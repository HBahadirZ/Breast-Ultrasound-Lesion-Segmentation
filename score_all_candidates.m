function [best_mask, best_score] = score_all_candidates( ...
        label_map, num_labels, img_rows, img_cols, intensity_img, score_offset, scoring_mode, max_area_frac, grad_mag)
% Score connected components and return the best.
% Optional grad_mag (same size as intensity_img): Sobel magnitude for boundary saliency.

    if nargin < 7 || isempty(scoring_mode)
        scoring_mode = 'default';
    end
    if nargin < 8 || isempty(max_area_frac)
        max_area_frac = 0.60;
    end
    if nargin < 9
        grad_mag = [];
    end

    total_area = img_rows * img_cols;
    global_mean_int = mean(intensity_img(:));
    img_center_r = img_rows / 2;
    img_center_c = img_cols / 2;
    max_dist = sqrt(img_center_r^2 + img_center_c^2);

    % Allow very small focal lesions (e.g. ~20 px at 128^2); 0.003 was dropping GT on some cases.
    min_area = max(16, 0.0012 * total_area);
    max_area = min(0.60 * total_area, max_area_frac * total_area);

    % Scale border margin with image size (reference: 3px at 128px)
    border_margin = max(2, round(3 * min(img_rows, img_cols) / 128));

    best_score = -inf;
    best_mask = false(img_rows, img_cols);

    % First pass: collect candidate info to adapt weights
    candidates = [];
    for k = 1:num_labels
        mask_k = (label_map == k);
        area = sum(mask_k(:));

        if area < min_area || area > max_area
            continue;
        end

        [rs, cs] = find(mask_k);

        % Border ratio
        bp = sum(rs <= border_margin | rs >= img_rows - border_margin + 1 | ...
                 cs <= border_margin | cs >= img_cols - border_margin + 1);
        br = bp / area;

        % Relaxed border rejection: tiny lesions near the top/skin line can have high br.
        if area < 0.0025 * total_area
            if br > 0.96
                continue;
            end
        elseif br > 0.70
            continue;
        end

        % Centroid distance
        centroid_r = mean(rs);
        centroid_c = mean(cs);
        dist = sqrt((centroid_r - img_center_r)^2 + (centroid_c - img_center_c)^2);
        dist_norm = dist / max_dist;

        % Store candidate info
        c_info = struct();
        c_info.label = k;
        c_info.area = area;
        c_info.br = br;
        c_info.dist_norm = dist_norm;
        c_info.rs = rs;
        c_info.cs = cs;
        candidates = [candidates, c_info];
    end

    if isempty(candidates)
        return;
    end

    % Adapt weights based on candidate distribution
    % If all candidates are near edges, reduce centrality/border bias
    % so that edge lesions can still be selected on their merits.
    all_dists = [candidates.dist_norm];
    min_candidate_dist = min(all_dists);

    % When the closest candidate to center is still far (>0.5), reduce
    % the centrality and border penalty weights, redistribute to
    % area/darkness which are more reliable indicators.
    if strcmp(scoring_mode, 'compact')
        % After splitting an elongated merged blob, prefer round-ish lesions.
        w_area       = 0.12;
        w_combined   = 0.30;
        w_compact    = 0.45;
        w_border     = 0.08;
        w_dist       = 0.05;
    elseif min_candidate_dist > 0.5
        w_area       = 0.45;
        w_combined   = 0.25;
        w_compact    = 0.20;
        w_border     = 0.05;
        w_dist       = 0.05;
    else
        w_area       = 0.45;
        w_combined   = 0.20;
        w_compact    = 0.15;
        w_border     = 0.15;
        w_dist       = 0.05;
    end

    % Second pass: score each candidate
    for ci = 1:length(candidates)
        c = candidates(ci);
        mask_k = (label_map == c.label);

        dist_score = 1 - c.dist_norm;

        % Compactness
        bb_h = max(c.rs) - min(c.rs) + 1;
        bb_w = max(c.cs) - min(c.cs) + 1;
        compactness = c.area / (bb_h * bb_w);

        % Area score (log scale)
        area_frac = c.area / total_area;
        area_score = min(1, log(1 + area_frac * 100) / log(1 + 35));

        % Darkness
        region_mean = mean(intensity_img(mask_k));
        darkness = max(0, min(1, (global_mean_int - region_mean) / global_mean_int));

        border_pen = 1 - c.br;
        if strcmp(scoring_mode, 'compact')
            combined = area_score * 0.5 + darkness * 0.5;
        else
            combined = area_score * 0.5 + darkness * 0.5;
        end

        % Penalize tall, dark, bottom-heavy blobs (posterior acoustic shadow
        % under a bright reflector) so a small hypoechoic lesion can win.
        shadow_pen = acoustic_shadow_suspicion( ...
            c.rs, bb_h, bb_w, c.area, total_area, img_rows, darkness);
        w_shadow = 0.32;
        if strcmp(scoring_mode, 'compact')
            w_shadow = 0.16;
        end

        r_ring = max(2, round(2 * min(img_rows, img_cols) / 128));
        se_r = create_disk_se(r_ring);
        dil_k = morph_dilate(mask_k, se_r);
        ring_k = dil_k & ~mask_k;
        if sum(ring_k(:)) >= 6
            mi = mean(intensity_img(mask_k));
            mr = mean(intensity_img(ring_k));
            ring_contrast = min(1, abs(mi - mr) / max(0.06, global_mean_int));
        else
            ring_contrast = 0;
        end

        edge_n = 0;
        if ~isempty(grad_mag)
            ero1 = morph_erode(mask_k, create_disk_se(1));
            bnd_k = mask_k & ~ero1;
            if sum(bnd_k(:)) >= 1
                edge_n = min(1, mean(grad_mag(bnd_k)) / 0.34);
            end
        end

        w_ring = 0.14;
        w_grad = 0;
        if ~isempty(grad_mag)
            w_grad = 0.13;
        end
        if strcmp(scoring_mode, 'compact')
            w_ring = 0.10;
            if ~isempty(grad_mag)
                w_grad = 0.10;
            end
        end

        score = w_area     * area_score + ...
                w_combined * combined + ...
                w_compact  * compactness + ...
                w_border   * border_pen + ...
                w_dist     * dist_score + ...
                w_ring     * ring_contrast + ...
                w_grad     * edge_n + ...
                score_offset - w_shadow * shadow_pen;

        % Favor tiny compact hypoechoic nodules vs. larger shadow/tissue fragments (e.g. image 15).
        if strcmp(scoring_mode, 'default') && area_frac <= 0.003 && compactness >= 0.40
            score = score + 0.11;
        end
        if strcmp(scoring_mode, 'default') && area_frac <= 0.0045 && compactness >= 0.35 && ring_contrast >= 0.22
            score = score + 0.07;
        end

        if score > best_score
            best_score = score;
            best_mask = mask_k;
        end
    end
end

function p = acoustic_shadow_suspicion(rs, bb_h, bb_w, area, total_area, img_rows, darkness)
% High when region looks like posterior shadow, not a focal lesion.
    p = 0;
    if area < 1
        return;
    end
    aspect = max(bb_h, bb_w) / max(min(bb_h, bb_w), 1);
    area_frac = area / total_area;
    centroid_r = mean(rs);
    pct_deep = sum(rs > 0.62 * img_rows) / area;
    margin = max(2, round(0.06 * img_rows));
    bottom_touch = sum(rs >= img_rows - margin) / area;

    if aspect >= 1.85
        p = p + 0.28 * min(1, (aspect - 1.85) / 2.3);
    end
    if centroid_r > 0.56 * img_rows && area_frac > 0.042
        p = p + 0.20;
    end
    if pct_deep > 0.20 && area_frac > 0.065
        p = p + 0.26;
    end
    if bottom_touch > 0.30 && aspect >= 1.65
        p = p + 0.20;
    end

    % Shadow is hypoechoic; scale penalty down if region is not clearly dark.
    p = p * (0.30 + 0.70 * min(1, darkness / 0.30));
    p = min(1, p);
end
