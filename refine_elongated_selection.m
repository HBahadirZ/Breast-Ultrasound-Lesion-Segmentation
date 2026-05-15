function result_mask = refine_elongated_selection(result_mask, denoised, rows, cols, total_area, scale_factor, params, grad_mag)
% Try to split wide merged blobs and re-select a compact lesion.

    if sum(result_mask(:)) == 0
        return;
    end
    if nargin < 8 || isempty(grad_mag)
        grad_mag = [];
    end
    if ~isfield(params, 'elong_aspect_thresh'), params.elong_aspect_thresh = 2.02; end
    if ~isfield(params, 'elong_compact_thresh'), params.elong_compact_thresh = 0.42; end
    if ~isfield(params, 'elong_min_area_frac'), params.elong_min_area_frac = 0.006; end
    if ~isfield(params, 'split_radius_ref'), params.split_radius_ref = 2; end

    [rs, cs] = find(result_mask);
    area = numel(rs);
    if area < params.elong_min_area_frac * total_area
        return;
    end

    bb_h = max(rs) - min(rs) + 1;
    bb_w = max(cs) - min(cs) + 1;
    compactness = area / (bb_h * bb_w);
    aspect = max(bb_h, bb_w) / max(min(bb_h, bb_w), 1);
    elongated = (aspect >= params.elong_aspect_thresh) || (compactness < params.elong_compact_thresh);
    if ~elongated
        return;
    end

    r_split = max(2, round(params.split_radius_ref * scale_factor));
    split_bw = morph_open(result_mask, create_disk_se(r_split));
    [lm, nl] = connected_components(split_bw);

    line_len = max(7, round(9 * scale_factor));
    if mod(line_len, 2) == 0
        line_len = line_len + 1;
    end
    if nl < 2
        se_v = ones(line_len, 1);
        split_bw = morph_open(result_mask, se_v);
        [lm, nl] = connected_components(split_bw);
    end
    if nl < 2
        se_h = ones(1, line_len);
        split_bw = morph_open(result_mask, se_h);
        [lm, nl] = connected_components(split_bw);
    end
    if nl < 2
        return;
    end

    [alt_mask, ~] = score_all_candidates(lm, nl, rows, cols, denoised, 0.0, 'compact', [], grad_mag);
    alt_area = sum(alt_mask(:));
    if alt_area < 0.002 * total_area
        return;
    end

    [ar, ac] = find(alt_mask);
    alt_bb_h = max(ar) - min(ar) + 1;
    alt_bb_w = max(ac) - min(ac) + 1;
    alt_compact = alt_area / (alt_bb_h * alt_bb_w);

    % High bbox aspect on the original merge: trust compact re-score among parts.
    if aspect >= params.elong_aspect_thresh && alt_compact >= 0.26 && alt_area >= 0.003 * total_area
        result_mask = alt_mask;
        return;
    end

    more_compact = alt_compact > compactness + 0.02;
    much_smaller = alt_area <= 0.55 * area && alt_compact >= compactness - 0.06 && alt_area >= 0.003 * total_area;
    if more_compact || much_smaller
        result_mask = alt_mask;
    end
end
