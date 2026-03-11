function [best_mask, best_score] = score_all_candidates( ...
        label_map, num_labels, img_rows, img_cols, intensity_img, score_offset)
%SCORE_ALL_CANDIDATES Score connected components and return the best.

    total_area = img_rows * img_cols;
    global_mean_int = mean(intensity_img(:));
    img_center_r = img_rows / 2;
    img_center_c = img_cols / 2;
    max_dist = sqrt(img_center_r^2 + img_center_c^2);

    min_area = 0.003 * total_area;
    max_area = 0.60 * total_area;
    border_margin = 3;

    best_score = -inf;
    best_mask = false(img_rows, img_cols);

    for k = 1:num_labels
        mask_k = (label_map == k);
        area = sum(mask_k(:));

        if area < min_area || area > max_area
            continue;
        end

        [rs, cs] = find(mask_k);

        % Border rejection
        bp = sum(rs <= border_margin | rs >= img_rows - border_margin + 1 | ...
                 cs <= border_margin | cs >= img_cols - border_margin + 1);
        br = bp / area;
        if br > 0.50
            continue;
        end

        % Centroid distance
        centroid_r = mean(rs);
        centroid_c = mean(cs);
        dist = sqrt((centroid_r - img_center_r)^2 + (centroid_c - img_center_c)^2);
        dist_score = 1 - (dist / max_dist);

        % Compactness
        bb_h = max(rs) - min(rs) + 1;
        bb_w = max(cs) - min(cs) + 1;
        compactness = area / (bb_h * bb_w);

        % Area score (log scale)
        area_frac = area / total_area;
        area_score = min(1, log(1 + area_frac * 100) / log(1 + 35));

        % Darkness
        region_mean = mean(intensity_img(mask_k));
        darkness = max(0, min(1, (global_mean_int - region_mean) / global_mean_int));

        border_pen = 1 - br;
        combined = area_score * 0.5 + darkness * 0.5;

        score = 0.45 * area_score + ...
                0.20 * combined + ...
                0.15 * compactness + ...
                0.15 * border_pen + ...
                0.05 * dist_score + ...
                score_offset;

        if score > best_score
            best_score = score;
            best_mask = mask_k;
        end
    end
end
