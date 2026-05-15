function q = lesion_candidate_quality(mask, denoised, grad_mag, total_area, scale_factor, rows, cols)
% Polarity-agnostic score: ring contrast, boundary gradient, compactness, area, centrality. 
% Used to compare hypo vs hyperechoic picks.

    [rs, cs] = find(mask);
    if isempty(rs)
        q = -inf;
        return;
    end

    img_center_r = rows / 2;
    img_center_c = cols / 2;
    max_dist = sqrt(img_center_r^2 + img_center_c^2);
    centroid_r = mean(rs);
    centroid_c = mean(cs);
    dist = sqrt((centroid_r - img_center_r)^2 + (centroid_c - img_center_c)^2);
    dist_norm = dist / max_dist;
    dist_score = 1 - dist_norm;

    r_ring = max(2, round(2 * scale_factor));
    se = create_disk_se(r_ring);
    dil = morph_dilate(mask, se);
    ring = dil & ~mask;
    ni = sum(mask(:));
    nr = sum(ring(:));

    gmean = mean(denoised(:));
    mi = mean(denoised(mask));
    if nr >= 5
        mr = mean(denoised(ring));
        contrast = abs(mi - mr);
    else
        contrast = abs(mi - gmean);
    end
    contrast_n = min(1, contrast / max(0.05, gmean));

    ero = morph_erode(mask, create_disk_se(1));
    bnd = mask & ~ero;
    if sum(bnd(:)) < 1
        gedge_n = 0;
    else
        gb = mean(grad_mag(bnd));
        gedge_n = min(1, gb / 0.35);
    end

    bb_h = max(rs) - min(rs) + 1;
    bb_w = max(cs) - min(cs) + 1;
    compactness = ni / (bb_h * bb_w);

    area_frac = ni / total_area;
    area_score = min(1, log(1 + area_frac * 100) / log(1 + 35));

    w_contrast = 0.36;
    w_edge = 0.26;
    w_compact = 0.22;
    w_area = 0.10;
    w_dist = 0.06;

    q = w_contrast * contrast_n + w_edge * gedge_n + w_compact * compactness + ...
        w_area * area_score + w_dist * dist_score;
end
