function result_mask = pick_primary_or_bright_lesion(ld, nd, lb, nb, denoised, grad_mag, rows, cols, total_area, scale_factor)
% Classic hypo-echoic scoring first; hyperechoic CCs
%   override only when their polarity-agnostic quality clearly beats the dark pick
%   (handles isoechoic nodules on unseen tests without discarding dark lesions).

    mask_dark = score_all_candidates(ld, nd, rows, cols, denoised, 0.0, [], [], grad_mag);
    % Cap bright CC size so we prefer focal nodules over large bright tissue sheets
    mask_bright = select_best_lesion_candidate([], 0, lb, nb, denoised, grad_mag, rows, cols, total_area, scale_factor, 0.052);

    if sum(mask_bright(:)) < 1
        result_mask = mask_dark;
        return;
    end
    if sum(mask_dark(:)) < 1
        result_mask = mask_bright;
        return;
    end

    qd = lesion_candidate_quality(mask_dark, denoised, grad_mag, total_area, scale_factor, rows, cols);
    qb = lesion_candidate_quality(mask_bright, denoised, grad_mag, total_area, scale_factor, rows, cols);
    ad = sum(mask_dark(:));
    ab = sum(mask_bright(:));

    margin = 0.051;
    ab_min = 0.002 * total_area;
    ab_max = 0.053 * total_area;

    if ab >= ab_min && ab <= ab_max && qb > qd + margin
        result_mask = mask_bright;
    else
        result_mask = mask_dark;
    end
end
