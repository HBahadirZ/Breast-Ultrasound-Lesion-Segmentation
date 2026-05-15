function best_mask = select_best_lesion_candidate(ld, nd, lb, nb, denoised, grad_mag, rows, cols, total_area, scale_factor, max_area_frac)
% Pick one lesion among hypo-echoic and hypoerechoic CCs.
%   Uses polarity-agnostic cues: interior vs ring contrast, boundary gradient, compactness, and log area — no assumption that the lesion is dark.

    if nargin < 11 || isempty(max_area_frac)
        max_area_frac = 0.55;
    end

    min_area = max(16, 0.0012 * total_area);
    max_area = max_area_frac * total_area;
    border_margin = max(2, round(3 * min(rows, cols) / 128));

    merged_lm = [];
    nl = 0;
    if nd > 0 && nb > 0
        merged_lm = ld;
        off = max(ld(:));
        for k = 1:nb
            merged_lm(lb == k) = off + k;
        end
        nl = nd + nb;
    elseif nd > 0
        merged_lm = ld;
        nl = nd;
    elseif nb > 0
        merged_lm = lb;
        nl = nb;
    else
        best_mask = false(rows, cols);
        return;
    end

    best_q = -inf;
    best_mask = false(rows, cols);

    for k = 1:nl
        mask_k = (merged_lm == k);
        area = sum(mask_k(:));
        if area < min_area || area > max_area
            continue;
        end

        [rs, cs] = find(mask_k);
        bp = sum(rs <= border_margin | rs >= rows - border_margin + 1 | ...
                 cs <= border_margin | cs >= cols - border_margin + 1);
        br = bp / area;
        if area < 0.0025 * total_area
            if br > 0.96
                continue;
            end
        elseif br > 0.70
            continue;
        end

        q = lesion_candidate_quality(mask_k, denoised, grad_mag, total_area, scale_factor, rows, cols);
        if q > best_q
            best_q = q;
            best_mask = mask_k;
        end
    end
end
