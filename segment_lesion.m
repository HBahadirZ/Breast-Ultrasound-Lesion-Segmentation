function result_mask = segment_lesion(img, params)
% Full segmentation pipeline for one breast ultrasound image.

    if nargin < 2, params = struct(); end
    if ~isfield(params, 'median_size'),     params.median_size     = 5;    end
    if ~isfield(params, 'gauss_sigma'),     params.gauss_sigma     = 1.0;  end
    if ~isfield(params, 'local_win'),       params.local_win       = 31;   end
    if ~isfield(params, 'adapt_alpha'),     params.adapt_alpha     = 0.77; end
    if ~isfield(params, 'se_radius_open'),  params.se_radius_open  = 2;    end
    if ~isfield(params, 'se_radius_close'), params.se_radius_close = 3;    end
    if ~isfield(params, 'smooth_sigma'),    params.smooth_sigma    = 1.5;  end
    if ~isfield(params, 'grow_alpha'),      params.grow_alpha      = 0.94; end
    if ~isfield(params, 'grow_iters'),      params.grow_iters      = 3;    end
    if ~isfield(params, 'grow_max_frac'),   params.grow_max_frac   = 0.32; end
    if ~isfield(params, 'ref_size'),        params.ref_size        = 128;  end
    if ~isfield(params, 'overseg_frac'),   params.overseg_frac    = 0.25; end
    if ~isfield(params, 'reconstruct_radius'), params.reconstruct_radius = 2; end
    if ~isfield(params, 'elong_aspect_thresh'), params.elong_aspect_thresh = 2.02; end
    if ~isfield(params, 'elong_compact_thresh'), params.elong_compact_thresh = 0.42; end
    if ~isfield(params, 'elong_min_area_frac'), params.elong_min_area_frac = 0.006; end
    if ~isfield(params, 'split_radius_ref'), params.split_radius_ref = 2; end
    if ~isfield(params, 'he_local_beta'), params.he_local_beta = 1.06; end
    % Convert to grayscale double [0,1]
    if ndims(img) == 3
        img = 0.2989 * double(img(:,:,1)) + ...
              0.5870 * double(img(:,:,2)) + ...
              0.1140 * double(img(:,:,3));
    end
    img = double(img);
    if max(img(:)) > 1
        img = img / 255.0;
    end

    [rows, cols] = size(img);
    total_area = rows * cols;

    % Adaptive parameter scaling
    scale_factor = min(rows, cols) / params.ref_size;

    % Scale median filter size (must be odd, minimum 3)
    params.median_size = max(3, round_odd(params.median_size * scale_factor));

    % Scale Gaussian sigma proportionally
    params.gauss_sigma = params.gauss_sigma * scale_factor;

    % Scale local window size (must be odd, minimum 5)
    params.local_win = max(5, round_odd(params.local_win * scale_factor));

    % Scale morphological SE radii (minimum 1)
    params.se_radius_open  = max(1, round(params.se_radius_open  * scale_factor));
    params.se_radius_close = max(1, round(params.se_radius_close * scale_factor));

    % Scale smoothing sigma
    params.smooth_sigma = params.smooth_sigma * scale_factor;

    % Stage 1: Denoise
    denoised = median_filter_custom(img, params.median_size);
    g_kernel = build_gaussian_kernel(2*ceil(2*params.gauss_sigma)+1, params.gauss_sigma);
    denoised = imfilter(denoised, g_kernel, 'replicate');

    % Stage 2: Dual thresholding
    win = params.local_win;
    if mod(win, 2) == 0, win = win + 1; end
    box_kernel = ones(win) / win^2;
    local_mean = imfilter(denoised, box_kernel, 'replicate');

    bw_local = denoised < local_mean * params.adapt_alpha;

    [bw_otsu_hi, ~] = otsu_threshold(denoised);
    bw_otsu = ~bw_otsu_hi;

    bw = bw_local & bw_otsu;

    % Hyperechoic / isoechoic branch: brighter-than-local AND Otsu bright class
    bw_bright = (denoised > local_mean * params.he_local_beta) & bw_otsu_hi;

    % Stage 3: Morphological cleanup
    se_open = create_disk_se(params.se_radius_open);
    bw = morph_open(bw, se_open);

    se_close = create_disk_se(params.se_radius_close);
    bw = morph_close(bw, se_close);

    bw = fill_holes(bw);

    bw_bright = morph_open(bw_bright, se_open);
    bw_bright = morph_close(bw_bright, se_close);
    bw_bright = fill_holes(bw_bright);

    grad_mag = gradient_magnitude(denoised);

    % Stage 4: Connected components + polarity-agnostic selection
    [label_map, num_labels] = connected_components(bw);
    [lm_he, n_he] = connected_components(bw_bright);
    result_mask = pick_primary_or_bright_lesion(label_map, num_labels, lm_he, n_he, denoised, grad_mag, rows, cols, total_area, scale_factor);
    if sum(result_mask(:)) == 0
        result_mask = score_all_candidates(label_map, num_labels, rows, cols, denoised, 0.0, [], [], grad_mag);
    end
    result_mask = try_bright_nodule_escape(result_mask, denoised, rows, cols, total_area);

    % Stage 4b: Fallback for empty masks
    if sum(result_mask(:)) == 0
        % Fallback 1: use only Otsu (drop local adaptive requirement)
        bw_fb1 = bw_otsu;
        bw_fb1 = morph_open(bw_fb1, create_disk_se(max(1, params.se_radius_open - 1)));
        bw_fb1 = morph_close(bw_fb1, se_close);
        bw_fb1 = fill_holes(bw_fb1);
        [lm1, nl1] = connected_components(bw_fb1);
        result_mask = score_all_candidates(lm1, nl1, rows, cols, denoised, 0.0, [], [], grad_mag);
    end

    if sum(result_mask(:)) == 0
        % Fallback 2: use only local adaptive (drop Otsu requirement)
        bw_fb2 = bw_local;
        bw_fb2 = morph_open(bw_fb2, create_disk_se(max(1, params.se_radius_open - 1)));
        bw_fb2 = morph_close(bw_fb2, se_close);
        bw_fb2 = fill_holes(bw_fb2);
        [lm2, nl2] = connected_components(bw_fb2);
        result_mask = score_all_candidates(lm2, nl2, rows, cols, denoised, 0.0, [], [], grad_mag);
    end

    if sum(result_mask(:)) == 0
        % Fallback 3 (last resort): threshold at the global mean intensity
        bw_fb3 = denoised < mean(denoised(:));
        bw_fb3 = fill_holes(bw_fb3);
        [lm3, nl3] = connected_components(bw_fb3);
        result_mask = score_all_candidates(lm3, nl3, rows, cols, denoised, 0.0, [], [], grad_mag);
    end

    % Stage 4c: Elongated merged blob -> split + compact re-scoring
    result_mask = refine_elongated_selection(result_mask, denoised, rows, cols, total_area, scale_factor, params, grad_mag);

    % Stage 4d: Oversegmentation guard
    selected_area = sum(result_mask(:));
    if selected_area > params.overseg_frac * total_area
        % Tighten: use a stricter local adaptive threshold (lower alpha)
        tighter_alpha = params.adapt_alpha * 0.82;
        bw_tight = denoised < local_mean * tighter_alpha;
        % Restrict to the oversegmented region
        bw_tight = bw_tight & result_mask;
        bw_tight = morph_open(bw_tight, create_disk_se(params.se_radius_open));
        bw_tight = morph_close(bw_tight, se_close);
        bw_tight = fill_holes(bw_tight);
        [lm_t, nl_t] = connected_components(bw_tight);
        tight_mask = score_all_candidates(lm_t, nl_t, rows, cols, denoised, 0.0, [], [], grad_mag);
        % Only accept the tighter result if it found something reasonable
        tight_area = sum(tight_mask(:));
        if tight_area > 0.003 * total_area
            result_mask = tight_mask;
        end
    end

    % Stage 5: Region growing for small-medium regions
    initial_area = sum(result_mask(:));
    grow_min_seed = max(55, 0.0034 * total_area);
    if initial_area < params.grow_max_frac * total_area && initial_area > 0
        if initial_area >= grow_min_seed
            bw_grow = denoised < local_mean * params.grow_alpha;
            grow_se = create_disk_se(max(1, round(2 * scale_factor)));
            n_grow = params.grow_iters;
        else
            % Tiny seed: strict threshold + small SE + local ROI so shadow does not flood in.
            bw_grow = denoised < local_mean * (params.grow_alpha * 0.902);
            grow_se = create_disk_se(1);
            n_grow = 3;
            roi_lim = morph_dilate(result_mask, create_disk_se(max(3, round(22 * scale_factor))));
            bw_grow = bw_grow & roi_lim;
        end
        for iter = 1:n_grow
            expanded = morph_dilate(double(result_mask), grow_se);
            result_mask = (expanded > 0) & (bw_grow | result_mask);
        end
        result_mask = fill_holes(result_mask);
    end

    % Stage 5b: Morphological reconstruction (trim thin false lobes)
    if params.reconstruct_radius > 0 && sum(result_mask(:)) > 0
        r_erode = max(1, round(params.reconstruct_radius * scale_factor));
        se_erode = create_disk_se(r_erode);
        seed = morph_erode(result_mask, se_erode);
        if sum(seed(:)) > 0
            se_unit = create_disk_se(1);
            result_mask = morph_reconstruct(seed, result_mask, se_unit);
        end
    end

    % Stage 6: Boundary smoothing (skip for tiny masks: Gaussian can erase them)
    sa_smooth = sum(result_mask(:));
    if sa_smooth > max(48, 0.0035 * total_area)
        smooth_sz = 2 * ceil(3 * params.smooth_sigma) + 1;
        smooth_kernel = build_gaussian_kernel(smooth_sz, params.smooth_sigma);
        smoothed = imfilter(double(result_mask), smooth_kernel, 'replicate');
        result_mask = smoothed > 0.5;
    end
end

function v = round_odd(x)
% Round to nearest odd integer.
    v = 2 * floor(x / 2) + 1;
end
