function result_mask = segment_lesion(img, params)
%SEGMENT_LESION Full segmentation pipeline for one breast ultrasound image.
%   Combines local adaptive thresholding with Otsu's method, followed by
%   morphological cleanup, region selection, and region growing.

    if nargin < 2, params = struct(); end
    if ~isfield(params, 'median_size'),     params.median_size     = 5;    end
    if ~isfield(params, 'gauss_sigma'),     params.gauss_sigma     = 1.0;  end
    if ~isfield(params, 'local_win'),       params.local_win       = 31;   end
    if ~isfield(params, 'adapt_alpha'),     params.adapt_alpha     = 0.80; end
    if ~isfield(params, 'se_radius_open'),  params.se_radius_open  = 3;    end
    if ~isfield(params, 'se_radius_close'), params.se_radius_close = 4;    end
    if ~isfield(params, 'smooth_sigma'),    params.smooth_sigma    = 1.5;  end
    if ~isfield(params, 'grow_alpha'),      params.grow_alpha      = 0.92; end
    if ~isfield(params, 'grow_iters'),      params.grow_iters      = 2;    end
    if ~isfield(params, 'grow_max_frac'),   params.grow_max_frac   = 0.15; end

    % --- Convert to grayscale double [0,1] ---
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

    % --- Stage 1: Denoise ---
    denoised = median_filter_custom(img, params.median_size);
    g_kernel = build_gaussian_kernel(2*ceil(2*params.gauss_sigma)+1, params.gauss_sigma);
    denoised = imfilter(denoised, g_kernel, 'replicate');

    % --- Stage 2: Dual thresholding ---
    win = params.local_win;
    if mod(win, 2) == 0, win = win + 1; end
    box_kernel = ones(win) / win^2;
    local_mean = imfilter(denoised, box_kernel, 'replicate');

    bw_local = denoised < local_mean * params.adapt_alpha;

    [bw_otsu, ~] = otsu_threshold(denoised);
    bw_otsu = ~bw_otsu;

    bw = bw_local & bw_otsu;

    % --- Stage 3: Morphological cleanup ---
    se_open = create_disk_se(params.se_radius_open);
    bw = morph_open(bw, se_open);

    se_close = create_disk_se(params.se_radius_close);
    bw = morph_close(bw, se_close);

    bw = fill_holes(bw);

    % --- Stage 4: Connected component labeling and region selection ---
    [label_map, num_labels] = connected_components(bw);
    result_mask = score_all_candidates(label_map, num_labels, rows, cols, denoised, 0.0);

    % --- Stage 5: Region growing for small-medium regions ---
    initial_area = sum(result_mask(:));
    if initial_area < params.grow_max_frac * total_area && initial_area > 0
        bw_grow = denoised < local_mean * params.grow_alpha;
        grow_se = create_disk_se(2);
        for iter = 1:params.grow_iters
            expanded = morph_dilate(double(result_mask), grow_se);
            result_mask = (expanded > 0) & (bw_grow | result_mask);
        end
        result_mask = fill_holes(result_mask);
    end

    % --- Stage 6: Boundary smoothing ---
    smooth_sz = 2 * ceil(3 * params.smooth_sigma) + 1;
    smooth_kernel = build_gaussian_kernel(smooth_sz, params.smooth_sigma);
    smoothed = imfilter(double(result_mask), smooth_kernel, 'replicate');
    result_mask = smoothed > 0.5;
end
