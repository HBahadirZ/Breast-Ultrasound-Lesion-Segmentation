function save_intermediate_visuals(image_dir, img_nums)
% Saves intermediate pipeline stages for selected images to a 'visuals' subfolder.
% Usage: save_intermediate_visuals('Images', [5 3 15])

    if nargin < 1, image_dir = 'Images'; end
    if nargin < 2, img_nums = [5 3 15]; end

    out_dir = fullfile(image_dir, 'visuals');
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end

    params = struct();
    params.ref_size        = 128;
    params.median_size     = 5;
    params.gauss_sigma     = 1.0;
    params.local_win       = 31;
    params.adapt_alpha     = 0.77;
    params.se_radius_open  = 2;
    params.se_radius_close = 3;
    params.smooth_sigma    = 1.5;
    params.grow_alpha      = 0.94;
    params.grow_iters      = 3;
    params.grow_max_frac   = 0.32;
    params.overseg_frac    = 0.25;
    params.reconstruct_radius = 2;
    params.he_local_beta   = 1.06;

    for idx = 1:length(img_nums)
        n = img_nums(idx);
        img_path = fullfile(image_dir, sprintf('Test_Image_%d.png', n));
        if ~exist(img_path, 'file')
            fprintf('Skipping Test_Image_%d.png (not found)\n', n);
            continue;
        end

        fprintf('Generating visuals for Test_Image_%d ...\n', n);
        img = imread(img_path);
        prefix = fullfile(out_dir, sprintf('img%d', n));

        imwrite(img, [prefix '_0_original.png']);

        % --- Reproduce the pipeline with saves at each stage ---
        p = params;

        if ndims(img) == 3
            gray = 0.2989*double(img(:,:,1)) + 0.5870*double(img(:,:,2)) + 0.1140*double(img(:,:,3));
        else
            gray = double(img);
        end
        if max(gray(:)) > 1, gray = gray / 255.0; end

        [rows, cols] = size(gray);
        total_area = rows * cols;
        scale_factor = min(rows, cols) / p.ref_size;

        p.median_size = max(3, round_odd(p.median_size * scale_factor));
        p.gauss_sigma = p.gauss_sigma * scale_factor;
        p.local_win   = max(5, round_odd(p.local_win * scale_factor));
        p.se_radius_open  = max(1, round(p.se_radius_open  * scale_factor));
        p.se_radius_close = max(1, round(p.se_radius_close * scale_factor));
        p.smooth_sigma = p.smooth_sigma * scale_factor;

        imwrite(uint8(gray * 255), [prefix '_1_grayscale.png']);

        % Stage 1: Denoise
        denoised = median_filter_custom(gray, p.median_size);
        g_kernel = build_gaussian_kernel(2*ceil(2*p.gauss_sigma)+1, p.gauss_sigma);
        denoised = imfilter(denoised, g_kernel, 'replicate');
        imwrite(uint8(denoised * 255), [prefix '_2_denoised.png']);

        % Stage 2: Dual threshold
        win = p.local_win;
        if mod(win, 2) == 0, win = win + 1; end
        box_kernel = ones(win) / win^2;
        local_mean = imfilter(denoised, box_kernel, 'replicate');

        bw_local = denoised < local_mean * p.adapt_alpha;
        [bw_otsu_hi, ~] = otsu_threshold(denoised);
        bw_otsu = ~bw_otsu_hi;
        bw = bw_local & bw_otsu;
        bw_bright = (denoised > local_mean * p.he_local_beta) & bw_otsu_hi;

        imwrite(uint8(bw_local) * 255, [prefix '_3a_local_thresh.png']);
        imwrite(uint8(bw_otsu) * 255,  [prefix '_3b_otsu_dark.png']);
        imwrite(uint8(bw) * 255,       [prefix '_3c_combined_hypo.png']);
        imwrite(uint8(bw_bright) * 255, [prefix '_3d_bright_branch.png']);

        % Stage 3: Morphology
        se_open  = create_disk_se(p.se_radius_open);
        se_close = create_disk_se(p.se_radius_close);

        bw = morph_open(bw, se_open);
        bw = morph_close(bw, se_close);
        bw = fill_holes(bw);

        bw_bright = morph_open(bw_bright, se_open);
        bw_bright = morph_close(bw_bright, se_close);
        bw_bright = fill_holes(bw_bright);

        imwrite(uint8(bw) * 255,       [prefix '_4a_morph_hypo.png']);
        imwrite(uint8(bw_bright) * 255, [prefix '_4b_morph_bright.png']);

        % Stage 4: CC + selection
        grad_mag = gradient_magnitude(denoised);
        [label_map, num_labels] = connected_components(bw);
        [lm_he, n_he] = connected_components(bw_bright);

        % Save color-coded connected components
        save_cc_image([prefix '_5a_cc_labels.png'], label_map, num_labels, rows, cols);

        result_mask = pick_primary_or_bright_lesion(label_map, num_labels, lm_he, n_he, denoised, grad_mag, rows, cols, total_area, scale_factor);
        if sum(result_mask(:)) == 0
            result_mask = score_all_candidates(label_map, num_labels, rows, cols, denoised, 0.0, [], [], grad_mag);
        end
        result_mask = try_bright_nodule_escape(result_mask, denoised, rows, cols, total_area);

        if sum(result_mask(:)) == 0
            bw_fb1 = bw_otsu;
            bw_fb1 = morph_open(bw_fb1, create_disk_se(max(1, p.se_radius_open - 1)));
            bw_fb1 = morph_close(bw_fb1, se_close);
            bw_fb1 = fill_holes(bw_fb1);
            [lm1, nl1] = connected_components(bw_fb1);
            result_mask = score_all_candidates(lm1, nl1, rows, cols, denoised, 0.0, [], [], grad_mag);
        end
        if sum(result_mask(:)) == 0
            bw_fb2 = bw_local;
            bw_fb2 = morph_open(bw_fb2, create_disk_se(max(1, p.se_radius_open - 1)));
            bw_fb2 = morph_close(bw_fb2, se_close);
            bw_fb2 = fill_holes(bw_fb2);
            [lm2, nl2] = connected_components(bw_fb2);
            result_mask = score_all_candidates(lm2, nl2, rows, cols, denoised, 0.0, [], [], grad_mag);
        end
        if sum(result_mask(:)) == 0
            bw_fb3 = denoised < mean(denoised(:));
            bw_fb3 = fill_holes(bw_fb3);
            [lm3, nl3] = connected_components(bw_fb3);
            result_mask = score_all_candidates(lm3, nl3, rows, cols, denoised, 0.0, [], [], grad_mag);
        end

        imwrite(uint8(result_mask) * 255, [prefix '_5b_selected_candidate.png']);

        result_mask = refine_elongated_selection(result_mask, denoised, rows, cols, total_area, scale_factor, p, grad_mag);

        selected_area = sum(result_mask(:));
        if selected_area > p.overseg_frac * total_area
            tighter_alpha = p.adapt_alpha * 0.82;
            bw_tight = denoised < local_mean * tighter_alpha;
            bw_tight = bw_tight & result_mask;
            bw_tight = morph_open(bw_tight, create_disk_se(p.se_radius_open));
            bw_tight = morph_close(bw_tight, se_close);
            bw_tight = fill_holes(bw_tight);
            [lm_t, nl_t] = connected_components(bw_tight);
            tight_mask = score_all_candidates(lm_t, nl_t, rows, cols, denoised, 0.0, [], [], grad_mag);
            if sum(tight_mask(:)) > 0.003 * total_area
                result_mask = tight_mask;
            end
        end

        pre_grow_mask = result_mask;
        imwrite(uint8(pre_grow_mask) * 255, [prefix '_6a_before_region_grow.png']);

        % Stage 5: Region growing
        initial_area = sum(result_mask(:));
        grow_min_seed = max(55, 0.0034 * total_area);
        if initial_area < p.grow_max_frac * total_area && initial_area > 0
            if initial_area >= grow_min_seed
                bw_grow = denoised < local_mean * p.grow_alpha;
                grow_se = create_disk_se(max(1, round(2 * scale_factor)));
                n_grow = p.grow_iters;
            else
                bw_grow = denoised < local_mean * (p.grow_alpha * 0.902);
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

        imwrite(uint8(result_mask) * 255, [prefix '_6b_after_region_grow.png']);

        % Stage 5b: Reconstruction
        if p.reconstruct_radius > 0 && sum(result_mask(:)) > 0
            r_erode = max(1, round(p.reconstruct_radius * scale_factor));
            se_erode = create_disk_se(r_erode);
            seed = morph_erode(result_mask, se_erode);
            if sum(seed(:)) > 0
                se_unit = create_disk_se(1);
                result_mask = morph_reconstruct(seed, result_mask, se_unit);
            end
        end

        imwrite(uint8(result_mask) * 255, [prefix '_7_after_reconstruct.png']);

        % Stage 6: Smoothing
        sa_smooth = sum(result_mask(:));
        if sa_smooth > max(48, 0.0035 * total_area)
            smooth_sz = 2 * ceil(3 * p.smooth_sigma) + 1;
            smooth_kernel = build_gaussian_kernel(smooth_sz, p.smooth_sigma);
            smoothed = imfilter(double(result_mask), smooth_kernel, 'replicate');
            result_mask = smoothed > 0.5;
        end

        imwrite(uint8(result_mask) * 255, [prefix '_8_final.png']);

        % Save overlay: original with segmentation boundary in green
        overlay = img;
        if ndims(overlay) ~= 3
            overlay = repmat(overlay, [1 1 3]);
        end
        boundary = morph_dilate(double(result_mask), ones(3)) & ~result_mask;
        overlay(:,:,1) = uint8(double(overlay(:,:,1)) .* (1 - 0.8*double(boundary)));
        overlay(:,:,2) = uint8(min(255, double(overlay(:,:,2)) + 200*double(boundary)));
        overlay(:,:,3) = uint8(double(overlay(:,:,3)) .* (1 - 0.8*double(boundary)));
        imwrite(overlay, [prefix '_9_overlay.png']);

        % Save overlay with GT in red and prediction in green
        gt_path = fullfile(image_dir, sprintf('mask_%d.png', n));
        if exist(gt_path, 'file')
            gt = imread(gt_path);
            if ndims(gt) == 3, gt = gt(:,:,1); end
            gt_bin = double(gt) > 128;
            gt_bound = morph_dilate(double(gt_bin), ones(3)) & ~gt_bin;

            compare = img;
            if ndims(compare) ~= 3
                compare = repmat(compare, [1 1 3]);
            end
            % Green = prediction boundary, Red = GT boundary
            pred_bound = boundary;
            compare(:,:,1) = uint8(min(255, double(compare(:,:,1)) + 200*double(gt_bound)));
            compare(:,:,2) = uint8(min(255, double(compare(:,:,2)) + 200*double(pred_bound)));
            compare(:,:,3) = uint8(double(compare(:,:,3)) .* (1 - 0.7*double(gt_bound | pred_bound)));
            imwrite(compare, [prefix '_9b_gt_vs_pred.png']);
        end

        fprintf('  Saved visuals for image %d.\n', n);
    end
    fprintf('All visuals saved to: %s\n', out_dir);
end

function save_cc_image(filename, label_map, num_labels, rows, cols)
    rgb = zeros(rows, cols, 3, 'uint8');
    colors = [
        255 80 80;  80 255 80;  80 80 255;
        255 255 80; 255 80 255; 80 255 255;
        180 120 60; 120 60 180; 60 180 120;
        200 200 200; 255 160 80; 80 160 255
    ];
    nc = size(colors, 1);
    for k = 1:num_labels
        mask_k = label_map == k;
        c = colors(mod(k-1, nc)+1, :);
        for ch = 1:3
            channel = rgb(:,:,ch);
            channel(mask_k) = c(ch);
            rgb(:,:,ch) = channel;
        end
    end
    imwrite(rgb, filename);
end

function v = round_odd(x)
    v = 2 * floor(x / 2) + 1;
end
