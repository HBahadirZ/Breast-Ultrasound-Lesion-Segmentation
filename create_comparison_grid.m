function create_comparison_grid(image_dir)
% Creates comparison grid images: Original | Ground Truth | Result | Overlay
% Saves both individual rows and a combined grid.

    if nargin < 1, image_dir = 'Images'; end
    out_dir = fullfile(image_dir, 'visuals');
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end

    img_nums = [5 3 1 20 18 14 9 15];
    ious =     [0.8202 0.7899 0.7842 0.7890 0.7558 0.6537 0.6207 0.3354];

    rows_collected = {};

    for idx = 1:length(img_nums)
        n = img_nums(idx);
        orig_path   = fullfile(image_dir, sprintf('Test_Image_%d.png', n));
        gt_path     = fullfile(image_dir, sprintf('mask_%d.png', n));
        result_path = fullfile(image_dir, sprintf('result_%d.png', n));

        if ~exist(orig_path, 'file') || ~exist(result_path, 'file')
            continue;
        end

        orig = imread(orig_path);
        if ndims(orig) ~= 3, orig = repmat(orig, [1 1 3]); end

        result = imread(result_path);
        if ndims(result) == 3, result = result(:,:,1); end
        result_bin = double(result) > 128;

        if exist(gt_path, 'file')
            gt = imread(gt_path);
            if ndims(gt) == 3, gt = gt(:,:,1); end
            gt_bin = double(gt) > 128;
        else
            gt_bin = zeros(size(result_bin));
        end

        [h, w, ~] = size(orig);

        gt_rgb = uint8(zeros(h, w, 3));
        gt_rgb(:,:,1) = uint8(gt_bin * 255);
        gt_rgb(:,:,2) = uint8(gt_bin * 255);
        gt_rgb(:,:,3) = uint8(gt_bin * 255);

        res_rgb = uint8(zeros(h, w, 3));
        res_rgb(:,:,1) = uint8(result_bin * 255);
        res_rgb(:,:,2) = uint8(result_bin * 255);
        res_rgb(:,:,3) = uint8(result_bin * 255);

        % Overlay: green=prediction, red fill for GT boundary region comparison
        overlay = orig;
        % Semi-transparent green overlay on prediction
        for ch = 1:3
            ov_ch = double(overlay(:,:,ch));
            if ch == 2
                ov_ch = ov_ch .* (1 - 0.35*result_bin) + 255*0.35*result_bin;
            else
                ov_ch = ov_ch .* (1 - 0.25*result_bin);
            end
            overlay(:,:,ch) = uint8(ov_ch);
        end
        % Red outline for GT
        gt_bound = morph_dilate(double(gt_bin), ones(3)) & ~gt_bin;
        gt_bound_thick = morph_dilate(double(gt_bound), ones(3));
        for ch = 1:3
            ov_ch = double(overlay(:,:,ch));
            if ch == 1
                ov_ch = ov_ch .* (1 - 0.9*gt_bound_thick) + 255*0.9*gt_bound_thick;
            else
                ov_ch = ov_ch .* (1 - 0.7*gt_bound_thick);
            end
            overlay(:,:,ch) = uint8(ov_ch);
        end

        gap = 4;
        white_gap = uint8(255 * ones(h, gap, 3));
        row_img = [orig, white_gap, gt_rgb, white_gap, res_rgb, white_gap, overlay];
        rows_collected{end+1} = row_img;

        fname = fullfile(out_dir, sprintf('compare_row_%d_iou%.0f.png', n, ious(idx)*100));
        imwrite(row_img, fname);
    end

    % Build a 4-row grid for the best 4 images (top results slide)
    if length(rows_collected) >= 4
        target_h = size(rows_collected{1}, 1);
        target_w = size(rows_collected{1}, 2);

        hgap = uint8(255 * ones(3, target_w, 3));
        grid4 = rows_collected{1};
        for k = 2:4
            row_k = rows_collected{k};
            [rh, rw, ~] = size(row_k);
            if rh ~= target_h || rw ~= target_w
                row_k = imresize_nearest(row_k, target_h, target_w);
            end
            grid4 = [grid4; hgap; row_k];
        end
        imwrite(grid4, fullfile(out_dir, 'comparison_grid_top4.png'));
    end

    % Build full 8-row grid
    if length(rows_collected) >= 2
        target_h = size(rows_collected{1}, 1);
        target_w = size(rows_collected{1}, 2);
        hgap = uint8(255 * ones(3, target_w, 3));
        grid_all = rows_collected{1};
        for k = 2:length(rows_collected)
            row_k = rows_collected{k};
            [rh, rw, ~] = size(row_k);
            if rh ~= target_h || rw ~= target_w
                row_k = imresize_nearest(row_k, target_h, target_w);
            end
            grid_all = [grid_all; hgap; row_k];
        end
        imwrite(grid_all, fullfile(out_dir, 'comparison_grid_all8.png'));
    end

    fprintf('Comparison grids saved to: %s\n', out_dir);
end

function out = imresize_nearest(img, target_h, target_w)
    [h, w, c] = size(img);
    row_idx = max(1, min(h, round((1:target_h) * h / target_h)));
    col_idx = max(1, min(w, round((1:target_w) * w / target_w)));
    out = img(row_idx, col_idx, :);
end
