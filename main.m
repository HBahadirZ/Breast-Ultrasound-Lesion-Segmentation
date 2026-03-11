function main(image_dir)
%MAIN Entry point for breast ultrasound lesion segmentation.
%   main()             - processes images in the default 'Images' folder
%   main('path/dir')   - processes images in the specified directory
%
%   Reads all Test_Image_*.png files, segments lesions, saves results as
%   result_*.png, and computes IoU against ground truth masks if available.

    if nargin < 1
        image_dir = 'Images';
    end

    listing = dir(fullfile(image_dir, 'Test_Image_*.png'));
    if isempty(listing)
        fprintf('No Test_Image_*.png files found in "%s".\n', image_dir);
        return;
    end

    % Tuned parameters
    params = struct();
    params.median_size     = 5;
    params.gauss_sigma     = 1.0;
    params.local_win       = 31;
    params.adapt_alpha     = 0.80;
    params.se_radius_open  = 3;
    params.se_radius_close = 4;
    params.smooth_sigma    = 1.5;
    params.grow_alpha      = 0.92;
    params.grow_iters      = 2;
    params.grow_max_frac   = 0.15;

    num_images = length(listing);
    iou_values = zeros(1, num_images);
    has_gt = false(1, num_images);

    fprintf('=== Breast Ultrasound Lesion Segmentation ===\n');
    fprintf('Processing %d images from: %s\n\n', num_images, image_dir);

    for i = 1:num_images
        img_name = listing(i).name;
        img_path = fullfile(image_dir, img_name);

        tokens = regexp(img_name, 'Test_Image_(\d+)', 'tokens');
        if ~isempty(tokens)
            img_num = tokens{1}{1};
        else
            img_num = num2str(i);
        end

        fprintf('Processing %s ... ', img_name);

        img = imread(img_path);
        result_mask = segment_lesion(img, params);

        result_name = sprintf('result_%s.png', img_num);
        result_path = fullfile(image_dir, result_name);
        imwrite(uint8(result_mask) * 255, result_path);

        gt_name = sprintf('mask_%s.png', img_num);
        gt_path = fullfile(image_dir, gt_name);

        if exist(gt_path, 'file')
            gt = imread(gt_path);
            if ndims(gt) == 3
                gt = gt(:,:,1);
            end
            gt_binary = double(gt) > 128;

            iou_val = compute_iou(result_mask, gt_binary);
            iou_values(i) = iou_val;
            has_gt(i) = true;
            fprintf('IoU = %.4f  [saved: %s]\n', iou_val, result_name);
        else
            fprintf('[saved: %s] (no ground truth)\n', result_name);
        end
    end

    if any(has_gt)
        mean_iou = mean(iou_values(has_gt));
        fprintf('\n=== Results Summary ===\n');
        fprintf('Images with GT: %d / %d\n', sum(has_gt), num_images);
        fprintf('Mean IoU: %.4f\n', mean_iou);
    end

    fprintf('Done.\n');
end
