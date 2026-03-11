function processed = preprocess_image(img, params)
%Preprocess the image for the segmentation pipeline

    if nargin < 2, params = struct(); end
    if ~isfield(params, 'median_size'),  params.median_size = 7;    end
    if ~isfield(params, 'gauss_size'),   params.gauss_size  = 9;    end
    if ~isfield(params, 'gauss_sigma'),  params.gauss_sigma = 1.5;  end
    if ~isfield(params, 'clahe_tiles'),  params.clahe_tiles = 8;    end
    if ~isfield(params, 'clahe_clip'),   params.clahe_clip  = 0.01; end

    % Convert to grayscale if RGB
    if ndims(img) == 3
        img = 0.2989 * double(img(:,:,1)) + ...
              0.5870 * double(img(:,:,2)) + ...
              0.1140 * double(img(:,:,3));
    end

    % Normalize to double [0, 1]
    img = double(img);
    if max(img(:)) > 1
        img = img / 255.0;
    end

    % Step 1: Median filter for speckle noise reduction
    img = median_filter_custom(img, params.median_size);

    % Step 2: Gaussian smoothing
    g_kernel = build_gaussian_kernel(params.gauss_size, params.gauss_sigma);
    img = imfilter(img, g_kernel, 'replicate');

    % Step 3: Adaptive histogram equalization (CLAHE)
    processed = adaptive_histeq(img, params.clahe_tiles, params.clahe_clip);
end
