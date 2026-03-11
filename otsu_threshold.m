function [bw, threshold] = otsu_threshold(img)
%OTSU_THRESHOLD Compute optimal threshold using Otsu's method.
%   [bw, threshold] = otsu_threshold(img)
%   Maximizes inter-class variance to find the best threshold separating
%   foreground and background.
%   img       - 2D grayscale image in [0,1] (double)
%   bw        - binary image (logical)
%   threshold - optimal threshold value in [0,1]

    num_bins = 256;
    [rows, cols] = size(img);
    total_pixels = rows * cols;

    % Compute histogram
    hist_counts = zeros(1, num_bins);
    for r = 1:rows
        for c = 1:cols
            bin = min(num_bins, max(1, round(img(r, c) * (num_bins - 1)) + 1));
            hist_counts(bin) = hist_counts(bin) + 1;
        end
    end

    prob = hist_counts / total_pixels;
    bin_centers = (0:num_bins-1) / (num_bins - 1);

    best_thresh = 0;
    max_variance = 0;

    cum_prob = 0;
    cum_mean = 0;
    global_mean = sum(prob .* bin_centers);

    for t = 1:num_bins - 1
        cum_prob = cum_prob + prob(t);
        cum_mean = cum_mean + prob(t) * bin_centers(t);

        if cum_prob == 0 || cum_prob == 1
            continue;
        end

        bg_mean = cum_mean / cum_prob;
        fg_mean = (global_mean - cum_mean) / (1 - cum_prob);

        between_var = cum_prob * (1 - cum_prob) * (bg_mean - fg_mean)^2;

        if between_var > max_variance
            max_variance = between_var;
            best_thresh = bin_centers(t);
        end
    end

    threshold = best_thresh;
    bw = img > threshold;
end
