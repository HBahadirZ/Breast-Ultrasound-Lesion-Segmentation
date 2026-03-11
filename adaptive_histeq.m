function out = adaptive_histeq(img, num_tiles, clip_limit)
% Contrast-Limited Adaptive Histogram Equalization (CLAHE).

    if nargin < 2, num_tiles = 8; end
    if nargin < 3, clip_limit = 0.01; end

    [rows, cols] = size(img);
    num_bins = 256;

    tile_h = floor(rows / num_tiles);
    tile_w = floor(cols / num_tiles);

    % Compute the mapping (CDF) for each tile
    mappings = zeros(num_tiles, num_tiles, num_bins);

    for tr = 1:num_tiles
        for tc = 1:num_tiles
            r1 = (tr - 1) * tile_h + 1;
            c1 = (tc - 1) * tile_w + 1;
            r2 = min(tr * tile_h, rows);
            c2 = min(tc * tile_w, cols);

            tile = img(r1:r2, c1:c2);
            mappings(tr, tc, :) = compute_clipped_cdf(tile(:), num_bins, clip_limit);
        end
    end

    out = zeros(rows, cols);

    for r = 1:rows
        for c = 1:cols
            % Determine which tile centers this pixel is between
            tr = (r - 0.5) / tile_h - 0.5;
            tc = (c - 0.5) / tile_w - 0.5;

            tr1 = max(1, floor(tr) + 1);
            tr2 = min(num_tiles, tr1 + 1);
            tc1 = max(1, floor(tc) + 1);
            tc2 = min(num_tiles, tc1 + 1);

            % Interpolation weights
            wr = tr - (tr1 - 1);
            wr = max(0, min(1, wr));
            wc = tc - (tc1 - 1);
            wc = max(0, min(1, wc));

            bin = min(num_bins, max(1, round(img(r, c) * (num_bins - 1)) + 1));

            % Bilinear interpolation of the four surrounding tile mappings
            val_tl = mappings(tr1, tc1, bin);
            val_tr = mappings(tr1, tc2, bin);
            val_bl = mappings(tr2, tc1, bin);
            val_br = mappings(tr2, tc2, bin);

            top = val_tl * (1 - wc) + val_tr * wc;
            bot = val_bl * (1 - wc) + val_br * wc;
            out(r, c) = top * (1 - wr) + bot * wr;
        end
    end

    out = max(0, min(1, out));
end

function cdf = compute_clipped_cdf(pixels, num_bins, clip_limit)
    hist_counts = zeros(1, num_bins);
    n = numel(pixels);

    for i = 1:n
        bin = min(num_bins, max(1, round(pixels(i) * (num_bins - 1)) + 1));
        hist_counts(bin) = hist_counts(bin) + 1;
    end

    % Clip the histogram and redistribute excess
    clip_val = max(1, round(clip_limit * n));
    excess = 0;
    for i = 1:num_bins
        if hist_counts(i) > clip_val
            excess = excess + hist_counts(i) - clip_val;
            hist_counts(i) = clip_val;
        end
    end
    hist_counts = hist_counts + floor(excess / num_bins);

    % Compute CDF
    cdf = cumsum(hist_counts);
    cdf = cdf / cdf(end);
end
