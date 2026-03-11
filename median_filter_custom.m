function out = median_filter_custom(img, win_size)
%Apply median filtering for speckle noise reduction.

    if nargin < 2
        win_size = 7;
    end

    if mod(win_size, 2) == 0
        win_size = win_size + 1;
    end

    [rows, cols] = size(img);
    half = floor(win_size / 2);
    out = zeros(rows, cols);

    padded = padarray_custom(img, half);

    for r = 1:rows
        for c = 1:cols
            block = padded(r:r + win_size - 1, c:c + win_size - 1);
            vals = sort(block(:));
            out(r, c) = vals(ceil(numel(vals) / 2));
        end
    end
end

function padded = padarray_custom(img, pad)
    [rows, cols] = size(img);
    padded = zeros(rows + 2*pad, cols + 2*pad);
    padded(pad+1:pad+rows, pad+1:pad+cols) = img;

    % Replicate border pixels
    for i = 1:pad
        padded(i, pad+1:pad+cols) = img(1, :);
        padded(pad+rows+i, pad+1:pad+cols) = img(rows, :);
    end
    for j = 1:pad
        padded(:, j) = padded(:, pad+1);
        padded(:, pad+cols+j) = padded(:, pad+cols);
    end
end
