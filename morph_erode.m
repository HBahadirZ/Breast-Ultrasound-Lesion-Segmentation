function out = morph_erode(bw, se)
%MORPH_ERODE Erode a binary image with a structuring element.
%   out = morph_erode(bw, se)
%   A pixel is 1 in the output only if ALL pixels under the SE are 1.

    [rows, cols] = size(bw);
    [se_h, se_w] = size(se);
    pad_r = floor(se_h / 2);
    pad_c = floor(se_w / 2);

    padded = zeros(rows + 2*pad_r, cols + 2*pad_c);
    padded(pad_r+1:pad_r+rows, pad_c+1:pad_c+cols) = bw;

    out = zeros(rows, cols);
    se_sum = sum(se(:));

    for r = 1:rows
        for c = 1:cols
            block = padded(r:r+se_h-1, c:c+se_w-1);
            if sum(block(:) .* se(:)) == se_sum
                out(r, c) = 1;
            end
        end
    end
end
