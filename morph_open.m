function out = morph_open(bw, se)
% Morphological opening (erosion then dilation).
%   Removes small foreground objects / noise.

    out = morph_erode(bw, se);
    out = morph_dilate(out, se);
end
