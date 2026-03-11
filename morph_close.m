function out = morph_close(bw, se)
%MORPH_CLOSE Morphological closing (dilation then erosion).
%   Fills small gaps and holes in foreground regions.

    out = morph_dilate(bw, se);
    out = morph_erode(out, se);
end
