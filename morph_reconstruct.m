function out = morph_reconstruct(seed, mask, se)
% Geodesic dilation of seed constrained to mask until stable.
%   Repeatedly dilates seed with se and intersects with mask (standard binary reconstruction).
%   Stops when no change or after rows+cols iterations.

    seed = logical(seed);
    mask = logical(mask);
    out = seed & mask;
    max_iter = sum(size(mask));
    for iter = 1:max_iter
        dil = morph_dilate(double(out), se);
        next = logical(dil) & mask;
        if isequal(next, out)
            break;
        end
        out = next;
    end
end
