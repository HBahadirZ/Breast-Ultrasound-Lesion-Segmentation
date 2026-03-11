function kernel = build_gaussian_kernel(ksize, sigma)
% Create a 2D Gaussian kernel.

    if nargin < 1, ksize = 9; end
    if nargin < 2, sigma = 1.5; end

    if mod(ksize, 2) == 0
        ksize = ksize + 1;
    end

    half = floor(ksize / 2);
    kernel = zeros(ksize, ksize);

    for i = 1:ksize
        for j = 1:ksize
            x = i - half - 1;
            y = j - half - 1;
            kernel(i, j) = exp(-(x^2 + y^2) / (2 * sigma^2));
        end
    end

    kernel = kernel / sum(kernel(:));
end
