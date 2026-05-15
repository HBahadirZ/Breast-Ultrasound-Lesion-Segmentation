function g = gradient_magnitude(img)
% Sobel gradient magnitude (uses imfilter only).
    gx = imfilter(img, [-1 0 1; -2 0 2; -1 0 1] / 8, 'replicate');
    gy = imfilter(img, [-1 -2 -1; 0 0 0; 1 2 1] / 8, 'replicate');
    g = sqrt(gx .* gx + gy .* gy);
end
