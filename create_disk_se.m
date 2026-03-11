function se = create_disk_se(radius)
%CREATE_DISK_SE Create a disk-shaped binary structuring element.
%   se = create_disk_se(radius)
%   radius - radius of the disk in pixels (default 5)

    if nargin < 1, radius = 5; end

    diameter = 2 * radius + 1;
    se = zeros(diameter, diameter);

    for i = 1:diameter
        for j = 1:diameter
            dist = sqrt((i - radius - 1)^2 + (j - radius - 1)^2);
            if dist <= radius
                se(i, j) = 1;
            end
        end
    end
end
