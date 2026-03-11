function filled = fill_holes(bw)
%FILL_HOLES Fill holes in a binary image using border flood fill.
%   Flood-fills from all border pixels on the inverted mask.
%   Anything not reached by the flood fill is a hole and gets filled.

    [rows, cols] = size(bw);
    inv = ~bw;
    visited = false(rows, cols);

    % BFS queue seeded with all border background pixels
    queue_r = [];
    queue_c = [];

    for r = 1:rows
        if inv(r, 1)
            queue_r(end+1) = r; queue_c(end+1) = 1;
            visited(r, 1) = true;
        end
        if inv(r, cols)
            queue_r(end+1) = r; queue_c(end+1) = cols;
            visited(r, cols) = true;
        end
    end
    for c = 1:cols
        if inv(1, c) && ~visited(1, c)
            queue_r(end+1) = 1; queue_c(end+1) = c;
            visited(1, c) = true;
        end
        if inv(rows, c) && ~visited(rows, c)
            queue_r(end+1) = rows; queue_c(end+1) = c;
            visited(rows, c) = true;
        end
    end

    head = 1;
    dr = [-1, 1, 0, 0];
    dc = [0, 0, -1, 1];

    while head <= length(queue_r)
        cr = queue_r(head);
        cc = queue_c(head);
        head = head + 1;

        for d = 1:4
            nr = cr + dr(d);
            nc = cc + dc(d);
            if nr >= 1 && nr <= rows && nc >= 1 && nc <= cols && ...
               ~visited(nr, nc) && inv(nr, nc)
                visited(nr, nc) = true;
                queue_r(end+1) = nr;
                queue_c(end+1) = nc;
            end
        end
    end

    % Pixels that are background but not reachable from border are holes
    filled = bw | ~visited;
end
