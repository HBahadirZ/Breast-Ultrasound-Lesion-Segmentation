function [label_map, num_labels] = connected_components(bw)
%CONNECTED_COMPONENTS 8-connected component labeling using BFS.
%   [label_map, num_labels] = connected_components(bw)
%   bw         - binary image (logical or 0/1)
%   label_map  - matrix of same size with integer labels (0 = background)
%   num_labels - total number of connected components found

    [rows, cols] = size(bw);
    label_map = zeros(rows, cols);
    current_label = 0;

    % 8-connectivity offsets
    dr = [-1, -1, -1, 0, 0, 1, 1, 1];
    dc = [-1,  0,  1,-1, 1,-1, 0, 1];

    for r = 1:rows
        for c = 1:cols
            if bw(r, c) && label_map(r, c) == 0
                current_label = current_label + 1;
                % BFS from this pixel
                queue_r = r;
                queue_c = c;
                label_map(r, c) = current_label;
                head = 1;

                while head <= length(queue_r)
                    cr = queue_r(head);
                    cc = queue_c(head);
                    head = head + 1;

                    for d = 1:8
                        nr = cr + dr(d);
                        nc = cc + dc(d);
                        if nr >= 1 && nr <= rows && nc >= 1 && nc <= cols && ...
                           bw(nr, nc) && label_map(nr, nc) == 0
                            label_map(nr, nc) = current_label;
                            queue_r(end+1) = nr;
                            queue_c(end+1) = nc;
                        end
                    end
                end
            end
        end
    end

    num_labels = current_label;
end
