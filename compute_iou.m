function iou = compute_iou(predicted, ground_truth)
%COMPUTE_IOU Pixel-level Intersection over Union.
%   iou = compute_iou(predicted, ground_truth)
%   Both inputs should be binary (logical or 0/1) of the same size.

    pred = predicted > 0;
    gt = ground_truth > 0;

    intersection = sum(pred(:) & gt(:));
    union = sum(pred(:) | gt(:));

    if union == 0
        iou = 1.0;  % both empty
    else
        iou = intersection / union;
    end
end
