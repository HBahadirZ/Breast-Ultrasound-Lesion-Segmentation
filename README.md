# Breast Ultrasound Lesion Segmentation

MATLAB project for automated lesion segmentation in breast ultrasound images using a fully hand-crafted pipeline.

## Requirements

- MATLAB (tested on R2025b)
- Image Processing Toolbox (used only for `imread`, `imwrite`, and `imfilter`)

## How To Run

1. Open MATLAB and navigate to the project folder:

```matlab
cd('path/to/BreastCancer')
```

2. Run the main script:

```matlab
main()
```

This processes all `Test_Image_*.png` files in the `Images` folder.

3. To process images from a different folder:

```matlab
main('path/to/your/images')
```

4. Results are saved as `result_N.png` in the same directory as the input images.

## Input Format

- Grayscale PNG images named `Test_Image_N.png`
- Optional ground-truth masks named `mask_N.png` (binary, white = lesion)

## Output

- Binary segmentation masks saved as `result_N.png` (white = lesion, black = background)
- Per-image IoU scores printed to console (when ground truth is available)
- Mean IoU printed at the end

## Algorithm Overview

The pipeline contains six main stages.

### 1) Preprocessing

- Custom median filter removes ultrasound speckle noise
- Gaussian smoothing further reduces noise
- Spatial parameters (filter sizes, sigmas, structuring-element radii) scale with image size

### 2) Segmentation (Dual Hypotheses)

- **Hypoechoic (dark) branch:** pixel darker than `0.77 * local_mean` and in Otsu dark class
- **Hyperechoic/isoechoic (bright) branch:** pixel brighter than `1.06 * local_mean` and in Otsu bright class
- Both branches go through identical morphological cleanup

### 3) Morphological Cleanup (From Scratch)

- Opening (`erode -> dilate`) removes small noise
- Closing (`dilate -> erode`) fills small gaps
- Hole filling via border flood-fill creates solid regions

### 4) Region Selection

- 8-connected components using BFS labeling
- Candidate scoring uses area, darkness, compactness, border penalty, and shadow penalties
- Adaptive weighting reduces edge penalties when all candidates are near borders
- Dark and bright best-candidates are compared by quality
- Fallback chain if empty result:
  - Otsu-only
  - Local-adaptive-only
  - Global-mean threshold

### 4f) Oversegmentation Guard

- If selected region exceeds 25% of image area, re-threshold more aggressively inside that region
- Keep original region if aggressive tightening removes everything

### 5) Region Growing

- Dilate-and-intersect with relaxed threshold for a few iterations to recover edges
- Very small seeds use stricter growth and a local ROI to avoid leakage into acoustic shadow

### 5b) Appendage Trimming (Morphological Reconstruction)

- Erode mask to create seed
- Geodesically dilate seed inside original mask until stable
- Removes thin-neck false appendages

### 6) Boundary Smoothing

- Gaussian smoothing on binary mask
- Re-threshold at 0.5 for smoother contours
- Skipped for very small masks to avoid erasing lesion

## Custom Implementations

All major functions are implemented from scratch:

- `median_filter_custom.m` - custom sliding-window median filter
- `build_gaussian_kernel.m` - 2D Gaussian kernel construction
- `otsu_threshold.m` - Otsu threshold via inter-class variance
- `gradient_magnitude.m` - Sobel gradient magnitude
- `lesion_candidate_quality.m` - polarity-agnostic quality score
- `pick_primary_or_bright_lesion.m` - dark vs bright candidate decision
- `select_best_lesion_candidate.m` - best connected component from merged labels
- `morph_erode.m` - binary erosion
- `morph_dilate.m` - binary dilation
- `morph_open.m` - morphological opening
- `morph_close.m` - morphological closing
- `morph_reconstruct.m` - geodesic reconstruction (binary)
- `fill_holes.m` - border flood-fill hole filling
- `create_disk_se.m` - disk structuring element creation
- `connected_components.m` - 8-connected component labeling (BFS)
- `score_all_candidates.m` - multi-feature candidate scoring
- `refine_elongated_selection.m` - elongated-merge refinement
- `try_bright_nodule_escape.m` - localized bright-core recovery
- `compute_iou.m` - pixel-level IoU computation

Only `imread`, `imwrite`, and `imfilter` are used from MATLAB libraries.

## Final Report

### Project Goal

Build an automated breast ultrasound lesion segmentation pipeline that outputs binary lesion masks and is evaluated by pixel-level IoU against ground truth.

### Approach Summary

The final method combines:

- Resolution-adaptive denoising
- Dual-polarity thresholding (dark + bright lesion hypotheses)
- Morphological cleanup and connected-component analysis
- Feature-based candidate selection
- Region growing and reconstruction-based refinement
- Boundary smoothing

Key robustness choices:

- Compare best dark and bright candidates instead of assuming lesions are always dark
- Adaptive scoring behavior when candidates are near borders
- Fallback thresholding chain to always return a mask

### Quantitative Results (8 Test Images)

| Image | IoU |
| --- | ---: |
| 5 | 0.82 |
| 3 | 0.79 |
| 20 | 0.79 |
| 1 | 0.78 |
| 18 | 0.76 |
| 14 | 0.65 |
| 9 | 0.62 |
| 15 | 0.34 |

**Mean IoU:** `0.69`

### Visual Results

Top 4 performing segmentations:

![Top 4 IoU comparisons](Images/visuals/comparison_grid_top4.png)

All 8 test-image comparisons:

![All 8 IoU comparisons](Images/visuals/comparison_grid_all8.png)

Representative best-case row (Image 5, IoU 0.82):

![Image 5 comparison row](Images/visuals/compare_row_5_iou82.png)

Representative hard-case row (Image 15, IoU 0.34):

![Image 15 comparison row](Images/visuals/compare_row_15_iou34.png)

Pipeline snapshots (Image 5):

<p align="center">
  <img src="Images/visuals/img5_0_original.png" alt="Image 5 original" width="24%" />
  <img src="Images/visuals/img5_2_denoised.png" alt="Image 5 denoised" width="24%" />
  <img src="Images/visuals/img5_8_final.png" alt="Image 5 final mask" width="24%" />
  <img src="Images/visuals/img5_9b_gt_vs_pred.png" alt="Image 5 prediction vs ground truth" width="24%" />
</p>

Pipeline snapshots (Image 15 hard case):

<p align="center">
  <img src="Images/visuals/img15_0_original.png" alt="Image 15 original" width="24%" />
  <img src="Images/visuals/img15_2_denoised.png" alt="Image 15 denoised" width="24%" />
  <img src="Images/visuals/img15_8_final.png" alt="Image 15 final mask" width="24%" />
  <img src="Images/visuals/img15_9b_gt_vs_pred.png" alt="Image 15 prediction vs ground truth" width="24%" />
</p>

### Interpretation

- Strong performance on medium-to-large lesions with clearer contrast
- Best-case overlap reaches 0.82 IoU
- Hardest cases are tiny/low-contrast lesions where small boundary offsets cause large IoU drops
- Moderate failure mode: over-segmentation into nearby similar-intensity tissue

### Main Contributions

- End-to-end from-scratch lesion segmentation system
- Dual-polarity lesion handling (hypoechoic and hyperechoic)
- Multi-feature candidate ranking with adaptive behavior
- Robust fallback strategy that guarantees output
- Scale-aware parameters for resolution generalization

### Limitations

- Tiny, faint lesions remain difficult for threshold-heavy methods
- Region growing can occasionally leak into similar adjacent tissue
- Evaluation set is small (8 images), so broader validation is still needed

### Future Work

- Add texture descriptors for better tissue discrimination
- Use multi-scale analysis for small-lesion recovery
- Add contour-evolution refinement (active contour / level-set style)
- Evaluate on larger and more diverse ultrasound datasets

## File List

- `main.m` - entry point script
- `segment_lesion.m` - full segmentation pipeline
- `median_filter_custom.m` - custom median filter
- `build_gaussian_kernel.m` - Gaussian kernel builder
- `otsu_threshold.m` - Otsu thresholding
- `gradient_magnitude.m` - Sobel gradient magnitude
- `lesion_candidate_quality.m` - region quality metric
- `pick_primary_or_bright_lesion.m` - hypo vs hyper selection
- `select_best_lesion_candidate.m` - best candidate from CCs
- `morph_erode.m` - binary erosion
- `morph_dilate.m` - binary dilation
- `morph_open.m` - morphological opening
- `morph_close.m` - morphological closing
- `morph_reconstruct.m` - geodesic reconstruction
- `fill_holes.m` - hole filling
- `create_disk_se.m` - disk structuring element
- `connected_components.m` - connected-component labeling
- `score_all_candidates.m` - region scoring and selection
- `refine_elongated_selection.m` - elongated-merge refinement
- `try_bright_nodule_escape.m` - bright-core rescue
- `compute_iou.m` - IoU metric
- `README.md` - project documentation
