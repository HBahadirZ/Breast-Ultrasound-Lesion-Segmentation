========================================================
  Breast Ultrasound Lesion Segmentation
  ENSC 474/895 - Course Project
========================================================

REQUIREMENTS
------------
- MATLAB R2020b or later (tested on R2025b)
- Image Processing Toolbox (only for imfilter, imread, imwrite)

HOW TO RUN
----------
1. Open MATLAB and navigate to this project folder:
      cd('path/to/BreastCancer')

2. Run the main script:
      main()
   This processes all Test_Image_*.png files in the 'Images' folder.

3. To process images from a different folder:
      main('path/to/your/images')

4. Results are saved as result_N.png in the same directory as the input
   images, where N matches the image number.

INPUT FORMAT
------------
- Grayscale PNG images named Test_Image_N.png
- Ground truth masks (optional) named mask_N.png (binary, white=lesion)

OUTPUT
------
- Binary segmentation masks saved as result_N.png (white=lesion, black=background)
- Per-image IoU scores printed to the console (when ground truth is available)
- Mean IoU printed at the end

ALGORITHM OVERVIEW
------------------
The algorithm uses a multi-stage pipeline:

  1. PREPROCESSING
     - Custom 5x5 median filter removes ultrasound speckle noise
     - Gaussian smoothing (sigma=1.0) further reduces noise

  2. SEGMENTATION (Dual Thresholding)
     - Local adaptive threshold: pixels darker than 80% of their
       local neighborhood mean (31x31 window) are marked as candidates
     - Global Otsu threshold (implemented from scratch): maximizes
       inter-class variance to separate dark/bright regions
     - A pixel must satisfy BOTH criteria to be selected

  3. MORPHOLOGICAL CLEANUP (all implemented from scratch)
     - Opening (erosion + dilation, disk SE radius=3): removes small
       noise regions
     - Closing (dilation + erosion, disk SE radius=4): fills small
       gaps within the lesion
     - Hole filling via border flood-fill: ensures solid regions

  4. REGION SELECTION
     - 8-connected component labeling using BFS
     - Each component is scored based on:
       * Area (log-scaled, favors larger regions)
       * Mean darkness relative to global image mean
       * Compactness (area / bounding-box area)
       * Border proximity penalty (rejects edge artifacts)
     - The highest-scoring component is selected as the lesion

  5. REGION GROWING
     - For small-to-medium initial regions (<15% of image area),
       iteratively dilate and intersect with a relaxed threshold
       (0.92 * local mean) to capture lesion edges

  6. BOUNDARY SMOOTHING
     - Gaussian filter (sigma=1.5) applied to the binary mask
     - Re-threshold at 0.5 for smooth boundaries

CUSTOM IMPLEMENTATIONS
----------------------
All major functions are implemented from scratch:
  - median_filter_custom.m    Custom sliding-window median filter
  - build_gaussian_kernel.m   2D Gaussian kernel construction
  - adaptive_histeq.m         CLAHE (available but not used in pipeline)
  - otsu_threshold.m          Otsu's method via inter-class variance
  - morph_erode.m             Binary erosion
  - morph_dilate.m            Binary dilation
  - morph_open.m              Morphological opening
  - morph_close.m             Morphological closing
  - fill_holes.m              Border flood-fill hole filling
  - create_disk_se.m          Disk structuring element creation
  - connected_components.m    8-connected component labeling (BFS)
  - score_all_candidates.m    Multi-feature region scoring
  - compute_iou.m             Pixel-level IoU computation

Only imread, imwrite, and imfilter are used from MATLAB libraries.

FILE LIST
---------
  main.m                  Entry point script
  segment_lesion.m        Full segmentation pipeline
  preprocess_image.m      Preprocessing pipeline wrapper
  median_filter_custom.m  Custom median filter
  build_gaussian_kernel.m Gaussian kernel builder
  adaptive_histeq.m       CLAHE implementation
  otsu_threshold.m        Otsu's thresholding
  morph_erode.m           Binary erosion
  morph_dilate.m          Binary dilation
  morph_open.m            Morphological opening
  morph_close.m           Morphological closing
  fill_holes.m            Hole filling
  create_disk_se.m        Disk structuring element
  connected_components.m  Connected component labeling
  score_all_candidates.m  Region scoring and selection
  compute_iou.m           IoU metric
  readme.txt              This file
