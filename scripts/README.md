# MRIPET_SingleDrawThresholding_Public.m

MATLAB script for ROI-based thresholding and comparison of co-registered
MRI and PET images across two PET timepoints.

## What it does

1. Prompts you to select an MRI DICOM file and two PMOD-exported PET
   `.img` files (Time 1 and Time 2), each with a matching `.hdr` header
   file in the same folder.
2. Lets you scroll through MRI slices and pick the slice range that
   contains the tumor/region of interest.
3. For each slice in that range, has you draw:
   - a small circular background ROI on the MRI, and
   - a freehand ROI around the region to threshold.
4. Thresholds each ROI as `background mean + factor * background std`
   (MRI and PET use independent threshold factors) and applies the same
   MRI-derived mask/background to both PET timepoints.
5. Computes per-ROI statistics (average, std, max, thresholded volume),
   centroid distance between MRI and PET masks, percent overlap, Dice,
   and Jaccard coefficients for both timepoints.
6. Opens an interactive viewer with MRI, PET T1, PET T2, and
   MRI/PET overlay panels, with scrollable slices, an adjustable PET
   transparency slider, and an adjustable PET color-scale slider.

## Requirements

- MATLAB with the Image Processing Toolbox (`drawcircle`, `drawfreehand`,
  `visboundaries`, `regionprops3`, `dice`, `jaccard`) and
  `medicalVolume`/DICOM support.
- One MRI DICOM file.
- Two PMOD-exported PET volumes, each as a `.img`/`.hdr` Interfile pair,
  with the `.hdr` describing matrix size, data type, byte order, and the
  rescale slope/offset used to convert stored counts to physical units.

## Configuration

Nothing in this script is hardcoded to a specific machine, user, or
dataset — file paths are chosen interactively via file-browser dialogs,
and PET matrix size/data type/byte order are parsed automatically from
each `.hdr` file. The only settings you may want to change live in the
`USER CONFIGURATION` block near the top of the script:

| Variable                | Purpose                                                                 |
|--------------------------|--------------------------------------------------------------------------|
| `defaultDataFolder`      | Folder the file-selection dialogs open in by default.                  |
| `thresholdFactor_MRI`    | MRI threshold = background mean + this * background std.               |
| `thresholdFactor_PET`    | PET threshold = background mean + this * background std.               |
| `pet_units`              | Label used on PET axes/colorbars (not parsed from the header).         |
| `pet_max_display_init`   | Initial PET color-scale max; leave `[]` to auto-scale from the data.   |
| `coronalSliceIndex`      | Slice shown in the reference coronal figure; leave `[]` for mid-slice. |

## Usage

1. Open `MRIPET_SingleDrawThresholding_Public.m` in MATLAB and edit the
   `USER CONFIGURATION` block if needed.
2. Run the script.
3. Select the MRI DICOM file when prompted.
4. Select the PET Time 1 `.img` file, then the PET Time 2 `.img` file
   (their `.hdr` files must sit alongside them).
5. In the MRI slice browser, scroll/use arrow keys to find the slice
   range containing the region of interest, then click
   **Select Slice Range** and enter it (e.g. `25:40`).
6. For each slice, draw the background circle, then the freehand ROI,
   for the MRI pass, then repeat is done automatically for both PET
   timepoints using the MRI-derived masks.
7. Review the printed results tables and explore the interactive
   MRI/PET/overlay viewer (scroll or arrow keys to change slice, sliders
   to adjust PET transparency and color scale).

## Output

- Console tables: per-image ROI statistics (MRI, PET T1, PET T2) and a
  spatial-overlap table (centroid distance, percent overlap, Dice,
  Jaccard) for each PET timepoint vs. MRI.
- Interactive figure for visual inspection of ROIs and overlays.
- A reference coronal-view figure of the MRI volume.

Slice-by-slice image export (`saveSlicesAsImages`) is available but
commented out by default — uncomment the call near `%% PET load` to use
it.
