# GlycoRNA spatial association analysis

MATLAB workflow for quantifying spatial association between RNA in situ hybridization (RISH) and wheat germ agglutinin (WGA) fluorescence line profiles. Supports U1, Y5 and P27 across-cell and along-membrane profiles.

## Requirements

- MATLAB R2020a or newer (proposed minimum; not runtime verified).
- Signal Processing Toolbox (`findpeaks`).
- Statistics and Machine Learning Toolbox (`mad`).

## Usage

Clone or download this repository, open MATLAB in the repository folder, and run:

```matlab
glycoRNA_spatial_analysis('example_data', 'example_results')
```

For experimental data, substitute your own input and output directories. Use a fresh output directory for each run to avoid stale diagnostic plots. Existing result workbooks in the output directory are replaced.

## Input format

One `.xlsx` file per profile, with a header row and five numeric columns in this exact order:

| Distance | Membrane | WGA | Target | DAPI |
|---|---|---|---|---|
| Spatial coordinate | Membrane marker intensity | WGA intensity | RISH intensity | Nuclear marker intensity |

Filenames must contain one target identifier (`U1`, `Y5`, `P27`) and one profile identifier (`Across`, `Membrane`), e.g. `U1_Across_01.xlsx`. Distances must be unique; rows are sorted by distance. Nonfinite rows are removed across all five channels. Use consistent distance units (preferably µm), sampling, and fluorescence preprocessing across profiles. The script does not normalize intensities or subtract background. The prominence threshold is in the supplied intensity units; 0.10 is appropriate only if justified for the chosen intensity scale.

## Parameters

Edit the user settings section of the MATLAB function before running.

| Parameter | Default | Meaning |
|---|---:|---|
| `minProminence` | 0.10 | Minimum peak prominence in input intensity units |
| `matchTolerance` | 1.0 | Maximum peak separation in input distance units |
| `boundaryHalfWidth` | 1.0 | Half-width of membrane ROI in input distance units |
| `nPermutations` | 1000 | Number of random circular shifts |
| `wgaMADMultiplier` | 1.0 | Multiplier of median absolute deviation for WGA threshold |
| RNG seed | 1 | Fixed Twister seed |

Choose parameters a priori based on sampling, optical resolution and preprocessing; report actual values in the manuscript. Defaults are inherited from the original script, not independently validated.

## Analysis

**Across-cell:** The strongest membrane-marker value in each outer 40% of the profile defines a boundary. ROIs extend by the specified half-width on either side. The script calculates absolute displacement of RISH and WGA maxima, Pearson correlations within each ROI and their union, membrane-to-interior mean RISH ratio, and the fraction of nonnegative boundary RISH intensity at WGA-positive positions. WGA positivity is defined as the boundary median plus the specified multiplier of the unscaled median absolute deviation.

**Along-membrane:** Peaks are detected by prominence. Eligible RISH–WGA peak pairs are greedily matched in ascending order of absolute separation, without reusing peaks. Coincidence is reported relative to each channel's peak count. Random circular shifts of RISH peak positions preserve circular spacing and count; WGA positions remain fixed. Chance-corrected coincidence is `(observed - null mean)/(1 - null mean)`. The one-sided Monte Carlo p-value is `(1 + number of null values >= observed)/(1 + number of valid shifts)`.

## Outputs

- `RISH_WGA_Spatial_Association_Results.xlsx`: one row per analyzed input profile, with separate sheets for across-cell and along-membrane results when available.
- Profile-specific PNG diagnostic plots (300 dpi).
- Null distribution plots for eligible along-membrane profiles.
- Undefined metrics are represented by NaN (may appear blank in Excel).

## Limitations and quality control

- Across-cell scans must start outside the cell and finish outside it. Inspect boundary locations visually; the algorithm does not establish that each maximum is a genuine membrane peak.
- Boundary maxima are not prominence-filtered; noise or flat signals, particularly negative controls, can yield misleading displacement values.
- Greedy matching does not guarantee maximum-cardinality matching. The original matching method is retained to avoid silently changing the analysis.
- Circular shifts assume a periodic null model; assess suitability for open membrane traces and nonuniform sampling. Matching distances remain linear, including near endpoints.
- A constant WGA signal can classify all boundary positions as positive under the inclusive threshold. Inspect such profiles.
- Intensity fractions are sample-weighted rather than distance-weighted; use uniform sampling for interpretation.
- Profile-level p-values do not account for biological replicate nesting or multiple testing. Perform appropriate downstream inference separately.
- Spatial association does not establish molecular binding or direct colocalization.

## Example data and validation

The included Excel profiles are synthetic demonstration inputs, not experimental data. They exercise both analysis branches. No MATLAB runtime validation has been performed for this repository version. Compare results with the original script and inspect diagnostics before publication.

## Citation and license

This work can be cited. Adade E.E., Imtiaz Y., Lashkari M., Singha S., Fuchs G., Yigit MV. (2026). Cell-Cell Interfaces Exhibit Distinct Spatial Patterns of GlycoRNA-Associated Fluorescence Revealed by Amplification-Free Imaging......
