# Local inputs and units

WORK is a private directory outside the source tree. All file and column names are case sensitive. CSV files have a header, commas and decimal points. Use empty fields for missing numerical measurements. Keep a consistent pseudonymous case key across files within each cohort. Use letters, digits, underscores and hyphens, avoiding missing-value tokens such as NA. Never use names, pathology numbers or identifying filenames.

## Cases and features

~~~text
WORK/
  TCGA/
    cases.csv
    folds.json
    features/<case_id>.npy
    minus20/<case_id>.npy     optional
    plus20/<case_id>.npy      optional
    tpm.csv
  Hospital/
    cases.csv
    features/<case_id>.npy
    slides/<case_id>.npy
~~~

- TCGA cases have columns `case_id,tss,tmb_score,smoke_ever,purity,TP53,rna_file_count`. The training input includes only the LUAD development cohort. tss is the tissue source site string. Preserve leading zeros. TMB is mutations per megabase and the binary cut-off is ≥10. Smoking history and TP53 are 0/1 indicators. Leave missing observations blank. Purity is the ABSOLUTE estimate. The RNA file count identifies the single-file sensitivity subset.
- Hospital cases have columns `case_id,tmb_score,tp,tissue,ki,hot,provisional`. Use 0/1 for a reported TP53 small variant, tissue-based TMB measurement, explicit Ki-67 hotspot and provisional linkage, respectively. ki is a percentage on the 0–100 scale. Preserve missing Ki-67. The exact rank-sum implementation is intended for the study-sized hospital cohort. The two assays use different mutation-counting conventions.
- Each feature array has shape (number of retained tiles, 1024), in the original storage order, with one row per UNI feature vector and no object arrays. Slide indices are an aligned one-dimensional integer array per hospital case. Use the actual slide order for ties. TCGA has one slide per case. Hospital classification uses all retained slides. Only the slide with the most retained tiles enters the paired contrast.
- The fold file is a JSON array of five objects. Each object has integer `fold` (1–5) and two ordered lists of strings, `original_train_ids` and `heldout_ids`. The lists must partition the TCGA cohort without overlap of patients or sites. Each patient appears in a held-out fold exactly once. Preserve training order because tile sampling consumes a shared fold-specific random stream. No hospital case is used for training.
- The TPM file has one row per case with an eligible primary tumour RNA sample and one column per gene using the symbols in `luad.expression.GENES`, plus case_id. Start with unlogged, unstranded TPM. Where multiple GDC STAR files qualify, use the first by sample barcode and file identifier. Restrict to the eligible TCGA cohort before standardisation. Preserve the original row order for exact resampling. No whole transcriptome matrix is needed.

## Starting from intermediate data

The score stage creates the following files under each cohort directory. To bypass model fitting, supply the intermediate files consumed by the relevant stage.

| File | Fields |
| --- | --- |
| votes.csv | case_id and raw (voting fraction from 0 to 1), with optional TCGA minus20 and plus20 fractions |
| scores/&lt;case_id&gt;.npz | raw is a one-dimensional vector of continuous tile decisions in storage order, required for TCGA redraws |
| draws.csv | case_id,arm,draw,patch_key,logit. The arm is low, high or pool. Draw and patch_key are zero-based integers. |
| fixed.csv | case_id,patch_key for eight evenly spaced indices per patient, independent of score |

The two meanings of raw above are specific to their file types. A negative tile decision is a valid value. Patient fractions cannot be used to recover tile rankings.

Rank within the selected slide using continuous scores, breaking ties with the seeded stream. Sample eight tiles from each extreme fifth without replacement. The separate TCGA pool contains 128 randomly selected keys per eligible case. The redraw stage removes overlap with the original 16 before resampling within the original extreme fifths. Original seeds depend on the case keys. Changing those keys changes the sample. Preserve validated draw files for exact comparisons whenever possible.

## Tile measurements

For each cohort, save one JSON object per selected key under the corresponding directory. Keys are ordinary decimal integers without leading zeros. When a key occurs in several samples, reuse its measurement.

- `tiles/<case_id>/<patch_key>.json` contains HoVer-NeXt measurements for both extremes, the fixed indices and the TCGA pool.
- `cellvit/<case_id>/<patch_key>.json` contains CellViT-SAM-H measurements for both extremes in both cohorts, plus the TCGA fixed indices. Include cases failing the primary nuclear count criterion.

Both formats require string case_id, integer key and areas, a list of retained predicted neoplastic nuclear areas in µm². An empty list represents no such nuclei. The HoVer-NeXt record also contains counts (neoplastic, inflammatory, connective tissue, dead, other epithelial), pixels (tissue pixel count), tissue (mm²), sat_sum and val_sum (8-bit saturation and brightness totals over the tissue mask). The first count equals the length of areas. The tissue mask uses saturation >8 and value <250. An absent file is a missing input, not an empty tile.

## Optional image processing

Work with authorised 256 × 256 RGB uint8 tiles, targeting 0.5 µm per pixel. Use the **actual** x and y pixel sizes at the 256-pixel scale. See [whole-slide preprocessing](WSI.md) for local OpenSlide decoding, calibration and GrandQC inference. The helpers in `luad.imaging` implement the following steps.

1. Apply `spatial_cap` to the ordered list of candidate QC regions (limit 128). Pass aligned integer GrandQC class-map crops to `accepted`. Keep at least 50% model tissue with at most 10% artefact within tissue and 1% unknown area. Cap the sorted eligible tiles at 1,024 per patient.
2. Load a local UNI v1 checkpoint with `load_uni`. Use `encode(model, rgb_tiles)` in batches, preserving order. Use factors 0.8 and 1.2 separately on the same TCGA tiles for the colour sensitivity analysis. Save the resulting arrays as described above.
3. Install the matching HoVer-NeXt implementation providing `src.multi_head_unet` and the CellViT implementation providing `cellvit.models.cell_segmentation.cellvit_sam`. Keep their dependencies and weights outside this repository. Separate environments may be necessary. Use the PanNuke ConvNeXtV2 Tiny fold 1 directory containing params.toml and train/best_model, and the CellViT SAM-H checkpoint with its normalisation configuration.
4. After score-based selection, generate one record per key as follows. The input variables below must be supplied by the local image reader. Store the returned dictionaries as JSON. Both implementations interpolate to 512 × 512, exclude objects touching the tile boundary or smaller than 40 upsampled pixels and use the area conversion mpp_x × mpp_y / 4.

~~~python
from luad import imaging

hover = imaging.load_hover(hover_weights_directory)
cellvit, config = imaging.load_cellvit(cellvit_checkpoint)
primary = imaging.hover_record(hover, rgb, case_id, key, mpp_x, mpp_y)
secondary = imaging.cellvit_record(cellvit, config, rgb, case_id, key, mpp_x, mpp_y)
~~~

For Figure 2, call `luad.display.prepare(workspace, hover, fetch)` after paired analysis. Define fetch(cohort, case_id, key) locally to return the path to the original tile JPEG and both pixel sizes. This step writes copies of the 32 selected JPEGs and derived contours to WORK/Figure2 for the R renderer. The case selection uses proximity to the cohort median paired difference. The R script selects the displayed tile and inset. Keep the entire workspace private, including generated figures and per-case outputs. Review image permissions before disclosure.
