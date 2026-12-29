# Nuclear morphometry in lung adenocarcinoma

Analysis code for *Nuclear area in lung adenocarcinoma tiles ranked by a classifier trained on tumour mutational burden*.

The primary outcome is a within-slide contrast. For each case we subtract the 90th percentile (P90) of predicted neoplastic nuclear area in low-scoring tiles from P90 in high-scoring tiles. A positive value means a larger upper tail in the high-scoring sample. The tile classifier was trained with patient-level TMB labels. Tile scores have no local TMB or proliferation reference.

## Scope

This is a curated implementation of the analyses used in the manuscript. The original machine-specific file readers have been replaced with a documented interface for local inputs. The statistical workflow starts with ordered UNI embeddings or the intermediate data for the desired stage. Selected image-processing functions are provided separately for researchers with access to images, calibration and model weights.

The [TCGA directory](tcga/) contains the study cohort, public file identifiers, selected study variables and ordered fold assignments. The repository does not include slide images, figures, model weights, third-party source trees or a scanner-specific whole-slide reader. Earlier comparator training experiments summarised in Supplementary Table S2 are outside the scope of this release. Exact replication of the study requires the original inputs, their order, case keys, model versions and study fold plan. The hospital data are not distributed here.

## Whole-slide preprocessing

See [From TCGA whole slides to UNI embeddings](WSI.md) for OpenSlide reading, calibration, GrandQC filtering, JPEG encoding, ordered feature extraction and CPU checks.

## Setup

Use Python 3.11 or later in an isolated environment. From the repository root, run the following commands after activating the environment.

~~~sh
python -m pip install -r requirements.txt
python -m luad --help
~~~

The numerical workflow was checked on CPU using Python 3.14, NumPy 2.5, pandas 3.0, SciPy 1.18, scikit-learn 1.9 and Matplotlib 3.11. Dependency ranges describe the interfaces used. They are not a lock file for every historical model environment.

Optional microscopy functions in `luad/imaging.py` and `luad/display.py` use `requirements-imaging.txt` and separately installed model implementations. See [Input formats and image processing](INPUTS.md). They default to CPU. Statistical analyses require no image model installation.

For the R scripts, use R 4.5 with the packages below. The plotting scripts use UTF-8 and the Arial font. PDF output uses Cairo.

~~~r
install.packages(c("sandwich", "jsonlite", "jpeg", "ragg"))
~~~

## Workflow

Prepare a separate, access-controlled working directory using [INPUTS.md](INPUTS.md). Replace WORK in each command with its path. Stages write intermediate results, including individual measurements, into that directory. Use a fresh workspace for each run. Do not run in an archive of frozen results. Keep Python assertions enabled.

| Stage | Manuscript use | Output |
| --- | --- | --- |
| `python -m luad score WORK` | Site-held-out classification and tile ranking | votes, tile scores, paired and fixed tile selections |
| `python -m luad paired WORK` | Figure 2, Tables S4 and S8 | arm summaries, paired contrasts, sign tests, bootstrap intervals and image adjustment |
| `python -m luad weight WORK` | Figure 3c | equal nuclear and tile weights, site sensitivity |
| `python -m luad redraw WORK` | Figure 3a鈥揵, Table S11 | 500 redraws excluding the original pairs |
| `python -m luad compare WORK` | Figure 3d, Tables 2 and S12 | paired CellViT and HoVer-NeXt contrasts on identical tiles |
| `python -m luad expression WORK` | Figure 4, Table S3 | bulk RNA signatures, rank correlations and adjusted associations |
| `python -m luad joint WORK` | Figure 5, Tables S6鈥揝7 | complete-case flow, patient correlations and HC3 estimates |
| `python -m luad stability WORK` | Figure S2, Table S5 | split-sample repeatability and the 64-tile sensitivity analysis |
| `python -m luad hospital WORK` | Figures 1, 4 and S3, Tables S9鈥揝10 | cohort AUC intervals, reported Ki-67 and TP53 comparisons |
| `Rscript site_intervals.R WORK` | Table S7 and Figure S4 | site-clustered intervals and leave-one-site-out coefficients |

1. Run the score stage with `--colour` to include the two saturation variants for Figure S4. Supply the original and altered embeddings in matching tile order. The hospital ensemble averages five voting fractions for a patient but five continuous decisions for each tile.
2. Between scoring and paired analysis, prepare the local nuclear measurements for the selected keys as described in INPUTS.md. Existing validated intermediates can be used to start downstream.
3. Run the remaining stages in the order shown. The expression analysis uses 10,000 resamples for each association. Stability uses 500 permutations. The hospital analysis uses 99,999 permutations for Ki-67.
4. Render Figure 3 with `python -m luad figure3 WORK`. Use `Rscript figures.R WORK` for Figures 1, 4, 5 and S1鈥揝4. Add `--raster` for PNG and TIFF. Figure 2 requires additional authorised image inputs and `Rscript figure2.R WORK`. The R panels contain study-specific captions, axis limits, sample sizes and checks against the reported cohort. Do not reuse their labels for a new cohort.

## Interpretation and reproducibility checks

- Both groups must contain at least 30 predicted neoplastic nuclei for the primary contrast. In the manuscript, 325 of 400 sampled TCGA cases and 28 of 45 hospital records were evaluable. Patients, rather than nuclei, are resampled for the primary intervals.
- Use the original cohort-specific `effects.csv` for primary estimates. The later segmentation and weighting checks use independent random streams. Their confidence limits can differ slightly. The 500-redraw percentiles describe sampling variability and are not patient-bootstrap confidence intervals.
- The adjusted RNA model uses voting fractions. Divide its score coefficient and interval endpoints by ten to report changes per 10 percentage points. Joint models instead use the percentage score as the outcome. The patient-level P90 in those models is based on score-independent sampling.
- A missing nuclear measurement is not zero. Reported TP53 variants and Ki-67 values come from separate hospital reports. An unreported TP53 variant does not establish wild-type status.

TCGA images and expression inputs are accessible through the [Genomic Data Commons](https://portal.gdc.cancer.gov/). PanCancer Atlas TMB estimates are available via [cBioPortal](https://www.cbioportal.org/), subject to the applicable access conditions. Use locally authorised data only. This code is for research use.
