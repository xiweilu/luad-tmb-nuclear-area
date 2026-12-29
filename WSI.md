# From TCGA whole slides to UNI embeddings

Run from the repository root with Python 3.11 or later. This CPU implementation handles one calibrated OpenSlide-readable slide per TCGA case. Use a private working directory outside Git. Obtain the files listed in [slides.tsv](tcga/slides.tsv) from GDC and verify the file IDs and checksums. Obtain GrandQC MPP1 and the original UNI weights through their respective authors under their access terms. SHA-256 checks in luad/wsi.py enforce the study versions. Do not disable the GrandQC check because that checkpoint contains a serialized Python model.

## 1. Extract tiles

Use a dedicated environment for the legacy GrandQC network. Install CPU builds of torch and torchvision for your platform. For example, in a fresh environment run

~~~sh
python -m pip install "torch>=2.2" torchvision "numpy>=1.26" scipy Pillow opencv-python-headless openslide-python openslide-bin "segmentation-models-pytorch==0.3.1" "timm==0.4.12"
python -m luad.check_wsi
python -m luad.wsi cut /work/TCGA TCGA-05-4244 /weights/GrandQC_MPP1.pth --slide /slides/example.svs
~~~

Replace the example slide path with the matching GDC file. Repeat for each case with its own ID. The smoke test uses a synthetic slide and model doubles. OpenSlide needs its native library, available separately on platforms without openslide-bin.

The program reads both microns-per-pixel values, rejects missing calibration and checks the physical scale after pyramid rounding. A thumbnail mask (HSV saturation >8, value <250, elliptical 5 × 5 closing) routes candidate regions. Up to 128 spatially spaced regions enter GrandQC at approximately 1 µm per pixel. Each region covers a 4 × 4 grid. Only complete tiles passing the [study thresholds](INPUTS.md) are eligible. Up to 1,024 tiles are retained by evenly spaced indices after sorting by y then x.

The tiles/CASE directory holds quality-90 JPEGs at 256 × 256 and tiles.json. The zero-based JPEG index equals the feature row and patch_key. The yx array gives level-zero origins in row order. Use mpp_x and mpp_y for nuclear measurements. JPEG files replace the historical LMDB container. No stain normalisation is applied.

## 2. Encode tiles

Switch to a separate environment for modern timm. Use the same working directory and case ID.

~~~sh
python -m pip install -r requirements-imaging.txt
python -m luad.wsi features /work/TCGA TCGA-05-4244 /weights/pytorch_model.bin --batch 8
~~~

For the saturation checks, repeat with minus20 and plus20 in place of features. Each stage writes a float32 array of shape (retained tiles, 1024) in its own directory. The encoder decodes JPEG to RGB, resizes to 224 × 224 using OpenCV linear interpolation and applies ImageNet normalisation. Compare row counts with tcga/cohort.csv before using [the scoring workflow](README.md). Investigate mismatches before proceeding. Use fresh output locations for reruns.

## Validation and limits

On TCGA-05-4244, replaying archived QC masks gave 1,668 passing tiles and reproduced all 1,024 retained coordinates in order. For the first three archived JPEGs, CPU UNI embeddings had cosine similarity above 0.99999 to the archived vectors, with a maximum absolute component difference of 0.0132 or less. Different numerical runtimes can change borderline scores. These checks do not establish exact replication across all slides.

The hospital scanner reader and multi-slide pooling are outside this single-slide command. Do not apply the per-slide caps independently to hospital slides. No clinical records, slides, images or model weights are distributed.
