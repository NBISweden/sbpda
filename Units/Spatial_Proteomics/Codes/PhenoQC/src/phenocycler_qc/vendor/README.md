Bundled PIPEX segmentation adapter

Origin: PIPEX `segmentation.py` (the version used for the facility's earlier cell SNR analyses). Original MIT license retained in PIPEX_LICENSE.

This copy adds guards around optional multi-Otsu-derived features for constant or low-distinct-value marker images. StarDist segmentation and native cell-mean measurement are unchanged. Full source and model hashes are recorded per run. The installed PIPEX source is not modified. NPY segmentation_data.npy is the label-ID source; the scaled mask TIFF is not used for quantification or audit.


PhenoQC change (v0.14.0): `stardist_tile_threshold` lowered from 4096 to 2048 px, so fields larger than 2048 px on both sides (whole-image / drawn-ROI fields of up to 4096 px) are segmented blockwise; edge fields with one side ≤2048 px are predicted whole (predict_instances_big requires both sides ≥ one block) with `predict_instances_big` (2048-px blocks, 128-px overlap). Fields up to 2048 px, including the default 1024-px fields, are segmented exactly as before.
