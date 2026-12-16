# PhenoQC

PhenoQC is a Python-based image analysis and quality control (QC) tool developed by the Spatial Proteomics Unit at SciLifeLab for evaluating protein marker staining in multiplex immunofluorescence images. Its cell-based Top20bottom10 metric estimates signal relative to background by dividing the mean intensity of the brightest 20% of cells by the mean intensity of the dimmest 10% (with a denominator floor of one intensity unit). The software also supports image-level QC, whole-slide signal visualization and optional cellular and spatial analyses.

Image quality control for multiplex immunofluorescence slides: PhenoCycler (QPTIFF), Opal / PhenoImager (QPTIFF) and Lunaphore COMET (OME-TIFF).

PhenoQC is a browser-based workbench that runs on your own computer or on a shared analysis workstation. It reads one slide at a time, never modifies the image, and writes a portable HTML report with every number traceable to its parameters, software versions and output checksums. Under the browser interface is a Python package with a Snakemake workflow, so every run can also be started from the command line.

Developed by the Spatial Proteomics unit, SciLifeLab, Sweden. Current version: 0.14.1.

## What it does

**Full QC** (default) runs image QC and cell-based SNR in one job.

- **Image QC.** Metadata and panel checks, tissue mask, spatially separated native-resolution fields, intensity and background per channel, clipping at the stored integer ceiling, contrast against off-tissue background (CNR) and a sharpness proxy.
- **Whole-slide signal maps.** Every channel shown over all tissue, so artefacts outside the sampled fields (stripes, edge loss, uneven staining) are visible.
- **Screening lists for review.** Weak or absent markers (regional markers listed apart), same-cycle spillover and adjacent-cycle carryover candidates, out-of-focus fields and registration shifts between cycles. Without the appropriate controls, these are leads for inspection and not confirmed findings.
- **Cycle inference.** PhenoCycler-Fusion cycles are inferred from channel order when no panel is given; COMET cycle metadata is read from the OME-XML.
- **Cell-based SNR.** DAPI nuclei are segmented with StarDist through a bundled PIPEX adapter and expanded to approximate cells (default 2.5 µm). Per marker, the SNR is the mean of the brightest 20% of cells divided by max(mean of the dimmest 10%, 1 intensity unit). An optional definition, mean of the 20 brightest cells divided by the dimmest 10%, is also available.

**Where to measure:** automatic fields, the whole image (segmented in 4096-px fields), rectangles drawn on the slide preview, or an existing segmentation supplied as an AnnData cell table.

**Facility review layer.** A reviewer can record per-marker decisions (pass, needs optimisation, not pass, note) with comments and initials, paste the panel table from Excel (exposures, concentrations, cycles), and print a QC summary for the user. Reviewer decisions are stored next to the automated results and never change them.

**Cell downstream (optional).** From PIPEX cell tables: cell QC, arcsinh transformation, PCA and clustering with reviewed annotation, and spatial modules (distance to a reviewed tumour boundary, neighbourhood composition, proximity enrichment, cell niches). Open **Cell downstream** in the sidebar; it needs `pip install -e '.[downstream]'`.

## Status words

| Status | Meaning |
|---|---|
| PASS | No configured trigger fired in the sampled data. Not a validation of antibody specificity or assay acceptance. |
| REVIEW | Something needs a person to look: low contrast, clipping, ambiguous metadata, limited sampling or a screening candidate. |
| NOT ASSESSABLE | The data or controls needed for a conclusion are missing. |
| FAILED | The workflow failed; read the log, fix the cause and resume. |

## Install

Python 3.12. The locked environment is in `requirements.lock.txt`.

```sh
./setup.sh                 # macOS / Linux: builds ~/.venvs/phenocycler-qc
./start.command            # starts the server; open http://127.0.0.1:8765
```

```powershell
powershell -ExecutionPolicy Bypass -File setup.ps1
powershell -ExecutionPolicy Bypass -File start.ps1 -Root D:\data -Runs D:\phenoqc-runs
```

Set `PHENOQC_ENV` to use another environment. Setup needs internet access; QC runs do not.

Cell SNR needs a separate [PIPEX](https://github.com/CellProfiling/pipex) conda environment and the StarDist `2D_versatile_fluo` model. Point to them with the environment variables `PHENOQC_PIPEX_PYTHON` and `PHENOQC_STARDIST_MODEL`. Paths to executables are never accepted from the browser.

## Use

By default the server listens on 127.0.0.1 only. Use `--root` to choose which folders the input browser can see (repeat it for several roots). Results are written under `runs/`.

Command line, without the browser:

```sh
export PYTHONPATH="$PWD/src"
python -m phenocycler_qc.cli run --config config/sample.example.json --output runs/my-slide
```

Running the same command again resumes the run. If the input, panel or parameters changed, use a new output directory.

Panel CSV (optional): zero-based `index`, plus any of `marker`, `cycle`, `dye`, `barcode`, `exposure_ms`. See `config/panel.example.csv`.

### Shared workstation with a login

```sh
python -m phenocycler_qc.cli serve --public-name <hostname> --users /path/outside/repo/users.json
python -m phenocycler_qc.cli user set-shared --file /path/outside/repo/users.json   # one team password
python -m phenocycler_qc.cli user add <name> --file /path/outside/repo/users.json    # or individual accounts
```

The server then accepts only requests addressed to that host name and asks for an HTTP Basic login. Passwords are stored as salted PBKDF2-SHA256 hashes. Plain HTTP sends the password unencrypted, so use this only on an internal network behind a firewall, and keep the users file out of the repository.

## Outputs

Each run directory contains the normalised configuration, a job state file, the log and an `output/` folder. The output folder holds channel and field tables (CSV), structured results (JSON), figures, a standalone HTML report and a SHA-256 manifest. Full QC adds `output/cell/` and a combined `full_report.html`.

## Tests

```sh
PYTHONPATH="$PWD/src" python -m pytest tests -q
```

90 tests on synthetic fixtures: TIFF and OME-TIFF reading, panels, tissue masks, field sampling, end-to-end Snakemake runs, resume and recovery, the cell SNR definitions, screening, drawn regions, AnnData input, reviewer decisions and the login layer. On Windows without long-path support, add `--basetemp D:\pt`.

During development PhenoQC was checked on PhenoCycler, COMET and Opal slides from six facility projects; that validation record is kept by the unit.

## Limits

PhenoQC does not do spectral compensation, confirm antigen loss or spillover without controls, give calibrated detector SNR, set focus acceptance limits or diagnose tissue. Nuclear expansion approximates cells; it is not membrane segmentation. Each slide is analysed on its own; there is no automatic group comparison.

## Credits and licence

MIT licence, see [LICENSE](LICENSE). The bundled segmentation adapter is derived from [PIPEX](https://github.com/CellProfiling/pipex) (MIT, CellProfiling); its licence is kept in `src/phenocycler_qc/vendor/PIPEX_LICENSE`. Nuclear segmentation uses [StarDist](https://github.com/stardist/stardist). If you use PhenoQC, please cite it as described in [CITATION.cff](CITATION.cff).
