import subprocess, sys
import phenocycler_qc
from pathlib import Path
CONFIG = str(Path(config['run_config']).resolve())
OUT = str(Path(config['output']).resolve())
SOURCE = str(Path(config['source']).resolve())
PANEL = [str(Path(config['panel']).resolve())] if config.get('panel') else []
PYTHON = sys.executable

def stage(name):
    # Argument list, not a shell string: identical on POSIX shells and Windows cmd.exe, spaces included.
    subprocess.run([PYTHON, '-m', 'phenocycler_qc.cli', 'stage', name, '--config', CONFIG, '--output', OUT], check=True)

CODE = [str(Path(phenocycler_qc.__file__).parent / n) for n in ['cell_snr.py','pipeline.py','reader.py','common.py','compat.py','screens.py','vendor/pipex_segmentation.py']]
METRICS = ['result.json','channels.csv','native_fields.csv','pairs.json','all_channels.png','channel_montage.jpg','screening.png','candidates.jpg','correlation.png','cell_snr.csv','cell_counts.csv','cell_measurements.zip','pipex_provenance.json']
rule all:
    input: [OUT + '/' + n for n in ['metadata.json','regions.json','roi_map.png','report.html','manifest.json']+METRICS]
rule inspect:
    input: source=SOURCE, config=CONFIG, panel=PANEL, code=CODE
    output: OUT + '/metadata.json'
    resources: mem_mb=2048, io=1
    run: stage('inspect')
rule overview:
    input: OUT + '/metadata.json', CONFIG, CODE
    output: directory(OUT + '/rois'), OUT + '/regions.json', OUT + '/roi_map.png'
    resources: mem_mb=4096, io=1
    run: stage('overview')
rule metrics:
    input: OUT + '/rois', OUT + '/regions.json', OUT + '/metadata.json', CONFIG, CODE
    output: [OUT + '/' + n for n in METRICS]
    resources: mem_mb=6144, io=1
    run: stage('metrics')
rule report:
    input: [OUT + '/' + n for n in METRICS]+[OUT + '/roi_map.png', OUT + '/metadata.json', OUT + '/regions.json', CONFIG]+CODE
    output: OUT + '/report.html', OUT + '/manifest.json'
    resources: mem_mb=2048
    run: stage('report')
