"""Shared locations of the published inputs (relative to the repository root)."""
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
OR1 = ROOT / 'online_resource_1'
OR2 = ROOT / 'online_resource_2'
BASE_RESULTS = OR1 / '1_phantom_model' / 'results'
MULTI = OR2 / '1_multi_anatomy'
SPM = OR2 / '2_spm25_standard_space'
ATLAS_QC = OR2 / '4_atlas_qc'
OUT = Path(__file__).resolve().parent / 'results'
# Tracer-specific Centiloid equations used in the manuscript (CL = a * SUVR + b)
TRACERS = {'flutemetamol': (121.42, -121.16),
           'PiB': (100 / 1.067, -100 * 1.009 / 1.067),
           'florbetaben': (153.4, -154.9),
           'florbetapir': (175.56, -182.64)}
