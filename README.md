# centiloid-atrophy-phantom

Code, result tables and QC records for

> Suda M, Sohara K, Sekine T, Nosaka H, Nakamura M, Matsuda H, Kumita S.
> **Atrophy-related partial-volume bias in amyloid PET Centiloid quantification: a tissue-replacement digital phantom study across four tracers.**
> *Annals of Nuclear Medicine* (manuscript ANME-D-26-00697, under revision).

A BrainWeb-based digital phantom in which grey matter (GM) is replaced by CSF inside each voxel
(no voxel moves, no tissue is created), so that the Centiloid (CL) change caused by cortical atrophy can be
measured for [18F]flutemetamol, [11C]PiB, [18F]florbetaben and [18F]florbetapir.

## Contents

| Folder | What it holds | Manuscript |
|---|---|---|
| `online_resource_1/` | Baseline phantom generation (`gen_v3.py`), noise-free PET simulation, tracer-specific CL conversion, Centiloid Level-1 replication (79 GAAIN PiB scans) and SPM25 normalisation of the phantom, with result tables and QC | Online Resource 1 |
| `online_resource_2/` | Four further BrainWeb anatomies (subjects 04, 05, 06, 18), SPM25 standard-space analysis, OSEM reconstruction sub-study, atlas QC, figure scripts and the Equation 2 fit | Online Resource 2 |
| `revision_R1/` | Analyses added in the first revision: precision of the five-anatomy mean, linearity residuals, head-size relations, cerebellar GM loss, and regional heterogeneity of uptake and atrophy | Revised manuscript |

Each `online_resource_*` folder has its own `README.txt` and `SHA256SUMS.txt`; their contents are identical to
the Online Resources submitted with the manuscript except for the README header.

### revision_R1

| Script | Output (`revision_R1/results/`) | Runs from |
|---|---|---|
| `anatomy_precision.py` | `anatomy_precision.csv` | published slopes (seconds) |
| `linearity_residuals.py` | `linearity_residuals.csv`, head-size correlations (printed) | published component means (seconds) |
| `cerebellar_gm_loss.py` | `cerebellar_GM_loss.csv` | published component means (seconds) |
| `heterogeneity/run_het.py` | `het_components.json` (included) | regenerated phantoms (about 1–2 h) |
| `heterogeneity/analyze_het.py` | `heterogeneity_slopes.csv`, `heterogeneity_regional_GM_loss.csv` | `het_components.json` (seconds) |
| `heterogeneity/sensitivity_other_weight.py` | `heterogeneity_other_weight_sensitivity.csv` | `het_components.json` (seconds) |
| `heterogeneity/run_other049.py` | `het_components_other049.json` (included) | regenerated phantoms (about 4 min) |
| `heterogeneity/analyze_other049.py` | slopes with the other-cortex thinning weight 0.49 (printed) | `het_components.json`, `het_components_other049.json` (seconds) |
| `figures/make_fig1_annals_R1.py`, `figures/make_figs_annals_R1.py` | revised Figs. 1–3 | phantom NIfTI files (Fig. 1); published result tables (Figs. 2–3) |
| `mta/mta_agreement.py` | `mta/mta_agreement.csv` (ICC, weighted κ, Kendall's W with bootstrap CIs) | `mta/mta_scores.csv`: blinded visual MTA scores of three raters (seconds) |
| `clinical/regional_uptake_90min.py`, `clinical/thickness_by_amyloid.py` | group-level tables in `clinical/` | clinical data (not distributed) |

The regional uptake weights (frontal 0.93, posterior 0.92, temporal 0.78, medial temporal 0.23, other 0.55) and the
posterior-predominant thinning weights (posterior 1.0, temporal 0.40, frontal 0.26, other 0.30) used by the
heterogeneity scripts were set from the group-level tables in `revision_R1/clinical/`, as described in the manuscript.
The other-cortex thinning weight is the mean of the sensorimotor (0.34) and insula (0.24) ratios; occipital cortex,
which lies largely outside CTX, was not included. `run_other049.py` repeats the posterior-predominant patterns with
this weight set to 0.49 (occipital included).

## Requirements

- Python 3.9 or later with `numpy`, `scipy`, `pandas`, `matplotlib` (`pip install -r requirements.txt`).
  NIfTI files are read and written by `online_resource_1/1_phantom_model/scripts/nii.py` (no nibabel needed).
- ANTs 2.5.4 (registration of the additional anatomies and the ANTs Level-1 pipeline).
- MATLAB R2025b Update 1 with SPM25 (25.01.02) for the SPM steps. Script names containing "spm12" are historical;
  all SPM runs used SPM25.

## Data not included

| Data | Where to get it |
|---|---|
| BrainWeb normal anatomical models (fuzzy tissue models; baseline and subjects 04, 05, 06, 18) | https://brainweb.bic.mni.mcgill.ca |
| GAAIN Centiloid Level-1 PiB images and standard VOIs (`voi_ctx_2mm.nii`, `voi_WhlCbl_2mm.nii`) | https://www.gaain.org/centiloid-project |
| Neuromorphometrics labels (distributed with SPM) | SPM; subject to the Neuromorphometrics licence |
| Baseline phantom inputs (tissue fractions, 8 regional GM supports, native CTX/WC weights, ventricle mask; 12 MB) | Zenodo data record https://doi.org/10.5281/zenodo.25551016, CC BY-NC 4.0; set `PHANTOM_DIR` to it for `revision_R1/heterogeneity` |
| Other generated phantom NIfTI files | reproducible with the scripts |
| Clinical PET and MRI data | not shareable (see below) |

The clinical cohort used in `revision_R1/clinical/` was analysed under a study approved by the Central Ethics
Committee of Nippon Medical School (M-2025-428), with an opt-out procedure. Only group-level summary values are
included in this repository; no patient-level data, identifiers or images are distributed.

## Reproducing the revision analyses

```bash
pip install -r requirements.txt
cd revision_R1
python anatomy_precision.py
python linearity_residuals.py
python cerebellar_gm_loss.py
cd heterogeneity && python analyze_het.py
cd ../mta && python mta_agreement.py
```

These five scripts read only files that are in this repository and reproduce the CSV files in `revision_R1/results/` and `revision_R1/mta/`.

## Licence

Code: BSD 3-Clause (see `LICENSE`), copyright Ibaraki Prefectural University of Health Sciences.
Third-party data and atlases keep their own licences and are not redistributed here.

## Citation

See `CITATION.cff`. Please cite the article and the archived software release (https://doi.org/10.5281/zenodo.25550838).

## Contact

Masaya Suda, Department of Radiological Sciences, Ibaraki Prefectural University of Health Sciences
(ORCID [0009-0009-1979-609X](https://orcid.org/0009-0009-1979-609X)).
