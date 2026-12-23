Atrophy-related partial-volume bias in amyloid PET Centiloid quantification: a tissue-replacement digital phantom study across four tracers
Annals of Nuclear Medicine
Masaya Suda1,2*, Koji Sohara2, Tetsuro Sekine2, Hiroki Nosaka1, Minami Nakamura3, Hiroshi Matsuda4, Shinichiro Kumita2
Corresponding author: Masaya Suda; Department of Radiological Sciences, Ibaraki Prefectural University of Health Sciences, Ami, Ibaraki, Japan; sudama@ipu.ac.jp

Online Resource 1 — Baseline phantom, simulated PET and pipeline validation
Manuscript: see title above (Annals of Nuclear Medicine, manuscript ANME-D-26-00697)
Repository copy: identical to the Online Resource submitted with the original manuscript, except this header.

Software environment
  Python 3 (numpy, scipy, nibabel-free NIfTI I/O in scripts/nii.py), ANTs 2.5.4,
  MATLAB R2025b Update 1 + SPM25 (25.01.02).
  Script names containing "spm12" are historical; all SPM runs used SPM25 (25.01.02).
  Absolute paths in scripts and logs were replaced by placeholders (<HOME>, <WORK>, <INPUT>, <OUTPUT>, <MNT>);
  Original execution records are retained by the authors. Execution reports are in Japanese.

Contents
  1_phantom_model/scripts/   gen_v3.py (in-place GM/WM->CSF atrophy operators, F1–F4, C10–C20, ventricle variants),
                             prep.py, vent3.py, qc_v3.py, verify_files.py, verify_direct.py,
                             pet_sim.py / analyze_pet.py (noise-free PET, Gaussian PSF, VOI sampling),
                             cl_anchor.py / cl_tracers.py (tracer-specific Centiloid conversion, slopes),
                             fig_pet.py / fig_v3.py, make_pet_nifti.py, sig.py, nii.py
  1_phantom_model/results/   morphology_QC_v3.json, QC_all.json, pet_component_means.json, pet_results_long.csv,
                             CL_by_tracer.csv, CL_slope_by_tracer.csv, CL_anchored_results.csv
  2_level1_validation/       Centiloid Level-1 replication on the GAAIN 79-scan PiB set (see its README.txt);
                             per-scan results (file Supplementary_Table_S1_Level1_by_subject_v2.csv; historical name,
                             summarized in Online Resource 3, Table S3)
  3_phantom_spm25/           phantom_spm25.m (SPM25 spatial normalization of the baseline phantom),
                             phantom_SPM25_components.csv, phantom_log.txt,
                             analysis/ (standard-space vs native comparison, Level-1 check, summary)

Note on the florbetapir equation
  1_phantom_model/scripts/cl_tracers.py and the tables it wrote (CL_by_tracer.csv, CL_slope_by_tracer.csv)
  use the earlier coefficients CL = 175.2*SUVR - 182.2. The manuscript uses 175.56*SUVR - 182.64 (standard
  Centiloid VOIs, derived from the GAAIN subject-level values), as do the Online Resource 2 scripts and
  3_phantom_spm25/analysis. The florbetapir slopes differ by < 0.01 CL per 1% GM loss and round to
  the same reported values.

Not included (size or licence): BrainWeb source volumes (https://brainweb.bic.mni.mcgill.ca),
GAAIN Level-1 images (https://www.gaain.org/centiloid-project), generated NIfTI phantoms
(reproducible with the scripts), SPM25 itself.
Integrity: SHA256SUMS.txt lists every file in this archive.

Publication-copy note: These are edited copies for supplementary distribution. Numerical results and analysis settings were not changed. Checksums in SHA256SUMS.txt apply to these publication copies, not to the original execution records.
