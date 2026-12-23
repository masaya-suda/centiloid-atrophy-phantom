Centiloid Level-1 replication (GAAIN 79-scan [11C]PiB set)
Environment actually used: MATLAB R2025b Update 1 + SPM25 (25.01.02).
The script name centiloid_level1_spm12.m (and the strings "SPM12" inside it and in its output file name)
are historical only; the script runs unchanged under SPM25 and calls only standard spm_* functions.
Files
  centiloid_level1_spm12.m        Level-1 pipeline (coregistration, Normalise: Estimate & Write, standard VOIs)
  published_WC.csv                published GAAIN reference SUVR/CL values used for comparison
  Supplementary_Table_S1_Level1_by_subject_v2.csv   per-scan results (manuscript Table S1)
  spm25_final/                    final SPM25 run: inputs corrections, DICOM geometry checks, full 79-scan rerun,
                                  determinism check, SHA-256 before/after of inputs, validation summary
  ants/level1_ANTs_pkg/           ANTs-based native-space cross-check (scripts and results)
The GAAIN images themselves are not redistributed (available from https://www.gaain.org/centiloid-project).
