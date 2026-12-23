Atrophy-related partial-volume bias in amyloid PET Centiloid quantification: a tissue-replacement digital phantom study across four tracers
Annals of Nuclear Medicine
Masaya Suda1,2*, Koji Sohara2, Tetsuro Sekine2, Hiroki Nosaka1, Minami Nakamura3, Hiroshi Matsuda4, Shinichiro Kumita2
Corresponding author: Masaya Suda; Department of Radiological Sciences, Ibaraki Prefectural University of Health Sciences, Ami, Ibaraki, Japan; sudama@ipu.ac.jp

Online Resource 2 — Multi-anatomy, SPM25 standard-space, reconstruction and atlas-QC analyses
Manuscript: see title above (Annals of Nuclear Medicine, manuscript ANME-D-26-00697)
Repository copy: identical to the Online Resource submitted with the original manuscript, except this header.

Software environment: as Online Resource 1 (Python 3, ANTs 2.5.4, MATLAB R2025b Update 1 + SPM25 25.01.02).
Absolute paths were replaced by placeholders (<HOME>, <WORK>, <INPUT>, <OUTPUT>, <MNT>). Original execution records are retained by the authors.
Execution reports (RUN_REPORT.txt, *_log.txt) are in Japanese as generated.

Contents
  1_multi_anatomy/        BrainWeb-20 subjects 04, 05, 06, 18: convert.py (fuzzy models -> 1 mm 10-class grid),
                          reg.sh (ANTs SyN, baseline -> subject), prepare.py (atlas supports / CTX / WC transfer),
                          make_components.py, petsim_native.py, slopes.py; QC_all_s*.json, native_components_s*.json,
                          slopes_all.json, multi_anatomy_slopes.csv (native fixed-VOI slopes; main-text Figs. 2b and 3)
  2_spm25_standard_space/ make_noisy_pkg.py (synthetic T1 + Gaussian noise SD 20, seed 20261105),
                          spm_slopes.py, eval_noise_run.py, spm25_noisyT1_slopes_5anat.csv / _all.json (main-text Figs. 2b and 3),
                          stability*.json (between-condition correlation of normalized T1);
                          noise_run/ (phantom_spm25_anat.m, run report, validation, SHA-256 before/after, <anatomy>/phantom_SPM25_components.csv,
                          ); stability_diagnostic/ (noise-free repeatability diagnostic)
  3_reconstruction/       recon_sim.py (2 mm grid, parallel-beam projector, Poisson noise, OSEM with/without
                          resolution modeling), analyze_recon.py, recon_results_*.json, recon_summary_*.csv, logs (Online Resource 3, Fig. S2b)
  4_atlas_qc/             make_atlas_qc.py, atlas_qc_metrics.json, CTX / WC / atrophy-region overlays for all five anatomies
  5_figures/              make_fig1_annals.py (main-text Fig. 1) and make_figS1_annals.py (Online Resource 3, Fig. S1), drawn from
                          the generated MRI_T1_SPGR_approx and CSF_fraction NIfTI files (not included; reproducible), with nii_min.py (NIfTI reader);
                          make_figs_annals.py (main-text Figs. 2 and 3 of the Annals submission, drawn from
                          CL_by_tracer.csv [Online Resource 1], multi_anatomy_slopes.csv and spm25_noisyT1_slopes_5anat.csv);
                          fit_equation2.py and its output equation2_fits.csv (main-text Equation 2: joint fit of k and s*);
                          make_figs.py and PNG previews (earlier figure layout; historical numbering Figures 2–4)

Not included: BrainWeb-20 source volumes (https://brainweb.bic.mni.mcgill.ca), generated NIfTI phantoms,
SPM work images (reproducible with the scripts).
Integrity: SHA256SUMS.txt lists every file in this archive.

Publication-copy note: These are edited copies for supplementary distribution. Numerical results and analysis settings were not changed. Checksums in SHA256SUMS.txt apply to these publication copies, not to the original execution records.
