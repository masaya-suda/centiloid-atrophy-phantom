# Centiloid Level-1 (ANTs 2.5.4) and phantom in standard space — 2026-10-29

Pipeline (scripts/run_subject.sh): MR crop 185 mm below vertex, 1.5 mm resample, N4 → PET→MR rigid (Mattes MI, COM init)
→ MR→avg152T1 rigid+affine (MI) + SyN (CC r=2) → PET to MNI 2 mm (trilinear, no modulation) → GAAIN CTX/WC VOIs.
7 AD PET files (AD10, AD23, AD27, AD35, AD37, AD41, AD45) have qform/sform codes 0; axes set as diag(-px,-py,pz) (prep_nii.py).

## Level-1 (n = 79; results/level1_ANTs_summary.json, key "first_pass_rigid" = reported pipeline)
- YC-0 mean SUVR 1.0401 (+3.1%), AD-100 2.0130 (−3.0%) → outside ±2%
- CL_local vs CL_published: slope 0.916, intercept 2.68, R² 0.987 → FAIL (only R² passes)
- SUVR_ANTs = 0.9162·SUVR_std + 0.1127
- Pipeline-specific: CL = 100·(SUVR − 1.0401)/0.9729 → slope 1.005, intercept −0.26, R² 0.987
- Key "final_brain_masked_rigid" = an exploratory alternative PET→MR strategy (brain-masked metric + NMI choice); worse (gross misregistrations), not used.

## Phantom (results/phantom_ANTs_summary.json, CL_ANTs_vs_native.csv)
FWHM 6, cW 2, slope ΔCL per 1 % CTX GM loss, ANTs vs fixed native VOI:
FMM CL0 −0.48/−0.46, CL25 −0.79/−0.71, CL100 −1.69/−1.45 (C20 −34.5/−29.4);
PiB −1.60/−1.36, FBB −1.84/−1.59, FBP −2.00/−1.73 (CL100). R² ≥ 0.996.
ANTs ΔCL = a_tracer·ΔSUVR_ANTs/0.9162 (PiB-derived mapping assumed for 18F tracers).
