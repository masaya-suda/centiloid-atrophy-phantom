#!/bin/bash
# ref (Colin BrainWeb, v3 F0) -> subject s; fixed = subject, moving = ref; GM + WM channels
A=<WORK>/ants_dl/ants/ants-2.5.4/bin
export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=${NT:-1}
s=$1; cd "$(dirname "$0")"
$A/antsRegistration -d 3 -o [ref2s${s}_] -r [GM_$s.nii.gz,GM_ref.nii.gz,1] \
 -t Affine[0.1] -m MI[GM_$s.nii.gz,GM_ref.nii.gz,1,32,Regular,0.25] -c [500x250x100,1e-6,10] -f 8x4x2 -s 3x2x1vox \
 -t SyN[0.1,3,0] -m CC[GM_$s.nii.gz,GM_ref.nii.gz,0.5,2] -m CC[WM_$s.nii.gz,WM_ref.nii.gz,0.5,2] -c [100x70x50x20,1e-6,10] -f 8x4x2x1 -s 3x2x1x0vox \
 -u 1 -z 1 > reg_$s.log 2>&1 && echo "$s done $(date +%T)"
