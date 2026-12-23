#!/bin/bash
# Centiloid-style standard-space SUVR with ANTs 2.5.4
# usage: run_subject.sh SID MR.nii PET.nii OUTDIR
set -e
A=<WORK>/ants_dl/ants/ants-2.5.4/bin
export PATH=$A:$PATH ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=${NT:-1}
H=$(cd "$(dirname "$0")"; pwd)
TPL=<INPUT>/spm/canonical/avg152T1.nii
SID=$1; MR=$2; PET=$3; O=$4/$SID; mkdir -p $O
python3 $H/prep_nii.py "$MR" $O/mr.nii.gz
python3 $H/prep_nii.py "$PET" $O/pet.nii.gz
python3 $H/crop_head.py $O/mr.nii.gz $O/mr_c.nii.gz > /dev/null
echo N4 $(date +%T) >&2; N4BiasFieldCorrection -d 3 -i $O/mr_c.nii.gz -o $O/mr_n4.nii.gz -s 3 -b [200] -c [50x50x30,1e-6] > /dev/null
echo rigid $(date +%T) >&2
# 1) PET -> MR rigid (Mattes MI), centre-of-mass initialisation
antsRegistration -d 3 -o [$O/pet2mr_] -r [$O/mr_n4.nii.gz,$O/pet.nii.gz,1] \
  -t Rigid[0.1] -m MI[$O/mr_n4.nii.gz,$O/pet.nii.gz,1,32,Regular,0.25] -c [500x250x100,1e-6,10] -f 8x4x2 -s 4x2x1vox \
  -u 1 -z 1 -w [0.005,0.995] > /dev/null
echo mni $(date +%T) >&2
# 2) MR -> MNI (avg152T1): rigid + affine + SyN
antsRegistration -d 3 -o [$O/mr2mni_,$O/mr_mni.nii.gz] -r [$TPL,$O/mr_n4.nii.gz,1] \
  -t Rigid[0.1]  -m MI[$TPL,$O/mr_n4.nii.gz,1,32,Regular,0.25] -c [500x250x100,1e-6,10] -f 8x4x2 -s 3x2x1vox \
  -t Affine[0.1] -m MI[$TPL,$O/mr_n4.nii.gz,1,32,Regular,0.25] -c [500x250x100,1e-6,10] -f 8x4x2 -s 3x2x1vox \
  -t SyN[0.1,3,0] -m CC[$TPL,$O/mr_n4.nii.gz,1,2] -c [100x70x20,1e-6,10] -f 4x2x1 -s 2x1x0vox \
  -u 1 -z 1 -w [0.005,0.995] > /dev/null
echo apply $(date +%T) >&2
# 3) PET -> MNI through both (linear interpolation, no Jacobian modulation)
antsApplyTransforms -d 3 -i $O/pet.nii.gz -r $TPL -o $O/pet_mni.nii.gz -n Linear \
  -t $O/mr2mni_1Warp.nii.gz -t $O/mr2mni_0GenericAffine.mat -t $O/pet2mr_0GenericAffine.mat
rm -f $O/mr.nii.gz $O/mr_c.nii.gz
