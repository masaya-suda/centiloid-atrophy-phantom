#!/bin/bash
# usage: run_all.sh WORKER NWORKERS  (skips subjects already finished)
H=$(cd "$(dirname "$0")"; pwd); G=<INPUT>/clode/gaain
i=0; n=0; MAX=${3:-999}
for SID in $(tail -n +2 $H/../level1/published_WC.csv | cut -d, -f1); do
  i=$((i+1)); [ $(( (i-1) % $2 )) -ne $1 ] && continue
  [ -f $H/out_all/$SID/pet_mni.nii.gz ] && continue
  n=$((n+1)); [ $n -gt $MAX ] && break
  if [[ $SID == AD* ]]; then g=AD-100; else g=YC-0; fi
  NT=1 $H/run_subject.sh $SID $G/${g}_MR/nifti/${SID}_MR.nii $G/${g}_PET_5070/nifti/${SID}_PiB_5070.nii $H/out_all 2>/dev/null && echo "$SID done $(date +%T)" || echo "$SID FAILED"
done
