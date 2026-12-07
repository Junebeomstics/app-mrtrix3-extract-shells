#!/bin/bash
# Extract the requested b-value shells (and optionally the b=0 volumes) from a DWI, optionally subsampling each
# shell to a fixed number of uniformly spread directions. Runs inside brainlife/mrtrix3:3.0.0.

set -x
set -e

NCORE=8
dwi=`jq -r '.dwi' config.json`
bvals=`jq -r '.bvals' config.json`
bvecs=`jq -r '.bvecs' config.json`
shells=`jq -r '.shells' config.json | tr -d ' '`
with_bzero=`jq -r '.with_bzero' config.json`
num_directions=`jq -r '.num_directions // 0' config.json`

mkdir -p dwi

python ./select_volumes.py \
	--bvals ${bvals} \
	--bvecs ${bvecs} \
	--shells ${shells} \
	--num-directions ${num_directions} \
	--with-bzero ${with_bzero} \
	--out selected_volumes.txt

mrconvert ${dwi} \
	-fslgrad ${bvecs} ${bvals} \
	-coord 3 `cat selected_volumes.txt` \
	./dwi/dwi.nii.gz \
	-export_grad_fsl ./dwi/dwi.bvecs ./dwi/dwi.bvals \
	-nthreads $NCORE \
	-force

mrinfo ./dwi/dwi.nii.gz -fslgrad ./dwi/dwi.bvecs ./dwi/dwi.bvals -shell_bvalues -shell_sizes
