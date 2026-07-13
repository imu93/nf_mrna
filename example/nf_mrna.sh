#!/usr/bin/bash
#SBATCH --job-name=nf_mrna  # Job name
#SBATCH --export=ALL
#SBATCH --nodes=1	# How many nodes
#SBATCH --cpus-per-task=120	# Set the N thread
#SBATCH --time=08:00:00               # Time limit hrs:min:sec
#SBATCH --output=srnf.%j.log

module load apptainer

SIFPATH=/home/isaac12/sif
SRCPATH=/home/isaac12/software/NF_MRNA
mkdir -p "$PWD/.nextflow"
apptainer exec \
  -B $PWD:$PWD \
  -B "$SRCPATH":"$SRCPATH" \
  --env NXF_HOME="$PWD/.nextflow" \
  --env NXF_DISABLE_CHECK_LATEST=true \
  --env NXF_OFFLINE=true \
  $SIFPATH/container.sif \
            nextflow run $SRCPATH/main.nf \
                     -c $PWD/params.config -with-timeline -with-report -resume
