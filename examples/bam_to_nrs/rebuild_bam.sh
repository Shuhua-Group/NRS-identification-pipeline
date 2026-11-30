#!/usr/bin/env bash
# Optional: regenerate the bundled BAM from the artificial reference and paired reads.
set -euo pipefail
if [[ $# != 1 ]]; then
    echo "Usage: bash rebuild_bam.sh NEW_DIRECTORY" >&2
    exit 2
fi
example=$(cd "$(dirname "$0")" && pwd -P)
python3 "$example/make_inputs.py" "$1" --reads
cd "$1"
bowtie2-build --quiet reference.fa index
bowtie2 --end-to-end --very-sensitive --score-min L,0,0 -p 1 --seed 42 \
    -x index -1 R1.fq -2 R2.fq --rg-id demo --rg SM:demo |
    awk '$1 != "@PG"' | samtools sort --no-PG -o demo.bam -
samtools quickcheck demo.bam
samtools flagstat demo.bam
