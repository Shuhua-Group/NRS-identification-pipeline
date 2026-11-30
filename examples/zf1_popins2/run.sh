#!/usr/bin/env bash
# Exercise the ZF1 production entry point with a small, fully synthetic reference and BAM.
set -euo pipefail
export LC_ALL=C BLAST_USAGE_REPORT=false PYTHONDONTWRITEBYTECODE=1
if [[ $# != 1 ]]; then
    echo "Usage: bash examples/zf1_popins2/run.sh NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
example=$(cd "$(dirname "$0")" && pwd -P)
repo=$(cd "$example/../.." && pwd -P)
shared="$repo/examples/bam_to_nrs"
p1=Part1-human_pangenome_debug5.Part.clean
p2=Part2-human_pangenome_Part2.2.Mt.reWriteLeftRight
for tool in make "${CXX:-g++}" python3 popins2 sickle samtools bowtie2 bowtie2-build bedtools \
            makeblastdb blastdbcmd blastn nucmer delta-filter show-coords; do
    command -v "$tool" >/dev/null || { echo "Missing executable: $tool" >&2; exit 1; }
done
python3 -c 'import Bio, regex, networkx, tkinter'
mkdir -- "$1"
work=$(cd "$1" && pwd -P)
if [[ ! $work =~ ^/[A-Za-z0-9_./+-]+$ ]]; then
    echo "Choose an output path without spaces or shell metacharacters." >&2
    exit 1
fi
cd "$work"
echo "Example directory: $work"
make -j4 -C "$repo/$p1" CXX="${CXX:-g++}" > build.log 2>&1
popins2 assemble --version
python3 "$shared/make_inputs.py" inputs
python3 "$repo/scripts/prepare_zf1.py" "$example/synthetic-accessions.fa.gz" inputs/ZF1.chr.fa
samtools faidx inputs/ZF1.chr.fa
awk 'END {exit (NR != 24)}' inputs/ZF1.chr.fa.fai
mkdir bams
cp "$example/demo.bam" bams/demo.bam
samtools quickcheck bams/demo.bam
samtools index bams/demo.bam
makeblastdb -dbtype nucl -parse_seqids -in inputs/ZF1.chr.fa -out inputs/refdb > indexes.log
makeblastdb -dbtype nucl -parse_seqids -in inputs/markers.fa -out inputs/markers >> indexes.log

# Run the release script with private copies of the configuration files.
profile="$work/pipeline/configs/ZF1"
mkdir -p "$profile" pipeline/scripts
cp "$repo/scripts/run_reference.sh" pipeline/scripts/
cp "$repo/configs/part1.common.conf" pipeline/configs/
cp "$repo/configs/ZF1/"{part1,part2}.conf "$profile/"
ln -s "$repo/$p1" "pipeline/$p1"
ln -s "$repo/$p2" "pipeline/$p2"
cat >> "$profile/part1.conf" <<EOF
ReferenceFasta = $work/inputs/ZF1.chr.fa
PopinsPath = popins2
PopinsLayout = upstream
buildThread = 1
endmapThread = 1
blastThread = 1
blastNThread = 1
blastindex = $work/inputs/markers
accession = $work/inputs/accession.tsv
lineage = $work/inputs/lineage.dmp
EOF
printf 'ReferenceBlastDB = %s/inputs/refdb\n' "$work" >> "$profile/part2.conf"

bash pipeline/scripts/run_reference.sh ZF1 "$work/bams" "$work/results" > pipeline.log 2>&1
python3 "$shared/check_results.py" "$work" popins2 --results "$work/results/ZF1" --fai "$work/inputs/ZF1.chr.fa.fai"
