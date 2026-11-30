#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C BLAST_USAGE_REPORT=false PYTHONDONTWRITEBYTECODE=1

usage() { echo "Usage: bash examples/bam_to_nrs/run.sh [--assembler megahit|popins2|popins2-site] [new-output-directory]"; }
assembler=megahit
if [[ ${1:-} == --help ]]; then usage; exit 0; fi
if [[ ${1:-} == --assembler ]]; then
    if (( $# < 2 )); then usage >&2; exit 2; fi
    assembler=$2
    shift 2
fi
if (( $# > 1 )) || [[ $assembler != megahit && $assembler != popins2 && $assembler != popins2-site ]]; then
    usage >&2
    exit 2
fi
example=$(cd "$(dirname "$0")" && pwd -P)
repo=$(cd "$example/../.." && pwd -P)
p1="$repo/Part1-human_pangenome_debug5.Part.clean"
p2="$repo/Part2-human_pangenome_Part2.2.Mt.reWriteLeftRight"
if [[ $assembler != megahit ]]; then
    assembly_tools=("${POPINS2_BIN:-popins2}" sickle)
else
    assembly_tools=(megahit)
fi
for tool in make "${CXX:-g++}" python3 samtools "${assembly_tools[@]}" bowtie2 bowtie2-build bedtools \
            makeblastdb blastn nucmer delta-filter show-coords; do
    command -v "$tool" >/dev/null || { echo "Missing executable: $tool" >&2; exit 1; }
done
if [[ $assembler != megahit ]]; then
    popins=$(command -v "${POPINS2_BIN:-popins2}")
    popins=$(cd "$(dirname "$popins")" && printf '%s/%s' "$(pwd -P)" "$(basename "$popins")")
fi
python3 -c 'import Bio, regex, networkx, tkinter'
if (( $# == 1 )); then
    mkdir -- "$1"
    work=$(cd "$1" && pwd -P)
else
    work=$(mktemp -d "${TMPDIR:-/tmp}/nrs-bam.XXXXXXXX")
    work=$(cd "$work" && pwd -P)
fi
echo "Example directory: $work"
if [[ ! $work =~ ^/[a-zA-Z0-9_./+-]+$ ]]; then
    echo "Choose an output path without spaces or shell metacharacters." >&2
    exit 1
fi
cd "$work"
trap 'echo "Example failed. See logs in $work" >&2' ERR
make -j4 -C "$p1" CXX="${CXX:-g++}" > build.log 2>&1
python3 "$example/make_inputs.py" inputs
mkdir bams
cp "$example/demo.bam" bams/demo.bam
samtools quickcheck bams/demo.bam
samtools index bams/demo.bam
if [[ $assembler != megahit ]]; then
    # The project build and the upstream release look for different BAI filenames.
    ln bams/demo.bam.bai bams/demo.bai
fi
samtools faidx inputs/reference.fa
makeblastdb -dbtype nucl -parse_seqids -in inputs/reference.fa -out inputs/reference > indexes.log
makeblastdb -dbtype nucl -parse_seqids -in inputs/markers.fa -out inputs/markers >> indexes.log

cat > part1.conf <<EOF
%include $repo/configs/part1.common.conf
Steps = 0
ReferenceFasta = $work/inputs/reference.fa
buildThread = 1
blastNThread = 1
blastThread = 1
endmapThread = 1
Vrmt = slow
blastindex = $work/inputs/markers
accession = $work/inputs/accession.tsv
lineage = $work/inputs/lineage.dmp
EOF
if [[ $assembler == megahit ]]; then
    printf 'Assembletool = megahit\nMegahitPath = megahit -t 1 -m 1000000000 --min-contig-len 500\n' >> part1.conf
else
    printf 'Assembletool = popins\nPopinsPath = %s\n' "$popins" >> part1.conf
    if [[ $assembler == popins2 ]]; then
        echo "PopinsLayout = upstream" >> part1.conf
    else
        echo "PopinsLayout = site" >> part1.conf
    fi
fi
printf 'IniEnv = :;\nReferenceBlastDB = %s/inputs/reference\n' "$work" > part2.conf
"$p1/bin/pangenomeDebug5.Part.clean" --indir "$work/bams" --outdir "$work/Part1" \
    --config "$work/part1.conf" > part1.log 2>&1
test -s Part1/pan_demo/novelContig_demo.fa
test -s Part1/pan_demo/demoMateRegionSort
python3 "$p2/pangenomePart2.py" --indir "$work/Part1" --outdir "$work/Part2" \
    --config "$work/part2.conf" > part2.log 2>&1
python3 "$example/check_results.py" "$work" "$assembler"
