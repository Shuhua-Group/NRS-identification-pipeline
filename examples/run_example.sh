#!/usr/bin/env bash
set -euo pipefail
export BLAST_USAGE_REPORT=false

if [[ $# -gt 1 ]]; then
    echo "Usage: bash examples/run_example.sh [new-output-directory]" >&2
    exit 2
fi
root=$(cd "$(dirname "$0")/.." && pwd -P)
p1="$root/Part1-human_pangenome_debug5.Part.clean"
p2="$root/Part2-human_pangenome_Part2.2.Mt.reWriteLeftRight"
cxx=${CXX:-g++}
for tool in "$cxx" make samtools nucmer delta-filter python3 makeblastdb blastn; do
    command -v "$tool" >/dev/null || { echo "Missing executable: $tool" >&2; exit 1; }
done
if [[ $# == 1 ]]; then
    work=$1
    mkdir -- "$work"
else
    work=$(mktemp -d "${TMPDIR:-/tmp}/nrs-example.XXXXXXXX")
fi
cd -- "$work"
echo "Example directory: $(pwd -P)"

# Reuse the small mapping fixture, which calls the Part1 end-mapping code.
make -j4 -C "$p1" CXX="$cxx" > build.log 2>&1 || { cat build.log >&2; exit 1; }
"$cxx" -std=c++17 -pthread -I"$p1/src" -I"$p1/src/libcuckoo" \
    "$root/tests/reference_lengths.cpp" "$p1/src/endmapping.o" "$p1/src/rmcont.o" \
    -lz -lcurl -o check_lengths
./check_lengths > mapping.log 2>&1 || { cat mapping.log >&2; exit 1; }
cat placements.tsv

# Query the Part2 database with a 150 bp sequence taken from the synthetic reference.
for size in 4000 5500; do
    fa=$("$p1/bin/pangenomeDebug5.Part.clean" --config "$size/part1.conf" --print-reference-fasta)
    printf 'ReferenceBlastDB = %s/blast/ref\n' "$size" > "$size/part2.conf"
    db=$(python3 "$p2/logAndcon.py" "$size/part2.conf")
    mkdir "$size/blast"
    makeblastdb -dbtype nucl -parse_seqids -in "$fa" -out "$db" > "$size/makeblastdb.log"
    samtools faidx "$fa" "chr19:$((size - 229))-$((size - 80))" > "$size/control.fa"
    blastn -query "$size/control.fa" -db "$db" -outfmt '6 sseqid length nident sstart send' \
        -out "$size/control-hit.tsv"
    awk -v size="$size" '$1=="chr19" && $2==150 && $3==150 && $4==size-229 && $5==size-80 {ok=1}
        END {if (!ok) {print "Expected reference BLAST hit missing" > "/dev/stderr"; exit 1}}' \
        "$size/control-hit.tsv"
done
echo "PASS: four Part1 placements and both reference BLAST lookups matched."
