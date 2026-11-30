#!/usr/bin/env bash
# Run a fresh Part1 + Part2 analysis for one assembly.
set -euo pipefail
if [[ $# != 3 ]]; then
    echo "Usage: bash run_reference.sh GRCh38|CHM13|Yao|ZF1 BAM_DIRECTORY OUTPUT_PARENT" >&2
    exit 2
fi
tag=$1
case "$tag" in GRCh38|CHM13|Yao|ZF1) ;; *) echo "Unknown reference profile: $tag" >&2; exit 2;; esac
root=$(cd "$(dirname "$0")/.." && pwd -P)
bamdir=$(cd "$2" && pwd -P)
mkdir -p "$3"
parent=$(cd "$3" && pwd -P)
run=$parent/$tag
p1="$root/Part1-human_pangenome_debug5.Part.clean/bin/pangenomeDebug5.Part.clean"
p2="$root/Part2-human_pangenome_Part2.2.Mt.reWriteLeftRight/pangenomePart2.py"
cfg1="$root/configs/$tag/part1.conf"
cfg2="$root/configs/$tag/part2.conf"
if [[ ! -x "$p1" ]]; then
    echo "Compile Part1 before running: $p1" >&2
    exit 1
fi
fa=$("$p1" --config "$cfg1" --print-reference-fasta)
db=$(python3 "$(dirname "$p2")/logAndcon.py" "$cfg2")
# Upstream tools construct unquoted shell commands from these paths.
for path in "$bamdir" "$run" "$fa" "$db"; do
    if [[ ! $path =~ ^/[A-Za-z0-9_./+-]+$ ]]; then
        echo "Use absolute paths with letters, digits, slash, dot, underscore, plus or hyphen: $path" >&2
        exit 1
    fi
done
if [[ ! -r "$fa" || ! -s "$fa.fai" ]]; then
    echo "Check the reference FASTA and its .fai: $fa" >&2
    exit 1
fi
blastdbcmd -db "$db" -info >/dev/null
shopt -s nullglob
inputs=("$bamdir"/*.bam)
if (( ${#inputs[@]} == 0 )); then
    echo "No BAM inputs in $bamdir" >&2; exit 1
fi
for bam in "${inputs[@]}"; do
    sample=${bam##*/}
    if [[ ! $sample =~ ^[A-Za-z0-9_][A-Za-z0-9_.]*\.bam$ ]]; then
        echo "Unsupported BAM name for Part2 contig labels: $sample" >&2; exit 1
    fi
    # Compare by name (BAM dictionaries may have a different order).
    samtools view -H "$bam" | awk -v bam="$bam" '
      function primary(n) {return n ~ /^chr([1-9]|1[0-9]|2[012]|X|Y)$/}
      FILENAME != "-" {if (primary($1)) ref[$1]=$2; next}
      $1=="@SQ" {
        sn=ln=""
        for (i=2; i<=NF; i++) {
          if ($i ~ /^SN:/) sn=substr($i,4)
          if ($i ~ /^LN:/) ln=substr($i,4)
        }
        if (primary(sn)) {
          if (!(sn in ref) || ref[sn] != ln || sn in seen) bad=1
          seen[sn]=1
        }
      }
      END {
        for (sn in ref) if (!(sn in seen)) bad=1
        if (length(seen)==0 || bad) {
          print "BAM/FASTA primary SN or LN mismatch: " bam > "/dev/stderr"
          exit 1
        }
      }' "$fa.fai" -
done
# mkdir (without -p) also prevents two jobs from using the same profile output.
mkdir "$run"
"$p1" --indir "$bamdir" --outdir "$run/Part1" --config "$cfg1"
for bam in "${inputs[@]}"; do
    name=${bam##*/}; sample=${name%.bam}
    pan="$run/Part1/pan_$sample"
    for product in "$pan/novelContig_$sample.fa" "$pan/${sample}MateRegionSort" \
                   "$pan/contigRegion/"{leftEndMapping,rightEndMapping,BothEndMapping,unmappedContig}; do
        [[ -f $product ]] || { echo "Missing Part1 output: $product" >&2; exit 1; }
    done
done
python3 "$p2" --indir "$run/Part1" --outdir "$run/Part2" --config "$cfg2"
