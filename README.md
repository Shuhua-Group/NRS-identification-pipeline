# NRS Identification Pipeline with Multiple Reference Genomes

The `multi-reference` branch supports NRS identification against GRCh38,
T2T-CHM13 v2.0, T2T-Yao, and the Tibetan ZF1 assembly. Select the reference
profile that matches the assembly used to align your input BAMs. Part1 reads
chromosome lengths from the selected FASTA index (`.fai`), and Part2 filters
candidate sequences against a BLAST database built from the same FASTA.

The original GRCh38 workflow is available on the `main` branch.

## Pipeline overview

This pipeline identifies human non-reference sequences (NRS). Part1 assembles candidate contigs from each sample, removes contaminants, and uses the contig ends to place candidates on the selected reference. Part2 filters candidates against that reference and clusters sequences across samples analyzed against the same assembly.

## Choose the reference

Choose the assembly used to align your BAMs. The first argument to the run script selects **both** configuration files in the corresponding directory. To compare assemblies, prepare a separate set of alignments and run the pipeline once per assembly.

| Assembly used for alignment | Run argument | Configuration files | Example reference FASTA |
|---|---|---|---|
| GRCh38, no alternate loci | `GRCh38` | [Part1](configs/GRCh38/part1.conf) · [Part2](configs/GRCh38/part2.conf) | `GRCh38_no_alt.fa` |
| T2T-CHM13 v2.0 | `CHM13` | [Part1](configs/CHM13/part1.conf) · [Part2](configs/CHM13/part2.conf) | `chm13v2.0.fa` |
| T2T-Yao, with chromosome names standardized | `Yao` | [Part1](configs/Yao/part1.conf) · [Part2](configs/Yao/part2.conf) | `T2T-YAO-v1.hp.chr.fa` |
| Tibetan ZF1, GWHAAEW00000000 | `ZF1` | [Part1](configs/ZF1/part1.conf) · [Part2](configs/ZF1/part2.conf) | `ZF1.chr.fa` |

- In **`part1.conf`**, set `ReferenceFasta` to the absolute path of the FASTA used for alignment. Part1 reads chromosome lengths from the adjacent `.fai` and extracts both end-mapping windows from that FASTA.
- In **`part2.conf`**, set `ReferenceBlastDB` to the database prefix passed to `makeblastdb -out` when indexing the same FASTA. For example, the CHM13 profile uses `/data/ref/CHM13/blast/ref`.
- In the **shared Part1 configuration**, set `PopinsPath`, the decontamination database prefix (`blastindex`), and the taxonomy files (`accession` and `lineage`) for your server. The supplied profiles use `Steps = 0` for a full run and `Vrmt = slow` for decontamination. [Shared Part1 configuration](configs/part1.common.conf)

The updated programs also accept the original keys `Grch38Noalt` (Part1) and `G38path` (Part2). If both names for a setting appear with nonempty values, their paths must agree.

## Compile on a Linux server

Run the commands below from the repository root. Build Part1 once for all four profiles. The build requires GNU Make, a C++17 compiler such as GCC 10.3, and the development headers and libraries for zlib and libcurl.

```bash
p1=Part1-human_pangenome_debug5.Part.clean
make -B -j4 -C "$p1" CXX=g++
"$p1/bin/pangenomeDebug5.Part.clean" -h
```

For analysis, load Bash, GNU coreutils, SAMtools, Bowtie2, BEDTools, NCBI BLAST+, and MUMmer (`nucmer`, `delta-filter`, `show-coords`). The supplied profiles use the project's PopIns2 build (`PopinsLayout = site`), whose `assemble -s` option takes an output directory. For public PopIns2 v0.13.0, set `PopinsLayout = upstream` in the shared Part1 configuration. Part1 then passes the parent directory with `-p` and the sample directory name with `-s`. Both layouts use the `Assembletool = popins` branch and read the assembler's `assembly_final.contigs.fa`, `single.fastq`, and `non_ref.bam`. Part2 also calls `popins merge` for applicable contig pairs and requires Python 3 with Biopython, `regex`, `networkx`, and `tkinter`. Activate the environment before running. Sites using environment modules may need to adapt the module names in the original scripts.

## Quick check of end mapping

Run this command from the repository root. It builds Part1, generates two synthetic contigs and mate coordinates, and maps the ends against two artificial versions of `chr19`. It also builds a BLAST database for each reference and queries a known 150 bp match using the database prefix read from the Part2 configuration. The example runs offline and requires the Part1 build dependencies, SAMtools, MUMmer, Python 3, and BLAST+.

```bash
bash examples/run_example.sh
```

The script prints its working directory. Open `queries.fa` for the two input contigs, `4000/mates.txt` for the mate coordinates, and `placements.tsv` to compare the observed positions with the expectations below.

| Synthetic chr19 length (bp) | Left end of k1 | Right end of k2 |
|---:|---:|---:|
| 4,000 | 3,920 | 3,771 |
| 5,500 | 5,420 | 5,271 |

The last line should read `PASS: four Part1 placements and both reference BLAST lookups matched.` This example starts at contig end mapping. [Example script](examples/run_example.sh)

## End-to-end example from a simulated BAM

The bundled `examples/bam_to_nrs/demo.bam` contains 1,358 pairs of synthetic reads aligned to a 12,000 bp artificial `chr19`. Both commands start with this same coordinate-sorted BAM, generate the reference index and toy BLAST/taxonomy databases locally, and run Part1 from `Steps = 0` with `Vrmt = slow`, followed by Part2. Use a new output directory for each run.

### Run on Linux

Load the build and analysis dependencies listed above. For the public PopIns2 run, install **PopIns2 v0.13.0** with Sickle 1.33 and the GATB/Minia submodule pinned by that release. Its `gatb` driver requires a working `python2` (2.7), in addition to Python 3 for Part2. Keep the installed GATB executables at the paths configured when PopIns2 was built. [Upstream build instructions for v0.13.0](https://github.com/kehrlab/PopIns2/tree/v0.13.0)

```bash
# From the repository root. The example compiles Part1 before running.
popins2 assemble --version
bash examples/bam_to_nrs/run.sh --assembler popins2 /tmp/nrs-popins2
cat /tmp/nrs-popins2/expected_vs_observed.tsv

# Run the MEGAHIT 1.2.9 comparison on the same BAM.
bash examples/bam_to_nrs/run.sh --assembler megahit /tmp/nrs-megahit
```

Running `bash examples/bam_to_nrs/run.sh` without arguments selects MEGAHIT and creates a temporary output directory. For a server with the **project's customized PopIns2**, select its original command-line interface explicitly:

```bash
POPINS2_BIN=/path/to/site/popins2 bash examples/bam_to_nrs/run.sh --assembler popins2-site /tmp/nrs-site
```

The site command uses `assemble -s <absolute-sample-directory>`. The upstream command uses `assemble -p <absolute-parent> -s <sample-directory-name>`. The example provides both `demo.bam.bai` and `demo.bai` as names for the same index. For real runs with the upstream release, use `samtools index sample.bam` to generate `sample.bam.bai`. The site binary was unavailable for the run reported below.

### Measured results on the bundled BAM

Public PopIns2 **v0.13.0** (commit `07b2936`, SeqAn 2.2.0) ran from source on Debian 12.15, Linux 6.1.0-50-arm64. Part1 was compiled with GCC 12.2.0. The guest used SAMtools 1.16.1, Bowtie2 2.5.0, BLAST+ 2.12.0, and Python 3.11.2. The pinned GATB driver ran its bundled x86-64 Minia executable under QEMU user-mode emulation in the ARM64 guest. The MEGAHIT 1.2.9 comparison ran in the same guest, also using QEMU for its x86-64 core. Both end-to-end checks exited with status 0. The BAM SHA-256 was `b97b99bc0fae0fdff52af31630a7baed984cdad332ccd5f03ee314e92f047833`.

| Checkpoint | Public PopIns2 | MEGAHIT 1.2.9 |
|---|---:|---:|
| Part1 assembled contigs ≥500 bp | 6 | 6 |
| Part1 retained after decontamination | 5 | 5 |
| Part2 retained after reference filtering | 4 | 4 |
| Final left-end / right-end / both-end / unplaced | 0 / 2 / 0 / 2 | 1 / 1 / 1 / 1 |

The contaminant control was removed in Part1 and the reference-like control in Part2. All four remaining FASTA sequences matched their planted markers. The table gives the **observed Part2 outputs** for each event. Numbers in brackets are the start and end columns written to the BED file.

| Planted event on synthetic chr19 | Public PopIns2 result | MEGAHIT result |
|---|---|---|
| Left junction at 2,400 | Unplaced | Left-end, BED `[2327, 2401)` |
| Right junction at 5,400 | Right-end, BED `[5400, 5476)`, stored insertion call 5,399 | Right-end, BED `[5400, 5476)` |
| Both ends at the 8,600 junction | Right-end, BED `[8602, 8676)`, stored insertion call 8,601 | Both-end, BED `[8600, 8601)` |
| No reference flank | Unplaced | Unplaced |

PopIns2's `single.fastq` and `non_ref.bam` contained 16 matching mate pairs used for placement, eight from the right flank of each of the 5,400 and 8,600 events. The 2,400 event had no retained anchor. On this BAM, Bowtie2 assigns `AS:i:0` to the exact end-to-end alignments. The public PopIns2 cropping code classifies the left-flank mapped mates as low-scoring and retains the right-flank mapped mates via its opposite-orientation rule. Part2 accounts for contig orientation when assigning left and right. This explains the two right-end BED rows and the empty left-end and both-end BED files. The fixture has no overlapping cluster pair eligible for the optional Part2 `popins merge` step.

The checker verifies the two controls, the identities of the four final sequences, the coverage of Part1 candidates, the reference length from the FAI, and the BED coordinates of called loci (within 2 bp of the planted junction). For the upstream release, the final line reads:

```text
PASS: upstream PopIns2 recovered all four sequences; two right-end and two unplaced.
```

For MEGAHIT the final line is `PASS: one left, one right, one both-end and one unplaced NRS.` The site-build check reports its observed classes. Each run writes `expected_vs_observed.tsv` with the planted event label, final class, contig ID and reported interval. Inspect `part1.log` and `part2.log` in the same directory for individual commands and results. [Example runner](examples/bam_to_nrs/run.sh) · [Synthetic input generator](examples/bam_to_nrs/make_inputs.py) · [Result checks](examples/bam_to_nrs/check_results.py)

```bash
# Optional. Recreate demo.bam from synthetic FASTQs in a new directory.
bash examples/bam_to_nrs/rebuild_bam.sh /tmp/nrs-demo-rebuild
```

### Run the ZF1 profile on a simulated BAM

From the repository root, run the following command on Linux after loading the public PopIns2 v0.13.0 dependencies listed above. Choose a fresh output directory.

```bash
bash examples/zf1_popins2/run.sh /tmp/nrs-zf1-popins2
cat /tmp/nrs-zf1-popins2/expected_vs_observed.tsv
```

The example starts from 1,358 synthetic read pairs aligned to 24 artificial chromosomes. It standardizes their names with the ZF1 accession map, builds the FASTA and BLAST indexes locally, and invokes `scripts/run_reference.sh ZF1` with copies of the two ZF1 configuration files. The copies select the toy resources and public PopIns2 interface. Part1 uses `Steps = 0`, `Assembletool = popins`, and `Vrmt = slow`. The working directory contains the effective configurations under `pipeline/configs/`, both stage outputs under `results/ZF1/`, and the command output in `pipeline.log`. [ZF1 example runner](examples/zf1_popins2/run.sh)

**Measured on Debian 12.15 (Linux 6.1.0-50-arm64).** Public PopIns2 v0.13.0 (`07b2936`) ran with its pinned GATB/Minia backend. Minia's x86-64 executable ran under QEMU in the ARM64 guest. Both the original mock BAM and the bundled copy passed. Removing the original BAM's two `@PG` headers preserved the alignment records. The BAM distributed here has SHA-256 `84d9cf2eb261f555c5a91407bdc81e30e3b8ee1a0de6fb1f8aa2879448e9b9c8`.

| ZF1 profile checkpoint | Observed result |
|---|---|
| Reference supplied to both stages | 24 chromosomes in the Part1 FASTA index and 24 sequences in the Part2 BLAST database |
| Part1 assembly and decontamination | 6 assembled contigs, 5 retained after removal of the contaminant control |
| PopIns2 placement evidence | 16 singleton reads and 16 records in the linkage BAM |
| Part2 reference filtering | 4 marker-confirmed NRS after removal of the reference-like control |
| Final placement classes | 0 left-end, 2 right-end, 0 both-end, 2 unplaced |
| Right-end BED intervals on artificial chr19 | `[5400, 5476)` for the 5,400 bp event and `[8602, 8676)` for the 8,600 bp event |
| Unplaced sequences | The marker from the 2,400 bp event and the marker with no reference flank |

On the same mock alignments, the earlier macOS MEGAHIT run also recovered four NRS, one in each final class. These checks cover the ZF1 profile on synthetic data. The fixture has no eligible pair for the optional Part2 `popins merge` branch. Whole-genome results require the full ZF1 assembly and ZF1-aligned sample BAMs.

## Prepare the reference and BAMs

### Prepare the ZF1 release

The ZF1 profile targets the chromosome-level Tibetan assembly **GWHAAEW00000000**. The release contains 24 nuclear sequences (`chr1`–`chr22`, `chrX`, `chrY`) totaling 2,845,586,846 bp. The accession-to-chromosome table comes from the release GFF's `OriSeqID` and `Accession` fields. For example, `GWHAAEW00000023` is `chrX` and `GWHAAEW00000024` is `chrY`. [Genome Warehouse assembly record](https://ngdc.cncb.ac.cn/gwh/Assembly/128/show) · [Published ZF1 assembly](https://academic.oup.com/nsr/article/7/2/391/5602645) · [Release GFF](https://download.cncb.ac.cn/gwh/Animals/Homo_sapiens_ZF1_GWHAAEW00000000/GWHAAEW00000000.gff.gz) · [Chromosome map](configs/ZF1/chromosomes.tsv)

Run the commands below from the repository root on Linux. If you already have the official compressed FASTA, set `src` to that file and start at the checksum command. If you already have the same assembly standardized to `chr1`–`chrY`, point `ReferenceFasta` at it and continue with indexing.

```bash
set -euo pipefail
dir=/data/ref/ZF1
mkdir -p "$dir"
src="$dir/GWHAAEW00000000.genome.fasta.gz"
base=https://download.cncb.ac.cn/gwh/Animals/Homo_sapiens_ZF1_GWHAAEW00000000
curl -fL --retry 3 -o "$src" "$base/GWHAAEW00000000.genome.fasta.gz"
printf '178b884e93c5e64a15e544443d495b73  %s\n' "$src" | md5sum -c -
python3 scripts/prepare_zf1.py "$src" "$dir/ZF1.chr.fa"
```

The helper accepts gzipped or plain accession-named FASTA, preserves sequence order and bases, and writes a new plain FASTA after checking all 24 chromosome records. An accession that conflicts with its header's `OriSeqID` stops the conversion. The checksum above applies to the published compressed file. [Official checksums](https://download.cncb.ac.cn/gwh/Animals/Homo_sapiens_ZF1_GWHAAEW00000000/GWHAAEW00000000_md5.txt)

Align sample reads to this standardized **ZF1** FASTA and prepare sorted, duplicate-marked, indexed BAMs under `/data/bam/ZF1`. For existing alignments, confirm they were made with the same ZF1 sequence and naming scheme. Switching from GRCh38, CHM13 or Yao requires realignment. ZF1 placement coordinates are relative to ZF1. Part1 takes chromosome lengths from `ZF1.chr.fa.fai`, and Part2 uses the BLAST database built from `ZF1.chr.fa`.

### Index the selected reference

After editing the paths, run this block once for each reference you plan to use. Set `ref` to the run argument from the table. Existing indexes built from the identical FASTA can be reused.

```bash
set -euo pipefail
ref=ZF1
p1=Part1-human_pangenome_debug5.Part.clean/bin/pangenomeDebug5.Part.clean
p2=Part2-human_pangenome_Part2.2.Mt.reWriteLeftRight
fa=$("$p1" --config "configs/$ref/part1.conf" --print-reference-fasta)
db=$(python3 "$p2/logAndcon.py" "configs/$ref/part2.conf")
samtools faidx "$fa"
mkdir -p "$(dirname "$db")"
makeblastdb -dbtype nucl -parse_seqids -in "$fa" -out "$db"
blastdbcmd -db "$db" -info
```

For **T2T-Yao**, standardize primary chromosome names to `chr1` through `chr22`, `chrX`, and `chrY` where present, using the accession-to-chromosome mapping for your assembly. Rebuild the indexes after renaming. Use BAMs aligned to the renamed FASTA, or update names in a BAM copy from the identical assembly after verifying sequence identity, order, and lengths. Reindex the updated BAM. Part1 places contigs on the primary nuclear chromosomes present in the FASTA index. Part2 filters against all sequences included in the reference BLAST database.

Put coordinate-sorted, duplicate-marked BAMs and their indexes in the input directory for that assembly. The run script reads top-level `*.bam` files, derives sample IDs from their filenames (for example, `sample01.bam`), and checks primary chromosome names and lengths against the FASTA index. Use letters, digits, underscores, or internal periods in sample IDs. Use absolute paths without spaces or shell metacharacters.

## Run Part1 and Part2

Choose the command for your input alignments. Replace the BAM directory and output parent with paths on your server.

```bash
bash scripts/run_reference.sh GRCh38 /data/bam/GRCh38 /work/nrs
bash scripts/run_reference.sh CHM13  /data/bam/CHM13  /work/nrs
bash scripts/run_reference.sh Yao    /data/bam/Yao    /work/nrs
bash scripts/run_reference.sh ZF1    /data/bam/ZF1    /work/nrs
```

For example, the ZF1 command writes per-sample results to `/work/nrs/ZF1/Part1/` and then runs Part2 in `/work/nrs/ZF1/Part2/`. The script requires a fresh profile output directory. Use a new output parent for a repeat run because Part2 reuses reference-filtered sequences from an existing run.

To schedule the stages separately, the following example uses the same two CHM13 profiles. Start Part2 after Part1 completes successfully. Part1 also accepts `--inPath /path/to/bam-list.txt` in place of `--indir`, with one absolute BAM path per line.

```bash
set -euo pipefail
ref=CHM13
out="/work/nrs_manual/$ref"
mkdir -p "$(dirname "$out")"
mkdir "$out"
Part1-human_pangenome_debug5.Part.clean/bin/pangenomeDebug5.Part.clean \
    --indir "/data/bam/$ref" --outdir "$out/Part1" --config "configs/$ref/part1.conf"
python3 Part2-human_pangenome_Part2.2.Mt.reWriteLeftRight/pangenomePart2.py \
    --indir "$out/Part1" --outdir "$out/Part2" --config "configs/$ref/part2.conf"
```

## Read the results

Paths below are relative to the selected profile's output directory. Placement coordinates refer to that profile's assembly.

| Output | Contents |
|---|---|
| `Part1/pan_<sample>/novelContig_<sample>.fa` | Decontaminated candidate contigs for one sample |
| `Part1/pan_<sample>/contigRegion/` | Per-sample placement tables named `leftEndMapping`, `rightEndMapping`, `BothEndMapping`, and `unmappedContig` |
| `Part2/leftEnding/Left.ending.bed`, `Part2/rightEnding/Right.ending.bed`, `Part2/bothEnding/Both.ending.bed` | Placement intervals used for clustering |
| `UpRepCluTot2.fa` in each of those three Part2 directories | Clustered sequences for the corresponding placement class |
| `Part2/unmapped/UpG38Unmap.fa` | Unplaced sequences for the selected assembly. All profiles use this historical filename. |
| `Part2/MergeLefRig/MergeContain.position` and `MergeOverlap.position` | Placement records for containment and overlap merges, when available |

To confirm which resources a run used, check the `.fai` path in `Part1/pan_genome.log` and the BLAST database prefix in `Part2/pangenomePart2.log`. The companion guide covers rerunning Part1 step 2 from existing intermediates, checking single-end placement lengths, and running the small regression test. [Detailed operating guide (Chinese)](MULTI_REFERENCE.md)

Kong Shuang developed the original pipeline.
