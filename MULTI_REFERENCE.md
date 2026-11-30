# NRS 流程的多参考基因组运行说明

同一个 Part1 可执行程序和同一套 Part2 脚本可分析 GRCh38、T2T-CHM13 v2.0、T2T-Yao 和西藏人群参考组装 ZF1。每次运行选择一个参考，并使用比对到该参考的、已标记重复的坐标排序 BAM。每个参考单独运行 Part2；同一参考下可以合并多个样本。

## 四套配置

| 配置目录 | Part1 的 `ReferenceFasta` 示例值 | Part2 的 `ReferenceBlastDB` 示例值 |
|---|---|---|
| `configs/GRCh38/` | `/data/ref/GRCh38/GRCh38_no_alt.fa` | `/data/ref/GRCh38/blast/ref` |
| `configs/CHM13/` | `/data/ref/CHM13/chm13v2.0.fa` | `/data/ref/CHM13/blast/ref` |
| `configs/Yao/` | `/data/ref/Yao/T2T-YAO-v1.hp.chr.fa` | `/data/ref/Yao/blast/ref` |
| `configs/ZF1/` | `/data/ref/ZF1/ZF1.chr.fa` | `/data/ref/ZF1/blast/ref` |

每个目录有 `part1.conf` 和 `part2.conf`。把其中的示例路径改成服务器绝对路径。Part1 的 `ReferenceFasta` 填参考 FASTA 本身的路径。程序启动时在该路径后追加 `.fai`，从索引读取现有 chr1–chr22、chrX、chrY 的长度，并从同一份 FASTA 提取左右端窗口。chrM、替代序列和未定位 scaffold 不参与 Part1 末端定位。Part2 可以使用整份 FASTA 建库，从而用其中的全部序列进行参考过滤。

Part2 的 `ReferenceBlastDB` 填用这份 FASTA 建库时传给 `makeblastdb -out` 的数据库前缀。已有配置可以沿用 Part1 的 `Grch38Noalt` 和 Part2 的 `G38path`。同一阶段同时填写新旧键时，两处的路径字符串须一致；路径冲突时程序报错。升级时先重新编译 Part1 并更新 Part2 脚本。仅改配置键名时可复用原有的 FASTA、.fai 和 BLAST 数据库。

四套 Part1 配置通过相对路径引用 `configs/part1.common.conf`。首次运行前配置该文件中的 PopIns2 路径、去污染 nt 库以及对应的 accession 和 lineage 文件。示例按完整运行设置 `Steps = 0`，沿用原配置的 `Vrmt = slow` 和筛选阈值。已有验证过的去污染资源、软件环境或阈值时，可填入原项目所用值。普通配置键要求填写实际值，程序不展开 `$VAR` 或 `~`。

## Linux 服务器编译

在复制的项目根目录执行。需要 GNU Make、支持 C++17 的 g++（原项目用过 GCC 10.3），以及 zlib、libcurl 的开发头文件和库。

```bash
p1=Part1-human_pangenome_debug5.Part.clean
make -B -j4 -C "$p1" CXX=g++
"$p1/bin/pangenomeDebug5.Part.clean" -h
```

编译结果写入 Part1 自己的 `bin/`。服务器只需编译一次，四个参考共用这个可执行文件。`-B` 会从源码重编，可用于仓库原来已附带旧 .o 或旧可执行文件的情况。

运行环境需要 Bash、GNU sort、SAMtools、Bowtie2、BEDTools、BLAST+、MUMmer（nucmer、delta-filter、show-coords），以及能生成本流程预期的 `contigs_<样本>/non_ref.bam`、`single.fastq` 和 `assembly_final.contigs.fa` 的 PopIns2 assemble 环境。原项目定制版使用 `PopinsLayout = site`，`assemble -s` 接收输出目录。使用上游 PopIns2 v0.13.0 时，设置 `PopinsLayout = upstream`，由 Part1 分别传入 `-p` 和 `-s`。Part2 在相应合并分支调用 `popins merge`，Python 环境须能导入 Bio（Biopython）、regex、networkx 和 tkinter。先在服务器加载现有项目验证过的工具环境。配置示例的 `IniEnv = :;` 表示直接使用现有 PATH，原脚本个别命令还会尝试使用站点的 module 命令。沿用原流程的输出检查，查看日志中的外部程序错误。

## 准备每套参考和输入 BAM

ZF1 使用 GWHAAEW00000000 的 24 条核染色体。在服务器上取得官方压缩 FASTA 并核对发布方 MD5 后，运行下列命令生成染色体名标准化的副本。序列名映射来自同一发布版本的 GFF 注释，两条性染色体分别为 GWHAAEW00000023（chrX）和 GWHAAEW00000024（chrY）。使用这份 FASTA 重新构建比对器索引、.fai 和 BLAST 库。其他参考上的 BAM 需要重新比对到 ZF1。[下载和校验命令](README.md#prepare-the-zf1-release) · [染色体对应表](configs/ZF1/chromosomes.tsv)

```bash
python3 scripts/prepare_zf1.py /data/ref/ZF1/GWHAAEW00000000.genome.fasta.gz /data/ref/ZF1/ZF1.chr.fa
```

下面的命令按各套配置指定的路径读取现有 FASTA、生成相邻 .fai 并构建对应的 BLAST 库。对初次准备的参考执行一次。已用相同 FASTA 构建并核实的资源可以直接复用。更改 FASTA 序列名后重新构建相关索引，包括上游重新比对时用的比对器索引。

```bash
set -euo pipefail
p1=Part1-human_pangenome_debug5.Part.clean/bin/pangenomeDebug5.Part.clean
for ref in GRCh38 CHM13 Yao ZF1; do
    fa=$("$p1" --config "configs/$ref/part1.conf" --print-reference-fasta)
    db=$(python3 Part2-human_pangenome_Part2.2.Mt.reWriteLeftRight/logAndcon.py "configs/$ref/part2.conf")
    samtools faidx "$fa"
    mkdir -p "$(dirname "$db")"
    makeblastdb -dbtype nucl -parse_seqids -in "$fa" -out "$db"
    blastdbcmd -db "$db" -info
done
```

为四套组装各准备一份相应的 BAM 输入目录，并按所用 PopIns2 版本准备索引（如 `samtools index sample.bam` 生成 `sample.bam.bai`）。不同组装之间需要分别比对。从同一版 Yao 的原名改成 chr 名时，必须确认碱基序列、序列顺序和长度一致，使用经核对的名称映射更新 BAM 副本中的参考名称与相关按名标签，重建 BAM 索引。重用 Part1 中间结果时，同样核对 `non_ref.bam` 的参考字典。运行脚本检查输入 BAM 头中核染色体的 SN/LN 与 .fai 一致；参考序列身份由建库和比对时使用的 FASTA 决定。

在 Linux 上验证 ZF1 配置时，可先从仓库根目录运行 `bash examples/zf1_popins2/run.sh /tmp/nrs-zf1-popins2`。该示例用上游 PopIns2 v0.13.0、24 条模拟染色体和模拟 BAM 调用正式 ZF1 入口。实测组装 6 条，去污染后保留 5 条，Part2 检出 4 条，其中右端定位 2 条、未定位 2 条。[运行环境与逐位点结果](README.md#run-the-zf1-profile-on-a-simulated-bam)

## 从 BAM 运行两个阶段

以下命令均在项目根目录执行，BAM 放在对应目录的顶层。脚本使用 BAM 文件名去掉 .bam 作为样本 ID，示例为 `sample01.bam`。样本 ID 采用字母、数字、点和下划线，流程传给外部命令的路径使用无空格或 shell 特殊字符的绝对路径。输出父目录可共用，脚本为每套参考新建独立子目录，避免混用 Part2 缓存。

```bash
bash scripts/run_reference.sh GRCh38 /data/bam/GRCh38 /work/nrs
bash scripts/run_reference.sh CHM13  /data/bam/CHM13  /work/nrs
bash scripts/run_reference.sh Yao    /data/bam/Yao    /work/nrs
bash scripts/run_reference.sh ZF1    /data/bam/ZF1    /work/nrs
```

如需自己调度 Part1 和 Part2，下例等价于分别调用两个入口。使用新的输出路径并在确认 Part1 成功后运行 Part2。

```bash
set -euo pipefail
ref=CHM13
repo=$(pwd -P)
out=/work/nrs_manual/$ref
mkdir -p /work/nrs_manual
mkdir "$out"
"$repo/Part1-human_pangenome_debug5.Part.clean/bin/pangenomeDebug5.Part.clean" \
    --indir "/data/bam/$ref" --outdir "$out/Part1" --config "$repo/configs/$ref/part1.conf"
python3 "$repo/Part2-human_pangenome_Part2.2.Mt.reWriteLeftRight/pangenomePart2.py" \
    --indir "$out/Part1" --outdir "$out/Part2" --config "$repo/configs/$ref/part2.conf"
```

## 只重跑已有的 Part1 step2

输入为同一参考、同一批 BAM 及其已完成组装和去污染的 Part1 目录。准备可写的独立工作副本（或文件系统的写时复制快照），保持 `pan_<样本>/`、`contigs_<样本>/` 等相对布局。确认副本有已去污染的 `pan_<样本>/novelContig_<样本>.fa`、其索引或建立索引所需的写权限，以及对应的 `contigs_<样本>/single.fastq` 和 `non_ref.bam`。普通硬链接会共享内容，不能用于可能被截断重写的原结果文件。

```bash
set -euo pipefail
ref=Yao
repo=$(pwd -P)
work=/work/nrs_replay/Yao
# 先把该参考的 Part1 工作副本准备在 $work/Part1。
printf '%%include %s\nSteps = 2\n' "$repo/configs/$ref/part1.conf" > "$work/step2.conf"
"$repo/Part1-human_pangenome_debug5.Part.clean/bin/pangenomeDebug5.Part.clean" \
    --indir "/data/bam/$ref" --outdir "$work/Part1" --config "$work/step2.conf"
test ! -e "$work/Part2"
python3 "$repo/Part2-human_pangenome_Part2.2.Mt.reWriteLeftRight/pangenomePart2.py" \
    --indir "$work/Part1" --outdir "$work/Part2" --config "$repo/configs/$ref/part2.conf"
```

## 结果核对

Part1 的 `pan_genome.log` 记录所读 .fai 及纳入的核染色体数。检查左右端定位表的第 6 列是否等于当前参考的长度，可用下面的命令。无单端定位记录的样本会显示检查了 0 行。

```bash
ref=CHM13
p1=Part1-human_pangenome_debug5.Part.clean/bin/pangenomeDebug5.Part.clean
fa=$("$p1" --config "configs/$ref/part1.conf" --print-reference-fasta)
awk 'NR==FNR {len[$1]=$2; next} {n++; if (!($2 in len) || $6!=len[$2]) {
    print FILENAME, $1, $2, $6, len[$2] > "/dev/stderr"; bad=1
}} END {print "single-end rows checked:", n+0; exit bad}' \
    "$fa.fai" /work/nrs/"$ref"/Part1/pan_*/contigRegion/{leftEndMapping,rightEndMapping}
```

Part2 读取 Part1 的 `leftEndMapping`、`rightEndMapping`、`BothEndMapping` 和 `unmappedContig`，并在负链上交换单端左右分类。三个 ending BED 和最终的 `UpRepCluTot2.fa` 均属当前参考坐标体系。`unmapped/UpG38Unmap.fa` 保留历史文件名，内容为当前运行的最终未定位类。已有 `novelSeq/filter_novel.fa` 时旧流程会跳过参考过滤，因此每次切换参考都使用新的 Part2 输出目录。

## 小数据回归测试

要从模拟 BAM 检查两个阶段，在仓库根目录运行 `bash examples/bam_to_nrs/run.sh`。此示例使用 MEGAHIT 1.2.9 和小型人工去污染库，依次执行 Part1 的组装、去污染、定位，以及 Part2 的参考过滤和聚类。预期组装出 6 条 contig，去污染后留 5 条，参考过滤后留 4 条，左端、右端、双端和未定位各 1 条。脚本打印输出目录，并按序列标记和坐标核对结果。同一个 BAM 也可在 Linux 上用 `bash examples/bam_to_nrs/run.sh --assembler popins2` 验证上游 PopIns2。实测同样检出 4 条，其中右端定位 2 条、未定位 2 条。定制版复跑命令和逐条结果见[英文说明](README.md)。

编译 Part1 并加载 SAMtools 和 MUMmer 之后，在仓库根目录运行以下命令。测试创建两份仅数千碱基的人工参考，逐项检查 .fai 长度、核染色体筛选、左右窗口终点和插入坐标。输出保存在单独的临时目录。

```bash
set -euo pipefail
p1=Part1-human_pangenome_debug5.Part.clean
tmp=$(mktemp -d)
g++ -std=c++17 -pthread -I"$p1/src" -I"$p1/src/libcuckoo" tests/reference_lengths.cpp \
    "$p1/src/endmapping.o" "$p1/src/rmcont.o" -lz -lcurl -o "$tmp/check_lengths"
for key in ReferenceFasta Grch38Noalt; do
    mkdir "$tmp/$key"
    (cd "$tmp/$key" && ../check_lengths "$key")
done
```

## 合并到已有 GitHub 仓库

最小的功能改动是让 Part1 装载当前 .fai 并把同一份长度表用于锚点筛选、左右窗口和单端表第 6 列。Part2 使用 `ReferenceBlastDB` 选择同一参考的 BLAST 数据库。在服务器具备原软件环境时，指定这两个键即可复用原分析逻辑。

建议在现有仓库维护一份双阶段源码，为四种参考各提供配置，在更新前给现有 GRCh38 发布版本打标签。此副本还把 Part1 构建输出限定在项目目录，Part2 显式从标准输入排序 BED，并按实际文件路径处理跨类移动，使带连字符的 T2T 输出路径可用。聚类和过滤阈值沿用原流程。

若使用本地随附的 `GitHub-pipeline-multiref.patch`，在现有仓库根目录先检查适用性，再应用到工作副本。补丁基于提供的本地流程源码；若仓库源码已有差异，可按同名文件逐项合并。

```bash
git apply --check /path/to/GitHub-pipeline-multiref.patch
git apply /path/to/GitHub-pipeline-multiref.patch
```

使用源码压缩包更新现有仓库时，解压 `GitHub-pipeline-multiref.zip`，将其中的文件放入仓库根目录。包内的 [英文 README](README.md) 是三参考版本的 GitHub 首页，与本说明同级。源码包与补丁提供同一版本。补丁以原项目提供的 `README_EN.md` 为英文首页基线。如果仓库中只有首页内容与基线不同，可用 `git apply --check --exclude=README.md` 和 `git apply --exclude=README.md` 检查并应用其余修改（两条命令末尾均加补丁路径），再用压缩包中的 `README.md` 更新首页。服务器运行前从源码重新编译 Part1。
