"""Check simulated events independently of assembler contig IDs and orientation."""

import argparse
import csv
from pathlib import Path

from Bio import SeqIO
from make_inputs import reverse_complement


def expect(condition, message):
    if not condition:
        raise SystemExit(f"FAIL: {message}")


def main(work, assembler, results, fai):
    with (work / "inputs/truth.tsv").open() as file:
        truth = {row["event"]: row for row in csv.DictReader(file, delimiter="\t")}

    def check_fasta(path, expected=None):
        ids = {}
        for record in SeqIO.parse(path, "fasta"):
            seq = str(record.seq).upper()
            matches = [label for label, row in truth.items()
                       if row["barcode"] in seq or reverse_complement(row["barcode"]) in seq]
            expect(len(matches) == 1, f"{path}: ambiguous or unknown sequence {record.id}")
            label = matches[0]
            expect(label not in ids, f"{path}: duplicate {label}")
            ids[label] = record.id
        if expected is not None:
            expect(set(ids) == set(expected), f"{path}: expected {sorted(expected)}, got {sorted(ids)}")
        return ids

    pan = results / "Part1/pan_demo"
    part2 = results / "Part2"
    categories = ("left", "right", "both", "unplaced")
    assembled = check_fasta(pan / "contigs_demo/final.contigs.fa", truth)
    retained = check_fasta(pan / "novelContig_demo.fa", (*categories, "ref_like"))
    check_fasta(pan / "unaligned_demo.fa", ["decoy"])
    filtered = check_fasta(part2 / "novelSeq/filter_novel.fa", categories)
    print(f"Assembled {len(assembled)} | after decontamination {len(retained)} | after reference filtering {len(filtered)}")

    region = pan / "contigRegion"
    chr_length = {name: int(length) for name, length, *_ in
                  (line.split() for line in fai.read_text().splitlines())}["chr19"]
    singles = [line.split() for name in ("leftEndMapping", "rightEndMapping")
               for line in (region / name).read_text().splitlines()]
    both = [line.split() for line in (region / "BothEndMapping").read_text().splitlines()]
    unplaced = (region / "unmappedContig").read_text().split()
    expect(sorted([row[0] for row in singles + both] + unplaced) == sorted(retained.values()),
           "Part1 placements must account for each retained marker exactly once")
    for row in singles:
        expect(row[1] == "chr19" and int(row[5]) == chr_length, "Part1 single-end chromosome or length")
    for row in both:
        expect(row[1] == "chr19", "Part1 both-end chromosome")
    expect(retained["ref_like"] in unplaced, "Part1 reference-like control should be unplaced")

    # Label by independent sequence markers before comparing assembler-specific placement classes.
    observed = {}
    summary = ["class\tfinal_sequence\tchromosome\tbed_start\tbed_end\ttruth_event"]
    for kind in categories:
        directory = part2 / (kind + "Ending")
        path = part2 / "unmapped/UpG38Unmap.fa" if kind == "unplaced" else directory / "UpRepCluTot2.fa"
        ids = check_fasta(path)
        bed_by_id = {}
        if kind != "unplaced":
            for line in (directory / (kind.capitalize() + ".ending.bed")).read_text().splitlines():
                chrom, start, end, name, strand = line.split()
                contig = name.rsplit("-", 2 if kind == "both" else 3)[0]
                expect(contig not in bed_by_id, f"{kind}: duplicate BED ID {contig}")
                bed_by_id[contig] = (chrom, int(start), int(end), name)
            expect(set(bed_by_id) == {filtered[label] for label in ids}, f"{kind}: BED and FASTA IDs differ")

        for label, name in sorted(ids.items()):
            expect(label in filtered and label not in observed, f"Unexpected or duplicate final event: {label}")
            observed[label] = kind
            contig = filtered[label]
            if kind == "unplaced":
                expect(name == contig and retained[label] in unplaced, f"{label}: inconsistent unplaced ID")
                summary.append(f"{kind}\t{name}\t.\t.\t.\t{label}")
                continue
            expect(name == f"{contig}={contig}", f"{label}: expected a singleton cluster")
            chrom, lo, hi, bed_name = bed_by_id[contig]
            expect(chrom == "chr19" and 0 <= lo <= hi <= chr_length, f"{label}: invalid BED interval")
            expect(retained[label] in {row[0] for row in (both if kind == "both" else singles)},
                   f"{label}: inconsistent Part1 placement")
            site = int(truth[label]["right_offset" if kind == "right" else "left_offset"])
            expect(site > 0, f"{label}: unexpected {kind} placement")
            if kind == "both":
                expect(abs(lo - site) <= 2 and abs(hi - int(truth[label]["right_offset"])) <= 2,
                       f"{label}: wrong insertion boundaries")
            else:
                call = int(bed_name.rsplit("-", 1)[1])
                expect(abs(call - site) <= 2 and lo - 2 <= site <= hi + 2, f"{label}: wrong insertion site")
            summary.append(f"{kind}\t{name}\t{chrom}\t{lo}\t{hi}\t{label}")
    expect(set(observed) == set(categories), "Each of the four NRS markers must occur once in final FASTAs")
    (work / "expected_vs_observed.tsv").write_text("\n".join(summary) + "\n")
    print("\n".join(summary))
    if assembler == "megahit":
        expect(observed == {k: k for k in categories}, f"MEGAHIT placement classes: {observed}")
        print("PASS: one left, one right, one both-end and one unplaced NRS.")
    elif assembler == "popins2":
        expected = dict(left="unplaced", right="right", both="right", unplaced="unplaced")
        expect(observed == expected, f"Upstream PopIns2 placement classes: {observed}")
        print("PASS: upstream PopIns2 recovered all four sequences; two right-end and two unplaced.")
    else:
        counts = ", ".join(f"{k}={list(observed.values()).count(k)}" for k in categories)
        print(f"PASS: four site-build sequences and their reported placements checked ({counts}).")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("assembler", nargs="?", default="megahit",
                        choices=("megahit", "popins2", "popins2-site"))
    parser.add_argument("--results", type=Path, help="directory containing Part1 and Part2")
    parser.add_argument("--fai", type=Path, help="index of the reference used for the run")
    args = parser.parse_args()
    main(args.work, args.assembler, args.results or args.work, args.fai or args.work / "inputs/reference.fa.fai")
