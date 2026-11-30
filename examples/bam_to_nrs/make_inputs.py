"""Generate the artificial reference, BLAST markers and checks for demo.bam."""

import argparse
import random
from pathlib import Path


def reverse_complement(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def write_pairs(directory, chromosome, events):
    """Emit error-free paired reads for rebuilding the distributed BAM."""
    read_size = 125
    fragment = 255
    with (directory / "R1.fq").open("w") as first, (directory / "R2.fq").open("w") as second:
        def pair(name, read1, read2):
            for file, seq in ((first, read1), (second, reverse_complement(read2))):
                assert len(seq) == read_size
                file.write(f"@{name}\n{seq}\n+\n{'I' * read_size}\n")

        for label, seq, left, right in events:
            for start in range(0, len(seq) - fragment + 1, 3):
                end = start + fragment
                pair(f"{label}_{start}", seq[start:start + read_size], seq[end - read_size:end])
            for offset in range(8):
                if left is not None:
                    start = left - 250 + offset
                    pair(f"{label}_L{offset}", chromosome[start:start + read_size],
                         seq[offset:offset + read_size])
                if right is not None:
                    start = right + 180 + offset
                    end = len(seq) - offset
                    pair(f"{label}_R{offset}", seq[end - read_size:end], chromosome[start:start + read_size])
        for start in range(100, 400, 10):
            pair(f"background_{start}", chromosome[start:start + read_size],
                 chromosome[start + fragment - read_size:start + fragment])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--reads", action="store_true", help="also generate the original paired FASTQs")
    args = parser.parse_args()
    directory = args.directory
    directory.mkdir()
    rng = random.Random(63812)

    def bases(n):
        return "".join(rng.choices("ACGT", k=n))

    chromosome = bases(12000)
    (directory / "reference.fa").write_text(">chr19\n" + chromosome + "\n")
    # Positions are zero-based cut offsets. Keep loci apart for independent calls.
    sites = [("left", 2400, None), ("right", None, 5400), ("both", 8600, 8600),
             ("unplaced", None, None), ("decoy", None, None), ("ref_like", None, None)]
    events = []
    with (directory / "markers.fa").open("w") as db, (directory / "accession.tsv").open("w") as acc, \
            (directory / "truth.tsv").open("w") as truth:
        acc.write("accession\taccession.version\ttaxid\tgi\n")
        truth.write("event\tleft_offset\tright_offset\tbarcode\n")
        for i, (label, left, right) in enumerate(sites, 1):
            prefix = chromosome[left - 75:left] if left is not None else ""
            suffix = chromosome[right:right + 75] if right is not None else ""
            seq = prefix + bases(900 - len(prefix) - len(suffix)) + suffix
            if label == "ref_like":
                # No exact 125 bp read matches. BLAST still finds a full-length homolog.
                sequence = list(chromosome[10100:11000])
                for j in range(19, len(sequence), 40):
                    sequence[j] = rng.choice("ACGT".replace(sequence[j], ""))
                seq = "".join(sequence)
            events.append((label, seq, left, right))
            acc.write(f"MARKER{i}\tMARKER{i}.1\t{2 if label == 'decoy' else 1}\t0\n")
            db.write(f">MARKER{i}.1\n{seq[300:500]}\n")
            truth.write(f"{label}\t{left or 0}\t{right or 0}\t{seq[600:666]}\n")
    with (directory / "lineage.dmp").open("w") as lineage:
        fields = "taxid name species genus family order class phylum kingdom domain".split()
        for row in (fields, ["1", "Demo", "Demo", "Homo", "A", "B", "C", "D", "E", "F"],
                    ["2", "Decoy", "Decoy", "Other", "A", "B", "C", "D", "E", "F"]):
            lineage.write("\t|\t".join(row) + "\t|\n")
    if args.reads:
        write_pairs(directory, chromosome, events)


if __name__ == "__main__":
    main()
