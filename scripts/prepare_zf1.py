#!/usr/bin/env python3
"""Rename the 24 GWH ZF1 chromosome records in a plain or gzipped FASTA."""
import argparse
import gzip
import os
from pathlib import Path
import re
from tempfile import NamedTemporaryFile


def rename_reference(source, destination):
    table = Path(__file__).resolve().parents[1] / "configs/ZF1/chromosomes.tsv"
    with table.open("rb") as fp:
        next(fp)  # accession, chromosome
        chromosome = dict(line.split() for line in fp)
    nuclear = {f"chr{i}".encode() for i in (*range(1, 23), "X", "Y")}
    if len(chromosome) != 24 or set(chromosome.values()) != nuclear:
        raise ValueError(f"Incomplete ZF1 chromosome map in {table}")
    if destination.exists():
        raise FileExistsError(f"Output already exists: {destination}")

    with source.open("rb") as fp:
        compressed = fp.read(2) == b"\x1f\x8b"
    open_source = gzip.open if compressed else open
    seen = set()
    current = None
    declared = None
    length = 0

    def check_length():
        if current is not None and (length == 0 or (declared is not None and length != declared)):
            raise ValueError(f"{current.decode()}: read {length} bases (header Len={declared})")

    with open_source(source, "rb") as src, NamedTemporaryFile(dir=destination.parent, delete=False) as out:
        temp = Path(out.name)
        try:
            for line in src:
                if line.startswith(b">"):
                    check_length()
                    header = re.match(rb">([^\s]+)", line)
                    if not header or header[1] not in chromosome:
                        raise ValueError(f"Unknown ZF1 FASTA record: {line[:90]!r}")
                    current = header[1]
                    if current in seen:
                        raise ValueError(f"Duplicate accession: {current.decode()}")
                    seen.add(current)
                    for name in re.findall(rb"(?:^|\s)OriSeqID=([^\s]+)", line):
                        if name != chromosome[current]:
                            raise ValueError(f"{current.decode()}: conflicting OriSeqID={name.decode()}")
                    match = re.search(rb"(?:^|\s)Len=([^\s]+)", line)
                    declared = int(match[1]) if match else None
                    length = 0
                    out.write(b">" + chromosome[current] + line[header.end():])
                else:
                    if current is None:
                        raise ValueError("Expected a FASTA header before the first sequence")
                    length += len(line.rstrip(b"\r\n"))
                    out.write(line)
            check_length()
            missing = sorted(chromosome.keys() - seen)
            if missing:
                raise ValueError("Missing ZF1 records: " + ", ".join(x.decode() for x in missing))
            out.flush()
            os.link(temp, destination)  # Publish the complete FASTA without replacing another file.
        finally:
            temp.unlink()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_fasta", type=Path)
    parser.add_argument("new_fasta", type=Path, help="new uncompressed .fa file")
    args = parser.parse_args()
    try:
        rename_reference(args.input_fasta, args.new_fasta)
    except (OSError, ValueError, EOFError) as error:
        parser.exit(1, f"{error}\n")
    print(f"Wrote 24 ZF1 chromosomes to {args.new_fasta}")
