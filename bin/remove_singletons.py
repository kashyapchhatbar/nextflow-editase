#!/usr/bin/env python

import typer
from Bio.Seq import Seq
import pysam
import mmh3
from collections import defaultdict, Counter


def main(bamfile: str, bamfile_index: str, output_bamfile: str, min_count: int = 10):    
    bamfile_i = pysam.AlignmentFile(bamfile, "rb")
    sequences = defaultdict(list)
    sequence_counts = Counter()

    for read in bamfile_i.fetch():
        seq = Seq(read.seq)
        hashed_seq = min(mmh3.hash(str(seq)), 
            mmh3.hash(str(seq.reverse_complement())))
        sequences[hashed_seq].append(read.query_name)
        sequence_counts[hashed_seq] += 1


    filtered_sequence_counts = Counter(
        {k: c for k, c in sequence_counts.items() if c >= min_count}
        )

    bamfile_i.close()

    bamfile_i = pysam.AlignmentFile(bamfile, "rb")
    bamfile_w = pysam.AlignmentFile(output_bamfile, "wb", template=bamfile_i)

    for read in bamfile_i.fetch():
        seq = Seq(read.seq)
        hashed_seq = min(mmh3.hash(str(seq)), 
            mmh3.hash(str(seq.reverse_complement())))
        if hashed_seq in filtered_sequence_counts:
            bamfile_w.write(read)

    bamfile_w.close()
    bamfile_i.close()
    
    
if __name__ == "__main__":
    typer.run(main)