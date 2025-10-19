#!/usr/bin/env python

import typer
from cyvcf2 import VCF
import pandas as pd
from collections import defaultdict


def main(vcf_file: str, vcf_index: str, allelic_depth_output: str, allelic_fraction_output: str):
    allelic_freq = defaultdict(dict)

    for variant in VCF(vcf_file):
        alleles = [variant.REF] + variant.ALT
        for a, freq in zip(alleles, variant.format("AD")[0]):
            allelic_freq[f"{variant.POS}{variant.REF}"][a] = freq

    pd.DataFrame(allelic_freq).fillna(0).astype(int).T.to_csv(
        allelic_depth_output, sep="\t"
    )

    depths = pd.DataFrame(allelic_freq).fillna(0).astype(int).T
    depths.apply(lambda x: x/x.sum(), axis=1).to_csv(allelic_fraction_output, sep="\t")
    
if __name__ == "__main__":
    typer.run(main)