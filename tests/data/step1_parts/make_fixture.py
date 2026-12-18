#!/usr/bin/env python3
"""Tiny PLINK 1 parts for the merge_step1_parts test: two 'chromosomes' (step1_part.1, step1_part.2), 6 samples,
case/control phenotypes in the .fam and one sample with ambiguous sex (0). PLINK 1.9 refuses --make-bed on such
a set unless --allow-no-sex is given (the bug found on Project MinE, Dec 2026). Re-run to regenerate."""
import random

random.seed(7)
fam = [('F1', 'S1', 1, 2), ('F2', 'S2', 2, 1), ('F3', 'S3', 0, 2),   # S3: ambiguous sex, with a phenotype
       ('F4', 'S4', 1, 1), ('F5', 'S5', 2, 2), ('F6', 'S6', 1, 1)]
parts = {1: [(1, 1000 * i) for i in range(1, 4)], 2: [(2, 5000 * i) for i in range(1, 3)]}
codes = {0: 0b00, 1: 0b10, 2: 0b11}   # PLINK .bed: 00 hom A1, 10 het, 11 hom A2 (01 = missing)

for part, variants in parts.items():
    pre = f'step1_part.{part}'
    with open(pre + '.fam', 'w') as f:
        for fid, iid, sex, pheno in fam:
            f.write(f'{fid} {iid} 0 0 {sex} {pheno}\n')
    with open(pre + '.bim', 'w') as f:
        for chrom, pos in variants:
            f.write(f'{chrom}\t{chrom}:{pos}:A:G\t0\t{pos}\tG\tA\n')
    with open(pre + '.bed', 'wb') as f:
        f.write(bytes([0x6c, 0x1b, 0x01]))                       # magic + variant-major
        for _ in variants:
            g = [random.choice([0, 1, 2]) for _ in fam]
            for i in range(0, len(g), 4):
                byte = 0
                for j, x in enumerate(g[i:i + 4]):
                    byte |= codes[x] << (2 * j)
                f.write(bytes([byte]))
