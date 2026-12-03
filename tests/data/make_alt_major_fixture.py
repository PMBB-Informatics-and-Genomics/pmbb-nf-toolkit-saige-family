#!/usr/bin/env python3
"""Build the allele-flip fixture for the gwas_plink1_alt_major unit test.

For each input PLINK1 fileset, write a copy where every variant appears twice:
  1. the original variant, unchanged
  2. "<id>_flip" at position + POS_OFFSET: the .bim A1/A2 columns swapped AND
     the .bed genotype codes inverted (hom-A1 <-> hom-A2; het and missing
     unchanged). That is an exact allele flip: same individuals, same
     genotypes, but the counted/effect allele is now the other allele.
     (Swapping the .bim columns alone only relabels; SAIGE would still test
     the same dosage vector.)

In every pair, one orientation therefore has the tested (effect) allele as the
major allele. A correct SAIGE step 2 gives identical p-values and variances for
both members of a pair, with BETA flipped in sign. SAIGE 1.4.5-1.5.2 with
--is_noadjCov=TRUE (the step2 default) inflates the variance of the
major-allele copy and deflates its p-value (saigegit/SAIGE#206).

Usage:
  python3 make_alt_major_fixture.py <in_prefix> <out_prefix> [<in_prefix> <out_prefix> ...]
"""
import shutil
import sys

POS_OFFSET = 1_000_000
BED_MAGIC = b"\x6c\x1b\x01"  # variant-major
# PLINK1 2-bit codes: 00 hom-A1, 01 missing, 10 het, 11 hom-A2. Flip swaps 00 <-> 11.
_CODE_FLIP = {0b00: 0b11, 0b01: 0b01, 0b10: 0b10, 0b11: 0b00}
FLIP_TABLE = bytes(
    sum(_CODE_FLIP[(b >> (2 * k)) & 0b11] << (2 * k) for k in range(4)) for b in range(256)
)


def flip_block(block: bytes, n_samples: int) -> bytes:
    out = bytearray(block.translate(FLIP_TABLE))
    pad = len(out) * 4 - n_samples
    if pad:  # keep the unused trailing 2-bit slots zeroed, as PLINK writes them
        out[-1] &= (1 << (2 * (4 - pad))) - 1
    return bytes(out)


def make_flip_fileset(in_prefix: str, out_prefix: str) -> None:
    with open(f"{in_prefix}.fam") as fh:
        n_samples = sum(1 for _ in fh)
    block = (n_samples + 3) // 4

    with open(f"{in_prefix}.bim") as fh:
        bim = [line.rstrip("\r\n").split() for line in fh if line.strip()]

    with open(f"{in_prefix}.bed", "rb") as fh:
        bed = fh.read()
    if bed[:3] != BED_MAGIC:
        sys.exit(f"{in_prefix}.bed is not a variant-major PLINK1 bed")
    body = bed[3:]
    if len(body) != block * len(bim):
        sys.exit(f"{in_prefix}.bed size does not match {len(bim)} variants x {n_samples} samples")

    flipped = []
    for chrom, vid, cm, pos, a1, a2 in bim:
        flipped.append([chrom, f"{vid}_flip", cm, str(int(pos) + POS_OFFSET), a2, a1])

    flipped_body = b"".join(
        flip_block(body[i * block:(i + 1) * block], n_samples) for i in range(len(bim))
    )
    with open(f"{out_prefix}.bed", "wb") as fh:
        fh.write(BED_MAGIC + body + flipped_body)
    with open(f"{out_prefix}.bim", "w") as fh:
        for row in bim + flipped:
            fh.write("\t".join(row) + "\n")
    shutil.copyfile(f"{in_prefix}.fam", f"{out_prefix}.fam")
    print(f"{out_prefix}: {len(bim)} original + {len(flipped)} flipped variants, {n_samples} samples")


def main(argv: list) -> None:
    if len(argv) < 2 or len(argv) % 2:
        sys.exit(__doc__)
    for in_prefix, out_prefix in zip(argv[0::2], argv[1::2]):
        make_flip_fileset(in_prefix, out_prefix)


if __name__ == "__main__":
    main(sys.argv[1:])
