#!/usr/bin/env python3
"""Test format converters: PLINK BED/BIM/FAM, PLINK PED/MAP, VCF -> LINKAGE."""

import os
import struct
import tempfile
from pathlib import Path

import numpy as np

from pygenehunter import (
    plink_bed_to_linkage,
    plink_ped_to_linkage,
    vcf_to_linkage,
    read_locus_file,
    read_pedigree_file,
)


def make_plink_bed(prefix: Path, n_samples=6, n_snps=5, seed=42):
    """Create a small PLINK BED/BIM/FAM trio for testing."""
    rng = np.random.default_rng(seed)

    # BIM
    bim_lines = []
    for j in range(n_snps):
        bim_lines.append(f"1\trs{j+1}\t{(j+1)*1.0}\t{(j+1)*1_000_000}\tA\tG")
    (prefix.with_suffix(".bim")).write_text("\n".join(bim_lines) + "\n")

    # FAM - a small pedigree: 2 parents + 4 kids
    fam_lines = [
        "fam1\t1\t0\t0\t1\t0",
        "fam1\t2\t0\t0\t2\t0",
        "fam1\t3\t1\t2\t1\t2",
        "fam1\t4\t1\t2\t2\t2",
        "fam1\t5\t1\t2\t1\t1",
        "fam1\t6\t1\t2\t2\t1",
    ][:n_samples]
    prefix.with_suffix(".fam").write_text("\n".join(fam_lines) + "\n")

    # BED: 3 magic bytes + SNP-major packed genotypes
    # Codes: 0=hom A1, 1=missing, 2=het, 3=hom A2
    # Using PLINK encoding: byte value = sum(code_i << (2*i)) for i in 0..3
    genos = rng.integers(0, 4, size=(n_snps, n_samples), dtype=np.uint8)
    # Ensure no all-missing SNPs
    genos[genos == 1] = 0

    bytes_per_snp = (n_samples + 3) // 4
    with open(prefix.with_suffix(".bed"), "wb") as f:
        f.write(bytes([0x6c, 0x1b, 0x01]))
        for j in range(n_snps):
            for b in range(bytes_per_snp):
                byte_val = 0
                for i in range(4):
                    sample = b * 4 + i
                    if sample < n_samples:
                        byte_val |= (int(genos[j, sample]) & 0x03) << (2 * i)
                f.write(bytes([byte_val]))

    return genos


def make_vcf(path: Path, sample_ids, n_variants=5, seed=42):
    """Create a small VCF for testing."""
    rng = np.random.default_rng(seed)
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=1>"]
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" +
                 "\t".join(sample_ids))
    for j in range(n_variants):
        pos = (j + 1) * 1_000_000
        row = ["1", str(pos), f"rs{j+1}", "A", "G", "100", "PASS", ".", "GT"]
        for _ in sample_ids:
            a = rng.integers(0, 2)
            b = rng.integers(0, 2)
            row.append(f"{a}/{b}")
        lines.append("\t".join(row))
    path.write_text("\n".join(lines) + "\n")


def main():
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)

        # ----- Test 1: PLINK BED -> LINKAGE -----
        print("=== PLINK BED/BIM/FAM -> LINKAGE ===")
        bed_prefix = tmp / "test_bed"
        genos = make_plink_bed(bed_prefix, n_samples=6, n_snps=5)
        locus_out = tmp / "bed.loci"
        ped_out = tmp / "bed.pre"
        plink_bed_to_linkage(bed_prefix, locus_out, ped_out)

        gmap = read_locus_file(locus_out)
        print(f"  Markers: {len(gmap.markers)}")
        print(f"  First marker: {gmap.markers[0].name}, freqs={gmap.markers[0].allele_freqs}")
        print(f"  Distances: {gmap.distances}")

        ped = read_pedigree_file(ped_out, n_markers=5)
        print(f"  Pedigree individuals: {len(ped['iid'])}"
              if 'iid' in ped else f"  Pedigree rows: {len(ped['ind_id'])}")
        # Verify at least one sample has genotype pair matching the BED
        for i, iid in enumerate(ped['ind_id']):
            sample_idx = int(iid) - 1
            bed_code = genos[0, sample_idx]
            a1, a2 = ped['marker1_1'][i], ped['marker1_2'][i]
            expected = {0: (1, 1), 2: (1, 2), 3: (2, 2), 1: (0, 0)}[bed_code]
            assert (a1, a2) == expected, \
                f"Mismatch for sample {iid}: BED code {bed_code}, got ({a1}, {a2}), expected {expected}"
        print("  Genotypes match BED encoding ✓")

        # ----- Test 2: PLINK PED/MAP -> LINKAGE -----
        print("\n=== PLINK PED/MAP -> LINKAGE ===")
        ped_path = tmp / "test.ped"
        map_path = tmp / "test.map"
        map_path.write_text(
            "\n".join([f"1\trs{j+1}\t{(j+1)*1.0}\t{(j+1)*1_000_000}"
                       for j in range(3)]) + "\n"
        )
        ped_path.write_text(
            "fam1\t1\t0\t0\t1\t0\tA A\tC C\tG G\n"
            "fam1\t2\t0\t0\t2\t0\tA T\tC G\tG T\n"
            "fam1\t3\t1\t2\t1\t2\tA T\tC G\tG G\n"
        )
        locus_out2 = tmp / "ped.loci"
        ped_out2 = tmp / "ped.pre"
        plink_ped_to_linkage(ped_path, map_path, locus_out2, ped_out2)
        gmap2 = read_locus_file(locus_out2)
        print(f"  Markers: {[m.name for m in gmap2.markers]}")
        ped2 = read_pedigree_file(ped_out2, n_markers=3)
        print(f"  Individual 1 marker1: ({ped2['marker1_1'][0]}, {ped2['marker1_2'][0]})")
        print(f"  Individual 2 marker1: ({ped2['marker1_1'][1]}, {ped2['marker1_2'][1]})")
        print(f"  Individual 3 marker1: ({ped2['marker1_1'][2]}, {ped2['marker1_2'][2]})")
        # A is the only allele in sample 1, so A->1. T in sample 2 becomes 2.
        # So sample 1 marker1 = 1,1; sample 2 = 1,2 (A,T); sample 3 = 1,2
        assert ped2['marker1_1'][0] == 1 and ped2['marker1_2'][0] == 1
        assert ped2['marker1_1'][1] == 1 and ped2['marker1_2'][1] == 2
        print("  Alleles recoded correctly ✓")

        # ----- Test 3: VCF -> LINKAGE -----
        print("\n=== VCF -> LINKAGE ===")
        vcf_path = tmp / "test.vcf"
        fam_path = tmp / "test.fam"
        samples = ["sample1", "sample2", "sample3", "sample4"]
        make_vcf(vcf_path, samples, n_variants=4)
        fam_path.write_text(
            "fam1\tsample1\t0\t0\t1\t0\n"
            "fam1\tsample2\t0\t0\t2\t0\n"
            "fam1\tsample3\tsample1\tsample2\t1\t2\n"
            "fam1\tsample4\tsample1\tsample2\t2\t1\n"
        )
        locus_out3 = tmp / "vcf.loci"
        ped_out3 = tmp / "vcf.pre"
        vcf_to_linkage(vcf_path, fam_path, locus_out3, ped_out3)
        gmap3 = read_locus_file(locus_out3)
        print(f"  Markers: {[m.name for m in gmap3.markers]}")
        print(f"  Allele freqs: {[m.allele_freqs for m in gmap3.markers]}")
        ped3 = read_pedigree_file(ped_out3, n_markers=4)
        print(f"  Samples written: {list(ped3['ind_id'])}")
        assert list(ped3['ind_id']) == samples
        print("  VCF samples preserved in pedigree order ✓")

    print("\nAll converter tests passed.")


if __name__ == "__main__":
    main()
