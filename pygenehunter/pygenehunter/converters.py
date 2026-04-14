"""Convert common genetic data formats to LINKAGE format for GeneHunter.

Supports PLINK BED/BIM/FAM, PLINK PED/MAP, and VCF -> LINKAGE.
Minimal dependencies: just numpy.
"""

from __future__ import annotations

import gzip
import struct
from pathlib import Path
from typing import Iterable, Optional, Union

import numpy as np

from ._formats import cm_to_theta, write_locus_file, write_pedigree_file
from ._types import DiseaseModel, GeneticMap, Marker


_DEFAULT_DISEASE = DiseaseModel(0.01, (0.001, 0.999, 0.999))


# ---------- PLINK BED/BIM/FAM ----------

def _read_bim(path: Path) -> dict:
    """Read PLINK BIM file. Returns dict of lists."""
    chrom, snp_id, cm, bp, a1, a2 = [], [], [], [], [], []
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        f = line.split()
        chrom.append(f[0])
        snp_id.append(f[1])
        cm.append(float(f[2]))
        bp.append(int(f[3]))
        a1.append(f[4])
        a2.append(f[5])
    return {"chrom": chrom, "snp_id": snp_id, "cm": cm, "bp": bp,
            "a1": a1, "a2": a2}


def _read_fam(path: Path) -> dict:
    """Read PLINK FAM file. Returns dict of lists."""
    fid, iid, pid, mid, sex, pheno = [], [], [], [], [], []
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        f = line.split()
        fid.append(f[0])
        iid.append(f[1])
        pid.append(f[2])
        mid.append(f[3])
        sex.append(int(f[4]))
        pheno.append(f[5])  # keep as string (can be -9, 0, 1, 2, or quantitative)
    return {"fid": fid, "iid": iid, "pid": pid, "mid": mid,
            "sex": sex, "pheno": pheno}


def _read_bed(path: Path, n_samples: int, n_snps: int) -> np.ndarray:
    """Read PLINK BED file. Returns (n_samples, n_snps) array of genotype codes.

    Codes: 0 = hom A1, 1 = missing, 2 = het, 3 = hom A2.
    BED is SNP-major: each SNP occupies ceil(n_samples / 4) bytes.
    """
    data = path.read_bytes()
    if data[:3] != b"\x6c\x1b\x01":
        raise ValueError("Invalid PLINK BED magic bytes or not SNP-major")

    bytes_per_snp = (n_samples + 3) // 4
    body = data[3:]
    if len(body) != bytes_per_snp * n_snps:
        raise ValueError(
            f"BED size mismatch: expected {bytes_per_snp * n_snps}, "
            f"got {len(body)}"
        )

    # Unpack 2-bit codes: each byte holds 4 samples in little-endian order
    arr = np.frombuffer(body, dtype=np.uint8).reshape(n_snps, bytes_per_snp)
    geno = np.empty((n_snps, n_samples), dtype=np.int8)
    for sample in range(n_samples):
        byte_idx = sample // 4
        bit_idx = (sample % 4) * 2
        geno[:, sample] = (arr[:, byte_idx] >> bit_idx) & 0x03

    # Return shape: (n_samples, n_snps)
    return geno.T


def plink_bed_to_linkage(
    bed_prefix: Union[str, Path],
    locus_out: Union[str, Path],
    pedigree_out: Union[str, Path],
    disease_model: Optional[DiseaseModel] = None,
    map_function: str = "kosambi",
    mb_to_cm: float = 1.0,
) -> tuple[Path, Path]:
    """Convert PLINK BED/BIM/FAM to LINKAGE locus + pedigree files.

    Parameters
    ----------
    bed_prefix : path prefix (without extension) -- reads .bed, .bim, .fam
    locus_out : path for LINKAGE locus file
    pedigree_out : path for LINKAGE pedigree file
    disease_model : optional disease model; defaults to rare dominant
    map_function : "kosambi" or "haldane"
    mb_to_cm : fallback cM-per-Mb conversion when BIM genetic distance is 0
    """
    bed_prefix = Path(bed_prefix)
    bim = _read_bim(bed_prefix.with_suffix(".bim"))
    fam = _read_fam(bed_prefix.with_suffix(".fam"))
    n_samples = len(fam["iid"])
    n_snps = len(bim["snp_id"])

    geno_codes = _read_bed(bed_prefix.with_suffix(".bed"), n_samples, n_snps)

    # Compute allele frequencies (frequency of A1)
    # Codes: 0 = AA, 2 = Aa, 3 = aa, 1 = missing
    # A1 allele count per sample: 0->2, 2->1, 3->0, 1->NA
    a1_count = np.where(geno_codes == 0, 2,
                np.where(geno_codes == 2, 1,
                np.where(geno_codes == 3, 0, -1)))

    markers = []
    distances = []
    for j in range(n_snps):
        valid = a1_count[:, j] >= 0
        if valid.sum() > 0:
            freq_a1 = a1_count[valid, j].sum() / (2 * valid.sum())
        else:
            freq_a1 = 0.5
        freq_a1 = max(min(freq_a1, 0.999), 0.001)  # clamp
        markers.append(Marker(bim["snp_id"][j], (freq_a1, 1 - freq_a1)))
        if j > 0:
            # cM from BIM if available, else fallback
            d = bim["cm"][j] - bim["cm"][j - 1]
            if d <= 0:
                d = (bim["bp"][j] - bim["bp"][j - 1]) / 1e6 * mb_to_cm
            distances.append(max(d, 0.001))

    dm = disease_model or _DEFAULT_DISEASE
    gmap = GeneticMap(tuple(markers), tuple(distances), dm)
    write_locus_file(gmap, locus_out)

    # Write pedigree: convert genotype codes to allele pairs
    # A1 = allele 1, A2 = allele 2
    # Code 0 (hom A1) -> 1 1, Code 2 (het) -> 1 2, Code 3 (hom A2) -> 2 2, Code 1 -> 0 0
    ped_lines = []
    for i in range(n_samples):
        # Map FAM phenotype "1" -> 1, "2" -> 2, everything else -> 0
        ph = fam["pheno"][i]
        try:
            aff = int(ph)
            if aff not in (0, 1, 2):
                aff = 0
        except ValueError:
            aff = 0

        geno_strs = []
        for j in range(n_snps):
            c = geno_codes[i, j]
            if c == 0:
                geno_strs.extend(["1", "1"])
            elif c == 2:
                geno_strs.extend(["1", "2"])
            elif c == 3:
                geno_strs.extend(["2", "2"])
            else:
                geno_strs.extend(["0", "0"])

        ped_lines.append("\t".join([
            fam["fid"][i], fam["iid"][i], fam["pid"][i], fam["mid"][i],
            str(fam["sex"][i]), str(aff), " ".join(geno_strs),
        ]))

    Path(pedigree_out).write_text("\n".join(ped_lines) + "\n")
    return Path(locus_out), Path(pedigree_out)


# ---------- PLINK PED/MAP ----------

def plink_ped_to_linkage(
    ped_path: Union[str, Path],
    map_path: Union[str, Path],
    locus_out: Union[str, Path],
    pedigree_out: Union[str, Path],
    disease_model: Optional[DiseaseModel] = None,
    map_function: str = "kosambi",
    mb_to_cm: float = 1.0,
) -> tuple[Path, Path]:
    """Convert PLINK PED/MAP files to LINKAGE format.

    PED: FID IID PID MID sex pheno allele1 allele2 allele1 allele2 ...
    MAP: chrom snp_id cM bp

    Alleles in PLINK PED are typically A/C/G/T; we recode per-marker to
    1/2 in the order they first appear.
    """
    ped_path = Path(ped_path)
    map_path = Path(map_path)

    # Read MAP
    chrom, snp_id, cm, bp = [], [], [], []
    for line in map_path.read_text().splitlines():
        if not line.strip():
            continue
        f = line.split()
        chrom.append(f[0])
        snp_id.append(f[1])
        cm.append(float(f[2]))
        bp.append(int(f[3]))
    n_snps = len(snp_id)

    # Read PED
    ped_lines_in = [l for l in ped_path.read_text().splitlines() if l.strip()]
    n_samples = len(ped_lines_in)

    # Per-marker allele recoding: string -> 1/2 in order of appearance
    allele_maps: list[dict[str, int]] = [{} for _ in range(n_snps)]
    recoded = np.zeros((n_samples, 2 * n_snps), dtype=int)
    sample_meta = []

    for i, line in enumerate(ped_lines_in):
        f = line.split()
        sample_meta.append(tuple(f[:6]))
        geno_toks = f[6:]
        if len(geno_toks) != 2 * n_snps:
            raise ValueError(
                f"PED row {i+1}: expected {2*n_snps} allele tokens, got {len(geno_toks)}"
            )
        for j in range(n_snps):
            for side in range(2):
                tok = geno_toks[2 * j + side]
                if tok in ("0", "-", "N", "."):
                    recoded[i, 2 * j + side] = 0
                    continue
                m = allele_maps[j]
                if tok not in m:
                    if len(m) >= 2:
                        raise ValueError(
                            f"Marker {snp_id[j]}: more than 2 alleles ({list(m)} + {tok})"
                        )
                    m[tok] = len(m) + 1
                recoded[i, 2 * j + side] = m[tok]

    # Build markers (compute allele frequencies from recoded data)
    markers = []
    distances = []
    for j in range(n_snps):
        col1 = recoded[:, 2 * j]
        col2 = recoded[:, 2 * j + 1]
        counts = {1: 0, 2: 0}
        for v in np.concatenate([col1, col2]):
            if v in counts:
                counts[v] += 1
        total = counts[1] + counts[2]
        freq1 = counts[1] / total if total > 0 else 0.5
        freq1 = max(min(freq1, 0.999), 0.001)
        markers.append(Marker(snp_id[j], (freq1, 1 - freq1)))
        if j > 0:
            d = cm[j] - cm[j - 1]
            if d <= 0:
                d = (bp[j] - bp[j - 1]) / 1e6 * mb_to_cm
            distances.append(max(d, 0.001))

    dm = disease_model or _DEFAULT_DISEASE
    gmap = GeneticMap(tuple(markers), tuple(distances), dm)
    write_locus_file(gmap, locus_out)

    # Write pedigree file
    out_lines = []
    for i in range(n_samples):
        fid, iid, pid, mid, sex, ph = sample_meta[i]
        try:
            aff = int(ph)
            if aff not in (0, 1, 2):
                aff = 0
        except ValueError:
            aff = 0
        geno_str = " ".join(str(v) for v in recoded[i])
        out_lines.append(f"{fid}\t{iid}\t{pid}\t{mid}\t{sex}\t{aff}\t{geno_str}")
    Path(pedigree_out).write_text("\n".join(out_lines) + "\n")
    return Path(locus_out), Path(pedigree_out)


# ---------- VCF ----------

def _open_vcf(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def vcf_to_linkage(
    vcf_path: Union[str, Path],
    pedigree: Union[str, Path, dict, "list[dict]"],
    locus_out: Union[str, Path],
    pedigree_out: Union[str, Path],
    region: Optional[tuple[str, int, int]] = None,
    disease_model: Optional[DiseaseModel] = None,
    sample_phenotypes: Optional[dict[str, int]] = None,
    mb_to_cm: float = 1.0,
) -> tuple[Path, Path]:
    """Convert VCF to LINKAGE format.

    VCF has no pedigree info, so you must supply it separately.

    Parameters
    ----------
    vcf_path : .vcf or .vcf.gz
    pedigree : path to a PLINK FAM file, OR a dict {iid: {"fid","pid","mid","sex"}},
               OR a list of dicts with keys fid/iid/pid/mid/sex.
    region : optional (chrom, start_bp, end_bp) filter
    sample_phenotypes : optional {iid: affected_status} mapping (0/1/2)
    """
    vcf_path = Path(vcf_path)

    # Parse pedigree info
    ped_info: dict[str, dict] = {}
    if isinstance(pedigree, (str, Path)):
        fam = _read_fam(Path(pedigree))
        for i in range(len(fam["iid"])):
            ped_info[fam["iid"][i]] = {
                "fid": fam["fid"][i], "iid": fam["iid"][i],
                "pid": fam["pid"][i], "mid": fam["mid"][i],
                "sex": fam["sex"][i], "pheno": fam["pheno"][i],
            }
    elif isinstance(pedigree, dict):
        for iid, rec in pedigree.items():
            ped_info[str(iid)] = {"iid": str(iid), **rec}
    elif isinstance(pedigree, list):
        for rec in pedigree:
            ped_info[str(rec["iid"])] = {str(k): v for k, v in rec.items()}
    else:
        raise TypeError("pedigree must be FAM path, dict, or list of dicts")

    # Parse VCF
    vcf_samples: list[str] = []
    snp_id: list[str] = []
    chrom_list: list[str] = []
    bp_list: list[int] = []
    freq_alt: list[float] = []
    # Genotype rows per sample, flattened per variant: list of lists of (a1, a2)
    genos: list[list[tuple[int, int]]] = []  # [variant][sample] = (a1, a2)

    with _open_vcf(vcf_path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                fields = line.split("\t")
                vcf_samples = fields[9:]
                continue
            if not line.strip():
                continue
            f = line.split("\t")
            chrom, pos, vid, ref, alt = f[0], int(f[1]), f[2], f[3], f[4]
            if region is not None:
                r_chr, r_s, r_e = region
                if chrom != r_chr or pos < r_s or pos > r_e:
                    continue
            # Skip multi-allelic (comma in ALT) for simplicity
            if "," in alt:
                continue
            format_field = f[8].split(":")
            if "GT" not in format_field:
                continue
            gt_idx = format_field.index("GT")

            a1_count = 0
            n_called = 0
            row_genos: list[tuple[int, int]] = []
            for gt_field in f[9:]:
                sub = gt_field.split(":")
                gt = sub[gt_idx] if gt_idx < len(sub) else "./."
                # Handle "0/1", "0|1", "./.", etc.
                sep = "/" if "/" in gt else "|"
                if sep not in gt:
                    row_genos.append((0, 0))
                    continue
                a, b = gt.split(sep)
                if a in (".", "") or b in (".", ""):
                    row_genos.append((0, 0))
                    continue
                try:
                    ai, bi = int(a), int(b)
                except ValueError:
                    row_genos.append((0, 0))
                    continue
                # Map REF (0) -> 1, ALT (1) -> 2 in LINKAGE
                a_code = ai + 1
                b_code = bi + 1
                row_genos.append((a_code, b_code))
                a1_count += (ai + bi)
                n_called += 2

            name = vid if vid != "." else f"{chrom}:{pos}"
            snp_id.append(name)
            chrom_list.append(chrom)
            bp_list.append(pos)
            f_alt = a1_count / n_called if n_called > 0 else 0.5
            freq_alt.append(max(min(f_alt, 0.999), 0.001))
            genos.append(row_genos)

    n_snps = len(snp_id)
    if n_snps == 0:
        raise ValueError("No variants found in VCF (after filtering)")

    # Build markers (allele freqs: P(REF)=1-f_alt, P(ALT)=f_alt)
    markers = []
    distances = []
    for j in range(n_snps):
        f_alt_j = freq_alt[j]
        markers.append(Marker(snp_id[j], (1 - f_alt_j, f_alt_j)))
        if j > 0:
            d = (bp_list[j] - bp_list[j - 1]) / 1e6 * mb_to_cm
            distances.append(max(d, 0.001))

    dm = disease_model or _DEFAULT_DISEASE
    gmap = GeneticMap(tuple(markers), tuple(distances), dm)
    write_locus_file(gmap, locus_out)

    # Write pedigree file: one row per VCF sample
    # Order: use order of samples as they appear in VCF
    out_lines = []
    for s_idx, sample in enumerate(vcf_samples):
        if sample not in ped_info:
            # Sample in VCF but not in pedigree — treat as singleton founder
            info = {"fid": sample, "iid": sample, "pid": "0", "mid": "0",
                    "sex": 0, "pheno": "0"}
        else:
            info = ped_info[sample]
        aff = 0
        if sample_phenotypes and sample in sample_phenotypes:
            aff = int(sample_phenotypes[sample])
        else:
            try:
                aff = int(info.get("pheno", 0))
                if aff not in (0, 1, 2):
                    aff = 0
            except (ValueError, TypeError):
                aff = 0

        geno_toks = []
        for j in range(n_snps):
            a, b = genos[j][s_idx]
            geno_toks.extend([str(a), str(b)])

        out_lines.append("\t".join([
            str(info.get("fid", sample)), str(info.get("iid", sample)),
            str(info.get("pid", "0")), str(info.get("mid", "0")),
            str(int(info.get("sex", 0))), str(aff),
            " ".join(geno_toks),
        ]))

    Path(pedigree_out).write_text("\n".join(out_lines) + "\n")
    return Path(locus_out), Path(pedigree_out)
