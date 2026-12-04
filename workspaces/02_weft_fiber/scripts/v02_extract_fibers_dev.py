#!/usr/bin/env python3
"""v02_extract_fibers_dev.py — 3-letter strand-aware DAF-seq alignment & single-molecule
deamination matrix extractor for DEV loci (NAPA, WASF1, C1, C2).

Enforces vault_guard.assert_dev_only() as the first line on every run and locus.
Outputs compact .npz fiber matrices into scratch/02_weft_fiber/extracted/ and a QC
summary JSON into workspaces/02_weft_fiber/results/v02_extraction_qc.json.
"""

from __future__ import annotations

import gzip
import json
import re
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from vault_guard import assert_dev_only

REPO_ROOT = Path(__file__).resolve().parents[3]
SCRATCH = REPO_ROOT / "scratch" / "02_weft_fiber"
FASTQ_DIR = SCRATCH / "fastq"
REF_DIR = SCRATCH / "refs"
EXT_DIR = SCRATCH / "extracted"
LOCI_META_PATH = Path(__file__).resolve().parent.parent / "results" / "v02_dev_loci_coords.json"
QC_OUT_PATH = Path(__file__).resolve().parent.parent / "results" / "v02_extraction_qc.json"
MINIMAP2 = "/home/oliver/micromamba/envs/modtools/bin/minimap2"

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")

# (run_accession, allowed_loci_list, minimap2_preset, label, max_reads_cap)
# Cap Revio 76k runs at 50k reads max? No, 76k reads vs 10kb ref takes ~5 seconds! Process ALL reads.
DEV_EXTRACTION_JOBS = [
    ("SRR33130903", ["NAPA"], "map-pb", "Revio_GM12878_NAPA_Untreated"),
    ("SRR31836999", ["NAPA", "WASF1"], "map-pb", "Revio_GM12878_0.25uM_20m"),
    ("SRR31837001", ["NAPA", "WASF1"], "map-pb", "Revio_GM12878_4uM_20m"),
    ("SRR34300034", ["NAPA"], "map-ont", "ONT_GM12878_NAPA"),
    ("SRR34300548", ["NAPA"], "map-ont", "ONT_K562_NAPA"),
    ("SRR34300035", ["WASF1"], "map-ont", "ONT_GM12878_WASF1"),
    ("SRR34300549", ["WASF1"], "map-ont", "ONT_K562_WASF1"),
    ("SRR34300039", ["C2"], "map-ont", "ONT_GM12878_C2"),
    ("SRR34300553", ["C2"], "map-ont", "ONT_K562_C2"),
    ("SRR34300040", ["C1"], "map-ont", "ONT_GM12878_C1"),
    ("SRR34300554", ["C1"], "map-ont", "ONT_K562_C1"),
]


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


def load_fasta_seq(fa_path: Path) -> str:
    lines = []
    with fa_path.open() as fin:
        for line in fin:
            if not line.startswith(">"):
                lines.append(line.strip())
    return "".join(lines).upper()


def build_4contig_ref(loci: List[str], ref_seqs: Dict[str, str], out_fa: Path) -> None:
    with out_fa.open("w") as fout:
        for loc in loci:
            assert_dev_only(locus=loc)
            r = ref_seqs[loc]
            rc = revcomp(r)
            for tag, seq in (
                (f"{loc}|CT_FWD", r.replace("C", "T")),
                (f"{loc}|GA_FWD", r.replace("G", "A")),
                (f"{loc}|CT_REV", rc.replace("C", "T")),
                (f"{loc}|GA_REV", rc.replace("G", "A")),
            ):
                fout.write(f">{tag}\n{seq}\n")


def parse_sam_as_score(tags: List[str]) -> int:
    for t in tags:
        if t.startswith("AS:i:"):
            return int(t[5:])
    return -10**9


def iter_fastq_chunks(gz_path: Path, chunk_size: int = 20000):
    chunk: List[Tuple[str, str]] = []
    with gzip.open(gz_path, "rt") as fin:
        while True:
            h = fin.readline()
            if not h:
                break
            seq = fin.readline().strip().upper()
            _ = fin.readline()
            qual = fin.readline().strip()
            if not qual:
                break
            chunk.append((seq, qual))
            if len(chunk) >= chunk_size:
                yield chunk
                chunk = []
    if chunk:
        yield chunk


def extract_run(
    run_acc: str,
    loci: List[str],
    preset: str,
    label: str,
    ref_seqs: Dict[str, str],
    bin_bp: int = 25,
    min_bq: int = 20,
    min_mapq: int = 10,
) -> Dict[str, dict]:
    # FIRST-LINE VAULT GUARD!
    for loc in loci:
        assert_dev_only(run_accession=run_acc, locus=loc)

    t0 = time.perf_counter()
    fq_path = FASTQ_DIR / f"{run_acc}.fastq.gz"
    if not fq_path.exists():
        raise FileNotFoundError(f"Missing DEV fastq: {fq_path}")

    # Precompute reference arrays and bin geometry for each locus
    loc_data: Dict[str, dict] = {}
    for loc in loci:
        r_str = ref_seqs[loc]
        L = len(r_str)
        if L > 65535:
            raise ValueError(f"Locus {loc} length {L} exceeds uint16 coordinate capacity (65535)")
        r_arr = np.frombuffer(r_str.encode("ascii"), dtype=np.uint8)
        n_bins = (L + bin_bp - 1) // bin_bp
        loc_data[loc] = {
            "L": L,
            "ref_u8": r_arr,
            "is_C": r_arr == ord("C"),
            "is_G": r_arr == ord("G"),
            "n_bins": n_bins,
            # Per-position allele counts for endogenous germline SNP masking
            "ct_C_cov": np.zeros(L, dtype=np.int32),
            "ct_C_T": np.zeros(L, dtype=np.int32),
            "ga_C_cov": np.zeros(L, dtype=np.int32),
            "ga_C_T": np.zeros(L, dtype=np.int32),
            "ga_G_cov": np.zeros(L, dtype=np.int32),
            "ga_G_A": np.zeros(L, dtype=np.int32),
            "ct_G_cov": np.zeros(L, dtype=np.int32),
            "ct_G_A": np.zeros(L, dtype=np.int32),
            # Temporary per-read deamination records (kept compact as sparse lists before SNP mask!)
            "reads": [],  # list of (strand_id, r_start, r_end, ct_rate, ga_rate, pos_cov_u16, pos_deam_u16)
        }

    # Build lookup table for complement of ASCII uint8
    comp_lut = np.arange(256, dtype=np.uint8)
    for a, b in zip(b"ACGTNacgtn", b"TGCANtgcan"):
        comp_lut[a] = b

    total_reads = 0
    mapped_reads = 0

    with tempfile.TemporaryDirectory(dir=str(SCRATCH)) as tmpdir:
        tmp = Path(tmpdir)
        ref4_fa = tmp / "ref4.fa"
        build_4contig_ref(loci, ref_seqs, ref4_fa)

        for chunk_idx, chunk in enumerate(iter_fastq_chunks(fq_path, chunk_size=20000)):
            n_ch = len(chunk)
            total_reads += n_ch
            q_fa = tmp / f"chunk_{chunk_idx}.fa"
            with q_fa.open("w") as fout:
                for i, (seq, _qual) in enumerate(chunk):
                    fout.write(f">{i}|CT\n{seq.replace('C', 'T')}\n")
                    fout.write(f">{i}|GA\n{seq.replace('G', 'A')}\n")

            # Align forward-only to 4-contig 3-letter reference
            cmd = [
                MINIMAP2, "-t", "3", "--for-only", "-a", "--secondary=no",
                "-x", preset, str(ref4_fa), str(q_fa),
            ]
            proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
            best_hit: Dict[int, Tuple[int, str, str, int, str]] = {}
            assert proc.stdout is not None
            for line in proc.stdout:
                if not line or line[0] == "@":
                    continue
                parts = line.rstrip("\n").split("\t")
                flag = int(parts[1])
                if flag & (4 | 256 | 2048):
                    continue
                if flag & 16:
                    # Should never happen with --for-only, guard anyway
                    continue
                mapq = int(parts[4])
                if mapq < min_mapq:
                    continue
                qname = parts[0]
                rname = parts[2]
                q_id_s, q_mode = qname.split("|", 1)
                r_loc, r_mode = rname.split("|", 1)
                # Enforce exact valid 3-letter pairing:
                #   q|CT <-> CT_FWD (CT strand, fwd) or CT_REV (GA strand, rev)
                #   q|GA <-> GA_FWD (GA strand, fwd) or GA_REV (CT strand, rev)
                if q_mode == "CT" and r_mode not in ("CT_FWD", "CT_REV"):
                    continue
                if q_mode == "GA" and r_mode not in ("GA_FWD", "GA_REV"):
                    continue
                as_score = parse_sam_as_score(parts[11:])
                qid = int(q_id_s)
                pos0 = int(parts[3]) - 1
                cigar = parts[5]
                prev = best_hit.get(qid)
                if prev is None or as_score > prev[0]:
                    best_hit[qid] = (as_score, r_loc, r_mode, pos0, cigar)
            proc.wait()
            q_fa.unlink(missing_ok=True)

            # Parse original base calls against original locus reference
            for qid, (_score, r_loc, r_mode, pos0, cigar) in best_hit.items():
                seq_s, qual_s = chunk[qid]
                seq_u8 = np.frombuffer(seq_s.encode("ascii"), dtype=np.uint8)
                qual_u8 = np.frombuffer(qual_s.encode("ascii"), dtype=np.uint8) - 33

                ld = loc_data[r_loc]
                L = ld["L"]
                ref_u8 = ld["ref_u8"]
                is_rev = r_mode.endswith("_REV")
                # CT_FWD or GA_REV => top-strand CT deamination (strand_id=0)
                # GA_FWD or CT_REV => bottom-strand GA deamination (strand_id=1)
                strand_id = 0 if r_mode in ("CT_FWD", "GA_REV") else 1

                # Walk CIGAR in contig coordinates (j = contig pos, q = query pos)
                q_pos = 0
                j_pos = pos0
                ref_coords_list = []
                base_calls_list = []
                for m in _CIGAR_RE.finditer(cigar):
                    clen = int(m.group(1))
                    op = m.group(2)
                    if op in ("M", "=", "X"):
                        qs = seq_u8[q_pos : q_pos + clen]
                        qq = qual_u8[q_pos : q_pos + clen]
                        ok = qq >= min_bq
                        if np.any(ok):
                            idx_ok = np.flatnonzero(ok)
                            if is_rev:
                                r_coords = (L - 1) - (j_pos + idx_ok)
                                bases = comp_lut[qs[idx_ok]]
                            else:
                                r_coords = j_pos + idx_ok
                                bases = qs[idx_ok]
                            ref_coords_list.append(r_coords)
                            base_calls_list.append(bases)
                        q_pos += clen
                        j_pos += clen
                    elif op in ("I", "S", "H"):
                        # S/I consume query; H (if ever emitted) consumes original unclipped FASTQ query
                        q_pos += clen
                    elif op in ("D", "N"):
                        j_pos += clen

                if q_pos != seq_u8.size or not ref_coords_list:
                    continue
                r_coords = np.concatenate(ref_coords_list)
                bases = np.concatenate(base_calls_list)
                # Guard bounds
                inb = (r_coords >= 0) & (r_coords < L)
                if not np.all(inb):
                    r_coords = r_coords[inb]
                    bases = bases[inb]
                if r_coords.size < 200:
                    continue
                mapped_reads += 1

                r_start = int(r_coords.min())
                r_end = int(r_coords.max()) + 1
                ref_b = ref_u8[r_coords]

                # Track BOTH C->T and G->A on this read (for strand purity + endogenous SNP detection!)
                mask_C = ref_b == ord("C")
                mask_G = ref_b == ord("G")
                c_pos = r_coords[mask_C]
                c_is_T = bases[mask_C] == ord("T")
                g_pos = r_coords[mask_G]
                g_is_A = bases[mask_G] == ord("A")

                n_C = int(c_pos.size)
                n_CT = int(c_is_T.sum())
                n_G = int(g_pos.size)
                n_GA = int(g_is_A.sum())
                ct_rate = n_CT / n_C if n_C > 0 else 0.0
                ga_rate = n_GA / n_G if n_G > 0 else 0.0

                if strand_id == 0:
                    ld["ct_C_cov"][c_pos] += 1
                    ld["ct_C_T"][c_pos[c_is_T]] += 1
                    ld["ct_G_cov"][g_pos] += 1
                    ld["ct_G_A"][g_pos[g_is_A]] += 1
                    ld["reads"].append((0, r_start, r_end, ct_rate, ga_rate, c_pos.astype(np.uint16), c_pos[c_is_T].astype(np.uint16)))
                else:
                    ld["ga_G_cov"][g_pos] += 1
                    ld["ga_G_A"][g_pos[g_is_A]] += 1
                    ld["ga_C_cov"][c_pos] += 1
                    ld["ga_C_T"][c_pos[c_is_T]] += 1
                    ld["reads"].append((1, r_start, r_end, ct_rate, ga_rate, g_pos.astype(np.uint16), g_pos[g_is_A].astype(np.uint16)))

    # Post-pass: mask endogenous germline C/T (via GA reads) & G/A (via CT reads) SNPs,
    # then aggregate per-fiber 25 bp bins cleanly!
    EXT_DIR.mkdir(parents=True, exist_ok=True)
    qc_out: Dict[str, dict] = {}
    for loc in loci:
        ld = loc_data[loc]
        L = ld["L"]
        n_bins = ld["n_bins"]
        reads = ld["reads"]
        N_loc = len(reads)

        # Endogenous germline SNP mask: opposite-strand non-deaminated mismatch rate > 0.10 (with cov >= 20)
        ga_c_rate = np.divide(ld["ga_C_T"], np.maximum(ld["ga_C_cov"], 1))
        ct_g_rate = np.divide(ld["ct_G_A"], np.maximum(ld["ct_G_cov"], 1))
        snp_mask_C = (ld["ga_C_cov"] >= 20) & (ga_c_rate > 0.10)
        snp_mask_G = (ld["ct_G_cov"] >= 20) & (ct_g_rate > 0.10)

        bin25_k = np.zeros((N_loc, n_bins), dtype=np.uint16)
        bin25_n = np.zeros((N_loc, n_bins), dtype=np.uint16)
        strand_arr = np.zeros(N_loc, dtype=np.uint8)
        r_start_arr = np.zeros(N_loc, dtype=np.int32)
        r_end_arr = np.zeros(N_loc, dtype=np.int32)
        ct_rate_arr = np.zeros(N_loc, dtype=np.float32)
        ga_rate_arr = np.zeros(N_loc, dtype=np.float32)

        for idx, (sid, rs, re_pos, ctr, gar, cov_pos, deam_pos) in enumerate(reads):
            strand_arr[idx] = sid
            r_start_arr[idx] = rs
            r_end_arr[idx] = re_pos
            ct_rate_arr[idx] = ctr
            ga_rate_arr[idx] = gar
            mask = snp_mask_C if sid == 0 else snp_mask_G
            if cov_pos.size > 0:
                valid_cov = cov_pos[~mask[cov_pos]]
                if valid_cov.size > 0:
                    bin25_n[idx] = np.bincount(valid_cov // bin_bp, minlength=n_bins)[:n_bins]
            if deam_pos.size > 0:
                valid_deam = deam_pos[~mask[deam_pos]]
                if valid_deam.size > 0:
                    bin25_k[idx] = np.bincount(valid_deam // bin_bp, minlength=n_bins)[:n_bins]

        out_npz = EXT_DIR / f"{run_acc}__{loc}.npz"
        np.savez_compressed(
            out_npz,
            bin25_k=bin25_k,
            bin25_n=bin25_n,
            strand=strand_arr,
            read_start=r_start_arr,
            read_end=r_end_arr,
            ct_rate=ct_rate_arr,
            ga_rate=ga_rate_arr,
            snp_mask_C=snp_mask_C,
            snp_mask_G=snp_mask_G,
            bin_bp=np.int32(bin_bp),
            ref_len=np.int32(L),
        )

        ct_mask = strand_arr == 0
        ga_mask = strand_arr == 1
        qc = {
            "run": run_acc,
            "locus": loc,
            "label": label,
            "total_reads_in_run": total_reads,
            "mapped_reads_this_locus": N_loc,
            "mapped_frac_run": round(mapped_reads / max(1, total_reads), 4),
            "n_CT_fibers": int(ct_mask.sum()),
            "n_GA_fibers": int(ga_mask.sum()),
            "median_span_bp": int(np.median(r_end_arr - r_start_arr)) if N_loc > 0 else 0,
            "median_CT_rate_on_CT_fibers": round(float(np.median(ct_rate_arr[ct_mask])), 4) if np.any(ct_mask) else 0.0,
            "median_GA_rate_on_CT_fibers": round(float(np.median(ga_rate_arr[ct_mask])), 4) if np.any(ct_mask) else 0.0,
            "median_GA_rate_on_GA_fibers": round(float(np.median(ga_rate_arr[ga_mask])), 4) if np.any(ga_mask) else 0.0,
            "median_CT_rate_on_GA_fibers": round(float(np.median(ct_rate_arr[ga_mask])), 4) if np.any(ga_mask) else 0.0,
            "n_masked_C_snps": int(snp_mask_C.sum()),
            "n_masked_G_snps": int(snp_mask_G.sum()),
            "npz_path": str(out_npz),
            "wall_s": round(time.perf_counter() - t0, 2),
        }
        qc_out[f"{run_acc}__{loc}"] = qc
        print(
            f"  [EXTRACTED] {run_acc}__{loc:5s} ({label}): N={N_loc:6d} "
            f"(CT={qc['n_CT_fibers']}, GA={qc['n_GA_fibers']}) | "
            f"CT_on_CT={qc['median_CT_rate_on_CT_fibers']:.3f} (GA={qc['median_GA_rate_on_CT_fibers']:.4f}) | "
            f"GA_on_GA={qc['median_GA_rate_on_GA_fibers']:.3f} (CT={qc['median_CT_rate_on_GA_fibers']:.4f}) | "
            f"SNPs masked C/G={qc['n_masked_C_snps']}/{qc['n_masked_G_snps']} | {qc['wall_s']}s",
            flush=True,
        )

    return qc_out


def main() -> None:
    loci_meta = json.loads(LOCI_META_PATH.read_text())
    ref_seqs: Dict[str, str] = {}
    for loc, info in loci_meta.items():
        assert_dev_only(locus=loc)
        ref_seqs[loc] = load_fasta_seq(Path(info["ref_fasta"]))

    all_qc: Dict[str, dict] = {}
    for run_acc, loci, preset, label in DEV_EXTRACTION_JOBS:
        fq_path = FASTQ_DIR / f"{run_acc}.fastq.gz"
        if not fq_path.exists():
            print(f"  [SKIP] {run_acc} ({label}) not downloaded locally", flush=True)
            continue
        res = extract_run(run_acc, loci, preset, label, ref_seqs)
        all_qc.update(res)

    QC_OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    QC_OUT_PATH.write_text(json.dumps(all_qc, indent=2) + "\n")
    print(f"\nWrote extraction QC summary -> {QC_OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
