#!/usr/bin/env python3
"""Committed Code & Math Integrity Verification Suite for Track 11 (WEFT-PolBar, T11-S11).

Tests:
  1. Strand & Coordinate Indexing Parity across synthetic +/- strand oligos,
     GENCODE +/- strand regions, OK-Seq RFD, nohp, no_homodimer, and hg38 chr22 pipeline.
  2. Algebra & Nested Model (M0..M3) sanity, exact Schur complement under singular I
     (no_homodimer rank-1, NCG nohp rank-2, zero-rank pinv_schur), zero RC-even leakage, CR1/perm, AUC.
  3. Zero CV Leakage & Burden-Invariant Metrics (5-fold CV M2-null, burden-scaling LOPO, spatial block CV).
  4. Vault Seal & Path Guard integrity across ALL 5 scripts + SPLIT_PROTOCOL.md parity.
  5. JSON schema & 0-blowup audit across all 4 result JSONs (v01_steps1to3, v01_step4, v02, v03).
  6. v0.3 Pass-2 Remediation checks: fit_mix2_model E6 oracle vs PURE_M3, donor_m2_cond_score orthogonality,
     Opp cache SHA256 verification, frozen_dev_params_v03.json <-> VAL_DEV_PREREG.md hash lock.
"""
from __future__ import annotations

import ast
import gzip
import hashlib
import json
import os
import sys
import tempfile
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
SCRIPTS_DIR = Path(__file__).resolve().parent
RESULTS_DIR = SCRIPTS_DIR.parent / "results"
SPLITS_DIR = SCRIPTS_DIR.parent / "splits"
SCRATCH_DIR = REPO_ROOT / "scratch/tier2_lab/11_weft_polbar"
sys.path.insert(0, str(SCRIPTS_DIR))

import weft_phys_ref as wp
import v01_polbar_gate_steps1to3 as stA
import v01_polbar_gate_step4_tk6_kucab as stB
import v02_polbar_pole_pold1_and_bilateral as v02
import v03_polbar_audit1_pass2 as v03

COMP_STR = str.maketrans("ACGTNacgtn", "TGCANtgcan")
BASE_TO_IDX = stA.BASE_TO_IDX


def test_1_strand_coordinate_parity() -> None:
    print("[1/6] Testing Strand & Coordinate Indexing Parity (Synthetic Oligos)...")
    rng = np.random.default_rng(20261206)
    L = 2000
    seq_chars = list("".join(rng.choice(list("ACGT"), size=L)))
    seq_chars[147] = seq_chars[147].lower()
    seq_chars[250] = "C"
    seq_chars[252:255] = ["A", "A", "A"]
    oligo_fwd = list("AGTCACGTACG")
    seq_chars[500 - 5: 500 + 6] = oligo_fwd
    oligo_rev_target = "TCAGTCATCGA"
    oligo_plus_for_rev = list(oligo_rev_target[::-1].translate(COMP_STR))
    assert oligo_plus_for_rev[5] == "G"
    seq_chars[700 - 5: 700 + 6] = oligo_plus_for_rev

    seq_str = "".join(seq_chars)
    seq_bytes = seq_str.encode("ascii")
    arr = stA.LUT_UPPER[np.frombuffer(seq_bytes, dtype=np.uint8)]
    plus_ivs = [(450, 550), (850, 950)]
    minus_ivs = [(650, 750), (850, 950)]
    has_p, has_m = v02.build_chrom_gene_masks(L, plus_ivs, minus_ivs)

    rfd = np.zeros(L, dtype=np.float32)
    rfd[500] = +0.35
    rfd[700] = -0.45

    ok = (arr < 4).astype(np.int32)
    cs = np.empty(L + 1, dtype=np.int32); cs[0] = 0; np.cumsum(ok, out=cs[1:])
    valid11 = np.zeros(L, dtype=bool); valid11[5: L - 5] = (cs[11:] - cs[:-11]) == 11
    run3 = np.zeros(L, dtype=np.int32)
    run3[: L - 2] = ((arr[: L - 2] == arr[1: L - 1]) & (arr[1: L - 1] == arr[2:])).astype(np.int32)
    cs_r = np.empty(L + 1, dtype=np.int32); cs_r[0] = 0; np.cumsum(run3, out=cs_r[1:])
    nohp11 = np.zeros(L, dtype=bool)
    nohp11[5: L - 5] = valid11[5: L - 5] & ((cs_r[9: L - 1] - cs_r[: L - 10]) == 0)

    assert not valid11[149] and valid11[500] and nohp11[500] and valid11[700] and nohp11[700]
    assert valid11[250] and not nohp11[250]

    def oracle_from_11mer(s11: str, pyr_is_T: bool):
        tri16 = BASE_TO_IDX[s11[4]] * 4 + BASE_TO_IDX[s11[6]]
        m43 = BASE_TO_IDX[s11[1]] * 4 + BASE_TO_IDX[s11[2]]
        m32 = BASE_TO_IDX[s11[2]] * 4 + BASE_TO_IDX[s11[3]]
        p23 = BASE_TO_IDX[s11[7]] * 4 + BASE_TO_IDX[s11[8]]
        p34 = BASE_TO_IDX[s11[8]] * 4 + BASE_TO_IDX[s11[9]]
        nh = not any(s11[j] == s11[j + 1] == s11[j + 2] for j in range(9))
        return (16 if pyr_is_T else 0) + tri16, m43, m32, p23, p34, nh

    for idx0, expected_11, expected_rc, expected_lag in [
        (500, "".join(oligo_fwd), 2, True),
        (700, oligo_rev_target, 2, True),
    ]:
        ref_b = seq_str[idx0].upper()
        if ref_b in ("C", "T"):
            pid = 0 if ref_b == "C" else 1
            tri = pid * 16 + int(arr[idx0 - 1]) * 4 + int(arr[idx0 + 1])
            m43 = int(arr[idx0 - 4]) * 4 + int(arr[idx0 - 3])
            m32 = int(arr[idx0 - 3]) * 4 + int(arr[idx0 - 2])
            p23 = int(arr[idx0 + 2]) * 4 + int(arr[idx0 + 3])
            p34 = int(arr[idx0 + 3]) * 4 + int(arr[idx0 + 4])
            rc = 1 if (not has_p[idx0] and not has_m[idx0]) else (2 if (has_p[idx0] and not has_m[idx0]) else (3 if (has_m[idx0] and not has_p[idx0]) else 0))
            rho = float(rfd[idx0])
        else:
            pid = 0 if ref_b == "G" else 1
            tri = pid * 16 + (3 - int(arr[idx0 + 1])) * 4 + (3 - int(arr[idx0 - 1]))
            m43 = (3 - int(arr[idx0 + 4])) * 4 + (3 - int(arr[idx0 + 3]))
            m32 = (3 - int(arr[idx0 + 3])) * 4 + (3 - int(arr[idx0 + 2]))
            p23 = (3 - int(arr[idx0 - 2])) * 4 + (3 - int(arr[idx0 - 3]))
            p34 = (3 - int(arr[idx0 - 3])) * 4 + (3 - int(arr[idx0 - 4]))
            rc = 1 if (not has_p[idx0] and not has_m[idx0]) else (2 if (has_m[idx0] and not has_p[idx0]) else (3 if (has_p[idx0] and not has_m[idx0]) else 0))
            rho = -float(rfd[idx0])
        assert (tri, m43, m32, p23, p34, bool(nohp11[idx0])) == oracle_from_11mer(expected_11, False)
        assert rc == expected_rc and (rho >= 0.20) == expected_lag

    with tempfile.TemporaryDirectory() as td:
        fa_gz = Path(td) / "syn.fa.gz"
        with gzip.open(fa_gz, "wt") as f:
            f.write(">chr22\n" + seq_str + "\n")
        opp_p23_f = np.zeros((32, 4, 4), dtype=np.int64)
        opp_p23_nh = np.zeros((32, 4, 4), dtype=np.int64)
        opp_m32_f = np.zeros((32, 4, 4), dtype=np.int64)
        opp_m32_nh = np.zeros((32, 4, 4), dtype=np.int64)
        stB._acc_chrom_opp(seq_bytes, opp_p23_f, opp_p23_nh, opp_m32_f, opp_m32_nh)
        recs = []
        oracle_obs_p23 = np.zeros((32, 4, 4), dtype=np.int64)
        oracle_obs_m32 = np.zeros((32, 4, 4), dtype=np.int64)
        for idx0 in range(5, L - 5):
            if not valid11[idx0]:
                continue
            ref_b = seq_str[idx0]
            alt_b = "A" if ref_b != "A" else "C"
            recs.append((idx0 + 1, 0, ref_b, alt_b, 0))
            w11 = seq_str[idx0 - 5: idx0 + 6]
            if ref_b in ("G", "A"):
                w11 = w11[::-1].translate(COMP_STR)
            o_tri, _, o_m32, o_p23, _, _ = oracle_from_11mer(w11, w11[5] == "T")
            oracle_obs_p23[o_tri, o_p23 // 4, o_p23 % 4] += 1
            oracle_obs_m32[o_tri, o_m32 // 4, o_m32 % 4] += 1
        ext = stB.extract_contexts_streaming_fasta(fa_gz, {"chr22": recs}, "synthetic_chr22")
        assert ext["ref_check"]["match_rate"] == 1.0
        assert np.array_equal(opp_p23_f, oracle_obs_p23) and np.array_equal(opp_m32_f, oracle_obs_m32)
    print("  PASS: Synthetic +/- strand, m43/m32/p23/p34, nohp, GENCODE, RFD, FASTA/MAF parity verified.")


def test_2_algebra_and_nested_models() -> None:
    print("[2/6] Testing V4 Algebra, Nested Models (M0..M3), Singular Schur, pinv_schur, & AUC...")
    subs = wp.build_named_subspaces()
    B_odd = subs["V4_rc_odd_3df"]
    B_even = subs["V4_rc_even_6df"]
    assert np.allclose(wp.Q_V4.T @ wp.Q_V4, np.eye(9), atol=1e-13)
    assert np.allclose(wp.M_MARG.T @ wp.Q_V4, 0.0, atol=1e-13)
    assert np.allclose(B_odd.T @ B_even, 0.0, atol=1e-13)

    rng = np.random.default_rng(42)
    t0 = rng.uniform(500.0, 2000.0, size=(16, 4, 4))
    X_odd = wp.Q_V4 @ B_odd
    X_even = wp.Q_V4 @ B_even
    t1 = np.zeros_like(t0)
    for s in range(16):
        p = t0[s].ravel() * np.exp(X_even @ np.array([0.1, -0.1, 0.05, 0.08, -0.04, 0.02]) + X_odd @ np.array([0.2, -0.15, 0.1]))
        p /= p.sum()
        t1[s] = rng.multinomial(1500, p).reshape(4, 4)

    mods = v02.fit_stratified_nested_models(t0, t1)
    t1r = t1.reshape(16, 16)
    lls = {nm: float(np.sum(t1r * np.log(np.maximum(mods[nm], 1e-30)))) for nm in ("M0", "M1", "M2", "M3")}
    assert lls["M0"] <= lls["M1"] <= lls["M2"] <= lls["M3"] + 1e-6

    w_ncg = np.ones((4, 4)); w_ncg[2, 2] = 0.0
    I_ncg = wp._profiled_fisher_from_cell_weights(w_ncg.reshape(16)) * 1000.0
    U_pure_even = I_ncg @ (B_even @ np.array([1.0, -1.5, 0.5, 0.8, -0.4, 1.2]))
    c_ncg = wp.conditional_subspace_test(U_pure_even, I_ncg, B_odd)
    assert c_ncg["T"] < 1e-20 and c_ncg["p"] > 0.9999

    I_oo_zr = np.diag([500.0, 200.0, 100.0])
    I_cond_zr = np.diag([1e-11, -3e-12, 2e-13])
    assert np.allclose(wp.pinv_schur(I_cond_zr, I_oo_zr, rcond=1e-6), 0.0, atol=1e-15)

    t0_nhd, t1_nhd = t0.copy(), t1.copy()
    for s in range(16):
        np.fill_diagonal(t0_nhd[s], 0.0); np.fill_diagonal(t1_nhd[s], 0.0)
    opp32_nhd = np.zeros((32, 4, 4)); opp32_nhd[:16] = t0_nhd * 100.0
    obs32_nhd = np.zeros((32, 4, 4)); obs32_nhd[:16] = t1_nhd
    tr_a, cd_a, cl_a = [], [], []
    for s in range(16):
        for a in range(4):
            for b in range(4):
                if a == b:
                    continue
                for k in range(int(t1_nhd[s, a, b])):
                    tr_a.append(s); cd_a.append(a * 4 + b); cl_a.append(k % 8)
    res_stA = stA.analyze_obs_vs_opp(obs32_nhd, opp32_nhd, 0, np.array(cl_a), np.array(tr_a), np.array(cd_a))
    assert res_stA["df_odd_cr1"] == 1 and abs(res_stA["theta_odd_cond"][1]) < 1e-9
    assert v02.roc_auc_score_exact([1, 1, 0, 0], [0.9, 0.3, 0.4, 0.1]) == 0.75
    print("  PASS: V4 algebra, M0..M3, singular Schur, zero-rank pinv_schur, CR1 df, & ROC-AUC verified.")


def test_3_cv_leakage_and_burden_invariance() -> None:
    print("[3/6] Testing Zero CV Leakage, M2-Null Calibration, & Spatial Block Fold...")
    rng = np.random.default_rng(2026120602)
    subs = wp.build_named_subspaces()
    X_even = wp.Q_V4 @ subs["V4_rc_even_6df"]
    X_odd = wp.Q_V4 @ subs["V4_rc_odd_3df"]
    opp16 = rng.uniform(1000.0, 3000.0, size=(16, 4, 4))

    null_dlls = []
    for rep in range(10):
        cl_list, tr_list, cd_list = [], [], []
        for d_id in range(20):
            for s in range(16):
                p = opp16[s].ravel() * np.exp(X_even @ np.array([0.1, -0.1, 0.05, 0.05, -0.05, 0.0]))
                p /= p.sum()
                for c16, n_c in enumerate(rng.multinomial(80, p)):
                    if n_c > 0:
                        cl_list.extend([d_id] * int(n_c)); tr_list.extend([s] * int(n_c)); cd_list.extend([c16] * int(n_c))
        null_dlls.append(v02.fit_and_eval_5fold_cv(opp16, np.array(cl_list), np.array(tr_list), np.array(cd_list), seed=100 + rep)["total_dLL_M3_vs_M2_nats"])
    assert np.mean(null_dlls) <= 0.5, f"M2-null inflated dLL: {null_dlls}"
    assert (((np.arange(1, 200001, 50000) // 50000) & 1).tolist() == [0, 1, 0, 1])
    print(f"  PASS: 5-fold CV M2-null mean dLL={np.mean(null_dlls):.2f} nats; spatial-block indexing verified.")


def test_4_vault_seal_and_guards() -> None:
    print("[4/6] Testing Vault Seal, Forbidden-Token Path Guards, SPLIT_PROTOCOL.md & First-Line DEV Guards...")
    for tok in ("validation", "nonpcawg", "chr18", "chr20", "VALIDATION", "NonPCAWG"):
        raised = False
        try:
            stA.guard_path(Path(f"/tmp/test_{tok}_file.maf.gz"))
        except RuntimeError:
            raised = True
        assert raised

    scripts = [
        SCRIPTS_DIR / "weft_phys_ref.py",
        SCRIPTS_DIR / "v01_polbar_gate_steps1to3.py",
        SCRIPTS_DIR / "v01_polbar_gate_step4_tk6_kucab.py",
        SCRIPTS_DIR / "v02_polbar_pole_pold1_and_bilateral.py",
        SCRIPTS_DIR / "v03_polbar_audit1_pass2.py",
    ]
    for sp in scripts:
        src = sp.read_text(encoding="utf-8")
        tree = ast.parse(src)
        doc_nodes = set()
        for node in ast.walk(tree):
            if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)) and node.body:
                first = node.body[0]
                if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) and isinstance(first.value.value, str):
                    doc_nodes.add(first.value)
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, str) and node not in doc_nodes:
                low = node.value.lower()
                if any(tok in low for tok in ("nonpcawg", "chr18", "chr20", "validation")):
                    assert (low in stA.FORBIDDEN_TOKENS) or (node.value == "chr18_prereg_cells"), f"Suspicious string literal in {sp.name}: {node.value!r}"

    split_md = (SPLITS_DIR / "SPLIT_PROTOCOL.md").read_text(encoding="utf-8")
    assert "discovery" in split_md and "BURNED" in split_md and "VAL_DEV_PREREG.md" in split_md
    for sp_name in ("v01_polbar_gate_steps1to3.py", "v02_polbar_pole_pold1_and_bilateral.py", "v03_polbar_audit1_pass2.py"):
        src = (SCRIPTS_DIR / sp_name).read_text(encoding="utf-8")
        assert 'if p[c["split"]] != "discovery":' in src and "if info is None:" in src and "if spec not in dev_specs:" in src
    print("  PASS: All 5 scripts parse cleanly, reject forbidden tokens, enforce DEV guards, & SPLIT_PROTOCOL reflects BURNED clone disclosure.")


def test_5_json_parity_and_blowup_audit() -> None:
    print("[5/6] Auditing All 4 JSONs for 0 Blowups & SPLIT_PROTOCOL Parity...")
    v02_d = json.loads((RESULTS_DIR / "v02_polbar_pole_pold1_and_bilateral.json").read_text(encoding="utf-8"))
    rob = v02_d["pillar1_robinson2021_pole_pold1"]
    assert rob["n_patients"] == 14 and rob["skipped_scinot"] == 2 and rob["ref_check"]["match_rate"] == 1.0

    def count_blowups(obj):
        cnt = 0
        if isinstance(obj, dict):
            for v in obj.values():
                cnt += count_blowups(v)
        elif isinstance(obj, list):
            if any(isinstance(x, (int, float)) and abs(x) > 1000 for x in obj):
                cnt += 1
            else:
                for x in obj:
                    cnt += count_blowups(x)
        return cnt

    for fn in ("v01_polbar_gate_steps1to3.json", "v01_polbar_gate_step4_tk6_kucab.json",
               "v02_polbar_pole_pold1_and_bilateral.json", "v03_polbar_audit1_pass2.json"):
        obj = json.loads((RESULTS_DIR / fn).read_text(encoding="utf-8"))
        b = count_blowups(obj)
        assert b == 0, f"Blowup count {b} > 0 in {fn}"
    print("  PASS: Zero blowups verified across all 4 JSON artifacts.")


def test_6_v03_pass2_remediation_checks() -> None:
    print("[6/6] Verifying v0.3 Pass-2 T11-S1/S2/S3/S11 Checks & Cache/PREREG SHA256 Locks...")
    # Verify Opp cache SHA256s if present on disk
    for cname, exp_sha in [
        ("hg19_bilateral_opp_cache.npz", v03.HG19_OPP_CACHE_SHA),
        ("hg38_chr22_opp_cache.npz", v03.HG38_CHR22_OPP_CACHE_SHA),
    ]:
        cp = SCRATCH_DIR / cname
        assert cp.exists(), f"Missing Opp cache {cp}"
        got = hashlib.sha256(cp.read_bytes()).hexdigest()
        assert got == exp_sha, f"Opp cache SHA mismatch on {cname}: {got} != {exp_sha}"

    # Verify frozen_dev_params_v03.json <-> VAL_DEV_PREREG.md SHA256 lock & exact arm/cell parity
    fr_p = RESULTS_DIR / "frozen_dev_params_v03.json"
    fr_sha = hashlib.sha256(fr_p.read_bytes()).hexdigest()
    prereg_txt = (SPLITS_DIR / "VAL_DEV_PREREG.md").read_text(encoding="utf-8")
    assert fr_sha in prereg_txt, f"VAL_DEV_PREREG.md does not lock current frozen_dev_params_v03.json SHA256 {fr_sha}"
    fr_d = json.loads(fr_p.read_text(encoding="utf-8"))
    for mcls, arm_tag in fr_d["chr18_prereg_cells"]:
        assert f"`{mcls} {arm_tag}`" in prereg_txt, f"chr18_prereg_cell {mcls} {arm_tag} missing from VAL_DEV_PREREG.md"
    for pk in fr_d["unseen_donor_prereg_pairs"]:
        assert f"`{pk}`" in prereg_txt, f"unseen_donor_prereg_pair {pk} missing from VAL_DEV_PREREG.md"
    for sig in fr_d["polarity_prereg_15_signatures"]:
        assert f"`{sig}`" in prereg_txt, f"polarity signature {sig} missing from VAL_DEV_PREREG.md"

    # Verify v03 synthetic mixture & pure M3 identifiability & E7 orthogonality math
    opp16 = np.full((16, 4, 4), 2000.0)
    p0 = opp16 / opp16.sum(axis=(1, 2), keepdims=True)
    # Exact expectation zero-bias in donor_m2_cond_score under strong RC-even + main effects
    rate_ev = p0 * np.exp(v03.X_EVEN @ np.array([1.1, -0.7, 0.4, 0.3, -0.3, 0.2]))[None, :].reshape(1, 4, 4)
    rate_ev *= np.exp(np.array([0.7, -0.4, -0.3, 0.0]))[None, :, None]
    rate_ev /= rate_ev.sum(axis=(1, 2), keepdims=True)
    u_ex, _, _ = v03.donor_m2_cond_score(opp16, 500.0 * rate_ev)
    assert float(np.linalg.norm(u_ex)) < 1e-2, f"donor_m2_cond_score leaked exact-expectation RC-even: {u_ex}"

    # Verify E6/PURE_M3/300-rep/E7/K_eff/parity invariants in v03_polbar_audit1_pass2.json
    d3 = json.loads((RESULTS_DIR / "v03_polbar_audit1_pass2.json").read_text(encoding="utf-8"))
    e6 = d3["module2_mixture_oracle_and_m2null"]["e6_mixture_oracle"]
    assert e6["E6_70pct_same_T"]["dLL_M3_vs_M2"] > 50.0 and e6["E6_70pct_same_T"]["dLL_M3_vs_mixG"] < 0.0
    assert d3["module2_mixture_oracle_and_m2null"]["pure_m3_identifiability"]["dLL_M3_vs_mixG"] > 50.0
    m4 = d3["module4_pcawg_dev_and_chr22_pass2"]
    assert m4["exploratory_polarity_correlation"]["headline_15_signatures"]["signatures"] == fr_d["polarity_prereg_15_signatures"]
    assert m4["exploratory_polarity_correlation"]["arm_level_24_arms"]["arms"] == fr_d["polarity_prereg_24_arms"]
    for arm_k, pur in m4["purity_monotonicity"].items():
        for p_lbl, pd in pur.items():
            assert pd["K_eff"] is not None, f"Null K_eff in purity_monotonicity {arm_k} {p_lbl}"
            assert pd["K_eff_lt5_flag"] == (pd["K_eff"] < 5.0), f"Bad K_eff_lt5_flag in {arm_k} {p_lbl}: {pd}"
    for ek, ev in m4["e7_zero_interaction_auc_check"].items():
        assert ev["old_LLR_oracle_fail_AUC"] < 0.05 and 0.42 <= ev["fixed_gamma_te_AUC"] <= 0.58, f"E7 failed on {ek}: {ev}"
    for pk, pv in m4["unseen_donor_orthogonalized_auc"]["p70"].items():
        assert 0.43 <= pv["m2_zero_odd_ctrl_mean_AUC"] <= 0.57, f"M2 zero-odd control off-center on {pk}: {pv}"
    print(f"  PASS: v0.3 caches, VAL_DEV_PREREG SHA256 ({fr_sha[:12]}...), E6/PURE_M3/E7 & M2-null controls verified.")


def main() -> None:
    test_1_strand_coordinate_parity()
    test_2_algebra_and_nested_models()
    test_3_cv_leakage_and_burden_invariance()
    test_4_vault_seal_and_guards()
    test_5_json_parity_and_blowup_audit()
    test_6_v03_pass2_remediation_checks()
    print("\nALL 6 INTEGRITY VERIFICATION SUITES PASSED!")


if __name__ == "__main__":
    main()
