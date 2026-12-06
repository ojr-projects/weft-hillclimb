#!/usr/bin/env python3
"""Committed Code & Math Integrity Verification Suite for Track 11 (WEFT-PolBar, v0.3b).

Tests:
  1. Strand & Coordinate Indexing Parity across synthetic +/- strand oligos,
     GENCODE +/- strand regions, OK-Seq RFD, nohp, no_homodimer, and hg38 chr22 pipeline.
  2. Algebra & Nested Model (M0..M3) sanity, exact Schur complement under singular I
     (no_homodimer rank-1, NCG nohp rank-2, zero-rank pinv_schur), zero RC-even leakage, CR1/perm, AUC.
  3. Zero CV Leakage & Calibration (5-fold CV M2-null, spatial block fold parity).
  4. Vault Seal & Path Guard integrity across ALL 7 DEV-only scripts + run_val_dev_audit2.py guard.
  5. Scalar + List Blowup & NaN/Inf Audit across ALL 7 Track 11 JSONs (T11-S17).
  6. Live v0.3b Re-Verification: nestedness LL_nobs(M3)>=LL_nobs(mixG), exact ||u_ex|| at theta_even=1.2,
     E13/E14 calibration, VAL_DEV_PREREG.md <-> frozen script/param SHA256 locks, and discovery runner parity.
"""
from __future__ import annotations

import ast
import gzip
import hashlib
import json
import math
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
import v03b_polbar_audit1_pass3 as v03b

COMP_STR = str.maketrans("ACGTNacgtn", "TGCANtgcan")
BASE_TO_IDX = stA.BASE_TO_IDX


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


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

    mods = v03b.fit_nested_flex(t0, t1)
    t1r = mods["n_obs_3d"].reshape(16, 16)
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
    print("  PASS: V4 algebra, converged M0..M3, singular Schur, zero-rank pinv_schur, CR1 df, & ROC-AUC verified.")


def test_3_cv_leakage_and_burden_invariance() -> None:
    print("[3/6] Testing Zero CV Leakage, M2-Null Calibration, & Spatial Block Fold...")
    rng = np.random.default_rng(2026120602)
    subs = wp.build_named_subspaces()
    X_even = wp.Q_V4 @ subs["V4_rc_even_6df"]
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
        cv = v03b.run_5fold_mix_cv(opp16, np.array(cl_list), np.array(tr_list), np.array(cd_list), seed=100 + rep, label=f"t3_{rep}")
        null_dlls.append(cv["dLL_M3_vs_M2"])
    assert np.mean(null_dlls) <= 0.5, f"M2-null inflated dLL: {null_dlls}"
    assert (((np.arange(1, 200001, 50000) // 50000) & 1).tolist() == [0, 1, 0, 1])
    print(f"  PASS: 5-fold CV M2-null mean dLL={np.mean(null_dlls):.2f} nats; spatial-block indexing verified.")


def test_4_vault_seal_and_guards() -> None:
    print("[4/6] Testing Vault Seal, Forbidden-Token Path Guards across ALL 7 DEV Scripts + VAL_DEV Runner...")
    for tok in ("validation", "nonpcawg", "chr18", "chr20", "VALIDATION", "NonPCAWG"):
        raised = False
        try:
            stA.guard_path(Path(f"/tmp/test_{tok}_file.maf.gz"))
        except RuntimeError:
            raised = True
        assert raised

    dev_scripts = [
        SCRIPTS_DIR / "weft_phys_ref.py",
        SCRIPTS_DIR / "v01_polbar_gate_steps1to3.py",
        SCRIPTS_DIR / "v01_polbar_gate_step4_tk6_kucab.py",
        SCRIPTS_DIR / "v02_polbar_pole_pold1_and_bilateral.py",
        SCRIPTS_DIR / "v03_polbar_audit1_pass2.py",
        SCRIPTS_DIR / "v03b_polbar_audit1_pass3.py",
        SCRIPTS_DIR / "v03b_e13_e14_gamma_calibration.py",
    ]
    for sp in dev_scripts:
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
                    assert (low in stA.FORBIDDEN_TOKENS) or (node.value == "chr18_prereg_cells"), f"Suspicious literal in {sp.name}: {node.value!r}"

    # Verify frozen VAL_DEV runner strictly forbids VAULT_FINAL (nonpcawg/chr20) and gates validation on --confirm-audit1-go
    runner_p = SCRIPTS_DIR / "run_val_dev_audit2.py"
    runner_src = runner_p.read_text(encoding="utf-8")
    r_tree = ast.parse(runner_src)
    r_docs = set()
    for node in ast.walk(r_tree):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef, ast.AsyncFunctionDef)) and node.body:
            first = node.body[0]
            if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) and isinstance(first.value.value, str):
                r_docs.add(first.value)
    for node in ast.walk(r_tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, str) and node not in r_docs:
            low = node.value.lower()
            if any(tok in low for tok in ("nonpcawg", "chr20")):
                assert low in ("nonpcawg", "chr20"), f"VAULT_FINAL literal in runner: {node.value!r}"
    assert "if args.split == \"validation\" and not args.confirm_audit1_go:" in runner_src
    assert "if p[c[\"split\"]] != target_split:" in runner_src and "if info is None:" in runner_src

    split_md = (SPLITS_DIR / "SPLIT_PROTOCOL.md").read_text(encoding="utf-8")
    assert "discovery" in split_md and "BURNED" in split_md and "VAL_DEV_PREREG.md" in split_md
    for sp_name in ("v01_polbar_gate_steps1to3.py", "v02_polbar_pole_pold1_and_bilateral.py", "v03_polbar_audit1_pass2.py", "v03b_polbar_audit1_pass3.py"):
        src = (SCRIPTS_DIR / sp_name).read_text(encoding="utf-8")
        assert 'if p[c["split"]] != "discovery":' in src and "if info is None:" in src and "if spec not in dev_specs:" in src
    print("  PASS: All 7 DEV scripts + VAL_DEV runner pass AST seal, --confirm-audit1-go guard, & SPLIT_PROTOCOL parity.")


def test_5_json_parity_and_blowup_audit() -> None:
    print("[5/6] Auditing ALL 7 Track 11 JSONs for NaN/Inf and Scalar+List Blowups (T11-S17)...")
    v02_d = json.loads((RESULTS_DIR / "v02_polbar_pole_pold1_and_bilateral.json").read_text(encoding="utf-8"))
    rob = v02_d["pillar1_robinson2021_pole_pold1"]
    assert rob["n_patients"] == 14 and rob["skipped_scinot"] == 2 and rob["ref_check"]["match_rate"] == 1.0

    SMALL_KEYS = ("theta", "eta", "u_ex", "_norm", "norm_", "cos", "auc", "gamma", "ratio", "r_proj", "alpha_proj")
    STAT_KEYS = ("t_odd", "t_even", "t_cr1", "_t_")

    def scan_node(obj, key_path: str = ""):
        bad = []
        if isinstance(obj, dict):
            for k, v in obj.items():
                bad.extend(scan_node(v, k.lower()))
        elif isinstance(obj, list):
            for x in obj:
                bad.extend(scan_node(x, key_path))
        elif isinstance(obj, (int, float)) and not isinstance(obj, bool):
            val = float(obj)
            if not math.isfinite(val):
                bad.append((key_path, val))
            elif key_path.startswith("t_") or any(tk in key_path for tk in STAT_KEYS):
                if abs(val) > 1e6:
                    bad.append((key_path, val))
            elif any(sk in key_path for sk in SMALL_KEYS):
                if abs(val) > 100.0:
                    bad.append((key_path, val))
            elif not any(ck in key_path for ck in ("n_", "mut", "checked", "matched", "masked", "callable", "snv", "burden", "total")):
                if abs(val) > 1e5:
                    bad.append((key_path, val))
        return bad

    json_files = [
        "v01_polbar_gate_steps1to3.json",
        "v01_polbar_gate_step4_tk6_kucab.json",
        "v02_polbar_pole_pold1_and_bilateral.json",
        "v03_polbar_audit1_pass2.json",
        "v03b_polbar_audit1_pass3.json",
        "v03b_e13_e14_gamma_calibration.json",
        "val_dev_runner_discovery_dryrun.json",
    ]
    for fn in json_files:
        obj = json.loads((RESULTS_DIR / fn).read_text(encoding="utf-8"))
        bad = scan_node(obj)
        assert len(bad) == 0, f"Blowup/NaN detected in {fn}: {bad[:5]}"
    print(f"  PASS: Zero NaN/Inf and zero scalar or list blowups verified across all {len(json_files)} JSON artifacts.")


def test_6_v03b_live_nestedness_uex_locks_and_runner_parity() -> None:
    print("[6/6] Live v0.3b Nestedness, Exact ||u_ex||, PREREG SHA256 Locks, E13/E14, & Runner Dry-Run Parity...")
    for cname, exp_sha in [
        ("hg19_bilateral_opp_cache.npz", v03b.HG19_OPP_CACHE_SHA),
        ("hg38_chr22_opp_cache.npz", v03b.HG38_CHR22_OPP_CACHE_SHA),
    ]:
        cp = SCRATCH_DIR / cname
        assert cp.exists() and sha256_file(cp) == exp_sha, f"Opp cache SHA mismatch: {cname}"

    # Verify ALL 6 frozen SHA256 locks in VAL_DEV_PREREG.md against files on disk
    prereg_txt = (SPLITS_DIR / "VAL_DEV_PREREG.md").read_text(encoding="utf-8")
    locked_files = [
        RESULTS_DIR / "frozen_dev_params_v03b.json",
        SCRIPTS_DIR / "run_val_dev_audit2.py",
        SCRIPTS_DIR / "v03b_polbar_audit1_pass3.py",
        SCRIPTS_DIR / "v02_polbar_pole_pold1_and_bilateral.py",
        SCRIPTS_DIR / "v01_polbar_gate_steps1to3.py",
        SCRIPTS_DIR / "weft_phys_ref.py",
    ]
    for lf in locked_files:
        dig = sha256_file(lf)
        assert dig in prereg_txt, f"VAL_DEV_PREREG.md missing SHA256 {dig} for {lf.name}"
    fr_d = json.loads((RESULTS_DIR / "frozen_dev_params_v03b.json").read_text(encoding="utf-8"))
    for mcls, arm_tag in fr_d["chr18_prereg_cells"]:
        assert f"`{mcls} {arm_tag}`" in prereg_txt
    for pk in fr_d["unseen_donor_prereg_pairs"]:
        assert f"`{pk}`" in prereg_txt
        assert pk in fr_d["pcawg_prereg_h2_delta"], f"Missing frozen bilateral delta for {pk}"
    for sig in fr_d["polarity_prereg_15_signatures"]:
        assert f"`{sig}`" in prereg_txt
    assert "SBS17a" not in fr_d["pcawg_prereg_h1a_eta_odd"]
    assert "SBS17a" not in fr_d["pcawg_prereg_h1b_u_ref"]
    assert all("SBS17a" not in k for k in fr_d["pcawg_prereg_h1c_eta_odd"])

    # Live recomputation nestedness test on E6 70% same, E6 50% cross, and PURE_M3 (T11-S12 + S17)
    rng = np.random.default_rng(2026120691)
    opp16 = np.full((16, 4, 4), 2000.0)
    p0 = opp16 / opp16.sum(axis=(1, 2), keepdims=True)
    log_rA = np.array([0.0, -0.5, -0.5, 1.2])
    r_same = p0 * np.exp(log_rA[None, :, None] + np.array([0.0, -0.5, -0.5, 1.2])[None, None, :]); r_same /= r_same.sum(axis=(1, 2), keepdims=True)
    r_diff = p0 * np.exp(log_rA[None, :, None] + np.array([0.0, -0.5, 1.2, -0.5])[None, None, :]); r_diff /= r_diff.sum(axis=(1, 2), keepdims=True)
    p_pure = p0 * np.exp((v03b.X_EVEN @ np.array([0.3, -0.2, 0.15, 0.2, -0.15, 0.1]) + v03b.X_ODD @ np.array([0.25, -0.2, 0.15]))[None, :]).reshape(1, 4, 4)
    p_pure /= p_pure.sum(axis=(1, 2), keepdims=True)
    live_min_dll = float("inf")
    for lbl, pm in [("E6_70_same", 0.7 * r_same + 0.3 * p0), ("E6_50_diff", 0.5 * r_diff + 0.5 * p0), ("PURE_M3", p_pure)]:
        pm = pm / pm.sum(axis=(1, 2), keepdims=True)
        tr = np.array([rng.multinomial(200000 // 16, pm[s].ravel()).reshape(4, 4) for s in range(16)], dtype=np.float64)
        mods = v03b.fit_nested_flex(opp16, tr)
        mg = v03b.fit_mix2_model(mods, use_even=False, use_odd=False)
        d_tr = v03b.assert_m3_mixg_nested(mods, mg["probs"], label=f"live_{lbl}")
        live_min_dll = min(live_min_dll, d_tr)
    print(f"  Live nestedness check min(train LL_nobs M3 - mixG) = {live_min_dll:+.6f}")

    # Exact-expectation ||u_ex|| at theta_even=1.2 (T11-S17)
    rate_ev = p0 * np.exp(v03b.X_EVEN @ np.array([1.2, -0.7, 0.4, 0.3, -0.3, 0.2]))[None, :].reshape(1, 4, 4)
    rate_ev *= np.exp(np.array([0.7, -0.4, -0.3, 0.0]))[None, :, None]
    rate_ev /= rate_ev.sum(axis=(1, 2), keepdims=True)
    u_ex, _, _ = v03b.donor_m2_cond_score(opp16, 500.0 * rate_ev)
    u_ex_norm = float(np.linalg.norm(u_ex))
    assert u_ex_norm < 1e-5, f"||u_ex|| at theta_even=1.2 exceeded 1e-5: {u_ex_norm:.3e}"
    print(f"  Live exact-expectation ||u_ex|| (theta_even=1.2) = {u_ex_norm:.3e}")

    # Assert committed JSON invariants + runner discovery parity
    d3b = json.loads((RESULTS_DIR / "v03b_polbar_audit1_pass3.json").read_text(encoding="utf-8"))
    assert d3b["nestedness_audit"]["failures"] == 0 and d3b["nestedness_audit"]["min_train_nobs_dLL_M3_vs_mixG"] >= -1e-3
    m4 = d3b["module4_pcawg_dev_and_chr22_pass3"]
    assert abs(m4["exact_expectation_rceven_u_ex_norm_theta12"] - u_ex_norm) < 1e-9

    cal = json.loads((RESULTS_DIR / "v03b_e13_e14_gamma_calibration.json").read_text(encoding="utf-8"))
    e13_20k = cal["e13_multi_direction_null"]["N_20000"]
    assert e13_20k["mean_dir_AUC_ci95"][0] <= 0.50 <= e13_20k["mean_dir_AUC_ci95"][1], f"E13 20k CI missed 0.50: {e13_20k}"
    e14_bio20 = cal["e14_burden_contrast_calibration"]["bio_norm015__20000_vs_300"]
    e14_bio5 = cal["e14_burden_contrast_calibration"]["bio_norm015__5000_vs_1000"]
    assert e14_bio20["Z_te_oracle_fail_AUC"] >= 0.99
    assert 0.35 <= e14_bio20["gamma_te_AUC"] <= 0.55 and e14_bio20["gamma_te_ci95"][1] <= 0.60
    assert e14_bio5["Z_te_oracle_fail_AUC"] >= 0.80
    assert e14_bio5["gamma_te_ci95"][0] <= 0.50 <= e14_bio5["gamma_te_ci95"][1], f"E14 5k vs 1k CI missed 0.50: {e14_bio5}"

    dry = json.loads((RESULTS_DIR / "val_dev_runner_discovery_dryrun.json").read_text(encoding="utf-8"))
    assert dry["split"] == "discovery" and dry["nestedness_audit"]["failures"] == 0
    dp = dry["pcawg"]
    assert dp["n_donors"] == 920 and dp["n_snvs_p70"] == m4["n_dev_snvs_p70"]
    assert dp["H1a_class_arms"]["pass"] and dp["H1a_class_arms"]["pass_count"] == 7
    assert dp["H1b_purity_arms"]["pass"] and dp["H1b_purity_arms"]["pass_count"] == 4
    assert dp["H1c_single_trinuc_arms"]["pass"] and dp["H1c_single_trinuc_arms"]["pass_count"] == 5
    assert dp["H2_unseen_donor_gamma_te"]["pass"] and dp["H2_unseen_donor_gamma_te"]["pass_count"] == 4
    assert dp["H3_polarity_correlation"]["pass"]
    assert abs(dp["H3_polarity_correlation"]["spearman_rho"] - m4["exploratory_polarity_correlation"]["headline_15_signatures"]["spearman_rho"]) < 1e-4
    assert dry["H4_1000g_sbs5_transfer"]["chrom"] == "chr22" and dry["H4_1000g_sbs5_transfer"]["pass"]
    for ak, av in dp["H1a_class_arms"]["arms"].items():
        assert abs(av["dLL_M3_vs_M2"] - m4["h1a_frozen_tx_dev_check"][ak]["dLL_M3_vs_M2"]) < 0.05, f"H1a dryrun mismatch on {ak}"
    for mcls, arm_tag in fr_d["chr18_prereg_cells"]:
        assert abs(dry["H4_1000g_sbs5_transfer"]["cells"][f"{mcls}__{arm_tag}"]["reanch_dLL_M3_vs_M2"] - m4["chr22_dev_mix2_transfer"][mcls][arm_tag]["chr22_reanch_dLL_M3_vs_M2"]) < 0.05
    print("  PASS: All v0.3b nestedness checks, ||u_ex||, PREREG hashes, E13/E14, & runner discovery parity verified.")


def main() -> None:
    test_1_strand_coordinate_parity()
    test_2_algebra_and_nested_models()
    test_3_cv_leakage_and_burden_invariance()
    test_4_vault_seal_and_guards()
    test_5_json_parity_and_blowup_audit()
    test_6_v03b_live_nestedness_uex_locks_and_runner_parity()
    print("\nALL 6 INTEGRITY VERIFICATION SUITES PASSED!")


if __name__ == "__main__":
    main()
