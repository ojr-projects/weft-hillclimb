#!/usr/bin/env python3
"""WEFT-Ribo (Track 05) Pass 3 — PyTorch CUDA GPU Worker for LogLoss_MLP (T05-S15).

Runs under `/home/oliver/micromamba/envs/spliceai/bin/python3` (`torch 2.6.0+cu124` + CUDA).
Executing via subprocess guarantees 100% deterministic GPU training/tuning and complete host-RAM /
VRAM release upon exit.

Architecture & Objective (matched to weighted QB conditional-binomial logistic loss):
  Linear(168, h0) -> ReLU -> Linear(h0, h1) -> ReLU -> Linear(h1, 1) + Embedding(ng, 1) (init alpha_O1)
  Loss = mean(w * BCEWithLogits(eta, y)) + wd * sum(||W||^2) + 1e-6 * sum(ag^2)
  Early stopping (`tune_and_fit` mode) profiles unseen gene intercepts (`eval_qll_given_offset`)
  strictly on held-out paralog families (`val_sub`) after every epoch.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.special import expit
import torch
import torch.nn as nn
import torch.nn.functional as F


def eval_qll_given_offset(
    off_te: np.ndarray,
    y_te: np.ndarray,
    w_te: np.ndarray,
    gid_te: np.ndarray,
    ng_te: int,
) -> float:
    """Exact match to `ribo_v03_audit1_polish.eval_qll_given_offset`: profile gene intercepts cleanly."""
    a_te = np.zeros(ng_te, dtype=np.float64)
    for _ in range(10):
        p = expit(np.clip(a_te[gid_te] + off_te, -12.0, 12.0))
        v = w_te * np.maximum(p * (1.0 - p), 1e-5)
        r = w_te * (y_te - p)
        a_te += np.clip(
            np.bincount(gid_te, weights=r, minlength=ng_te)
            / np.maximum(np.bincount(gid_te, weights=v, minlength=ng_te) + 1e-4, 1e-12),
            -2.0, 2.0,
        )
    p = np.clip(expit(np.clip(a_te[gid_te] + off_te, -12.0, 12.0)), 1e-7, 1.0 - 1e-7)
    return float(np.sum(w_te * (y_te * np.log(p) + (1.0 - y_te) * np.log(1.0 - p))))


class ConditionalBinomialMLP(nn.Module):
    def __init__(self, in_dim: int, hidden: Tuple[int, int], alpha_init: np.ndarray):
        super().__init__()
        self.fc1 = nn.Linear(in_dim, hidden[0])
        self.fc2 = nn.Linear(hidden[0], hidden[1])
        self.fc_out = nn.Linear(hidden[1], 1)
        self.ag = nn.Embedding(len(alpha_init), 1)
        with torch.no_grad():
            self.ag.weight.copy_(torch.from_numpy(alpha_init.astype(np.float32)[:, None]))

    def forward_seq(self, x: torch.Tensor) -> torch.Tensor:
        h = F.relu(self.fc1(x))
        h = F.relu(self.fc2(h))
        return self.fc_out(h)

    def kernel_l2(self) -> torch.Tensor:
        return (
            (self.fc1.weight * self.fc1.weight).sum()
            + (self.fc2.weight * self.fc2.weight).sum()
            + (self.fc_out.weight * self.fc_out.weight).sum()
        )


def train_one_mlp_gpu(
    device: torch.device,
    X_tr_t: torch.Tensor,
    gid_tr_t: torch.Tensor,
    off_tr_t: torch.Tensor,
    y_tr_t: torch.Tensor,
    w_tr_t: torch.Tensor,
    alpha_init_tr: np.ndarray,
    X_te_t: torch.Tensor,
    hidden: Tuple[int, int],
    wd: float,
    seed: int,
    max_epochs: int,
    batch_size: int,
    X_val_t: Optional[torch.Tensor] = None,
    off_val_o1: Optional[np.ndarray] = None,
    y_val: Optional[np.ndarray] = None,
    w_val: Optional[np.ndarray] = None,
    gid_val: Optional[np.ndarray] = None,
    ng_val: int = 0,
    patience: int = 5,
    early_stop_on_val: bool = True,
) -> Dict:
    np.random.seed(seed)
    torch.manual_seed(seed)
    if device.type == "cuda":
        torch.cuda.manual_seed_all(seed)

    model = ConditionalBinomialMLP(X_tr_t.shape[1], hidden, alpha_init_tr).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3)
    n_tr = X_tr_t.shape[0]
    gen = torch.Generator(device=device)
    gen.manual_seed(seed + 17)

    best_val_qll = -1e18
    best_epoch = max_epochs
    best_state = None
    no_imp = 0

    for ep in range(1, max_epochs + 1):
        model.train()
        perm = torch.randperm(n_tr, generator=gen, device=device)
        for start in range(0, n_tr, batch_size):
            idx = perm[start: start + batch_size]
            xb = X_tr_t[idx]
            gb = gid_tr_t[idx]
            ob = off_tr_t[idx]
            yb = y_tr_t[idx]
            wb = w_tr_t[idx]

            opt.zero_grad(set_to_none=True)
            eta = ob + model.ag(gb) + model.forward_seq(xb)
            bce = F.binary_cross_entropy_with_logits(eta, yb, reduction="none")
            loss = (bce * wb).mean() + wd * model.kernel_l2() + 1e-6 * (model.ag.weight * model.ag.weight).sum()
            loss.backward()
            opt.step()

        if early_stop_on_val and X_val_t is not None:
            model.eval()
            with torch.no_grad():
                pred_v = model.forward_seq(X_val_t).squeeze(-1).cpu().numpy().astype(np.float64)
            pred_v -= float(np.mean(pred_v))
            q_v = eval_qll_given_offset(off_val_o1 + pred_v, y_val, w_val, gid_val, ng_val)
            if q_v > best_val_qll + 1e-4:
                best_val_qll = q_v
                best_epoch = ep
                best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
                no_imp = 0
            else:
                no_imp += 1
                if no_imp >= patience:
                    break

    if early_stop_on_val and best_state is not None:
        model.load_state_dict({k: v.to(device) for k, v in best_state.items()})

    model.eval()
    with torch.no_grad():
        preds_tr = []
        for s in range(0, n_tr, 16384):
            preds_tr.append(model.forward_seq(X_tr_t[s: s + 16384]).squeeze(-1).cpu().numpy())
        pred_tr = np.concatenate(preds_tr).astype(np.float64)

        preds_te = []
        for s in range(0, X_te_t.shape[0], 16384):
            preds_te.append(model.forward_seq(X_te_t[s: s + 16384]).squeeze(-1).cpu().numpy())
        pred_te = np.concatenate(preds_te).astype(np.float64)

    return {
        "pred_tr": pred_tr,
        "pred_te": pred_te,
        "best_epoch": int(best_epoch),
        "best_val_qll": round(float(best_val_qll), 4) if best_val_qll > -1e17 else None,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--json", required=True)
    args = parser.parse_args()

    t0 = time.time()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    data = np.load(args.input, allow_pickle=False)
    mode = str(data["mode"].item())
    batch_size = int(data["batch_size"].item())
    seeds = [int(s) for s in data["seeds"].tolist()]
    seed_offset = int(data["seed_offset"].item())

    X_tr_t = torch.from_numpy(data["X_tr"].astype(np.float32)).to(device)
    X_te_t = torch.from_numpy(data["X_te"].astype(np.float32)).to(device)
    gid_tr_t = torch.from_numpy(data["gid_tr"].astype(np.int64)).to(device)
    off_tr_t = torch.from_numpy(data["off_tr_o1"].astype(np.float32)[:, None]).to(device)
    kt_tr = data["kt_tr"].astype(np.float64)
    nt_tr = data["nt_tr"].astype(np.float64)
    y_tr_np = (kt_tr / np.maximum(nt_tr, 1.0)).astype(np.float32)[:, None]
    y_tr_t = torch.from_numpy(y_tr_np).to(device)
    w_tr_t = torch.from_numpy(data["w_tr"].astype(np.float32)[:, None]).to(device)
    alpha_init_tr = data["alpha_init_tr"].astype(np.float32)

    inner_val_mlp: Dict[str, Dict] = {}
    if mode == "tune_and_fit":
        itr_idx = data["itr_idx"]
        val_idx = data["val_idx"]
        X_itr_t = X_tr_t[torch.from_numpy(itr_idx).to(device)]
        X_val_t = X_tr_t[torch.from_numpy(val_idx).to(device)]
        gid_itr_t = torch.from_numpy(data["gid_itr"].astype(np.int64)).to(device)
        off_itr_t = torch.from_numpy(data["off_itr_o1"].astype(np.float32)[:, None]).to(device)
        y_itr_t = y_tr_t[torch.from_numpy(itr_idx).to(device)]
        w_itr_t = w_tr_t[torch.from_numpy(itr_idx).to(device)]
        alpha_init_itr = data["alpha_init_itr"].astype(np.float32)

        off_val_o1 = data["off_val_o1"].astype(np.float64)
        y_val = data["y_val"].astype(np.float64)
        w_val = data["w_val"].astype(np.float64)
        gid_val = data["gid_val"].astype(np.int64)
        ng_val = int(data["ng_val"].item())

        hid_grid = [(256, 128), (512, 256), (1024, 512), (1536, 768), (2048, 1024)]
        wd_grid = [1e-4, 3e-4, 1e-3, 3e-3]
        max_ep = 35
        best_mlp = ((1024, 512), 1e-3, 14)
        best_q = -1e18

        def eval_cfg(hid: Tuple[int, int], wdv: float, ep_cap: int = max_ep) -> Tuple[float, int]:
            nonlocal best_q, best_mlp
            key = f"h{hid[0]}x{hid[1]}_wd{wdv}" if ep_cap == max_ep else f"h{hid[0]}x{hid[1]}_wd{wdv}_ep{ep_cap}"
            if key in inner_val_mlp:
                return inner_val_mlp[key]["val_qll"], inner_val_mlp[key]["best_epoch"]
            sd = seed_offset + hid[0] + int(round(-100 * np.log10(wdv)))
            res_c = train_one_mlp_gpu(
                device, X_itr_t, gid_itr_t, off_itr_t, y_itr_t, w_itr_t, alpha_init_itr,
                X_val_t, hidden=hid, wd=wdv, seed=sd, max_epochs=ep_cap, batch_size=batch_size,
                X_val_t=X_val_t, off_val_o1=off_val_o1, y_val=y_val, w_val=w_val, gid_val=gid_val, ng_val=ng_val,
                patience=5, early_stop_on_val=True,
            )
            qv = float(res_c["best_val_qll"])
            ep = int(res_c["best_epoch"])
            inner_val_mlp[key] = {"val_qll": round(qv, 2), "best_epoch": ep}
            if qv > best_q:
                best_q, best_mlp = qv, (hid, wdv, ep)
            return qv, ep

        for hid in hid_grid:
            for wdv in wd_grid:
                eval_cfg(hid, wdv)

        # Auto-extend boundaries if hit on any axis
        if best_mlp[0] == (2048, 1024):
            for wdv in wd_grid:
                eval_cfg((3072, 1536), wdv)
        elif best_mlp[0] == (256, 128):
            for wdv in wd_grid:
                eval_cfg((128, 64), wdv)
        if best_mlp[1] == 1e-4:
            eval_cfg(best_mlp[0], 3e-5)
            if best_mlp[1] == 3e-5:
                eval_cfg(best_mlp[0], 1e-5)
        elif best_mlp[1] == 3e-3:
            eval_cfg(best_mlp[0], 1e-2)
        if best_mlp[2] >= max_ep - 1:
            eval_cfg(best_mlp[0], best_mlp[1], ep_cap=55)

        chosen_hid, chosen_wd, chosen_ep = best_mlp[0], best_mlp[1], max(2, best_mlp[2])
    else:
        chosen_hid = tuple(int(v) for v in data["hidden"].tolist())
        chosen_wd = float(data["wd"].item())
        chosen_ep = int(data["epochs"].item())

    pred_tr_seeds, pred_te_seeds = [], []
    for sd in seeds:
        res_f = train_one_mlp_gpu(
            device, X_tr_t, gid_tr_t, off_tr_t, y_tr_t, w_tr_t, alpha_init_tr,
            X_te_t, hidden=chosen_hid, wd=chosen_wd, seed=seed_offset + sd,
            max_epochs=chosen_ep, batch_size=batch_size, early_stop_on_val=False,
        )
        pred_tr_seeds.append(res_f["pred_tr"])
        pred_te_seeds.append(res_f["pred_te"])

    np.savez(
        args.output,
        pred_tr_seeds=np.vstack(pred_tr_seeds),
        pred_te_seeds=np.vstack(pred_te_seeds),
    )
    meta = {
        "torch": torch.__version__,
        "cuda_available": bool(torch.cuda.is_available()),
        "device": torch.cuda.get_device_name(0) if torch.cuda.is_available() else "cpu",
        "tuned_mlp_cfg": {"hidden": list(chosen_hid), "wd": float(chosen_wd), "epochs": int(chosen_ep)},
        "inner_val_mlp": inner_val_mlp,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    Path(args.json).write_text(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
