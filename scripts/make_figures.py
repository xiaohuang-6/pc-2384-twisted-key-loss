"""Generate crisp publication-grade PNG figures from certified JSON results."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    DATA_DIR,
    REPO_ROOT,
    arb_delta_cmi,
    arb_g,
    arb_log2,
    arb_to_float,
    enforce_no_optimize,
)

import flint  # noqa: E402
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

FIG_DIR = REPO_ROOT / "figures"


def make_fig1() -> None:
    """Fig. 1: PC-2384 upper vs lower bounds on Delta K_D(iota) at d=8, comparing
    #12759 Winter zero-key bound, Theorem 2 full-rank linear bound (mu_*=0.1, 0.01),
    pure-shield bound (<= iota), and Theorem 1 BEC_p locking lower bound (k=64, theta=1/6)."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    log_iotas = np.linspace(-10, -0.5, 160)
    iotas = 10.0**log_iotas
    d = 8
    logd = arb_log2(flint.arb(d))
    ub_12759 = []
    ub_lin_m1 = []
    ub_lin_m2 = []
    ub_d2_m1 = []
    ub_pure = []
    lb_lock = []
    # Gap for k=64, theta=1/6 from Theorem 1
    t1 = json.loads((DATA_DIR / "results_t1.json").read_text())
    k64_row = next(r for r in t1["finite_k_table_theta_1_6"] if r["k"] == 64)
    gap_64 = float(k64_row["gap_k_minus_U"])
    for io in iotas:
        ia = flint.arb(float(io))
        di = arb_delta_cmi(ia)
        w = arb_to_float(flint.arb(2) * di * logd + flint.arb(2) * arb_g(di))
        ub_12759.append(min(w, math.log2(d)))
        ub_lin_m1.append(min(4.0 * float(io) / 0.1, math.log2(d)))
        ub_lin_m2.append(min(4.0 * float(io) / 0.01, math.log2(d)))
        d2v = 2.0 * math.log2(1.0 + 2.0 * (1.0 - 2.0 ** (-float(io))) / 0.1)
        ub_d2_m1.append(min(d2v, math.log2(d)))
        ub_pure.append(float(io))
        lb_lock.append(float(io) * gap_64)

    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=180)
    ax.loglog(iotas, ub_12759, lw=2.2, color="#1f77b4", label=r"Prior #12759 Thm. 3(2) ($K_D=0$, $d=8$): $O(\sqrt{\iota}\log d)$")
    ax.loglog(iotas, ub_lin_m2, lw=2.0, ls="--", color="#2ca02c", label=r"Thm. 2 ($K_D=0$, $\mu_*=10^{-2}$): $4\iota/\mu_*$")
    ax.loglog(iotas, ub_lin_m1, lw=2.0, ls="-.", color="#006400", label=r"Thm. 2 ($K_D=0$, $\mu_*=10^{-1}$): $4\iota/\mu_*$")
    ax.loglog(iotas, lb_lock, lw=2.2, color="#d62728", label=r"Thm. 1 LB ($\mathrm{BEC}_p$, $k=64$, $\theta=1/6$): $p(k-U)$")
    ax.loglog(iotas, ub_pure, lw=1.8, ls=":", color="#444444", label=r"Pure-shield UB (#12759 Thm. 4(1)): $\Delta K_D \leq \iota$")

    ax.set_xlabel(r"Conditional mutual information $\iota = I(a:BB'|A'')_\rho$ (bits)", fontsize=10)
    ax.set_ylabel(r"Secret-key loss $\Delta K_D(\rho)$ (bits)", fontsize=10)
    ax.set_title(r"PC-2384 Bounds: Full-Rank Linear Tightening & $\mathrm{BEC}_p$ Locking Separation", fontsize=11)
    ax.set_xlim(1e-10, 0.35)
    ax.set_ylim(1e-10, 30)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower right", fontsize=7.6, framealpha=0.92)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_pc2384_bounds.png", dpi=180)
    plt.close(fig)


def make_fig2() -> None:
    """Fig. 2: Theorem 3 continuous zero-key privacy-test ceiling bridging 1/M <-> 1/sqrt(M)
    at M = 1024 and M = 2^20 as agreement error eps = 1 - p_agree varies."""
    t3 = json.loads((DATA_DIR / "results_t3.json").read_text())
    from prove_theorem_3 import solve_q_max  # noqa: E402

    fig, ax = plt.subplots(figsize=(7.2, 4.6), dpi=180)
    for log2M, col in ((10, "#1f77b4"), (20, "#d62728")):
        M = flint.arb(2) ** log2M
        exps = np.linspace(-1.4 * log2M, -0.1 * log2M, 60)
        eps_vals = 2.0**exps
        q_ours = []
        q_12759 = []
        for ep in eps_vals:
            ea = flint.arb(float(ep))
            qm, _ = solve_q_max(M, ea)
            q_ours.append(arb_to_float(qm))
            q_12759.append(math.sqrt((1.0 - float(ep)) / (2.0**log2M)))
        ax.loglog(eps_vals, q_12759, lw=1.7, ls="--", color=col, alpha=0.75, label=rf"#12759 $\sqrt{{(1-\epsilon)/M}}$, $M=2^{{{log2M}}}$")
        q_min = [min(a, b) for a, b in zip(q_ours, q_12759)]
        ax.loglog(eps_vals, q_min, lw=2.3, color=col, label=rf"Thm. 3 ceiling (ours), $M=2^{{{log2M}}}$")

    # Mark exact crossover points from results_t3.json
    for row in t3["crossover_table"]:
        if row["log2M"] in (10, 20):
            ep_c = float(row["eps_star"])
            qc = math.sqrt((1.0 - ep_c) / (2.0 ** row["log2M"]))
            ax.plot([ep_c], [qc], marker="o", ms=6, color="black", zorder=5)

    ax.set_xlabel(r"Agreement error $\epsilon = 1 - \mathrm{Tr}[P_{\mathrm{agree}}\xi]$", fontsize=10)
    ax.set_ylabel(r"Zero-key privacy-test ceiling on $\mathrm{Tr}[\Pi_M\xi]$", fontsize=10)
    ax.set_title(r"Theorem 3: Smooth $1/M \leftrightarrow 1/\sqrt{M}$ Privacy-Test Ceiling ($K_D(\xi)=0$)", fontsize=11)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower right", fontsize=8.0, framealpha=0.92)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_ceiling_bridge.png", dpi=180)
    plt.close(fig)


def main() -> None:
    enforce_no_optimize()
    make_fig1()
    make_fig2()
    print("FIGURES PASS: fig1_pc2384_bounds.png, fig2_ceiling_bridge.png")


if __name__ == "__main__":
    main()
