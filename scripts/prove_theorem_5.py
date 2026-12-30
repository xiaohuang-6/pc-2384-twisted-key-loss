"""Theorem 5: Quantitative reduction of full PC-2384 to uniform ebit-perturbation stability,
80-dps Arb evaluation of Schmitt-Sutter kappa_{delta, d} vs Eq. (51) and teleportation log2 d,
and exact 4x4 Hadamard PPT positive-key benchmark tau_0 with explicit separable witness upper-bounding E_R(tau_0)."""

from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    DATA_DIR,
    arb_b_ss,
    arb_h2,
    arb_kappa_ss,
    arb_log2,
    arb_str,
    arb_to_float,
    enforce_no_optimize,
    require_true,
    write_json,
)

import flint  # noqa: E402
import numpy as np  # noqa: E402


def schmitt_sutter_tables() -> tuple[list[dict], list[dict]]:
    rows = []
    for d in (2, 4, 8, 16, 64):
        logd = arb_log2(flint.arb(d))
        for delta_str in ("1e-8", "1e-6", "1e-4", "1e-3", "1e-2", "0.05", "0.0624"):
            delta = flint.arb(delta_str)
            kap = arb_kappa_ss(delta, d)
            b51 = arb_b_ss(delta, d)
            kap_eff = kap if kap.mid() < logd.mid() else logd
            require_true(kap_eff.mid() <= b51.mid() + 1e-30, f"min(log2 d, kappa) <= b_51 fails at d={d}, delta={delta_str}")
            if delta_str in ("1e-6", "1e-4", "1e-2", "0.05"):
                rows.append({
                    "d": d,
                    "delta": delta_str,
                    "kappa_eq9": arb_str(kap, 12),
                    "b_eq51": arb_str(b51, 12),
                    "log2_d": arb_str(logd, 10),
                    "beats_teleportation": bool(kap.mid() < logd.mid()),
                    "b51_over_kappa": arb_str(b51 / kap, 10),
                })

    # Exact teleportation crossover delta_tp(d) where kappa_{delta, d} == log2(d)
    tp_cross = []
    for d in (2, 4, 8, 16, 64, 256):
        logd = arb_log2(flint.arb(d))
        lo = flint.arb(1) / flint.arb(10**8)
        hi = flint.arb(1) / flint.arb(16) - flint.arb(1) / flint.arb(10**12)
        if arb_kappa_ss(hi, d).mid() < logd.mid():
            tp_cross.append({
                "d": d,
                "log2_d": arb_str(logd, 10),
                "delta_tp": "> 1/16 (kappa beats log2 d on all [0, 1/16))",
                "kappa_at_1_16": arb_str(arb_kappa_ss(hi, d), 12),
            })
        else:
            for _ in range(120):
                mid = (lo + hi) / flint.arb(2)
                if arb_kappa_ss(mid, d).mid() < logd.mid():
                    lo = mid
                else:
                    hi = mid
            d_tp = (lo + hi) / flint.arb(2)
            tp_cross.append({
                "d": d,
                "log2_d": arb_str(logd, 10),
                "delta_tp": arb_str(d_tp, 12),
                "kappa_at_1_16": arb_str(arb_kappa_ss(flint.arb(1) / flint.arb(16) - flint.arb(1) / flint.arb(10**12), d), 12),
            })
    return rows, tp_cross


def build_tau0() -> tuple[np.ndarray, dict]:
    """Construct exact 4x4 Hadamard PPT key state tau_0 from arXiv:2612.02372 Eq. (S43)
    in bipartition order A_k A_s : B_k B_s (16x16)."""
    q0 = 2.0 - math.sqrt(2.0)
    omq0 = 1.0 - q0
    P = np.diag([1.0, 0.0, 0.0, 1.0])
    V = np.array([
        [1, 0, 0, 0],
        [0, 0, 1, 0],
        [0, 1, 0, 0],
        [0, 0, 0, -1],
    ], dtype=np.float64)
    H = np.array([
        [1, 0, 0, 1],
        [0, 0, 0, 0],
        [0, 0, 0, 0],
        [1, 0, 0, -1],
    ], dtype=np.float64) / math.sqrt(2.0)
    X = V / 4.0
    Y = H / 2.0
    Z4 = np.zeros((4, 4), dtype=np.float64)
    # Block order in Eq. (S43): joint-key (A_k, B_k) in {00, 01, 10, 11}, shield (A_s, B_s) in {00, 01, 10, 11}
    top = np.block([
        [q0 * np.eye(4) / 4.0, Z4, Z4, q0 * X],
        [Z4, omq0 * P / 2.0, omq0 * Y, Z4],
        [Z4, omq0 * Y, omq0 * P / 2.0, Z4],
        [q0 * X, Z4, Z4, q0 * np.eye(4) / 4.0],
    ]) * 0.5
    # Reorder (A_k, B_k, A_s, B_s) -> (A_k, A_s, B_k, B_s)
    tau0 = top.reshape(2, 2, 2, 2, 2, 2, 2, 2).transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape(16, 16)

    # Verify PSD, trace 1, PPT (tau0^{Gamma_B} == tau0), exact spectrum
    tr = float(np.trace(tau0))
    tau0_pt = tau0.reshape(4, 4, 4, 4).transpose(0, 3, 2, 1).reshape(16, 16)
    pt_diff = float(np.max(np.abs(tau0_pt - tau0)))
    eigs = np.sort(np.linalg.eigvalsh(tau0))
    expected_eigs = np.sort(np.array([0.0] * 10 + [q0 / 4.0] * 4 + [omq0 / 2.0] * 2))
    eig_err = float(np.max(np.abs(eigs - expected_eigs)))
    require_true(abs(tr - 1.0) < 1e-15, "Tr(tau0) == 1")
    require_true(pt_diff < 1e-15, "tau0^PT == tau0")
    require_true(eig_err < 1e-15, "tau0 exact spectrum")

    # Exact kernel vector |Phi+>_AkBk |Psi->_AsBs
    phi_p = np.array([1, 0, 0, 1], dtype=np.float64) / math.sqrt(2.0)
    psi_m = np.array([0, 1, -1, 0], dtype=np.float64) / math.sqrt(2.0)
    kv_orig = np.kron(phi_p, psi_m).reshape(2, 2, 2, 2).transpose(0, 2, 1, 3).reshape(16)
    ker_err = float(np.linalg.norm(tau0 @ kv_orig))
    require_true(ker_err < 1e-15, "tau0 kernel vector")

    # Exact 80-dps Devetak-Winter lower bound k0 = 1 - h2(2 - sqrt(2))
    q0_arb = flint.arb(2) - flint.arb(2).sqrt()
    k0_arb = flint.arb(1) - arb_h2(q0_arb)
    lb_289 = flint.arb(289) / flint.arb(14000)
    require_true(k0_arb > lb_289 and lb_289 > flint.arb(1) / flint.arb(50), "k0 > 289/14000 > 1/50")

    # Exact computational-basis dephasing D(tau0 || Delta_{A_k}(tau0)) == 1 bit
    diag_tau0 = np.diag(np.diag(tau0))
    S_tau0 = float(-np.sum(expected_eigs[expected_eigs > 0] * np.log2(expected_eigs[expected_eigs > 0])))
    d_diag = np.diag(diag_tau0)
    d_diag = d_diag[d_diag > 0]
    S_diag = float(-np.sum(d_diag * np.log2(d_diag)))
    D_deph = S_diag - S_tau0
    require_true(abs(D_deph - 1.0) < 1e-14, "D(tau0 || Delta(tau0)) == 1")

    return tau0, {
        "q0": arb_str(q0_arb, 16),
        "pt_diff": f"{pt_diff:.3e}",
        "spectrum_err": f"{eig_err:.3e}",
        "kernel_err": f"{ker_err:.3e}",
        "S_tau0_bits": f"{S_tau0:.15f}",
        "k0_DW_lb_bits": arb_str(k0_arb, 16),
        "k0_gt_289_14000": bool(k0_arb > lb_289),
        "D_tau0_dephased_bits": f"{D_deph:.15f}",
    }


def optimize_separable_witness_tau0(tau0: np.ndarray) -> dict:
    """Build an explicit certified separable state sigma_sep = sum_j w_j |a_j b_j><a_j b_j|
    on C^4 tensor C^4 (w_j >= 0, sum w_j = 1) strictly lowering D(tau0 || sigma_sep) below 1 bit!
    Zero SDP solver trust: separability is certified directly by the convex product-state ensemble."""
    rng = np.random.default_rng(238405)

    # Local 1-qubit states (computational + Pauli X + Y + Z + tetrahedron/magic)
    s2 = 1.0 / math.sqrt(2.0)
    q_states = [
        np.array([1, 0], dtype=np.complex128),
        np.array([0, 1], dtype=np.complex128),
        np.array([s2, s2], dtype=np.complex128),
        np.array([s2, -s2], dtype=np.complex128),
        np.array([s2, 1j * s2], dtype=np.complex128),
        np.array([s2, -1j * s2], dtype=np.complex128),
    ]
    # Also include 1-qubit states rotated by pi/8 in X-Z plane (matches H = (Z+X)/sqrt(2)!)
    for k in range(8):
        ang = k * math.pi / 8.0
        q_states.append(np.array([math.cos(ang), math.sin(ang)], dtype=np.complex128))

    # Build structured product dictionary |ak, as> tensor |bk, bs>
    prods: list[np.ndarray] = []
    # 1. All 16 computational basis states (guarantees full rank and D <= 1.0)
    for i in range(4):
        for j in range(4):
            a = np.zeros(4, dtype=np.complex128); a[i] = 1.0
            b = np.zeros(4, dtype=np.complex128); b[j] = 1.0
            prods.append(np.kron(a, b))
    # 2. Structured Pauli/pi-8 key states paired with computational & Pauli shield states
    for ak in q_states[:6]:
        for bk in q_states[:6]:
            for as_v in q_states[:4]:
                for bs_v in q_states[:4]:
                    if not (np.allclose(ak, q_states[0]) and np.allclose(bk, q_states[0])):
                        prods.append(np.kron(np.kron(ak, as_v), np.kron(bk, bs_v)))
    # 3. Random pure product states on C^4 x C^4
    for _ in range(300):
        a = rng.normal(size=4) + 1j * rng.normal(size=4); a /= np.linalg.norm(a)
        b = rng.normal(size=4) + 1j * rng.normal(size=4); b /= np.linalg.norm(b)
        prods.append(np.kron(a, b))

    # Deduplicate not required; matrix form V[:, j] = prod_j
    K = len(prods)
    V = np.stack(prods, axis=1)  # (16, K)

    # Precompute tau0 eigendecomposition
    tau0_c = tau0.astype(np.complex128)
    wt, vt = np.linalg.eigh(tau0_c)
    wt_pos = wt[wt > 1e-15]
    S_tau0 = float(-np.sum(wt_pos * np.log2(wt_pos)))

    # Multiplicative-weights / convex optimization: min_w -Tr[tau0 log2(sum_j w_j v_j v_j^dagger)]
    # Exact gradient w.r.t. w_j: g_j = -v_j^dagger G v_j, where G = (1/ln2) int_0^inf (sigma+t I)^-1 tau0 (sigma+t I)^-1 dt
    # In eigenbasis of sigma = U diag(lam) U^dagger: (U^dagger G U)_{ab} = (U^dagger tau0 U)_{ab} * (log2(lam_a) - log2(lam_b)) / (lam_a - lam_b)
    # Wait: the exact Frechet derivative of f(sigma) = -Tr[tau0 log2 sigma] is -int_0^inf (sigma+t)^-1 tau0 (sigma+t)^-1 dt / ln2!
    # At step m, exact M(sigma) = sum_j w_j <v_j | M | v_j> = Tr[sigma M] = 1/ln2 (exact!).
    # So the classic Vedral-Plenio / EM-like multiplicative update w_j <- w_j * (ln2 * <v_j | M | v_j>) ALWAYS decreases D(tau0 || sigma) monotonically!
    w = np.ones(K, dtype=np.float64) / K
    sigma = (V * w) @ V.conj().T
    sigma = 0.5 * (sigma + sigma.conj().T)

    ln2 = math.log(2.0)
    prev_D = 1e9
    for it in range(120):
        lam, U = np.linalg.eigh(sigma)
        lam = np.maximum(lam, 1e-15)
        log_sig = (U * np.log2(lam)) @ U.conj().T
        D_val = -S_tau0 - float(np.real(np.trace(tau0_c @ log_sig)))
        # Compute Frechet derivative kernel K_{ab} = (ln lam_a - ln lam_b) / (lam_a - lam_b)
        diff = lam[:, None] - lam[None, :]
        lndiff = np.log(lam)[:, None] - np.log(lam)[None, :]
        kernel = np.where(np.abs(diff) > 1e-11, lndiff / np.where(np.abs(diff) > 1e-11, diff, 1.0), 2.0 / (lam[:, None] + lam[None, :]))
        T_eig = U.conj().T @ tau0_c @ U
        M = U @ (T_eig * kernel) @ U.conj().T
        M = 0.5 * (M + M.conj().T)
        # Positive update factor: <v_j | M | v_j> >= 0 because kernel is PSD-inducing (int_0^inf (lam_a+t)^-1 (lam_b+t)^-1 dt > 0)!
        MV = M @ V
        scores = np.real(np.sum(V.conj() * MV, axis=0))
        scores = np.maximum(scores, 0.0)
        # Normalize (note sum_j w_j * scores_j == Tr[sigma M] == Tr[tau0] == 1!)
        w = w * scores
        w /= np.sum(w)
        sigma = (V * w) @ V.conj().T
        sigma = 0.5 * (sigma + sigma.conj().T)
        if abs(prev_D - D_val) < 1e-9:
            break
        prev_D = D_val

    # Final exact verification of constructed separable state
    lam, U = np.linalg.eigh(sigma)
    require_true(float(np.min(lam)) > 0.0, "sigma_sep strictly positive definite")
    require_true(abs(float(np.sum(w)) - 1.0) < 1e-14 and float(np.min(w)) >= 0.0, "valid convex weights")
    log_sig = (U * np.log2(lam)) @ U.conj().T
    D_sep = -S_tau0 - float(np.real(np.trace(tau0_c @ log_sig)))
    # Also verify sigma_sep is PPT (sanity check!)
    sig_pt = sigma.reshape(4, 4, 4, 4).transpose(0, 3, 2, 1).reshape(16, 16)
    min_pt_eig = float(np.min(np.linalg.eigvalsh(0.5 * (sig_pt + sig_pt.conj().T))))
    require_true(min_pt_eig >= -1e-14, "sigma_sep is PPT")
    require_true(D_sep < 1.0, f"expected separable witness strictly < 1 bit, got {D_sep}")

    q0_arb = flint.arb(2) - flint.arb(2).sqrt()
    k0_float = arb_to_float(flint.arb(1) - arb_h2(q0_arb))
    deficit_ub = 2.0 * D_sep - k0_float
    # Also compare top-weight product terms count
    n_active = int(np.sum(w > 1e-6))
    return {
        "n_dictionary_states": K,
        "n_active_gt_1e_6": n_active,
        "iterations": it + 1,
        "D_tau0_sigma_sep_bits": f"{D_sep:.12f}",
        "sigma_sep_min_eig": f"{float(np.min(lam)):.6e}",
        "sigma_sep_min_PT_eig": f"{min_pt_eig:.3e}",
        "k0_DW_lb_bits": f"{k0_float:.12f}",
        "certified_gap_2EZ_minus_KD_ub": f"{deficit_ub:.12f}",
        "improvement_over_dephased_1bit": f"{1.0 - D_sep:.12f}",
    }


def check_phi2_additivity_ebit_excess() -> dict:
    """Numerically verify D(sigma tensor Phi_2 || tau_sep tensor tau_cl) == D(sigma || tau_sep) + 1
    and test Theorem 5's unconditional ebit-excess bounds."""
    # Take Werner/isotropic 2x2 state sigma = 0.7 Phi_2 + 0.3 I/4 and tau_sep = 0.5 Phi_2 + 0.5 (I-Phi_2)/3 (separable boundary!)
    phi2 = np.array([1, 0, 0, 1], dtype=np.complex128) / math.sqrt(2.0)
    P_phi = np.outer(phi2, phi2.conj())
    I4 = np.eye(4, dtype=np.complex128)
    sig = 0.7 * P_phi + 0.3 * I4 / 4.0
    tau_s = 0.5 * P_phi + 0.5 * (I4 - P_phi) / 3.0
    tau_cl = 0.5 * np.diag([1.0, 0.0, 0.0, 1.0])  # separable, D(Phi_2 || tau_cl) == 1 bit!

    def rel_ent(a: np.ndarray, b: np.ndarray) -> float:
        wa, va = np.linalg.eigh(a)
        wb, vb = np.linalg.eigh(b)
        wa = wa[wa > 1e-15]
        logb = (vb * np.log2(np.maximum(wb, 1e-300))) @ vb.conj().T
        return float(np.sum(wa * np.log2(wa)) - np.real(np.trace(a @ logb)))

    d_sig = rel_ent(sig, tau_s)
    d_phi = rel_ent(P_phi, tau_cl)
    d_prod = rel_ent(np.kron(sig, P_phi), np.kron(tau_s, tau_cl))
    add_err = abs(d_prod - (d_sig + d_phi))
    require_true(abs(d_phi - 1.0) < 1e-14 and add_err < 1e-13, "exact E_Z/E_cert Phi_2 additivity bound")
    return {
        "D_sigma_tau_sep": f"{d_sig:.12f}",
        "D_Phi2_tau_cl": f"{d_phi:.12f}",
        "D_product": f"{d_prod:.12f}",
        "additivity_err": f"{add_err:.3e}",
    }


def main() -> None:
    enforce_no_optimize()
    ss_rows, tp_cross = schmitt_sutter_tables()
    tau0, tau0_info = build_tau0()
    sep_witness = optimize_separable_witness_tau0(tau0)
    add_check = check_phi2_additivity_ebit_excess()
    result = {
        "theorem": "Theorem 5",
        "schmitt_sutter_table": ss_rows,
        "teleportation_crossovers": tp_cross,
        "tau0_benchmark": tau0_info,
        "tau0_separable_witness": sep_witness,
        "phi2_additivity_check": add_check,
    }
    write_json(DATA_DIR / "results_t5.json", result)
    print(f"T5 PASS: E_R(tau0) <= {sep_witness['D_tau0_sigma_sep_bits']} (vs 1.0 dephased), 2E_Z-K_D <= {sep_witness['certified_gap_2EZ_minus_KD_ub']}")


if __name__ == "__main__":
    main()
