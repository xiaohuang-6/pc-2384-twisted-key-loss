"""Theorem 2: Parameter-free twirled-Petz linear-in-CMI O(iota / mu_*) bound under
full-rank marginals rho_{aA''} > 0 and rho_{A''BB'} > 0 (rho_{aA''BB'} itself need not
have full rank), sharp ||Delta||_2^2 <= 2 delta^2 non-commuting D_2 inequality,
star-shaped mixture envelope, and explicit rank-deficient twisted-state witness."""

from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    DATA_DIR,
    arb_delta_cmi,
    arb_g,
    arb_log2,
    arb_str,
    arb_to_float,
    enforce_no_optimize,
    require_true,
    write_json,
)

import flint  # noqa: E402
import numpy as np  # noqa: E402
from scipy.linalg import sqrtm  # noqa: E402


def ptrace(rho: np.ndarray, dims: tuple[int, ...], keep: tuple[int, ...]) -> np.ndarray:
    """Partial trace keeping axes in `keep` (0-indexed)."""
    n = len(dims)
    drop = [i for i in range(n) if i not in keep]
    arr = rho.reshape(dims + dims)
    # Trace out dropped axes from highest to lowest
    for ax in sorted(drop, reverse=True):
        cur_n = arr.ndim // 2
        arr = np.trace(arr, axis1=ax, axis2=ax + cur_n)
    out_dim = int(np.prod([dims[i] for i in keep]))
    return arr.reshape(out_dim, out_dim)


def vne_bits(rho: np.ndarray) -> float:
    eigs = np.linalg.eigvalsh((rho + rho.conj().T) * 0.5)
    eigs = eigs[eigs > 1e-15]
    return float(-np.sum(eigs * np.log2(eigs)))


def mat_pow_herm(M: np.ndarray, power: complex) -> np.ndarray:
    """Complex matrix power of strictly positive Hermitian matrix."""
    w, v = np.linalg.eigh((M + M.conj().T) * 0.5)
    if np.min(w) <= 0:
        raise ValueError("Matrix must be strictly positive definite")
    return (v * (w**power)) @ v.conj().T


def twirled_petz_recover(
    rho_aAB: np.ndarray, da: int, dA: int, dB: int, n_quad: int = 81, t_max: float = 8.0
) -> np.ndarray:
    """Numerically evaluate JRSWW (arXiv:1509.07127, Thm. 2.1) twirled Petz map
    tilde_R(rho_{A''BB'}) = int beta_0(t) R^{t/2}_{sigma, Tr_a}(rho_{A''BB'}) dt
    where sigma = rho_{aA''} tensor (I_{BB'}/d_{BB'})."""
    rho_aA = ptrace(rho_aAB, (da, dA, dB), (0, 1))
    rho_A = ptrace(rho_aAB, (da, dA, dB), (1,))
    rho_AB = ptrace(rho_aAB, (da, dA, dB), (1, 2))

    # Trapezoidal quadrature on [-t_max, t_max] (exponentially accurate for beta_0 ~ exp(-pi|t|))
    ts = np.linspace(-t_max, t_max, n_quad)
    dt = ts[1] - ts[0]
    weights = (math.pi / 2.0) / (np.cosh(math.pi * ts) + 1.0) * dt
    weights /= np.sum(weights)

    Ia = np.eye(da, dtype=np.complex128)
    IB = np.eye(dB, dtype=np.complex128)
    out = np.zeros_like(rho_aAB, dtype=np.complex128)
    for t, w in zip(ts, weights):
        s = t / 2.0
        # R^s(X) = sigma^{(1-2is)/2} (I_a tensor rho_A^{-(1-2is)/2} X rho_A^{-(1+2is)/2}) sigma^{(1+2is)/2}
        # Note I_{BB'}/d_{BB'} cancels identically between sigma and N(sigma)!
        L_aA = mat_pow_herm(rho_aA, 0.5 - 1j * s)
        R_aA = L_aA.conj().T
        L_A = mat_pow_herm(rho_A, -0.5 + 1j * s)
        R_A = L_A.conj().T
        mid = np.kron(Ia, np.kron(L_A, IB) @ rho_AB @ np.kron(R_A, IB))
        K_L = np.kron(L_aA, IB)
        K_R = np.kron(R_aA, IB)
        out += w * (K_L @ mid @ K_R)
    out = 0.5 * (out + out.conj().T)
    return out


def root_fidelity(rho: np.ndarray, sig: np.ndarray) -> float:
    sr = sqrtm(0.5 * (rho + rho.conj().T))
    M = sr @ (0.5 * (sig + sig.conj().T)) @ sr
    M = 0.5 * (M + M.conj().T)
    w = np.linalg.eigvalsh(M)
    w = np.maximum(w, 0.0)
    return float(np.sum(np.sqrt(w)))


def rel_ent_bits(rho: np.ndarray, sig: np.ndarray) -> float:
    wr, vr = np.linalg.eigh(0.5 * (rho + rho.conj().T))
    ws, vs = np.linalg.eigh(0.5 * (sig + sig.conj().T))
    log_sig = (vs * np.log2(np.maximum(ws, 1e-300))) @ vs.conj().T
    wr_pos = wr[wr > 1e-15]
    return float(np.sum(wr_pos * np.log2(wr_pos)) - np.real(np.trace(rho @ log_sig)))


def d2_bits(rho: np.ndarray, sig: np.ndarray) -> float:
    ws, vs = np.linalg.eigh(0.5 * (sig + sig.conj().T))
    inv_sig = (vs * (1.0 / ws)) @ vs.conj().T
    val = float(np.real(np.trace((rho @ rho) @ inv_sig)))
    return math.log2(max(val, 1.0))


def test_random_full_rank_states() -> dict:
    rng = np.random.default_rng(238402)
    configs = [(2, 2, 2, 15), (2, 2, 3, 15)]
    max_d_minus_d2 = -1e9
    max_norm2_ratio = 0.0
    max_rec_violation = -1e9
    max_lin_violation = -1e9
    min_mu_ratio = 1e9
    max_tr_err = 0.0
    n_tested = 0
    max_star_violation = -1e9
    samples = []

    for da, dA, dB, count in configs:
        dim = da * dA * dB
        for idx in range(count):
            # Mix random state with white noise to span various condition numbers / mu_*
            eps = float(10.0 ** rng.uniform(-1.5, -0.2))
            G = rng.normal(size=(dim, dim)) + 1j * rng.normal(size=(dim, dim))
            rho0 = G @ G.conj().T
            rho0 /= np.trace(rho0)
            rho = (1.0 - eps) * rho0 + eps * np.eye(dim, dtype=np.complex128) / dim
            # On half the trials, bias toward nearly-Markov product state (rho_a tensor rho_AB)
            if idx % 2 == 0:
                eta = float(10.0 ** rng.uniform(-2.5, -0.5))
                Ga = rng.normal(size=(da, da)) + 1j * rng.normal(size=(da, da))
                ra = Ga @ Ga.conj().T
                ra /= np.trace(ra)
                rab = ptrace(rho, (da, dA, dB), (1, 2))
                rho = (1.0 - eta) * np.kron(ra, rab) + eta * rho

            rho_aA = ptrace(rho, (da, dA, dB), (0, 1))
            rho_A = ptrace(rho, (da, dA, dB), (1,))
            rho_AB = ptrace(rho, (da, dA, dB), (1, 2))
            iota = vne_bits(rho_aA) + vne_bits(rho_AB) - vne_bits(rho) - vne_bits(rho_A)
            iota = max(iota, 0.0)

            rho_tilde = twirled_petz_recover(rho, da, dA, dB)
            tr_err = abs(float(np.real(np.trace(rho_tilde))) - 1.0)
            max_tr_err = max(max_tr_err, tr_err)

            lam_min_tilde = float(np.min(np.linalg.eigvalsh(rho_tilde)))
            mu_star = (
                float(np.min(np.linalg.eigvalsh(rho_AB)))
                * float(np.min(np.linalg.eigvalsh(rho_aA)))
                / float(np.max(np.linalg.eigvalsh(rho_A)))
            )
            require_true(lam_min_tilde >= mu_star - 1e-12, f"mu_* bound violated: {lam_min_tilde} < {mu_star}")
            min_mu_ratio = min(min_mu_ratio, lam_min_tilde / mu_star)

            F = root_fidelity(rho, rho_tilde)
            neg2logF = -2.0 * math.log2(min(max(F, 1e-300), 1.0))
            max_rec_violation = max(max_rec_violation, neg2logF - iota)
            require_true(neg2logF <= iota + 1e-9, f"JRSWW bound violated: {neg2logF} > {iota}")

            Delta = rho - rho_tilde
            evals_D = np.linalg.eigvalsh(0.5 * (Delta + Delta.conj().T))
            delta = 0.5 * float(np.sum(np.abs(evals_D)))
            norm2_sq = float(np.sum(evals_D**2))
            if delta > 1e-14:
                max_norm2_ratio = max(max_norm2_ratio, norm2_sq / (2.0 * delta**2))
                require_true(norm2_sq <= 2.0 * delta**2 + 1e-14, "||Delta||_2^2 <= 2 delta^2")

            D_val = rel_ent_bits(rho, rho_tilde)
            D2_val = d2_bits(rho, rho_tilde)
            # Check exact identity Tr[rho^2 sig^-1] = 1 + Tr[Delta^2 sig^-1]
            ws, vs = np.linalg.eigh(rho_tilde)
            inv_rt = (vs * (1.0 / ws)) @ vs.conj().T
            chi2_val = float(np.real(np.trace((Delta @ Delta) @ inv_rt)))
            require_true(abs((2.0**D2_val) - (1.0 + chi2_val)) < 1e-8 * (1.0 + chi2_val), "D2 == log2(1+Tr[Delta^2 sig^-1])")

            max_d_minus_d2 = max(max_d_minus_d2, D_val - D2_val)
            require_true(D_val <= D2_val + 1e-9, f"D <= D2 violated: {D_val} > {D2_val}")

            d_min = min(da * dA, dB)
            ub_d2_exact = 2.0 * math.log2(1.0 + 2.0 * (1.0 - 2.0**(-iota)) / mu_star)
            ub_lin = 4.0 * iota / mu_star
            require_true(2.0 * D_val <= ub_d2_exact + 1e-8, "2 D <= 2 log2(1 + 2(1-2^-iota)/mu_*)")
            require_true(ub_d2_exact <= ub_lin + 1e-10, "log2 bound <= 4 iota / mu_*")
            max_lin_violation = max(max_lin_violation, 2.0 * D_val - ub_lin)

            # Star-shaped mixture operator check: rho >= (1 - min(1, delta/mu_*)) rho_tilde
            p_mix = min(1.0, delta / mu_star)
            if 1e-12 < p_mix < 1.0:
                gamma_un = (rho - (1.0 - p_mix) * rho_tilde) / p_mix
                min_eig_gamma = float(np.min(np.linalg.eigvalsh(0.5 * (gamma_un + gamma_un.conj().T))))
                max_star_violation = max(max_star_violation, -min_eig_gamma)
                require_true(min_eig_gamma >= -1e-10, f"star-shaped gamma not PSD: {min_eig_gamma}")

            if idx == 0 and (da, dA, dB) == (2, 2, 2):
                samples.append({
                    "iota": f"{iota:.8e}",
                    "delta": f"{delta:.8e}",
                    "mu_star": f"{mu_star:.8e}",
                    "lam_min_tilde": f"{lam_min_tilde:.8e}",
                    "two_D_val": f"{2.0 * D_val:.8e}",
                    "ub_lin_4_iota_over_mu": f"{ub_lin:.8e}",
                    "d_min": d_min,
                })
            n_tested += 1

    # Sharpness check of ||Delta||_2^2 <= 2 delta^2 on rank-2 Delta = diag(0.1, -0.1)
    d_sharp = 0.1
    D_sharp = np.diag([d_sharp, -d_sharp])
    sharp_ratio = float(np.sum(D_sharp**2)) / (2.0 * d_sharp**2)
    require_true(abs(sharp_ratio - 1.0) < 1e-15, "sharpness ratio == 1.0")

    return {
        "n_states_tested": n_tested,
        "max_trace_err": f"{max_tr_err:.3e}",
        "min_lam_min_over_mu_star": f"{min_mu_ratio:.6f}",
        "max_jrsww_violation": f"{max_rec_violation:.3e}",
        "max_D_minus_D2": f"{max_d_minus_d2:.3e}",
        "max_norm2_sq_over_2delta_sq": f"{max_norm2_ratio:.6f}",
        "rank2_sharpness_ratio": f"{sharp_ratio:.12f}",
        "max_2D_minus_4iota_over_mu": f"{max_lin_violation:.3e}",
        "max_star_gamma_neg_eig": f"{max_star_violation:.3e}",
        "samples": samples,
    }


def arb_compare_bounds() -> tuple[list[dict], list[dict]]:
    """80-dps Arb comparison of our linear/D2/star bounds vs #12759 Winter zero-key bound."""
    comp_rows = []
    for d in (4, 8, 16, 64):
        for mu_exp in (-1, -2, -3):
            mu = flint.arb(10) ** mu_exp
            for iota_exp in (-12, -10, -8, -6, -4, -2):
                iota = flint.arb(10) ** iota_exp
                del_i = arb_delta_cmi(iota)
                ub_12759 = flint.arb(2) * del_i * arb_log2(flint.arb(d)) + flint.arb(2) * arb_g(del_i)
                ub_12759 = min(ub_12759, arb_log2(flint.arb(d))) if ub_12759.mid() > arb_log2(flint.arb(d)).mid() else ub_12759
                ub_d2 = flint.arb(2) * arb_log2(flint.arb(1) + flint.arb(2) * (flint.arb(1) - (-flint.arb(2).log() * iota).exp()) / mu)
                ub_lin = flint.arb(4) * iota / mu
                del_fr = (flint.arb(1) - (-flint.arb(2).log() * iota).exp()).sqrt()
                p_star = del_fr / mu
                if p_star.mid() > flint.arb(1).mid():
                    p_star = flint.arb(1)
                ub_star = flint.arb(2) * p_star * arb_log2(flint.arb(d))
                ratio_12759_over_lin = ub_12759 / ub_lin
                if d in (8, 64) and mu_exp in (-1, -2) and iota_exp in (-10, -8, -6, -4):
                    comp_rows.append({
                        "d": d,
                        "mu_star": f"1e{mu_exp}",
                        "iota": f"1e{iota_exp}",
                        "ub_12759_winter": arb_str(ub_12759, 10),
                        "ub_d2_petz": arb_str(ub_d2, 10),
                        "ub_lin_4iota_mu": arb_str(ub_lin, 10),
                        "ub_star_mix": arb_str(ub_star, 10),
                        "speedup_12759_over_lin": arb_str(ratio_12759_over_lin, 10),
                    })

    # Exact crossover iota_c(mu_*, d) where ub_lin == ub_12759 (using Arb bisection on log10(iota) in [-30, 0])
    crossovers = []
    for d in (4, 8, 16, 64):
        logd = arb_log2(flint.arb(d))
        for mu_exp in (-1, -2, -3, -4):
            mu = flint.arb(10) ** mu_exp
            lo = flint.arb(-30)
            hi = flint.arb(-1)
            for _ in range(120):
                mid = (lo + hi) / flint.arb(2)
                iota = flint.arb(10) ** mid
                del_i = arb_delta_cmi(iota)
                f = (flint.arb(4) * iota / mu) - (flint.arb(2) * del_i * logd + flint.arb(2) * arb_g(del_i))
                if f.mid() < 0:
                    lo = mid
                else:
                    hi = mid
            iota_c = flint.arb(10) ** ((lo + hi) / flint.arb(2))
            crossovers.append({
                "d": d,
                "mu_star": f"1e{mu_exp}",
                "iota_crossover": arb_str(iota_c, 12),
                "log10_iota_crossover": arb_str((lo + hi) / flint.arb(2), 10),
            })
    return comp_rows, crossovers


def negative_control_rank_deficient() -> dict:
    """Confirm mu_* = 0 on a rank-deficient state (so linear bound explicitly gives +inf, no false claim)."""
    # Pure Bell state tensored with |0><0|_a: mu_* = 0
    rho = np.zeros((8, 8), dtype=np.complex128)
    phi = np.array([1, 0, 0, 1], dtype=np.complex128) / math.sqrt(2.0)
    ket0 = np.array([1, 0], dtype=np.complex128)
    psi = np.kron(ket0, phi)
    rho = np.outer(psi, psi.conj())
    rho_AB = ptrace(rho, (2, 2, 2), (1, 2))
    rho_aA = ptrace(rho, (2, 2, 2), (0, 1))
    rho_A = ptrace(rho, (2, 2, 2), (1,))
    mu_star = max(0.0, float(np.min(np.linalg.eigvalsh(rho_AB)))) * max(0.0, float(np.min(np.linalg.eigvalsh(rho_aA)))) / float(np.max(np.linalg.eigvalsh(rho_A)))
    require_true(mu_star < 1e-15, "rank-deficient control must have mu_* = 0")
    return {"mu_star": f"{mu_star:.3e}", "linear_bound_applies": False}


def test_rank_deficient_twisted_witness() -> list[dict]:
    """Explicit rank-deficient non-Schmidt Pauli-twisted family rho^(q)_{aAB} with
    d_A = d_B = d_a = 2, d_{B'} = 1 (d_A*d_B = 4 > 1), rank(rho) = 2 < 8,
    full-rank marginals rho_{aA} > 0 and rho_{AB} = diag(1-q, q) x I_2/2 > 0
    (hence K_D(A:B) = 0 unconditionally), non-commuting [rho_{aA}, I_a x rho_A] != 0
    for q in (0, 1/2), and exact verification of Theorem 2 and the rank-deficit bound
    (D - r) * mu_* <= delta_rec <= sqrt(1 - 2^-iota)."""
    ket0 = np.array([1.0, 0.0], dtype=np.complex128)
    ket1 = np.array([0.0, 1.0], dtype=np.complex128)
    ketp = (ket0 + ket1) / math.sqrt(2.0)
    ketm = (ket0 - ket1) / math.sqrt(2.0)
    I2 = np.eye(2, dtype=np.complex128)
    X2 = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
    Z2 = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
    Y2 = np.array([[0.0, -1j], [1j, 0.0]], dtype=np.complex128)
    # Build controlled unitary U on (a, A, B) controlled in {|0>,|1>}_A x {|+>,|->}_B
    basis_AB = [
        (np.kron(ket0, ketp), I2),
        (np.kron(ket0, ketm), X2),
        (np.kron(ket1, ketp), Z2),
        (np.kron(ket1, ketm), Y2),
    ]
    U_aAB = np.zeros((8, 8), dtype=np.complex128)
    for vec_AB, P_a in basis_AB:
        U_aAB += np.kron(P_a, np.outer(vec_AB, vec_AB.conj()))
    require_true(float(np.max(np.abs(U_aAB @ U_aAB.conj().T - np.eye(8)))) < 1e-14, "U_aAB unitary")

    rows = []
    for q in (0.5, 0.3):
        phi_q = math.sqrt(1.0 - q) * np.kron(ket0, ket0) + math.sqrt(q) * np.kron(ket1, ket1)
        rho_in = np.kron(0.5 * I2, np.outer(phi_q, phi_q.conj()))
        rho = U_aAB @ rho_in @ U_aAB.conj().T
        rho = 0.5 * (rho + rho.conj().T)

        eigs_rho = np.linalg.eigvalsh(rho)
        rank_rho = int(np.sum(eigs_rho > 1e-12))
        require_true(rank_rho == 2 and float(np.min(eigs_rho)) < 1e-14, "rho^(q) strictly rank-deficient (rank 2 < 8)")

        rho_aA = ptrace(rho, (2, 2, 2), (0, 1))
        rho_A = ptrace(rho, (2, 2, 2), (1,))
        rho_B = ptrace(rho, (2, 2, 2), (2,))
        rho_AB = ptrace(rho, (2, 2, 2), (1, 2))

        # Verify exact product form rho_{AB} = diag(1-q, q) x I_2/2 => K_D(A:B) = 0
        rho_AB_expected = np.kron(np.diag([1.0 - q, q]), 0.5 * I2)
        prod_err = float(np.sum(np.abs(np.linalg.eigvalsh(rho_AB - rho_AB_expected))))
        require_true(prod_err < 1e-14, "rho_AB exact product diag(1-q,q) x I_2/2")
        prod_self_err = float(np.sum(np.abs(np.linalg.eigvalsh(rho_AB - np.kron(rho_A, rho_B)))))
        require_true(prod_self_err < 1e-14, "rho_AB == rho_A x rho_B")

        # Verify closed-form eigenvalues of rho_{aA} and mu_*(q)
        lam_aA_min = float(np.min(np.linalg.eigvalsh(rho_aA)))
        lam_aA_exact = 0.25 * (1.0 - math.sqrt(1.0 - 2.0 * q * (1.0 - q)))
        require_true(abs(lam_aA_min - lam_aA_exact) < 1e-14, "closed-form lam_min(rho_aA)")
        lam_AB_min = float(np.min(np.linalg.eigvalsh(rho_AB)))
        lam_A_max = float(np.max(np.linalg.eigvalsh(rho_A)))
        mu_star = lam_AB_min * lam_aA_min / lam_A_max
        mu_exact = q * (1.0 - math.sqrt(1.0 - 2.0 * q * (1.0 - q))) / (8.0 * (1.0 - q))
        require_true(abs(mu_star - mu_exact) < 1e-14 and mu_star > 0.0, "closed-form mu_*(q) > 0")

        comm_norm = float(np.linalg.norm(rho_aA @ np.kron(I2, rho_A) - np.kron(I2, rho_A) @ rho_aA))
        if q < 0.49:
            require_true(comm_norm > 1e-3, "non-commuting [rho_aA, I_a x rho_A] != 0 at q=0.3")

        iota = max(vne_bits(rho_aA) + vne_bits(rho_AB) - vne_bits(rho) - vne_bits(rho_A), 0.0)
        ic_B_aA = vne_bits(rho_aA) - vne_bits(rho)
        rho_tilde = twirled_petz_recover(rho, 2, 2, 2)
        tr_err = abs(float(np.real(np.trace(rho_tilde))) - 1.0)
        require_true(tr_err < 1e-12, "twisted witness trace(rho_tilde) == 1")
        lam_min_tilde = float(np.min(np.linalg.eigvalsh(rho_tilde)))
        require_true(lam_min_tilde >= mu_star - 1e-12, "twisted witness lam_min(rho_tilde) >= mu_*")

        F = root_fidelity(rho, rho_tilde)
        neg2logF = -2.0 * math.log2(min(max(F, 1e-300), 1.0))
        require_true(neg2logF <= iota + 1e-9, "twisted witness JRSWW bound")
        delta_rec = 0.5 * float(np.sum(np.abs(np.linalg.eigvalsh(rho - rho_tilde))))
        delta_fr = math.sqrt(max(0.0, 1.0 - 2.0 ** (-iota)))
        require_true(delta_rec <= delta_fr + 1e-10, "twisted witness delta_rec <= delta_fr")

        # Rank-deficit spectral constraint: (D - r) * mu_* <= delta_rec <= sqrt(1 - 2^-iota)
        require_true((8 - rank_rho) * mu_star <= delta_rec + 1e-12, "rank-deficit (D-r)*mu_* <= delta_rec")
        require_true((8 - rank_rho) * mu_star <= delta_fr + 1e-12, "rank-deficit (D-r)*mu_* <= delta_fr")

        D_val = rel_ent_bits(rho, rho_tilde)
        D2_val = d2_bits(rho, rho_tilde)
        ub_d2 = 2.0 * math.log2(1.0 + 2.0 * (1.0 - 2.0 ** (-iota)) / mu_star)
        ub_lin = 4.0 * iota / mu_star
        require_true(D_val <= D2_val + 1e-9, "twisted witness D <= D2")
        require_true(2.0 * D_val <= ub_d2 + 1e-8 and ub_d2 <= ub_lin + 1e-10, "twisted witness Thm 2(1)")
        p_mix = min(1.0, delta_rec / mu_star)
        if 1e-12 < p_mix < 1.0:
            gamma_un = (rho - (1.0 - p_mix) * rho_tilde) / p_mix
            require_true(float(np.min(np.linalg.eigvalsh(0.5 * (gamma_un + gamma_un.conj().T)))) >= -1e-10, "twisted witness star-shaped gamma PSD")

        rows.append({
            "q": q,
            "d_A": 2,
            "d_B": 2,
            "d_a": 2,
            "dim_total": 8,
            "rank_rho": rank_rho,
            "KD_A_B": 0.0,
            "prod_trace_err": f"{prod_self_err:.3e}",
            "lam_min_rho_AB": f"{lam_AB_min:.12f}",
            "lam_min_rho_aA": f"{lam_aA_min:.12f}",
            "lam_max_rho_A": f"{lam_A_max:.12f}",
            "mu_star": f"{mu_star:.12f}",
            "lam_min_tilde": f"{lam_min_tilde:.12f}",
            "comm_norm_rho_aA": f"{comm_norm:.12e}",
            "iota_bits": f"{iota:.12f}",
            "Ic_B_given_aA_bits": f"{ic_B_aA:.12f}",
            "delta_rec": f"{delta_rec:.12f}",
            "delta_fr": f"{delta_fr:.12f}",
            "D_minus_r_times_mu_star": f"{(8 - rank_rho) * mu_star:.12f}",
            "two_D_bits": f"{2.0 * D_val:.12f}",
            "ub_d2_petz": f"{ub_d2:.12f}",
            "ub_lin_4iota_mu": f"{ub_lin:.12f}",
        })
    return rows


def main() -> None:
    enforce_no_optimize()
    rand_check = test_random_full_rank_states()
    twisted_wit = test_rank_deficient_twisted_witness()
    comp_rows, crossovers = arb_compare_bounds()
    neg_ctrl = negative_control_rank_deficient()
    result = {
        "theorem": "Theorem 2",
        "random_full_rank_tests": rand_check,
        "rank_deficient_twisted_witness": twisted_wit,
        "comparison_table": comp_rows,
        "crossovers": crossovers,
        "negative_control_rank_deficient": neg_ctrl,
    }
    write_json(DATA_DIR / "results_t2.json", result)
    print(f"T2 PASS: tested={rand_check['n_states_tested']} twisted_w={len(twisted_wit)} min_ratio={rand_check['min_lam_min_over_mu_star']} max_D-D2={rand_check['max_D_minus_D2']}")


if __name__ == "__main__":
    main()
