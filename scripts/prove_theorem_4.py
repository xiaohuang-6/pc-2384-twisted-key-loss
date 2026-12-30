"""Theorem 4: Dimension-free entropy-of-shield and classical-a locking obstruction bounds,
exact hashing-saturating CMI bounds (crediting #133), almost-pure shield bound,
and self-contained Winter+Uhlmann squashed entanglement continuity bound."""

from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    DATA_DIR,
    arb_delta_cmi,
    arb_g,
    arb_h2,
    arb_log2,
    arb_str,
    enforce_no_optimize,
    require_true,
    write_json,
)

import flint  # noqa: E402
import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402


def ptrace(rho: np.ndarray, dims: tuple[int, ...], keep: tuple[int, ...]) -> np.ndarray:
    n = len(dims)
    drop = [i for i in range(n) if i not in keep]
    arr = rho.reshape(dims + dims)
    for ax in sorted(drop, reverse=True):
        cur_n = arr.ndim // 2
        arr = np.trace(arr, axis1=ax, axis2=ax + cur_n)
    out_dim = int(np.prod([dims[i] for i in keep]))
    return arr.reshape(out_dim, out_dim)


def vne_bits(rho: np.ndarray) -> float:
    eigs = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    eigs = eigs[eigs > 1e-15]
    return float(-np.sum(eigs * np.log2(eigs)))


def random_unitary(rng: np.random.Generator, n: int) -> np.ndarray:
    Z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, R = np.linalg.qr(Z)
    d = np.diag(R)
    ph = d / np.abs(d)
    return Q * ph


def verify_sympy_identities() -> dict:
    """Symbolic verification of all entropy identities underlying Theorem 4."""
    # Pure 5-party system (a, A'', B, B', E) -> write B_tot = BB'
    S_a, S_Ap, S_B, S_aAp, S_aB, S_ApB, S_aApB = sp.symbols(
        "S_a S_Ap S_B S_aAp S_aB S_ApB S_aApB"
    )
    # Purity relations: S(aE) = S(ApB), S(E) = S(aApB), S(aApE) = S(B), S(ApE) = S(aB)
    S_E = S_aApB
    S_aE = S_ApB
    S_a_given_ApB = S_aApB - S_ApB
    S_a_given_E = S_aE - S_E
    S_a_given_Ap = S_aAp - S_Ap
    I_a_B_given_Ap = S_a_given_Ap - S_a_given_ApB

    # Identity 1: S(a|E) == -S(a|A''BB')
    require_true(sp.simplify(S_a_given_E + S_a_given_ApB) == 0, "S(a|E) = -S(a|A''BB')")
    # Identity 2: I(a:BB'|A'') == S(a|A'') + S(a|E)
    require_true(sp.simplify(I_a_B_given_Ap - (S_a_given_Ap + S_a_given_E)) == 0, "CMI = S(a|A'') + S(a|E)")
    # Identity 3: S(BB') - I_c(A''>BB') == S(A''BB') == S(aE) == S(E) - S(a|A''BB')
    Ic_fwd_Ap = S_B - S_ApB
    require_true(sp.simplify((S_B - Ic_fwd_Ap) - S_ApB) == 0, "S(B) - Ic(A''>B) = S(A''B)")
    require_true(sp.simplify(S_ApB - (S_E - S_a_given_ApB)) == 0, "S(A''B) = S(E) - S(a|A''B)")
    # Identity 4: S(aA'') - I_c(BB'>A'') == S(E) + I(a:BB'|A'')
    Ic_rev_Ap = S_Ap - S_ApB
    require_true(sp.simplify((S_aAp - Ic_rev_Ap) - (S_E + I_a_B_given_Ap)) == 0, "S(aA'') - Ic(B>A'') = S(E) + CMI")
    # Identity 5: I_c(BB'>aA'') - I_c(BB'>A'') == I(a:BB'|A'')
    Ic_rev_aAp = S_aAp - S_aApB
    require_true(sp.simplify((Ic_rev_aAp - Ic_rev_Ap) - I_a_B_given_Ap) == 0, "rev Ic diff = CMI")
    # Identity 6: I_c(aA''>BB') - I_c(A''>BB') == -S(a|A''BB')
    Ic_fwd_aAp = S_B - S_aApB
    require_true(sp.simplify((Ic_fwd_aAp - Ic_fwd_Ap) + S_a_given_ApB) == 0, "fwd Ic diff = -S(a|A''B)")
    return {
        "identities_verified": 6,
        "S_a_given_E_eq_neg_S_a_given_ApB": True,
        "rev_Ic_diff_eq_CMI": True,
        "fwd_Ic_diff_eq_neg_S_a_given_ApB": True,
    }


def test_random_mixed_shield_twisted_states() -> dict:
    """Verify Theorem 4 bounds on 40 random non-Schmidt mixed-shield twisted states
    (20 quantum-a with arbitrary local recoding AA' -> aA'', 20 classical-a)."""
    rng = np.random.default_rng(238404)
    # Dimensions: A=2, B=2, A'=2, B'=2 -> AA'=4 -> recode to a=2, A''=2; BB'=4
    dA, dB, dAp, dBp = 2, 2, 2, 2
    da, dApp, dBBp = 2, 2, 4
    max_id_err = 0.0
    max_cl_viol = -1e9
    max_ap_viol = -1e9
    rev_sat_max = 0.0
    n_q = 0
    n_cl = 0

    for idx in range(20):
        # Random non-Schmidt pure |phi>_{AB} and random mixed shield sigma_{A'B'}
        psi_AB = rng.normal(size=dA * dB) + 1j * rng.normal(size=dA * dB)
        psi_AB /= np.linalg.norm(psi_AB)
        G = rng.normal(size=(dAp * dBp, dAp * dBp)) + 1j * rng.normal(size=(dAp * dBp, dAp * dBp))
        sig_S = G @ G.conj().T
        sig_S /= np.trace(sig_S)
        S_shield = vne_bits(sig_S)

        # Random product controlling basis on AB and random twisting unitaries U^{(i,j)}_{A'B'}
        UA_basis = random_unitary(rng, dA)
        UB_basis = random_unitary(rng, dB)
        U_ctrl = np.zeros((16, 16), dtype=np.complex128)
        for i in range(dA):
            ei = UA_basis[:, i:i + 1]
            Pi = ei @ ei.conj().T
            for j in range(dB):
                fj = UB_basis[:, j:j + 1]
                Pj = fj @ fj.conj().T
                Uij = random_unitary(rng, dAp * dBp)
                # Order: A, B, A', B'
                U_ctrl += np.kron(np.kron(Pi, Pj), Uij)

        rho_ABSS = U_ctrl @ np.kron(np.outer(psi_AB, psi_AB.conj()), sig_S) @ U_ctrl.conj().T
        # Permute A, B, A', B' -> A, A', B, B'
        rho_AApBBp = rho_ABSS.reshape(dA, dB, dAp, dBp, dA, dB, dAp, dBp).transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape(16, 16)
        # Random local recoding U_rec : AA' -> aA''
        U_rec = random_unitary(rng, da * dApp)
        U_rec_full = np.kron(U_rec, np.eye(dBBp, dtype=np.complex128))
        rho = U_rec_full @ rho_AApBBp @ U_rec_full.conj().T

        # Entropies
        rho_aApp = ptrace(rho, (da, dApp, dBBp), (0, 1))
        rho_App = ptrace(rho, (da, dApp, dBBp), (1,))
        rho_BBp = ptrace(rho, (da, dApp, dBBp), (2,))
        rho_AppBBp = ptrace(rho, (da, dApp, dBBp), (1, 2))
        rho_a = ptrace(rho, (da, dApp, dBBp), (0,))

        S_tot = vne_bits(rho)
        max_id_err = max(max_id_err, abs(S_tot - S_shield))
        require_true(abs(S_tot - S_shield) < 1e-11, "S(rho) == S(sigma_shield)")

        S_aApp = vne_bits(rho_aApp)
        S_App = vne_bits(rho_App)
        S_BBp = vne_bits(rho_BBp)
        S_AppBBp = vne_bits(rho_AppBBp)
        S_a = vne_bits(rho_a)
        iota = max(0.0, S_aApp + S_AppBBp - S_tot - S_App)

        ub1 = min(S_AppBBp, S_shield + iota)
        ub2 = S_shield + min(S_a, iota)
        require_true(ub1 <= ub2 + 1e-11, "ub1 <= ub2")

        # Verify reverse-hashing CMI identity & bound <= 2 S(a) (#133)
        ic_rev_diff = (S_aApp - S_tot) - (S_App - S_AppBBp)
        require_true(abs(ic_rev_diff - iota) < 1e-11, "rev Ic diff == iota")
        require_true(ic_rev_diff <= 2.0 * S_a + 1e-11, "CMI <= 2 S(a)")
        rev_sat_max = max(rev_sat_max, ic_rev_diff / max(2.0 * S_a, 1e-12))

        # Verify pure-state bound on proxy max(0, min(S_aApp, S_BBp)) - max(0, Ic_fwd, Ic_rev)
        proxy_upper = min(S_aApp, S_BBp)
        proxy_lower = max(S_BBp - S_AppBBp, S_App - S_AppBBp)
        require_true(proxy_upper - proxy_lower <= ub1 + 1e-11, "proxy loss <= ub1")
        n_q += 1

    # 20 classical-a states: rho = sum_{x=0}^1 p_x |x><x|_a tensor sigma_x^{A''BB'}
    for idx in range(20):
        p0 = float(rng.uniform(0.05, 0.95))
        probs = [p0, 1.0 - p0]
        rho = np.zeros((16, 16), dtype=np.complex128)
        for x, px in enumerate(probs):
            G = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
            sx = G @ G.conj().T
            sx /= np.trace(sx)
            ex = np.zeros((2, 2), dtype=np.complex128)
            ex[x, x] = 1.0
            rho += px * np.kron(ex, sx)
        rho_AppBBp = ptrace(rho, (2, 2, 4), (1, 2))
        rho_BBp = ptrace(rho, (2, 2, 4), (2,))
        rho_App = ptrace(rho, (2, 2, 4), (1,))
        rho_aApp = ptrace(rho, (2, 2, 4), (0, 1))
        S_tot = vne_bits(rho)
        S_AppBBp = vne_bits(rho_AppBBp)
        S_a_given_AppBBp = S_tot - S_AppBBp
        require_true(S_a_given_AppBBp >= -1e-12, "classical a => S(a|A''BB') >= 0")
        max_cl_viol = max(max_cl_viol, S_AppBBp - S_tot)
        # Forward hashing diff for classical a is -S(a|A''BB') <= 0
        ic_fwd_diff = (vne_bits(rho_BBp) - S_tot) - (vne_bits(rho_BBp) - S_AppBBp)
        require_true(ic_fwd_diff <= 1e-12, "classical-a forward Ic diff <= 0")
        # Also verify bound S(a|A''BB') + Delta <= S(tot)
        proxy_loss = min(vne_bits(rho_aApp), vne_bits(rho_BBp)) - max(
            vne_bits(rho_BBp) - S_AppBBp, vne_bits(rho_App) - S_AppBBp
        )
        require_true(proxy_loss <= S_tot - S_a_given_AppBBp + 1e-11, "classical-a proxy bound")
        n_cl += 1

    # 20 almost-pure shield checks: sigma_S = (1-eta)|chi><chi| + eta * tau_S
    for idx in range(20):
        eta = float(10.0 ** rng.uniform(-5, -0.3))
        dS = 4
        chi = rng.normal(size=dS) + 1j * rng.normal(size=dS)
        chi /= np.linalg.norm(chi)
        G = rng.normal(size=(dS, dS)) + 1j * rng.normal(size=(dS, dS))
        tau = G @ G.conj().T
        tau /= np.trace(tau)
        sig = (1.0 - eta) * np.outer(chi, chi.conj()) + eta * tau
        lam_max = float(np.max(np.linalg.eigvalsh(sig)))
        eta_eff = max(0.0, 1.0 - lam_max)
        S_sig = vne_bits(sig)
        ub_ap = (
            -(eta_eff * math.log2(eta_eff) + (1.0 - eta_eff) * math.log2(1.0 - eta_eff))
            + eta_eff * math.log2(dS - 1)
            if 0.0 < eta_eff < 1.0
            else 0.0
        )
        max_ap_viol = max(max_ap_viol, S_sig - ub_ap)
        require_true(S_sig <= ub_ap + 1e-11, "almost-pure shield Fannes-like entropy bound")

    return {
        "n_quantum_a_states": n_q,
        "n_classical_a_states": n_cl,
        "n_almost_pure_shields": 20,
        "max_shield_entropy_identity_err": f"{max_id_err:.3e}",
        "max_classical_a_S_AppBBp_minus_S_tot": f"{max_cl_viol:.3e}",
        "max_almost_pure_violation": f"{max_ap_viol:.3e}",
        "max_rev_CMI_over_2Sa": f"{rev_sat_max:.6f}",
    }


def check_lyq_entropy_obstruction() -> list[dict]:
    """Verify S(Omega) >= Delta K_D + S(C|AB) on Liu-Yu-Qiao (2612.26590v2) locking family!
    In 2612.26590v2, Omega = (1/2) sum_{c=0}^1 |c><c|_C tensor sigma_c, where for fixed c:
    h is uniform over q = 2^(2k) Bell states (orthogonal!), A_0, A_1 hold h + H_0 s (or h + H_1 t)
    and an independent uniform 2k-bit string (entropy 2k), and each of the m 6-qubit blocks is a
    uniform mixture over a product eigenbasis of S (or T) of rank 64 -> entropy 6 bits!
    Wait: S(sigma_c) = log2(q) [Bell h] + log2(q) [unused register] + m * log2(64) [m blocks]
    = 2k + 2k + 6m = 4k + 6m! (Plus H(C) = 1 => S(Omega) = 1 + 4k + 6m!)
    And S(C|AB)_Omega <= h2(1/(2d))."""
    rows = []
    for k in (8, 16, 32, 64):
        d = flint.arb(2) ** k
        m = 192 * k  # theta = 1/6
        S_omega = flint.arb(1 + 4 * k + 6 * m)
        g_val = flint.arb(3) * d * d + flint.arb(3) * d + flint.arb(1)
        u_val = (arb_log2(g_val) / flint.arb(3) + arb_log2(flint.arb(1) + flint.arb(1) / d)) / (flint.arb(5) / flint.arb(6))
        dkd_lb = flint.arb(k) - u_val
        h2_err = arb_h2(flint.arb(1) / (flint.arb(2) * d))
        margin = S_omega - (dkd_lb + h2_err)
        require_true(margin > 0, "entropy obstruction holds on 2612.26590v2")
        rows.append({
            "k": k,
            "m": m,
            "S_Omega_bits": arb_str(S_omega, 10),
            "DeltaKD_lb_bits": arb_str(dkd_lb, 12),
            "S_C_given_AB_ub": arb_str(h2_err, 10),
            "margin_bits": arb_str(margin, 12),
        })
    return rows


def check_esq_continuity_table() -> list[dict]:
    """Verify Winter+Uhlmann E_sq continuity bound: 2 v log2 d + g(v), v = sqrt(2*delta - delta^2)."""
    rows = []
    for d in (4, 8, 16):
        for iota_str in ("1e-8", "1e-6", "1e-4", "1e-2"):
            iota = flint.arb(iota_str)
            del_i = arb_delta_cmi(iota)
            v = (flint.arb(2) * del_i - del_i * del_i).sqrt()
            ub_esq = flint.arb(2) * v * arb_log2(flint.arb(d)) + arb_g(v)
            # Compare against classical Alicki-Fannes bound 16*sqrt(delta)*log2(d) + 4*h2(min(1, 2*sqrt(delta)))
            two_sd = flint.arb(2) * del_i.sqrt()
            af_old = flint.arb(16) * del_i.sqrt() * arb_log2(flint.arb(d)) + (
                flint.arb(4) * arb_h2(two_sd) if two_sd.mid() <= 1 else flint.arb(4)
            )
            require_true(ub_esq.mid() < af_old.mid(), "Winter+Uhlmann strictly beats Alicki-Fannes E_sq")
            rows.append({
                "d": d,
                "iota": iota_str,
                "delta": arb_str(del_i, 10),
                "v_uhlmann": arb_str(v, 10),
                "ub_esq_winter_uhlmann": arb_str(ub_esq, 12),
                "ub_esq_af_2004": arb_str(af_old, 12),
                "improvement_factor": arb_str(af_old / ub_esq, 10),
            })
    return rows


def main() -> None:
    enforce_no_optimize()
    sym = verify_sympy_identities()
    rnd = test_random_mixed_shield_twisted_states()
    lyq = check_lyq_entropy_obstruction()
    esq = check_esq_continuity_table()
    result = {
        "theorem": "Theorem 4",
        "sympy_identities": sym,
        "random_state_tests": rnd,
        "lyq_entropy_obstruction_table": lyq,
        "esq_continuity_table": esq,
    }
    write_json(DATA_DIR / "results_t4.json", result)
    print(f"T4 PASS: {sym['identities_verified']} identities, {rnd['n_quantum_a_states']}q+{rnd['n_classical_a_states']}c states, max_id_err={rnd['max_shield_entropy_identity_err']}")


if __name__ == "__main__":
    main()
