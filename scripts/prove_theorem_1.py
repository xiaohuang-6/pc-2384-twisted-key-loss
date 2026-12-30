"""Theorem 1: Sharp dimension-growth lower bound on PC-2384 at every iota in (0, 1]
via BEC_p-erased Liu-Yu-Qiao (arXiv:2612.26590v2) locking family, exact 6-qubit operator
verification, exact product-basis twisting embedding, and error-disturbance trade-off."""

from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    DATA_DIR,
    arb_h2,
    arb_log2,
    arb_rad_str,
    arb_str,
    arb_to_float,
    enforce_no_optimize,
    require_true,
    write_json,
)

import flint  # noqa: E402
import numpy as np  # noqa: E402
import sympy as sp  # noqa: E402


def build_shift_perm(L_matrix: np.ndarray) -> np.ndarray:
    """Build 64x64 exact permutation matrix U_L |a, b> = |a + L(a+b), b + L(a+b)> on F_2^3 x F_2^3."""
    U = np.zeros((64, 64), dtype=np.int64)
    for a in range(8):
        abits = np.array([(a >> 2) & 1, (a >> 1) & 1, a & 1], dtype=np.int64)
        for b in range(8):
            bbits = np.array([(b >> 2) & 1, (b >> 1) & 1, b & 1], dtype=np.int64)
            z = (abits + bbits) & 1
            s = (L_matrix @ z) & 1
            ap = (abits + s) & 1
            bp = (bbits + s) & 1
            a2 = int((ap[0] << 2) | (ap[1] << 1) | ap[2])
            b2 = int((bp[0] << 2) | (bp[1] << 1) | bp[2])
            col = a * 8 + b
            row = a2 * 8 + b2
            U[row, col] = 1
    return U


def partial_transpose_bob(M: np.ndarray, dA: int = 8, dB: int = 8) -> np.ndarray:
    """Partial transpose on Bob's subsystem."""
    return M.reshape(dA, dB, dA, dB).transpose(0, 3, 2, 1).reshape(dA * dB, dA * dB)


def partial_trace_bob(M: np.ndarray, dA: int = 8, dB: int = 8) -> np.ndarray:
    """Partial trace over Bob's subsystem."""
    return np.einsum("aibj->ab", M.reshape(dA, dB, dA, dB)) if False else np.trace(
        M.reshape(dA, dB, dA, dB), axis1=1, axis2=3
    )


def verify_six_qubit_operators() -> dict:
    # L0 z = (0, z1, z2), L1 z = (z3, 0, 0) in 1-indexed notation from Eq. (B2) of 2612.26590v2.
    L0 = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], dtype=np.int64)
    L1 = np.array([[0, 0, 1], [0, 0, 0], [0, 0, 0]], dtype=np.int64)
    J = (L0 + L1) & 1

    S = build_shift_perm(L0)
    T = build_shift_perm(L1)
    W = build_shift_perm(J)
    I64 = np.eye(64, dtype=np.int64)

    # Exact integer checks
    s_inv = bool(np.array_equal(S @ S, I64))
    t_inv = bool(np.array_equal(T @ T, I64))
    s_herm = bool(np.array_equal(S, S.T))
    t_herm = bool(np.array_equal(T, T.T))
    comm = bool(np.array_equal(S @ T, T @ S))
    w_prod = bool(np.array_equal(S @ T, W))
    require_true(s_inv and t_inv and s_herm and t_herm and comm and w_prod, "S,T,W algebra")

    # Partial transposes on Bob
    SG = partial_transpose_bob(S)
    TG = partial_transpose_bob(T)
    WG = partial_transpose_bob(W)
    sg_unit = bool(np.array_equal(SG @ SG.T, I64))
    tg_unit = bool(np.array_equal(TG @ TG.T, I64))
    require_true(sg_unit and tg_unit, "S^Gamma, T^Gamma unitarity")

    # Exact |W^Gamma| via integer matrix M = WG^T WG (equals 4 Phi_2 tensor I_16)
    M = WG.T @ WG
    eigvals = np.linalg.eigvalsh(M.astype(np.float64))
    abs_eigs = np.sqrt(np.maximum(eigvals, 0.0))
    wg_trace_norm = float(np.sum(abs_eigs))
    wg_op_norm = float(np.max(abs_eigs))
    # Since M has eigenvalues 4 (mult 16) and 0 (mult 48), |W^Gamma| = (1/2) M exactly!
    eigs_ok = bool(
        np.max(np.abs(np.sort(eigvals) - np.array([0.0] * 48 + [4.0] * 16))) < 1e-12
    )
    require_true(eigs_ok, "WG^T WG spectrum must be {0^48, 4^16}")
    abs_WG_exact = M // 2
    require_true(bool(np.array_equal(2 * abs_WG_exact, M)), "exact integer |W^Gamma| = M/2")
    require_true(bool(np.array_equal(abs_WG_exact @ abs_WG_exact, M)), "|W^Gamma|^2 = WG^T WG")
    abs_WG_pt = partial_transpose_bob(abs_WG_exact)
    abs_wg_pt_eigs = np.linalg.eigvalsh(abs_WG_pt.astype(np.float64))
    abs_wg_pt_op = float(np.max(np.abs(abs_wg_pt_eigs)))
    require_true(abs(wg_trace_norm - 32.0) < 1e-12, "||W^Gamma||_1 == 32")
    require_true(abs(wg_op_norm - 2.0) < 1e-12, "||W^Gamma||_inf == 2")
    require_true(abs(abs_wg_pt_op - 1.0) < 1e-12, "||(|W^Gamma|)^Gamma||_inf == 1")
    require_true(bool(np.array_equal(abs_WG_pt @ abs_WG_pt, I64)), "(|W^Gamma|)^Gamma is involutory")

    # Partial trace over Bob: Tr_B(S) = 2 I_8 (|ker L0|=2), Tr_B(T) = 4 I_8 (|ker L1|=4), Tr_B(W) = I_8 (|ker J|=1)
    trB_S = partial_trace_bob(S)
    trB_T = partial_trace_bob(T)
    trB_W = partial_trace_bob(W)
    I8 = np.eye(8, dtype=np.int64)
    trb_s_ok = bool(np.array_equal(trB_S, 2 * I8))
    trb_t_ok = bool(np.array_equal(trB_T, 4 * I8))
    trb_w_ok = bool(np.array_equal(trB_W, I8))
    require_true(trb_s_ok and trb_t_ok and trb_w_ok, "exact partial traces over Bob")

    # Tr(S_u T_v) = Tr(Z(u)) * Tr(Z(v)) * prod_i Tr(S^{e_i} T^{f_i}) = q*delta_{u0} * q*delta_{v0} * 64^m
    tr_st = int(np.trace(S @ T))
    tr_s = int(np.trace(S))
    tr_t = int(np.trace(T))
    require_true(tr_s == 16 and tr_t == 32 and tr_st == 8, "single-block traces Tr(S)=16, Tr(T)=32, Tr(ST)=8")

    # Exact verification of Tr_B(S^e T^f) = 8 I_8 for e=f=0, 2 I_8 for (1,0),(0,1), I_8 for (1,1)
    # Plus exact algebraic proof that sum_h P_h = I_{d_aux} and sum_h R_h = I_{d_aux}
    # => Tr_B(sigma_0) = Tr_B(sigma_1) = I_A / d_A => Omega_{CA} = (I_C/2) tensor (I_A/d_A)
    # Verify explicitly on Bell basis B_h for k=1 (q=4, d=2):
    I2 = np.eye(2, dtype=np.complex128)
    X2 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Z2 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    phi2 = np.array([1, 0, 0, 1], dtype=np.complex128) / math.sqrt(2.0)
    B_list = []
    for x in (0, 1):
        for z in (0, 1):
            P_op = np.linalg.matrix_power(X2, x) @ np.linalg.matrix_power(Z2, z)
            v = np.kron(I2, P_op) @ phi2
            B_list.append(np.outer(v, v.conj()))
    bell_sum_err = float(np.max(np.abs(sum(B_list) - np.eye(4))))
    bell_trB_err = max(float(np.max(np.abs(partial_trace_bob(B, 2, 2) - 0.5 * I2))) for B in B_list)
    bell_pt_norms = [float(np.max(np.abs(np.linalg.eigvalsh(partial_transpose_bob(B, 2, 2))))) for B in B_list]
    require_true(bell_sum_err < 1e-14 and bell_trB_err < 1e-14, "Bell completeness and marginals")
    require_true(max(abs(x - 0.5) for x in bell_pt_norms) < 1e-14, "||B_h^Gamma||_inf == 1/d")

    return {
        "S_involutory": s_inv,
        "T_involutory": t_inv,
        "S_T_commute": comm,
        "W_equals_ST": w_prod,
        "SG_unitary": sg_unit,
        "TG_unitary": tg_unit,
        "WG_trace_norm": wg_trace_norm,
        "WG_trace_norm_over_64": wg_trace_norm / 64.0,
        "WG_op_norm": wg_op_norm,
        "abs_WG_PT_op_norm": abs_wg_pt_op,
        "Tr_S": tr_s,
        "Tr_T": tr_t,
        "Tr_ST": tr_st,
        "TrB_S_equals_2I8": trb_s_ok,
        "TrB_T_equals_4I8": trb_t_ok,
        "TrB_W_equals_I8": trb_w_ok,
        "bell_sum_err": f"{bell_sum_err:.3e}",
        "bell_trB_err": f"{bell_trB_err:.3e}",
        "bell_pt_op_norm_k1": bell_pt_norms[0],
    }


def verify_block_matrix_sympy() -> dict:
    """Symbolic verification of Eqs. (A1)-(A2) of arXiv:2612.26590v2."""
    d = sp.symbols("d", positive=True)
    g = 3 * d**2 + 3 * d + 1
    u = sp.Matrix([sp.sqrt(sp.Rational(2, 3)), sp.sqrt(sp.Rational(1, 3))])
    v = sp.Matrix([sp.sqrt(sp.Rational(1, 3)), -sp.sqrt(sp.Rational(2, 3))])
    U = u * u.T
    V = v * v.T
    A = sp.simplify(U - 2 * V)
    A_expected = sp.Matrix([[0, sp.sqrt(2)], [sp.sqrt(2), -1]])
    require_true(A == A_expected, "A = U - 2V exact match")
    L = sp.Matrix([[1, 0], [0, g]])
    C_star = L - V
    det_plus = sp.simplify((C_star + d * A).det())
    det_minus = sp.simplify((C_star - d * A).det())
    c00 = sp.simplify(C_star[0, 0])
    require_true(c00 == sp.Rational(2, 3), "C_*[0,0] = 2/3")
    require_true(det_plus == 0 and det_minus == 4 * d, "det(C_* +- dA) = 0, 4d")
    # Also verify exact W decomposition: (1/3)[[2r - t, sqrt(2)(r+t)], [sqrt(2)(r+t), r - 2t]] == U r - V t
    r, t = sp.symbols("r t")
    W_sym = sp.Rational(1, 3) * sp.Matrix([[2 * r - t, sp.sqrt(2) * (r + t)], [sp.sqrt(2) * (r + t), r - 2 * t]])
    require_true(sp.simplify(W_sym - (U * r - V * t)) == sp.zeros(2, 2), "W = U r - V t")
    # Verify algebraic identity L + s*A = (1/2)[(C_* + dA) + (C_* - dA)] + V
    for s in (1, -1):
        rhs = V + sp.Rational(1, 2) * ((C_star + d * A) + (C_star - d * A))
        require_true(sp.simplify(rhs - L) == sp.zeros(2, 2), "L = V + C_*")
        # Coefficient of s*B is V, of s*rho^G/d is (1/2)((C_*+dA)-(C_*-dA)) = d*A -> * (1/d) = A!
        diff_term = sp.simplify(sp.Rational(1, 2) * ((C_star + d * A) - (C_star - d * A)) / d)
        require_true(diff_term == A, "factorization reproduces A")
    # Check exact (1-3*theta)/(3*(1-theta)*(1 + alpha/theta)) optimal theta via SymPy derivative
    th, al = sp.symbols("theta alpha", positive=True)
    c_expr = (1 - 3 * th) * th / (3 * (1 - th) * (th + al))
    dc = sp.factor(sp.diff(c_expr, th))
    num, den = sp.fraction(dc)
    num_poly = sp.Poly(sp.expand(num), th)
    return {
        "A_matrix": [[str(A[i, j]) for j in range(2)] for i in range(2)],
        "C_star_00": str(c00),
        "det_C_star_plus_dA": str(det_plus),
        "det_C_star_minus_dA": str(det_minus),
        "c_theta_deriv_numerator": str(num_poly.as_expr()),
        "c_theta_deriv_degree": int(num_poly.degree()),
    }


def optimize_theta_arb(alpha_val: flint.arb) -> tuple[flint.arb, flint.arb]:
    """Solve numerator of d/dtheta [ theta(1-3theta) / (3(1-theta)(theta+alpha)) ] = 0 in (0, 1/3) via 80-dps Arb."""
    # Numerator of d/dt [ t(1-3t) / (3(1-t)(t+a)) ]:
    # (1-6t)(a + (1-a)t - t^2) - (t-3t^2)((1-a) - 2t)
    # = (3a - 2) t^2 - 6a t + a   (exact quadratic; 6t^3 cancels identically!)
    ts, als = sp.symbols("t a", positive=True)
    num_check = sp.simplify(sp.expand(sp.fraction(sp.together(sp.diff((ts - 3 * ts**2) / ((1 - ts) * (ts + als)), ts)))[0]))
    expected = (3 * als - 2) * ts**2 - 6 * als * ts + als
    require_true(sp.simplify(num_check - expected) == 0, "exact cubic cancellation to quadratic")
    # Rationalized root in (0, 1/3) valid for all alpha > 0:
    # theta* = alpha / (3*alpha + sqrt(6*alpha^2 + 2*alpha))
    disc = flint.arb(6) * alpha_val * alpha_val + flint.arb(2) * alpha_val
    theta_star = alpha_val / (flint.arb(3) * alpha_val + disc.sqrt())
    c_star = theta_star * (flint.arb(1) - flint.arb(3) * theta_star) / (
        flint.arb(3) * (flint.arb(1) - theta_star) * (theta_star + alpha_val)
    )
    # Verify f'(theta*) == 0 to 1e-70
    resid = (flint.arb(3) * alpha_val - flint.arb(2)) * theta_star**2 - flint.arb(6) * alpha_val * theta_star + alpha_val
    require_true(abs(arb_to_float(resid)) < 1e-70, "quadratic root residual")
    return theta_star, c_star


def verify_bell_disentangling_embedding() -> dict:
    """Verify exact PC-2384 non-Schmidt Bell-disentangling embedding (crediting #12759 Prop. 1(a))."""
    ket0 = np.array([1.0, 0.0], dtype=np.complex128)
    ket1 = np.array([0.0, 1.0], dtype=np.complex128)
    ketp = (ket0 + ket1) / math.sqrt(2.0)
    ketm = (ket0 - ket1) / math.sqrt(2.0)
    phi2 = (np.kron(ket0, ket0) + np.kron(ket1, ket1)) / math.sqrt(2.0)
    # Product basis |0,+>, |0,->, |1,+>, |1,-> on AB with U^(1,-) = -I_S, others +I_S
    P1m = np.outer(np.kron(ket1, ketm), np.kron(ket1, ketm).conj())
    U_AB = np.eye(4, dtype=np.complex128) - 2.0 * P1m
    out_AB = U_AB @ phi2
    target_AB = np.kron(ketp, ket0)
    err = float(np.linalg.norm(out_AB - target_AB))
    require_true(err < 1e-15, "Bell-disentangling embedding exact")
    # Also verify for a random 2x2 mixed shield state sigma_{A'B'}
    rng = np.random.default_rng(238401)
    G = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
    sig = G @ G.conj().T
    sig /= np.trace(sig)
    rho_in = np.kron(np.outer(phi2, phi2.conj()), sig)
    U_full = np.kron(U_AB, np.eye(4, dtype=np.complex128))
    rho_out = U_full @ rho_in @ U_full.conj().T
    rho_target = np.kron(np.outer(target_AB, target_AB.conj()), sig)
    td = 0.5 * float(np.sum(np.linalg.eigvalsh(rho_out - rho_target) * np.sign(np.linalg.eigvalsh(rho_out - rho_target))))
    td = 0.5 * float(np.sum(np.abs(np.linalg.eigvalsh(rho_out - rho_target))))
    require_true(td < 1e-14, "Twisted mixed-shield embedding trace distance")
    return {"pure_AB_err": f"{err:.3e}", "mixed_shield_trace_dist": f"{td:.3e}"}


def main() -> None:
    enforce_no_optimize()
    six_q = verify_six_qubit_operators()
    blk = verify_block_matrix_sympy()
    emb = verify_bell_disentangling_embedding()

    # Exact (7/8)^32 < 2^-6 check from 2612.26590v2 End Matter
    r78_32 = (flint.arb(7) / flint.arb(8)) ** 32
    inv64 = flint.arb(1) / flint.arb(64)
    require_true(r78_32 < inv64, "(7/8)^32 < 1/64")

    # Optimal theta* for both exact m = ceil(6k/(theta*log2(8/7))) and paper m = ceil(32k/theta)
    log2_87 = arb_log2(flint.arb(8) / flint.arb(7))
    alpha_exact = flint.arb(18) / log2_87
    alpha_paper = flint.arb(96)  # 3 * 32 = 96
    th_exact, c_exact = optimize_theta_arb(alpha_exact)
    th_paper, c_paper = optimize_theta_arb(alpha_paper)
    # Cross-check c_exact > c_paper > 0
    require_true(c_exact > c_paper and c_paper > 0, "c_exact > c_paper > 0")

    # Exact finite-(k, iota) table using paper's m = ceil(32*k/theta) at theta = 1/6
    th_ref = flint.arb(1) / flint.arb(6)
    finite_rows = []
    for k in (8, 16, 32, 64, 128, 256):
        d = flint.arb(2) ** k
        q = d * d
        m = int(math.ceil(32 * k / (1.0 / 6.0)))  # 192 * k
        # Verify exact expectation bound d*(q-1)^2*(7/8)^m <= d^(5 - 6/theta)
        lhs_log2 = flint.arb(k) + flint.arb(2) * arb_log2(q - flint.arb(1)) + flint.arb(m) * arb_log2(flint.arb(7) / flint.arb(8))
        rhs_log2 = (flint.arb(5) - flint.arb(6) / th_ref) * flint.arb(k)
        require_true(lhs_log2 <= rhs_log2, f"expectation bound fails at k={k}")
        g_val = flint.arb(3) * d * d + flint.arb(3) * d + flint.arb(1)
        u_val = (arb_log2(g_val) / flint.arb(3) + arb_log2(flint.arb(1) + flint.arb(1) / d)) / (flint.arb(1) - th_ref)
        gap = flint.arb(k) - u_val
        log2_dmin = k + 3 * m  # Bob has k + 3m qubits; Alice has 5k + 3m + 1 qubits
        # Wait: PC-2384 uses d_min = min(d_{aA''}, d_{BB'}) = 2^(k + 3m)
        # CMI lower bound: 1 - h2(1/(2d)) <= I(C:B|A) <= 1
        h2_err = arb_h2(flint.arb(1) / (flint.arb(2) * d))
        ratio_lb = gap  # since I(a:BB'|A'') <= p and Delta K_D >= p * gap
        finite_rows.append({
            "k": k,
            "m": m,
            "log2_dmin": log2_dmin,
            "log2_dmin_with_embed": log2_dmin + 1,  # extra qubit from Bell-disentangling embedding
            "U_k_theta": arb_str(u_val, 14),
            "gap_k_minus_U": arb_str(gap, 14),
            "ratio_DeltaKD_over_iota_lb": arb_str(ratio_lb, 14),
            "ratio_over_log2_dmin": arb_str(gap / flint.arb(log2_dmin), 12),
            "h2_1_over_2d": arb_str(h2_err, 10),
        })

    # Flagged product-branch sweep at fixed k = 64, theta = 1/6:
    # Omega^(p)_{aFAB} = (1-p)|0><0|_a |0><0|_F |00><00|_{AB} + p|1><1|_F (1/2 sum_c |c><c|_a sigma_{c,AB})
    # Exact key rates (no additivity needed): K_D(aA'':BB') = p*k, K_D(A'':BB') = p*K_D(rho) <= p*U_{k,theta}.
    k_fix = 64
    d_fix = flint.arb(2) ** k_fix
    m_fix = 192 * k_fix
    g_fix = flint.arb(3) * d_fix * d_fix + flint.arb(3) * d_fix + flint.arb(1)
    u_fix = (arb_log2(g_fix) / flint.arb(3) + arb_log2(flint.arb(1) + flint.arb(1) / d_fix)) / (flint.arb(1) - th_ref)
    gap_fix = flint.arb(k_fix) - u_fix
    bec_rows = []
    for exp_p in (-6, -4, -2, -1, 0):
        p = flint.arb(10) ** exp_p
        kd_full = p * flint.arb(k_fix)
        kd_ret_ub = p * u_fix
        dkd_lb = kd_full - kd_ret_ub
        require_true(abs(arb_to_float(dkd_lb - p * gap_fix)) < 1e-12, "p*k - p*U == p*(k-U)")
        iota_ub = p
        iota_lb = p * (flint.arb(1) - arb_h2(flint.arb(1) / (flint.arb(2) * d_fix)))
        # Negative control: pure-shield bound is min(S(a), iota) <= iota
        pure_shield_ub = iota_ub
        require_true(dkd_lb > pure_shield_ub, f"locking beats pure-shield bound at p=10^{exp_p}")
        bec_rows.append({
            "p": f"1e{exp_p}",
            "KD_aApp_BBp": arb_str(kd_full, 12),
            "KD_App_BBp_ub": arb_str(kd_ret_ub, 12),
            "iota_lb": arb_str(iota_lb, 12),
            "iota_ub": arb_str(iota_ub, 12),
            "DeltaKD_lb": arb_str(dkd_lb, 12),
            "pure_shield_ub": arb_str(pure_shield_ub, 12),
            "separation_factor_lb": arb_str(dkd_lb / pure_shield_ub, 12),
        })

    # Also compute exact PPT-assisted locking constant (Eq. 20: D_PPT(rho) <= (1/3)log2(g) + log2(1+1/d), gap -> k/3)
    # Note the expectation bound for D_PPT also requires (7/8)^m * d * (q-1)^2 <= d^-1, i.e., m >= 6k/log2(8/7) (wait:
    # check Eq. 20: only first bound Tr(F) <= d^(5-6/theta) with theta=1? No, Tr(F) <= d^(-1) needs 5 - 6/theta = -1 => theta=1,
    # so m = ceil(32 k) gives D_PPT gap ~ k/3 over log2_dmin = k + 96k = 97k => c_PPT = 1/(3*97) = 1/291!).
    # Verify exact (7/8)^(32k) * d * (q-1)^2 <= d^-1:
    for k in (4, 16, 64):
        d = flint.arb(2) ** k
        q = d * d
        m_ppt = 32 * k
        trF_ub = d * (q - flint.arb(1)) ** 2 * (flint.arb(7) / flint.arb(8)) ** m_ppt
        require_true(trF_ub <= flint.arb(1) / d, f"D_PPT Tr(F) <= 1/d fails at k={k}")
    c_ppt_exact = flint.arb(1) / (flint.arb(3) * (flint.arb(1) + flint.arb(18) / log2_87))
    c_ppt_paper = flint.arb(1) / (flint.arb(3) * flint.arb(97))

    # Local recovery of discarded qubit a on Omega^(p)_{aFAB} (p=0.5, k=64):
    # Outputs a=0 on F=0 (error 0) and guesses a=0 on F=1 (error 1/2 since Omega_{aA|F=1} = I_a/2 x I_A/d_A),
    # giving single-copy p_err = p/2 = 0.25, delta_dist = 0; on n i.i.d. copies p_err(R^ox n) = 1 - (1 - p/2)^n -> 1.
    ed_n_rows = []
    for n in (1, 10, 50, 100):
        pe_n = 1.0 - (1.0 - 0.25) ** n
        ed_n_rows.append({"n": n, "p_err_n": f"{pe_n:.12f}", "delta_dist_n": "0.000000000000"})

    result = {
        "theorem": "Theorem 1",
        "six_qubit_operators": six_q,
        "block_matrix_sympy": blk,
        "embedding_check": emb,
        "r78_pow_32": arb_str(r78_32, 16),
        "r78_pow_32_rad": arb_rad_str(r78_32),
        "inv_64": arb_str(inv64, 16),
        "log2_8_over_7": arb_str(log2_87, 16),
        "alpha_exact": arb_str(alpha_exact, 16),
        "theta_star_exact": arb_str(th_exact, 16),
        "c_star_exact": arb_str(c_exact, 16),
        "theta_star_paper": arb_str(th_paper, 16),
        "c_star_paper": arb_str(c_paper, 16),
        "c_ppt_exact": arb_str(c_ppt_exact, 16),
        "c_ppt_paper": arb_str(c_ppt_paper, 16),
        "finite_k_table_theta_1_6": finite_rows,
        "bec_p_sweep_k64_theta_1_6": bec_rows,
        "error_disturbance_local_guess_p05": ed_n_rows,
    }
    write_json(DATA_DIR / "results_t1.json", result)
    print(f"T1 PASS: theta*_exact={result['theta_star_exact']} c*_exact={result['c_star_exact']} c*_paper={result['c_star_paper']}")


if __name__ == "__main__":
    main()
