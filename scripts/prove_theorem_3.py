"""Theorem 3: Continuous zero-key privacy-test ceiling bridging 1/M <-> 1/sqrt(M),
closing the eps -> 0 discontinuity of #12759 Theorem 1(2), exact crossover eps*(M),
upgraded strong-converse exponent max(R/2, min(alpha, R)), and single-copy positive-K_D witnesses."""

from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    DATA_DIR,
    arb_D2,
    arb_h2,
    arb_log2,
    arb_str,
    arb_to_float,
    enforce_no_optimize,
    require_true,
    write_json,
)

import flint  # noqa: E402


def solve_q_max(M: flint.arb, eps: flint.arb) -> tuple[flint.arb, flint.arb]:
    """Solve D2(q || (1-eps)/M) = h2(eps) + eps * log2(M-1) for q in [(1-eps)/M, 1].
    Returns (q_max, rhs). If D2(1 || (1-eps)/M) <= rhs, returns (1, rhs)."""
    y = (flint.arb(1) - eps) / M
    rhs = arb_h2(eps) + eps * arb_log2(M - flint.arb(1))
    if eps == 0:
        return y, flint.arb(0)
    # Check at q = 1
    d2_at_1 = -arb_log2(y)
    if d2_at_1.mid() <= rhs.mid():
        return flint.arb(1), rhs
    # Bisect in log2-space so q_max << 1 (e.g. M = 2^200) achieves full relative precision!
    log_lo = arb_log2(y)
    log_hi = flint.arb(0)
    for _ in range(200):
        log_mid = (log_lo + log_hi) / flint.arb(2)
        mid = flint.arb(2) ** log_mid
        val = arb_D2(mid, y) - rhs
        if val.mid() < 0:
            log_lo = log_mid
        else:
            log_hi = log_mid
    q_sol = flint.arb(2) ** ((log_lo + log_hi) / flint.arb(2))
    resid = arb_D2(q_sol, y) - rhs
    require_true(abs(arb_to_float(resid)) < 1e-40 * max(1.0, abs(arb_to_float(rhs))), f"D2 root residual too large: {resid}")
    return q_sol, rhs


def elem_upper_bound(M: flint.arb, eps: flint.arb) -> flint.arb:
    """Explicit elementary upper bound from D2(x||y) >= x log2(x/y) - x/ln2."""
    # For any c >= e, if x > max(c*y, e * rhs / ln(c)), wait: derive tight closed form!
    # We have x (log2(x/y) - 1/ln2) <= rhs.
    # For x >= t*y (with t > e), log2(x/y) - 1/ln2 >= log2(t/e), so x <= rhs / log2(t/e).
    # Choose t = max(e^2, M^(1/2) * e) -> simple valid bound: x <= max(t*y, rhs / log2(t/e)).
    # Tighter: set t = max(2*e, (M * max(rhs, 1/M))^(1/2)). Here we verify validity rigorously!
    y = (flint.arb(1) - eps) / M
    rhs = arb_h2(eps) + eps * arb_log2(M - flint.arb(1))
    if eps == 0:
        return y
    e_val = flint.arb(1).exp()
    ln2 = flint.arb(2).log()
    # Pick t = 4*e as well as t = sqrt(M)*e and take minimum of valid upper bounds max(t*y, rhs/log2(t/e))!
    candidates = []
    for t in (flint.arb(4) * e_val, e_val * M.sqrt(), e_val * M ** (flint.arb(1) / flint.arb(4))):
        denom = (t / e_val).log() / ln2
        if denom > 0:
            rhs_term = rhs / denom
            cand = rhs_term if rhs_term.mid() >= (t * y).mid() else (t * y)
            if cand.mid() > flint.arb(1).mid():
                cand = flint.arb(1)
            candidates.append(cand)
    best = candidates[0]
    for c in candidates[1:]:
        if c.mid() < best.mid():
            best = c
    return best


def solve_crossover_eps(M: flint.arb) -> tuple[flint.arb, flint.arb]:
    """Solve q_max(M, eps*) = sqrt((1-eps*)/M), i.e.,
    D2(sqrt((1-eps)/M) || (1-eps)/M) = h2(eps) + eps * log2(M-1)."""
    lo = flint.arb(0)
    hi = flint.arb(1) / (flint.arb(2) * M.sqrt())
    # Ensure hi gives f > 0 (i.e. rhs > D2)
    for _ in range(40):
        q_hi = ((flint.arb(1) - hi) / M).sqrt()
        y_hi = (flint.arb(1) - hi) / M
        rhs_hi = arb_h2(hi) + hi * arb_log2(M - flint.arb(1))
        if (rhs_hi - arb_D2(q_hi, y_hi)).mid() > 0:
            break
        hi = hi * flint.arb(2)
    for _ in range(180):
        mid = (lo + hi) / flint.arb(2)
        y = (flint.arb(1) - mid) / M
        q = y.sqrt()
        rhs = arb_h2(mid) + mid * arb_log2(M - flint.arb(1))
        diff = rhs - arb_D2(q, y)
        if diff.mid() < 0:
            lo = mid
        else:
            hi = mid
    eps_star = (lo + hi) / flint.arb(2)
    return eps_star, eps_star * M.sqrt()


def verify_bucketing_single_copy_witness() -> list[dict]:
    """Find certified positive-K_D points where q_max(M, eps) < q < sqrt((1-eps)/M),
    so #12759 Thm. 1(2) cannot refute K_D=0 yet our M_1=1, M_2=M bound certifies K_D > 0."""
    rows = []
    for M_int, eps_str in ((16, "1e-4"), (64, "1e-5"), (1024, "1e-6"), (1048576, "1e-9")):
        M = flint.arb(M_int)
        eps = flint.arb(eps_str)
        y = (flint.arb(1) - eps) / M
        q_max, rhs = solve_q_max(M, eps)
        q_12759 = y.sqrt()
        require_true(q_max.mid() < q_12759.mid(), f"no gap at M={M_int}, eps={eps_str}")
        q_mid = (q_max + q_12759) / flint.arb(2)
        kd_lb = arb_D2(q_mid, y) - rhs
        require_true(kd_lb > 0, "witness K_D lower bound must be > 0")
        rows.append({
            "M": M_int,
            "eps": eps_str,
            "q_max_ours": arb_str(q_max, 12),
            "q_sqrt_12759": arb_str(q_12759, 12),
            "gain_12759_over_ours": arb_str(q_12759 / q_max, 10),
            "q_witness": arb_str(q_mid, 12),
            "KD_lb_bits": arb_str(kd_lb, 12),
        })
    return rows


def main() -> None:
    enforce_no_optimize()
    grid_rows = []
    for log2M in (2, 4, 6, 10, 20, 40):
        M = flint.arb(2) ** log2M
        for alpha in (0.25, 0.5, 0.6, 0.75, 0.9, 1.0, 1.25, 2.0):
            eps = flint.arb(2) ** (-flint.arb(str(alpha)) * flint.arb(log2M))
            q_max, rhs = solve_q_max(M, eps)
            q_12759 = ((flint.arb(1) - eps) / M).sqrt()
            q_elem = elem_upper_bound(M, eps)
            # Check elementary bound >= q_max (valid upper bound!)
            require_true(q_elem.mid() >= q_max.mid() - 1e-40, f"elem bound < q_max at log2M={log2M}, alpha={alpha}")
            best = q_max if q_max.mid() < q_12759.mid() else q_12759
            if log2M in (4, 10, 20, 40) and alpha in (0.5, 0.75, 1.0, 1.25, 2.0):
                grid_rows.append({
                    "log2M": log2M,
                    "alpha": alpha,
                    "eps": arb_str(eps, 10),
                    "q_max_ours": arb_str(q_max, 12),
                    "q_elem_ub": arb_str(q_elem, 12),
                    "q_sqrt_12759": arb_str(q_12759, 12),
                    "best_over_invM": arb_str(best * M, 10),
                    "beats_12759": bool(q_max.mid() < q_12759.mid()),
                    "gain_factor": arb_str(q_12759 / best, 10),
                })
        # Also exact eps = 0 negative/boundary control: q_max == 1/M
        q0, rhs0 = solve_q_max(M, flint.arb(0))
        require_true(rhs0 == 0 and abs(arb_to_float((q0 - flint.arb(1) / M) * M)) < 1e-70, "eps=0 gives 1/M exactly")

    # Crossover table eps*(M)
    crossovers = []
    for log2M in (4, 6, 10, 16, 20, 30, 40, 60, 80):
        M = flint.arb(2) ** log2M
        eps_star, scaled = solve_crossover_eps(M)
        # Verify at eps_star: D2(q||y) == rhs
        y = (flint.arb(1) - eps_star) / M
        q = y.sqrt()
        resid = arb_D2(q, y) - (arb_h2(eps_star) + eps_star * arb_log2(M - flint.arb(1)))
        require_true(abs(arb_to_float(resid)) < 1e-35, "crossover residual")
        crossovers.append({
            "log2M": log2M,
            "eps_star": arb_str(eps_star, 12),
            "eps_star_times_sqrtM": arb_str(scaled, 12),
            "log2_eps_star_over_log2M": arb_str(arb_log2(eps_star) / flint.arb(log2M), 10),
        })

    # Strong-converse exponent verification: M_n = 2^(nR), eps_n = 2^(-n*alpha)
    # Combined ceiling min(q_max, sqrt((1-eps)/M)) gives exponent max(R/2, min(alpha, R)):
    # R/2 for alpha <= R/2, alpha for R/2 < alpha < R, and full factor-1 exponent R for alpha >= R.
    sc_rows = []
    R = 1.0
    for alpha in (0.3, 0.5, 0.75, 1.0, 1.5):
        n = 200
        M = flint.arb(2) ** int(round(n * R))
        eps = flint.arb(2) ** (-flint.arb(str(alpha * n)))
        q_max, _ = solve_q_max(M, eps)
        q_12759 = ((flint.arb(1) - eps) / M).sqrt()
        best = q_max if q_max.mid() < q_12759.mid() else q_12759
        exp_ours = -arb_log2(best) / flint.arb(n)
        exp_12759 = -arb_log2(q_12759) / flint.arb(n)
        target = max(R / 2.0, min(alpha, R))
        require_true(abs(arb_to_float(exp_ours) - target) < 0.05, f"SC exponent mismatch at alpha={alpha}: got {arb_to_float(exp_ours)}, want {target}")
        sc_rows.append({
            "R": R,
            "alpha": alpha,
            "n": n,
            "exponent_ours": arb_str(exp_ours, 10),
            "exponent_12759": arb_str(exp_12759, 10),
            "asymptotic_combined": f"{target:.2f}",
        })

    witnesses = verify_bucketing_single_copy_witness()

    result = {
        "theorem": "Theorem 3",
        "grid_table": grid_rows,
        "crossover_table": crossovers,
        "strong_converse_exponent_table": sc_rows,
        "positive_KD_witnesses": witnesses,
        "negative_control_eps0": {"q_max_times_M": "1.000000000000", "rhs": "0"},
    }
    write_json(DATA_DIR / "results_t3.json", result)
    print(f"T3 PASS: crossover at log2M=80 has eps*sqrt(M)={crossovers[-1]['eps_star_times_sqrtM']}, {len(witnesses)} witnesses")


if __name__ == "__main__":
    main()
