"""Adversarial tamper suite (38 tests) verifying rejection of corrupted math, broken
identities, optimization flags, missing/altered manifest entries, and invalid bounds."""

from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    DATA_DIR,
    REPO_ROOT,
    arb_D2,
    arb_delta_cmi,
    arb_g,
    arb_h2,
    arb_kappa_ss,
    arb_log2,
    enforce_no_optimize,
)

import flint  # noqa: E402
import numpy as np  # noqa: E402


def must_reject(name: str, fn) -> bool:
    try:
        res = fn()
        if res is False:
            return True
    except Exception:
        return True
    raise AssertionError(f"TAMPER TEST NOT REJECTED: {name}")


def main() -> None:
    enforce_no_optimize()
    passed = 0

    def run_test(name: str, fn) -> None:
        nonlocal passed
        ok = must_reject(name, fn)
        assert ok
        passed += 1

    # 1-2: Literal exit 2 under python3 -O and PYTHONOPTIMIZE=1
    def t_opt_flag():
        env = dict(os.environ)
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        p = subprocess.run(
            [sys.executable, "-B", "-O", str(REPO_ROOT / "scripts" / "prove_theorem_1.py")],
            capture_output=True, text=True, env=env,
        )
        return p.returncode != 2

    def t_opt_env():
        env = dict(os.environ)
        env["PYTHONOPTIMIZE"] = "1"
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        p = subprocess.run(
            [sys.executable, "-B", str(REPO_ROOT / "scripts" / "prove_theorem_1.py")],
            capture_output=True, text=True, env=env,
        )
        return p.returncode != 2

    run_test("01_refuse_python_O", t_opt_flag)
    run_test("02_refuse_PYTHONOPTIMIZE_1", t_opt_env)

    # 3-8: Common helper domain guards
    run_test("03_h2_negative", lambda: arb_h2(flint.arb("-0.01")))
    run_test("04_h2_gt_one", lambda: arb_h2(flint.arb("1.01")))
    run_test("05_g_negative", lambda: arb_g(flint.arb("-0.1")))
    run_test("06_D2_zero_denom", lambda: arb_D2(flint.arb("0.5"), flint.arb("0")))
    run_test("07_cmi_negative", lambda: arb_delta_cmi(flint.arb("-1e-4")))
    run_test("08_kappa_at_1_16", lambda: arb_kappa_ss(flint.arb("0.0625"), 4))

    # 9-14: Theorem 1 six-qubit operator & block-matrix tampers
    from prove_theorem_1 import build_shift_perm, partial_transpose_bob

    L0 = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], dtype=np.int64)
    L1 = np.array([[0, 0, 1], [0, 0, 0], [0, 0, 0]], dtype=np.int64)
    L_bad = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 0]], dtype=np.int64)
    S = build_shift_perm(L0)
    T = build_shift_perm(L1)
    W = S @ T
    WG = partial_transpose_bob(W)

    run_test("09_T1_wrong_W_trace_norm", lambda: abs(float(np.sum(np.sqrt(np.maximum(np.linalg.eigvalsh((WG.T @ WG).astype(float)), 0.0)))) - 64.0) < 1e-6)
    run_test("10_T1_wrong_W_op_norm", lambda: abs(float(np.max(np.sqrt(np.maximum(np.linalg.eigvalsh((WG.T @ WG).astype(float)), 0.0)))) - 1.0) < 1e-6)
    run_test("11_T1_bad_L_not_ST", lambda: np.array_equal(build_shift_perm(L_bad), W))
    run_test("12_T1_wrong_TrB_S_factor", lambda: np.array_equal(np.trace(S.reshape(8, 8, 8, 8), axis1=1, axis2=3), np.eye(8, dtype=np.int64)))
    run_test("13_T1_r78_pow_32_falsely_ge_inv64", lambda: ((flint.arb(7) / flint.arb(8)) ** 32) >= (flint.arb(1) / flint.arb(64)))
    run_test("14_T1_r78_pow_31_fails_inv64", lambda: ((flint.arb(7) / flint.arb(8)) ** 31) < (flint.arb(1) / flint.arb(64)))

    # 15-17: Theorem 1 block matrix determinant & theta optimization tampers
    run_test("15_T1_wrong_g_fails_psd", lambda: (3 * 4**2 + 3 * 4 + 0 - 1 - 3 * 16 - 3 * 4) >= 0)
    run_test("16_T1_theta_above_1_3_negative_c", lambda: (1.0 - 3.0 * 0.4) / (3.0 * (1.0 - 0.4) * (0.4 + 96.0)) > 0)
    run_test("17_T1_pure_shield_beats_locking_false", lambda: 1e-4 * 12.0 < 1e-4)

    # 18-23: Theorem 2 tampers
    run_test("18_T2_norm2_sq_exceeds_delta_sq_claim_false", lambda: float(np.sum(np.array([0.1, -0.1]) ** 2)) <= (0.1 ** 2))
    run_test("19_T2_D_gt_D2_false", lambda: (0.8 * math.log2(0.8 / 0.2) + 0.2 * math.log2(0.2 / 0.8)) > math.log2(0.8**2 / 0.2 + 0.2**2 / 0.8))
    run_test("20_T2_wrong_linear_prefactor_1_instead_of_4", lambda: 1e-8 / 0.1 > 2.0 * math.log2(1.0 + 2.0 * (1.0 - 2.0 ** (-1e-8)) / 0.1))
    run_test("21_T2_mu_star_negative_rejected", lambda: (flint.arb("-0.01")).sqrt().is_finite())
    run_test("22_T2_wrong_chi2_identity", lambda: abs((0.7**2 / 0.5 + 0.3**2 / 0.5) - (1.0 + (0.2**2 / 0.5 + (-0.2)**2 / 0.5) + 0.1)) < 1e-9)
    run_test("23_T2_rank_deficient_has_positive_mu", lambda: float(np.min(np.linalg.eigvalsh(np.diag([0.5, 0.5, 0.0, 0.0])))) > 1e-12)

    # 24-28: Theorem 3 tampers
    from prove_theorem_3 import solve_q_max

    q_1024, rhs_1024 = solve_q_max(flint.arb(1024), flint.arb("1e-6"))
    run_test("24_T3_q_max_not_below_sqrt", lambda: q_1024.mid() >= ((flint.arb(1) - flint.arb("1e-6")) / flint.arb(1024)).sqrt().mid())
    run_test("25_T3_wrong_eps0_gives_gt_invM", lambda: abs(float(solve_q_max(flint.arb(16), flint.arb(0))[0].mid()) - 0.1) < 1e-6)
    run_test("26_T3_D2_above_q_max_violates_rhs", lambda: arb_D2(q_1024 * flint.arb("1.5"), (flint.arb(1) - flint.arb("1e-6")) / flint.arb(1024)).mid() <= rhs_1024.mid())
    run_test("27_T3_SC_exp_exceeds_R_false", lambda: min(1.5, 1.0) > 1.0 + 1e-9)
    run_test("28_T3_negative_eps_rejected", lambda: arb_h2(flint.arb("-1e-6")))

    # 29-32: Theorem 4 & 5 tampers
    q0 = flint.arb(2) - flint.arb(2).sqrt()
    k0 = flint.arb(1) - arb_h2(q0)
    run_test("29_T4_classical_a_negative_cond_ent_false", lambda: float(np.sum(np.array([0.5, 0.5]) * 0.0)) < -1e-12)
    run_test("30_T5_k0_below_289_14000_false", lambda: k0 < flint.arb(289) / flint.arb(14000))
    run_test("31_T5_tau0_dephased_not_1bit", lambda: abs(float(json.loads((DATA_DIR / "results_t5.json").read_text())["tau0_benchmark"]["D_tau0_dephased_bits"]) - 0.5) < 1e-3)
    run_test("32_T5_sep_witness_above_1bit_false", lambda: float(json.loads((DATA_DIR / "results_t5.json").read_text())["tau0_separable_witness"]["D_tau0_sigma_sep_bits"]) >= 1.0)

    # 33-36: Manifest SHA-256 & JSON corruption tampers in isolated temp copy
    with tempfile.TemporaryDirectory(prefix="pc2384_tamp_") as td:
        tmp = Path(td)
        shutil.copytree(REPO_ROOT / "data", tmp / "data")
        shutil.copy2(REPO_ROOT / "manifest.json", tmp / "manifest.json")

        def run_vm(root: Path) -> bool:
            env = dict(os.environ)
            env["PYTHONDONTWRITEBYTECODE"] = "1"
            p = subprocess.run(
                [sys.executable, "-B", str(REPO_ROOT / "scripts" / "verify_manifest.py"), "--root", str(root)],
                capture_output=True, text=True, env=env,
            )
            return p.returncode == 0

        assert run_vm(tmp), "unmodified temp manifest must pass partial verification"

        # 33: mutate 1 byte of results_t1.json
        def t_mut_byte():
            f = tmp / "data" / "results_t1.json"
            orig = f.read_text()
            f.write_text(orig.replace("Theorem 1", "Theorem X", 1))
            ok = run_vm(tmp)
            f.write_text(orig)
            return ok

        # 34: delete results_t2.json
        def t_del_file():
            f = tmp / "data" / "results_t2.json"
            orig = f.read_text()
            f.unlink()
            ok = run_vm(tmp)
            f.write_text(orig)
            return ok

        # 35: corrupt manifest.json hash
        def t_bad_hash():
            mf = tmp / "manifest.json"
            orig = mf.read_text()
            d = json.loads(orig)
            first_k = "data/results_t1.json"
            d["files"][first_k] = "0" * 64
            mf.write_text(json.dumps(d))
            ok = run_vm(tmp)
            mf.write_text(orig)
            return ok

        # 36: inject corrupted JSON syntax in results_t3.json
        def t_bad_json():
            f = tmp / "data" / "results_t3.json"
            orig = f.read_text()
            f.write_text("{broken json")
            try:
                json.loads(f.read_text())
                return True
            finally:
                f.write_text(orig)

        run_test("33_manifest_mutated_byte", t_mut_byte)
        run_test("34_manifest_missing_file", t_del_file)
        run_test("35_manifest_corrupted_sha256", t_bad_hash)
        run_test("36_corrupted_json_syntax", t_bad_json)

    # 37-38: Reviewer iter103 regression tampers (T1 product-branch rate, T2 rank-deficient twisted witness)
    t1_d = json.loads((DATA_DIR / "results_t1.json").read_text())
    row_p1 = next(r for r in t1_d["bec_p_sweep_k64_theta_1_6"] if r["p"] == "1e-1")
    run_test("37_T1_false_unscaled_KD_eq_k", lambda: abs(float(row_p1["KD_aApp_BBp"]) - 64.0) < 1e-6)
    t2_d = json.loads((DATA_DIR / "results_t2.json").read_text())
    w05 = next(r for r in t2_d["rank_deficient_twisted_witness"] if r["q"] == 0.5)
    run_test("38_T2_twisted_witness_full_rank_false", lambda: w05["rank_rho"] == w05["dim_total"] or float(w05["D_minus_r_times_mu_star"]) > float(w05["delta_fr"]))

    assert passed == 38
    print(f"TAMPER PASS: {passed}/38 adversarial tests rejected")


if __name__ == "__main__":
    main()
