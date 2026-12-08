#!/usr/bin/env python3
"""Cycle #14 (ARR-2026-2VBGTMYR9T8PPBB5) Pytest Verification & Regression Suite."""
import ast
import json
import re
from fractions import Fraction
from pathlib import Path
import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent


def test_01_zero_float_summary_all_pass():
    p = ROOT / "artifacts" / "zero_float_summary.json"
    assert p.exists(), "Run src/verify_zero_float.py first"
    data = json.loads(p.read_text(encoding="utf-8"))
    assert data["record_id"] == "ARR-2026-2VBGTMYR9T8PPBB5"
    for i in range(1, 11):
        assert data[f"cert_{i:02d}"]["status"] == "PASS"
    assert data["cert_10"]["float_literals"] == 0
    assert data["cert_10"]["float_calls"] == 0
    assert data["cert_10"]["float_imports"] == 0


def test_02_zero_float_ast_hygiene_independent():
    src = (ROOT / "src" / "verify_zero_float.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        assert not (isinstance(node, ast.Constant) and isinstance(node.value, float))
        if isinstance(node, ast.Import):
            for al in node.names:
                assert al.name.split(".")[0] not in {"numpy", "scipy", "math", "cmath", "mpmath"}
        if isinstance(node, ast.ImportFrom) and node.module:
            assert node.module.split(".")[0] not in {"numpy", "scipy", "math", "cmath", "mpmath"}


def test_03_lean_hygiene_and_axioms_audit():
    lean_p = ROOT / "lean" / "D4IteratedBalabanRGAndTensorGlueball.lean"
    audit_p = ROOT / "artifacts" / "lean_axioms_audit.txt"
    assert lean_p.exists() and audit_p.exists()
    raw = lean_p.read_text(encoding="utf-8")
    # Strip block and line comments before hygiene check
    clean = re.sub(r"/-.*?-/", "", raw, flags=re.S)
    clean = re.sub(r"--[^\n]*", "", clean)
    for forbidden in ("import ", "sorry", "axiom ", "native_decide", "admit"):
        assert forbidden not in clean, f"Forbidden token {forbidden!r} in Lean file!"
    audit = audit_p.read_text(encoding="utf-8")
    assert "sorryAx" not in audit
    assert "Lean.ofReduceBool" not in audit
    for i in range(1, 11):
        assert f"thm{i:02d}_" in audit


def test_04_b4_quartic_poly_and_enclosure_exact():
    def P4(a):
        return 129129 * a ** 4 - 695352 * a ** 3 + 1560054 * a ** 2 - 1862136 * a + 778648
    assert P4(Fraction(7650, 10000)) > 0
    assert P4(Fraction(7651, 10000)) < 0
    assert Fraction(7651, 10000) < Fraction(843, 1000)


def test_05_all_scale_dominance_and_tadpole_exact():
    # (7+2c)^2 - 9(5+4c) == 4(1-c)^2 for exact sample rationals
    for c in [Fraction(0), Fraction(1, 2), Fraction(7, 10), Fraction(-1, 3)]:
        assert (7 + 2 * c) ** 2 - 9 * (5 + 4 * c) == 4 * (1 - c) ** 2
    # Continuum-matched c1^{D4, K3} = 11/32 = 3/32 (acoustic) + 1/4 (optical) vs c1^{Z4} = 1/4:
    assert Fraction(11, 32) == Fraction(3, 32) + Fraction(1, 4)
    assert Fraction(11, 32) / Fraction(1, 4) == Fraction(11, 8)
    assert Fraction(1, 4) / Fraction(3, 32) == Fraction(8, 3)
    assert (Fraction(11, 32) / 3) / (Fraction(1, 4) / 4) == Fraction(11, 6)


def test_06_auxiliary_numerical_summary_consistent():
    p = ROOT / "artifacts" / "auxiliary_numerical_summary.json"
    assert p.exists()
    aux = json.loads(p.read_text(encoding="utf-8"))
    assert aux["b4_isotropy_and_scaling"]["empirical_disp_order"] > 3.95
    assert aux["b4_isotropy_and_scaling"]["pol_split_suppression_at_k004"] > 30000.0
    assert aux["b4_fluctuation_gap"]["peak_d4"]["ratio_eq_a"] > 13.0
    assert aux["b4_fluctuation_gap"]["peak_d4"]["ratio_eq_V"] > 19.0
    for row in aux["all_scale_face_centers"]:
        assert row["d4_face_hat_eq_a"] > row["z4_face_hat"]


def test_07_qmc_preflight_gauge_inv_and_zero_cross_slice_leak():
    import sys
    sys.path.insert(0, str(ROOT / "src"))
    import verify_cycle14_tensor_glueball_qmc as qmc
    pre = qmc.verify_preflight()
    assert pre["err_4d"] < 1e-12
    assert pre["err_3d"] < 1e-12
    assert pre["cross_slice_leak"] == 0.0
    assert pre["hb_pk3_b2"] > 0.65


def test_08_jackknife_and_cosh_mass_exact():
    import sys
    sys.path.insert(0, str(ROOT / "src"))
    import verify_cycle14_tensor_glueball_qmc as qmc
    # Exact jackknife linear regression check
    xs = np.arange(1, 51, dtype=np.float64)
    m, e = qmc.jackknife_blocked(xs, lambda a: float(np.mean(a)), n_blocks=10)
    assert abs(m - 25.5) < 1e-14
    block_means = xs.reshape(10, 5).mean(axis=1)
    expected_e = np.sqrt(np.sum((block_means - block_means.mean()) ** 2) / (10 * 9))
    assert abs(e - expected_e) < 1e-13
    # Exact cosh effective mass inversion
    L = 8
    m_true = 1.37
    ratio = np.cosh(m_true * (0 - L / 2.0)) / np.cosh(m_true * (1 - L / 2.0))
    assert abs(qmc.solve_cosh_mass(float(ratio), L, 0) - m_true) < 1e-9


def test_09_qmc_results_if_present():
    p = ROOT / "artifacts" / "cycle14_qmc_results.json"
    if not p.exists():
        pytest.skip("Cycle #14 QMC not yet run (queued after Cycle #13 QMC finishes)")
    data = json.loads(p.read_text(encoding="utf-8"))
    assert data["record_id"] == "ARR-2026-2VBGTMYR9T8PPBB5"
    assert len(data["chains"]) == 8
    # Verify weak-coupling pureK3 b=5.0 matches 1-loop prediction within 5%
    c5 = data["chains"]["pureK3_b5p00"]
    assert abs(c5["pk3"]["mean"] - c5["pk3"]["one_loop_pred"]) < 0.02
    # Verify Schur zero cross-channel mixing across confining chains (< 4 sigma from 0)
    for tag in ["pureK3_b1p20", "pureK3_b1p24", "magic_b1p20", "magic_b1p25", "magic_b1p30"]:
        sc = data["chains"][tag]["glueballs"]["schur_T2p_Ep_cross_dt0"]
        assert abs(sc["signed_norm_mean"]) < 4.0 * max(1e-6, sc["signed_norm_err"])
    # Verify code fix for non-negative rms_norm_6pairs (no reversed tuple unpacking!)
    src_qmc = (ROOT / "src" / "verify_cycle14_tensor_glueball_qmc.py").read_text(encoding="utf-8")
    assert "_, rms_cross = schur_norm_fn(idx_all)" in src_qmc
    assert "rms_cross, _ = schur_norm_fn(idx_all)" not in src_qmc
