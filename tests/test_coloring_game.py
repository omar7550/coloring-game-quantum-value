"""Tests for the K_n colouring game (arXiv:2611.19002v1): exact strategies, certificates, mutations, hygiene."""

from __future__ import annotations

import json
import random
import sys
from fractions import Fraction
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

from qc_lab.coloring_game import (  # noqa: E402
    ONE,
    Cyc,
    affine_value,
    certificate_from_json,
    check_pvm,
    classical_points,
    classical_value,
    concat_reduce,
    dagger,
    expand,
    fourier_strategy,
    game_polynomial,
    gram_polynomial,
    hadamard_family_4,
    hadamard_strategy,
    ldl_psd,
    ldl_psd_integer,
    mono_mul,
    poly_add,
    scale_to_integers,
    strategy_behaviour,
    synchronous_quantum_value,
    threshold_p,
    trureturing_classical_formula,
    verify_certificate,
    verify_certificate_file,
    win_probability,
    xi_mu,
)

DATA = ROOT / "data" / "coloring_game"
CERTS = DATA / "certificates"


# ------------------------------------------------------------------ algebra


def test_word_reduction_rules():
    assert concat_reduce(((0, 0),), ((0, 0),)) == ((0, 0),)  # P^2 = P
    assert concat_reduce(((0, 0),), ((0, 1),)) is None  # orthogonal outcomes
    assert concat_reduce(((0, 0),), ((1, 0),)) == ((0, 0), (1, 0))
    assert mono_mul((((0, 0),), ()), ((), ((2, 1),))) == (((0, 0),), ((2, 1),))  # A and B commute
    assert dagger((((0, 0), (1, 1)), ((2, 0),))) == (((1, 1), (0, 0)), ((2, 0),))


def test_completeness_expansion():
    for m in (3, 4):
        tot = {}
        for a in range(m):
            tot = poly_add(tot, expand([(1, a)], [], m))
        assert tot == {ONE: 1}


def test_game_polynomial_value_on_deterministic_strategy():
    n, m, p = 4, 3, Fraction(2, 7)
    W = game_polynomial(n, m, p)
    fa, fb = (0, 1, 2, 0), (0, 2, 1, 1)

    def ev(mono):
        v = 1
        for x, a in mono[0]:
            v *= 1 if fa[x] == a else 0
        for y, b in mono[1]:
            v *= 1 if fb[y] == b else 0
        return v

    val = sum(c * ev(k) for k, c in W.items())
    direct = sum(
        (p / n if x == y else (1 - p) / (n * (n - 1)))
        for x in range(n)
        for y in range(n)
        if (x == y) == (fa[x] == fb[y])
    )
    assert val == direct


def test_cyclotomic_arithmetic():
    z = Cyc.zeta(12)
    p = Cyc.of(12, 1)
    for _ in range(12):
        p = p * z
    assert p == Cyc.of(12, 1)
    s3 = z + z.conj()  # 2 cos(pi/6) = sqrt 3
    assert s3 * s3 == Cyc.of(12, 3)
    assert (s3 * s3.inverse()) == Cyc.of(12, 1)


# ------------------------------------------------------------------ T0 baseline


def test_threshold_and_paper_values_4_3():
    assert threshold_p(4, 3) == Fraction(5, 14)
    assert synchronous_quantum_value(4, 3, Fraction(5, 14)) == Fraction(13, 14)
    assert synchronous_quantum_value(4, 3, Fraction(1, 2)) == Fraction(17, 18)


@pytest.mark.parametrize("n,m", [(4, 3), (5, 3), (5, 4)])
def test_section_4_1_strategy_exact(n, m):
    psi, A, B = fourier_strategy(n, m)
    beh, _ = strategy_behaviour(psi, A, B)
    xi, mu = xi_mu(n, m, beh)
    assert xi == Cyc.of(xi.N, n)
    assert mu.rational() == Fraction(n * n, m) - n
    for p in (Fraction(1, 7), threshold_p(n, m), Fraction(1, 2)):
        assert win_probability(n, m, p, beh).rational() == synchronous_quantum_value(n, m, p)


def test_hadamard_family_strategies_are_synchronous_optimal_5_4():
    N = 20
    i = Cyc.zeta(N, 5)
    for a, b, c in ((1, 0, 1), (0, 1, 1), (3, 4, 5)):
        e = Cyc.of(N, Fraction(a, c)) + i * Fraction(b, c)
        psi, A, B = hadamard_strategy(5, 4, hadamard_family_4(e), N)
        beh, _ = strategy_behaviour(psi, A, B)
        xi, mu = xi_mu(5, 4, beh)
        assert (xi.rational(), mu.rational()) == (5, Fraction(5, 4))


def test_section_4_1_strategy_values_4_3():
    psi, A, B = fourier_strategy(4, 3)
    beh, _ = strategy_behaviour(psi, A, B)
    assert win_probability(4, 3, Fraction(5, 14), beh).rational() == Fraction(13, 14)
    assert win_probability(4, 3, Fraction(1, 2), beh).rational() == Fraction(17, 18)


@pytest.mark.parametrize("n,m", [(4, 3), (5, 3)])
def test_classical_formula_on_grid(n, m):
    pts = classical_points(n, m)
    for k in range(1, 200):
        p = Fraction(k, 200)
        if p < Fraction(2, m + 2):
            assert classical_value(n, m, p, pts) == trureturing_classical_formula(n, m, p)
    if (n, m) == (4, 3):
        for k in range(1, 200):
            p = Fraction(k, 200)
            assert classical_value(n, m, p, pts) == max(Fraction(5, 6) + p / 6, 1 - Fraction(3, 4) * p)


# ------------------------------------------------------------------ certificates


def _cert_files():
    return sorted(CERTS.glob("cert_*.json"))


@pytest.mark.parametrize("path", _cert_files(), ids=lambda p: p.name)
def test_certificate_exact(path):
    cert = json.loads(path.read_text())
    res = verify_certificate_file(cert)
    assert res["ok"], res["message"]
    if cert["kind"] == "tight":
        assert Fraction(cert["lam"]) == synchronous_quantum_value(cert["n"], cert["m"], Fraction(cert["p"]))


def test_t0_certificates_present():
    names = {p.name for p in _cert_files()}
    assert "cert_n4_m3_p5_14_tight.json" in names
    assert "cert_n4_m3_p1_2_tight.json" in names


def _load(name):
    cert = json.loads((CERTS / name).read_text())
    basis, G = certificate_from_json(cert)
    return cert, basis, G


def test_mutation_wrong_gram_entry_rejected():
    cert, basis, G = _load("cert_n4_m3_p1_2_tight.json")
    G2 = [row[:] for row in G]
    G2[1][5] += Fraction(1, 10**6)
    G2[5][1] += Fraction(1, 10**6)
    ok, msg = verify_certificate(4, 3, cert["p"], cert["lam"], basis, G2)
    assert not ok and "identity fails" in msg


def test_mutation_wrong_bound_rejected():
    cert, basis, G = _load("cert_n4_m3_p1_2_tight.json")
    ok, _ = verify_certificate(4, 3, cert["p"], Fraction(cert["lam"]) - Fraction(1, 10**9), basis, G)
    assert not ok
    ok, _ = verify_certificate(4, 3, Fraction(cert["p"]) + Fraction(1, 10**9), cert["lam"], basis, G)
    assert not ok


def test_mutation_non_psd_gram_rejected():
    cert, basis, G = _load("cert_n4_m3_p1_2_tight.json")
    seen = {}
    pair = None
    for i in range(len(basis)):
        for j in range(i + 1, len(basis)):
            w = mono_mul(dagger(basis[i]), basis[j])
            if w is None:
                continue
            if w in seen and seen[w][0] != i:
                pair = (seen[w], (i, j))
                break
            seen.setdefault(w, (i, j))
        if pair:
            break
    assert pair is not None
    (a, b), (c, d) = pair
    G2 = [row[:] for row in G]
    t = Fraction(1000)
    G2[a][b] += t
    G2[b][a] += t
    G2[c][d] -= t
    G2[d][c] -= t
    assert gram_polynomial(basis, G2) == gram_polynomial(basis, G)
    ok, msg = verify_certificate(4, 3, cert["p"], cert["lam"], basis, G2)
    assert not ok and "not PSD" in msg


def test_mutation_orbit_parameter_rejected():
    cert = json.loads((CERTS / "cert_n4_m3_p1_2_tight.json").read_text())
    bad = dict(cert)
    params = list(cert["orbit_parameters"])
    k = next(i for i, v in enumerate(params) if Fraction(v) != 0)
    params[k] = str(Fraction(params[k]) + 1)
    bad["orbit_parameters"] = params
    assert not verify_certificate_file(bad)["ok"]


def test_mutation_wrong_strategy_entry_rejected():
    psi, A, B = fourier_strategy(4, 3)
    A2 = [[[row[:] for row in P] for P in pvm] for pvm in A]
    A2[1][0][0][1] = A2[1][0][0][1] + Fraction(1, 100)
    ok, _ = check_pvm(A2[1])
    assert not ok
    with pytest.raises(ValueError):
        strategy_behaviour(psi, A2, B)


def test_ldl_detects_negative_direction():
    ok, _, _ = ldl_psd([[Fraction(1), Fraction(2)], [Fraction(2), Fraction(1)]])
    assert not ok
    ok, _, r = ldl_psd([[Fraction(1), Fraction(1)], [Fraction(1), Fraction(1)]])
    assert ok and r == 1


def test_integer_ldl_agrees_with_fraction_ldl():
    rng = random.Random(5)
    for _ in range(200):
        k = rng.randint(1, 6)
        r = rng.randint(1, k)
        V = [[Fraction(rng.randint(-3, 3), rng.randint(1, 4)) for _ in range(r)] for _ in range(k)]
        G = [[sum((V[i][t] * V[j][t] for t in range(r)), Fraction(0)) for j in range(k)] for i in range(k)]
        if rng.random() < 0.5:
            i = rng.randrange(k)
            G[i][i] -= Fraction(1, rng.randint(1, 50))
        a = ldl_psd(G)
        b = ldl_psd_integer(scale_to_integers(G)[0])
        assert a[0] == b[0] and (not a[0] or a[2] == b[2])
    cert, basis, G = _load("cert_n4_m3_p5_14_tight.json")
    assert ldl_psd(G)[2] == ldl_psd_integer(scale_to_integers(G)[0])[2] == 54


def test_dumping_strategy_value():
    from coloring_game_verify import dump_xi_mu

    assert dump_xi_mu(4, 3) == (1, 0)
    assert affine_value(4, 3, 1, 0, Fraction(1, 5)) == 1 - Fraction(3, 4) * Fraction(1, 5)
    assert synchronous_quantum_value(4, 3, Fraction(4, 31)) == affine_value(4, 3, 1, 0, Fraction(4, 31))


# ------------------------------------------------------------------ results & hygiene


def test_results_consistent_with_certificates():
    res = json.loads((DATA / "results.json").read_text())
    files = {p.name for p in _cert_files()}
    assert len(files) == 19
    for pair in res["pairs"]:
        for pt in pair["upper_bound_points"]:
            if pt.get("certificate"):
                assert pt["certificate"] in files
        if pair.get("proved_interval"):
            lo = Fraction(pair["proved_interval"]["from"])
            cert = json.loads((CERTS / pair["proved_interval"]["certificate"]).read_text())
            assert Fraction(cert["p"]) == lo and cert["kind"] == "tight"


def test_no_host_paths_or_attribution_in_release_files():
    bad = [w[::-1] for w in ("/emoh/", "/sresU/", "-yb-derohtua-oc", "edualc", "ciporhtna", "ianepo", "tpg", "inimeg",
                              "xedoc", "tolipoc")]
    files = (
        [
            ROOT / "README.md",
            ROOT / "LICENSE",
            ROOT / "pyproject.toml",
            ROOT / "verify.sh",
            ROOT / "src" / "qc_lab" / "coloring_game.py",
            Path(__file__),
        ]
        + sorted((ROOT / "scripts").glob("coloring_game_*.py"))
        + [p for p in sorted(DATA.rglob("*")) if p.is_file()]
    )
    for path in files:
        text = path.read_text(errors="ignore").lower()
        for b in bad:
            assert b not in text, (str(path.relative_to(ROOT)), b[:2])
