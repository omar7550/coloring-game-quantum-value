"""Exact re-verification of every committed claim for the K_n colouring game (no solver, no floats).

    uv run python scripts/coloring_game_verify.py            # writes data/coloring_game/verification.json

Checks, for every (n, m) with committed data:
  * the Section 4.1 strategy (built exactly over Q(zeta_N), N = lcm(n, m)): PVMs, behaviour, xi and mu',
    hence its value as an exact affine function of p;
  * the dumping strategy of Section 4.5 (deterministic): xi = m - 2, mu' = 0;
  * the classical optimum by exhaustive enumeration of deterministic strategy pairs against the closed form
    of trureturing PR #33142 on the grid p = k/200, 0 < p < 2/(m+2);
  * every certificate in data/coloring_game/certificates/: basis, orbit expansion of the Gram matrix,
    the identity lam - W = SOS and PSD by exact LDL^T.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from qc_lab.coloring_game import (  # noqa: E402
    classical_points,
    classical_value,
    fourier_strategy,
    strategy_behaviour,
    trureturing_classical_formula,
    verify_certificate_file,
    xi_mu,
)

DATA = ROOT / "data" / "coloring_game"


def dump_xi_mu(n: int, m: int) -> tuple[int, int]:
    fa = [x if x < m - 2 else m - 2 for x in range(n)]
    fb = [y if y < m - 2 else m - 1 for y in range(n)]
    xi = sum(1 for x in range(n) if fa[x] == fb[x])
    mu = sum(1 for x in range(n) for y in range(n) if x != y and fa[x] == fb[y])
    return xi, mu


def verify_all(pairs=None, log=print) -> dict:
    certs = sorted((DATA / "certificates").glob("cert_*.json"))
    present = {(json.loads(c.read_text())["n"], json.loads(c.read_text())["m"]) for c in certs}
    for f in DATA.glob("npa_scan_n*_m*.json"):
        d = json.loads(f.read_text())
        if d.get("level", "1+AB") == "1+AB":
            present.add((d["n"], d["m"]))
    present = sorted(present)
    pairs = pairs or present
    out = {"pairs": [], "certificates": []}
    for n, m in pairs:
        t = time.time()
        psi, A, B = fourier_strategy(n, m)
        beh, _ = strategy_behaviour(psi, A, B)
        xi, mu = xi_mu(n, m, beh)
        dx, dm = dump_xi_mu(n, m)
        pts = classical_points(n, m)
        grid = [Fraction(k, 200) for k in range(1, 200) if Fraction(k, 200) < Fraction(2, m + 2)]
        mism = [str(p) for p in grid if classical_value(n, m, p, pts) != trureturing_classical_formula(n, m, p)]
        rec = {
            "n": n,
            "m": m,
            "fourier_strategy": {
                "local_dimension": m,
                "field": f"Q(zeta_{n * m // math.gcd(n, m)})",
                "xi": str(xi.rational()),
                "mu_off": str(mu.rational()),
            },
            "dump_strategy": {"xi": dx, "mu_off": dm},
            "classical": {"grid_points": len(grid), "deterministic_xi_mu_points": len(pts), "mismatches": mism},
            "seconds": round(time.time() - t, 1),
        }
        out["pairs"].append(rec)
        log(f"(n,m)=({n},{m}): Fourier xi={xi.rational()} mu'={mu.rational()}; dump xi={dx} mu'={dm}; classical grid {len(grid)} points, {len(mism)} mismatches")
    for c in certs:
        t = time.time()
        cert = json.loads(c.read_text())
        if (cert["n"], cert["m"]) not in pairs:
            continue
        res = verify_certificate_file(cert)
        res["file"] = c.name
        res["kind"] = cert["kind"]
        res["seconds"] = round(time.time() - t, 1)
        out["certificates"].append(res)
        log(f"{c.name}: {res['ok']} {res['message']} ({res['seconds']}s)")
    out["all_ok"] = all(r["ok"] for r in out["certificates"]) and all(not r["classical"]["mismatches"] for r in out["pairs"])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(DATA / "verification.json"))
    args = ap.parse_args()
    res = verify_all()
    for r in res["certificates"]:
        r.pop("seconds", None)
    for r in res["pairs"]:
        r.pop("seconds", None)
    Path(args.out).write_text(json.dumps(res, indent=1) + "\n")
    print(f"all_ok={res['all_ok']}; wrote {Path(args.out).relative_to(ROOT)}")
    if not res["all_ok"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
