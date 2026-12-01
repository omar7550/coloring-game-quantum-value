"""Assemble data/coloring_game/results.json from committed certificates, strategies and numerics.

    uv run python scripts/coloring_game_results.py

Exact statements are derived only from certificates that ``coloring_game_verify.py`` accepts and from
the exact strategies; numerical files are copied into the 'numerical' section unchanged in meaning.
"""

from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from qc_lab.coloring_game import affine_value, synchronous_quantum_value, threshold_p  # noqa: E402

DATA = ROOT / "data" / "coloring_game"


def lower(n: int, m: int, p: Fraction) -> Fraction:
    """max of the Section 4.1 strategy and the Section 4.5 dumping strategy (xi = m - 2, mu' = 0)."""
    return max(synchronous_quantum_value(n, m, p), affine_value(n, m, m - 2, 0, p))


def crossing(n: int, m: int) -> Fraction:
    """p where the dumping line meets the synchronous line."""
    # 1 - p + p (m-2)/n = p + (1-p)(1-q),  q = (n-m)/(m(n-1))
    q = Fraction(n - m, m * (n - 1))
    # 1 - p + p(m-2)/n - p - (1-p)(1-q) = 0  ->  q - p(1 + 1 - (m-2)/n - 1 + q) ... solve linearly
    f = lambda p: 1 - p + p * Fraction(m - 2, n) - (p + (1 - p) * (1 - q))  # noqa: E731
    f0, f1 = f(Fraction(0)), f(Fraction(1))
    return f0 / (f0 - f1)


def build():
    ver = json.loads((DATA / "verification.json").read_text())
    ok_files = {c["file"] for c in ver["certificates"] if c["ok"]}
    certs = {}
    for path in sorted((DATA / "certificates").glob("cert_*.json")):
        if path.name not in ok_files:
            continue
        c = json.loads(path.read_text())
        certs.setdefault((c["n"], c["m"]), []).append((path.name, c))
    out = {"source": "arXiv:2611.19002v1", "pairs": []}
    for pair in ver["pairs"]:
        n, m = pair["n"], pair["m"]
        cs = certs.get((n, m), [])
        tight = sorted([(Fraction(c["p"]), name, c) for name, c in cs if c["kind"] == "tight"])
        strict = sorted([(Fraction(c["p"]), name, c) for name, c in cs if c["kind"] == "strict"])
        rec = {
            "n": n,
            "m": m,
            "p_th": str(threshold_p(n, m)),
            "sync_line": f"p + (1 - p)(1 - {Fraction(n - m, m * (n - 1))})",
            "dump_line": f"1 - p + p*{Fraction(m - 2, n)}",
            "dump_sync_crossing": str(crossing(n, m)),
            "fourier_strategy": pair["fourier_strategy"],
            "dump_strategy": pair["dump_strategy"],
        }
        p1 = tight[0][0] if tight else None
        if tight:
            rec["proved_interval"] = {
                "from": str(p1),
                "to": "1",
                "value": f"p + (1 - p)(1 - {Fraction(n - m, m * (n - 1))})",
                "certificate": tight[0][1],
                "level": tight[0][2]["level"],
                "sets": "tensor-product and commuting-operator",
                "argument": "Section 4.1 strategy attains the value; the tight certificate at p = from bounds the commuting-operator value there; both values are convex in p and equal 1 at p = 1, so they equal the synchronous line on [from, 1].",
            }
        pts = [{"p": "0", "lam": "1", "certificate": None, "kind": "trivial (1 - W is a sum of squares of the losing products)"}]
        for p, name, c in strict + tight:
            pts.append({"p": str(p), "lam": c["lam"], "certificate": name, "kind": c["kind"], "level": c["level"]})
        pts.sort(key=lambda q: Fraction(q["p"]))
        rec["upper_bound_points"] = pts
        segs = []
        for a, b in zip(pts, pts[1:]):
            pa, pb = Fraction(a["p"]), Fraction(b["p"])
            if p1 is not None and pa >= p1:
                break
            la, lb = Fraction(a["lam"]), Fraction(b["lam"])
            cand = [pa, pb] + [x for x in [crossing(n, m)] if pa < x < pb]
            gaps = []
            for x in cand:
                u = la + (lb - la) * (x - pa) / (pb - pa)
                gaps.append(u - lower(n, m, x))
            segs.append(
                {
                    "from": str(pa),
                    "to": str(pb),
                    "upper_at_from": str(la),
                    "upper_at_to": str(lb),
                    "lower": "max(sync line, dump line)",
                    "max_gap": str(max(gaps)),
                    "max_gap_float": float(max(gaps)),
                }
            )
        rec["certified_bound_segments"] = segs
        for name in ("npa_scan", "seesaw"):
            f = DATA / f"{name}_n{n}_m{m}.json"
            rec[name + "_file"] = f.name if f.exists() else None
        f = DATA / f"npa_scan_n{n}_m{m}.json"
        if f.exists():
            scan = json.loads(f.read_text())
            low = [q for q in scan["points"] if q["p_float"] <= 0.1 and q["npa_minus_max_lower"] > 1e-6]
            if low:
                slopes = [(1 - q["npa_upper_float"]) / q["p_float"] for q in low]
                ident = Fraction(sum(slopes) / len(slopes)).limit_denominator(200)
                rec["npa_low_p_line"] = {
                    "evidence": "numerical evidence only",
                    "points": [q["p"] for q in low],
                    "slopes_float": slopes,
                    "spread": max(slopes) - min(slopes),
                    "rational_with_denominator_at_most_200": str(ident),
                    "distance_to_it": max(abs(x - float(ident)) for x in slopes),
                }
        out["pairs"].append(rec)
    return out


def main():
    res = build()
    (DATA / "results.json").write_text(json.dumps(res, indent=1) + "\n")
    print("wrote data/coloring_game/results.json")


if __name__ == "__main__":
    main()
