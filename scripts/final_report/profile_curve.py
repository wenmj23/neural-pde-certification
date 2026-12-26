"""Run from the project root. Compute the diagnostic of Fig. 5 using stored weights."""

import sys, csv, hashlib, json
from pathlib import Path
from fractions import Fraction as F

if not __debug__:
    raise SystemExit("Run Python without -O")
if len(sys.argv) != 2:
    raise SystemExit("Usage: profile_curve.py new_profile.csv")
root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / "scripts"))
from flint import arb
from arb_polynomial_forcing import PolynomialForcing
from arb_shaped_remainder import ShapedVerifier
from arb_cubic_reconstruction import CubicVerifier
from arb_certification import exact_fraction as ef

base = root / "results/2026-11-02/new_forcing_study"
fixture = base / "training_metadata/frozen_networks.json"
sha = "28c3c7a9da832b21af635dee344cc25835e5f9fd0e74e5e83301aa0657c83795"
assert hashlib.sha256(fixture.read_bytes()).hexdigest() == sha
name = "poly_quadratic_12x2_depth2_seed402"
old = json.loads((base / "certificates/records.json").read_text())
n = 16
net = PolynomialForcing(fixture, name, sha, [0, 0, 12], bits=103)


def make_z(degree):
    v = (ShapedVerifier if degree == 2 else CubicVerifier)(net, "moment", subdivision=2)
    v.uniform(n)
    result = v.certify()
    prior = next(
        z
        for z in old
        if z["degree"] == degree and z["intervals"] == n and z["network"] == name
    )
    for k in ["lower", "upper", "remainder_upper", "z_lower", "z_upper"]:
        assert ef(result[k]) == F(prior[k])
    cells = v.prepare(v.nodes)
    powers = []
    for c in cells:
        if degree == 3:
            coef = c["p"]
        else:
            a, b, d = c["r0"], c["rm"], c["r1"]
            coef = [a, 4 * b - 3 * a - d, 2 * (a + d - 2 * b)]
        powers.append(coef)
    h = arb(1) / n
    slope = sum(
        h * sum(b * ((1 - i * h) / (j + 1) - h / (j + 2)) for j, b in enumerate(coef))
        for i, coef in enumerate(powers)
    )
    z = arb(0)
    pieces = []
    for coef in powers:
        poly = [z, h * slope] + [
            -h * h * b / ((j + 1) * (j + 2)) for j, b in enumerate(coef)
        ]
        pieces.append(poly)
        z = sum(poly)
        slope -= h * sum(b / (j + 1) for j, b in enumerate(coef))
    assert z.contains(0)

    def ev(k):
        i = min(k // 64, n - 1)
        t = arb(k - 64 * i) / 64
        a = arb(0)
        for b in pieces[i][::-1]:
            a = a * t + b
        return a

    return ev, result["remainder_upper"], result["z_upper"]


q, dq, uq = make_z(2)
c, dc, uc = make_z(3)
rows = []
for i in range(1025):
    x = arb(i) / 1024
    e = x * (1 - x) * net.network_jet(x, 0)[0] - (x - x**4)
    z2, z3 = q(i), c(i)
    assert (e - z2).abs_upper() <= dq and (e - z3).abs_upper() <= dc
    assert z2.abs_upper() <= uq and z3.abs_upper() <= uc
    rows.append([float(z.mid()) for z in (x, e, z2, z3, e - z2, e - z3, dq, dc)])
with Path(sys.argv[1]).open("x", newline="") as f:
    w = csv.writer(f)
    w.writerow(
        [
            "x",
            "signed_error",
            "z2",
            "z3",
            "error_minus_z2",
            "error_minus_z3",
            "D2",
            "D3",
        ]
    )
    w.writerows(rows)
print(
    "Sample minima, maxima (micro-units)",
    [(min(m) * 1e6, max(m) * 1e6) for m in list(zip(*rows))[1:]],
)
