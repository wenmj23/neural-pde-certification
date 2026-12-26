"""Recalculate key report claims with Python 3.12. No external packages needed."""

import sys, json, statistics, hashlib
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

root = Path(__file__).resolve().parents[2]
here = root / "results/2026-12-25"
nov = root / "results/2026-11-02"
archives = {
    "matched/records.json": nov / "new_pinn_baselines/accuracy/records.json",
    "continuous/records.json": nov / "new_forcing_study/certificates/records.json",
    "continuous/references.json": nov
    / "new_forcing_study/certificates/references.json",
}
if not __debug__:
    raise SystemExit("Run Python without -O")
if len(sys.argv) > 2:
    raise SystemExit("Usage: python verify.py [recomputed_run]")
run = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else None


def read(name):
    path = (run / name) if run else archives.get(name, here / name)
    return json.loads(path.read_bytes())


def outcome(l, u):
    return (
        "within" if u <= F(1, 100000) else "exceeds" if l > F(1, 100000) else "unknown"
    )


median = statistics.median
for line in (here / "SHA256SUMS").read_text().splitlines():
    h, rel = line.split("  ", 1)
    assert hashlib.sha256((here / rel).read_bytes()).hexdigest() == h, rel
print("Supplement file checksums passed.")
if run:
    for name, path in archives.items():
        assert read(name) == json.loads(path.read_bytes()), name
    assert (run / "profile.csv").read_text() == (
        here / "profile.csv"
    ).read_text(), "Figure 5 data mismatch"
    print("Matched archived certificates, continuous references and Figure 5 profile.")
data = read("matched/records.json")
assert (
    len(data) == 144
    and len(read("continuous/records.json")) == 120
    and len(read("continuous/references.json")) == 12
)
assert all(
    F(r["lower"]) <= F(r["reference_lower"]) <= F(r["reference_upper"]) <= F(r["upper"])
    for r in data
)
print("Table 2 at 64 cells: median upper bound / reference midpoint")
for method, expected in zip(
    ("global", "spatial", "signed_quadratic", "signed_cubic"),
    (149.56, 20.18, 1.0194, 1.0003),
):
    rows = [r for r in data if r["intervals"] == 64 and r["method"] == method]
    assert len(rows) == 12
    ratio = median(
        2 * F(r["upper"]) / (F(r["reference_lower"]) + F(r["reference_upper"]))
        for r in rows
    )
    counts = Counter(outcome(F(r["lower"]), F(r["upper"])) for r in rows)
    assert round(float(ratio), 4 if method.startswith("signed") else 2) == expected
    assert counts == (
        Counter(within=3, exceeds=9)
        if method.startswith("signed")
        else Counter(unknown=12)
    )
    print(method, expected, dict(counts))
a = read("equal_calls.json")
b = read("equal_calls_medians.json")
assert len(a) == 216 and len(b) == 72
ref = json.loads((here / "equal_calls.json").read_bytes())
for r, s in zip(a, ref):
    assert set(r) == set(s) and all(r[k] == s[k] for k in r if k != "wall_ns")
expected_ratios = {49: (1.9179, 1.1720), 97: (1.0587, 1.0059), 193: (1.0040, 1.0003)}
print("Table 5: residual calls, degree, median U/M, decided, tight, median time (ms)")
for calls, expected in [
    (49, ((4, 0), (6, 2))),
    (97, ((9, 2), (12, 7))),
    (193, ((12, 8), (12, 12))),
]:
    for degree, (decided, tight) in zip([2, 3], expected):
        rows = [r for r in b if r["calls"] == calls and r["degree"] == degree]
        assert len(rows) == len(set(r["network"] for r in rows)) == 12
        for r in rows:
            raw = [
                x
                for x in a
                if all(x[k] == r[k] for k in ("network", "calls", "degree"))
            ]
            assert len(raw) == 3 and all(
                all(x[k] == r[k] for k in r if k != "median_ns") for x in raw
            )
            assert median(x["wall_ns"] for x in raw) == r["median_ns"]
            l, u = F(r["L"]), F(r["U"])
            assert l <= F(r["ref_low"]) <= F(r["ref_high"]) <= u
            assert r["decision"] == outcome(l, u) and r["tight"] == (
                l > 0 and 50 * u <= 51 * l
            )
        assert (
            sum(r["decision"] != "unknown" for r in rows) == decided
            and sum(r["tight"] for r in rows) == tight
        )
        ratio = median(
            2 * F(r["U"]) / (F(r["ref_low"]) + F(r["ref_high"])) for r in rows
        )
        assert round(float(ratio), 4) == expected_ratios[calls][degree - 2]
        print(
            calls,
            degree,
            f"{float(ratio):.4f}",
            decided,
            tight,
            round(median(r["median_ns"] for r in rows) / 1e6, 2),
        )
for key, n in [("sine_caps.json", 8), ("sine_modes.json", 18)]:
    rows = read(key)
    assert len(rows) == n and all(x["matches"] for x in rows)
    assert rows == json.loads((here / key).read_bytes())
    print(key, n, "records passed")
print("PASS. Timings vary. The checks cover recorded results only.")
