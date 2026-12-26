"""Invoke from a clean project checkout, with a new destination directory as the argument."""

from pathlib import Path
import sys, hashlib, platform, json, subprocess, random, time, tempfile, statistics, os
from fractions import Fraction as F
import flint, mpmath
from itertools import product

if not __debug__:
    raise SystemExit("Run Python without -O")
if len(sys.argv) > 2:
    raise SystemExit("Usage: replay.py [new_output_directory]")
root = Path(__file__).resolve().parents[2]
out = (
    Path(sys.argv[1]).resolve()
    if len(sys.argv) == 2
    else root / "results/generated" / time.strftime("report_%Y%m%d_%H%M%S")
)
os.chdir(root)
print("Replay output:", out, flush=True)
out.mkdir(parents=True, exist_ok=False)
sys.path.insert(0, str(root / "scripts"))
from arb_polynomial_forcing import PolynomialForcing
from arb_shaped_remainder import ShapedVerifier
from arb_cubic_reconstruction import CubicVerifier, SixthOrderDeep
from arb_certification import exact_fraction as ef
from flint import arb, fmpq


def load(p):
    return json.loads(p.read_bytes())


def save(name, data):
    (out / name).write_text(json.dumps(data, indent=2) + "\n")


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def classify(l, u, t):
    return "within" if u <= t else "exceeds" if l > t else "unknown"


assert flint.__version__ == "0.9.0"
study = root / "results/2026-11-02/new_forcing_study"
fixture = study / "training_metadata/frozen_networks.json"
h = sha(fixture)
assert h == "28c3c7a9da832b21af635dee344cc25835e5f9fd0e74e5e83301aa0657c83795"
nets = load(fixture)["networks"]
refs = {
    r["network"]: (F(r["lower"]), F(r["upper"]))
    for r in load(study / "certificates/references.json")
}
m = load(root / "results/2026-11-02/new_pinn_baselines/accuracy/records.json")
revision = None
if (root / ".git").exists():
    try:
        revision = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], text=True
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        pass
plan = dict(
    commit=revision,
    python=platform.python_version(),
    os=platform.system(),
    arch=platform.machine(),
    flint=flint.__version__,
    mpmath=mpmath.__version__,
    poly_fixture_sha256=h,
    matched_calls=[49, 97, 193],
    degrees=[2, 3],
    bits=103,
    subdivision=2,
    mode="moment",
    shuffle_seed=20261225,
    repeats=3,
    warmup_per_setting=1,
    tolerance="1/100000",
    tightness="51/50",
    scope="In-process wall time: new model incl. fixture read, verifier, uniform mesh and certify; excludes checking, training, references, interpreter startup and JSON export. Timer trials are serial.",
)
save("plan.json", plan)


def solve(n, d, c):
    k = (c - 1) // d
    start = time.perf_counter_ns()
    model = PolynomialForcing(
        fixture, n["label"], h, n["source_coefficients"], bits=103
    )
    v = (ShapedVerifier if d == 2 else CubicVerifier)(model, "moment", subdivision=2)
    v.uniform(k)
    res = v.certify()
    elapsed = time.perf_counter_ns() - start
    l, u = ef(res["lower"]), ef(res["upper"])
    a, b = refs[n["label"]]
    assert (
        l <= a <= b <= u
        and v.residual_evaluations == c
        and v.curvature_evaluations == k
    )
    if d == 3:
        z = next(
            x
            for x in m
            if x["method"] == "signed_cubic"
            and x["intervals"] == k
            and x["network"] == n["label"]
        )
        assert (l, u) == (F(z["lower"]), F(z["upper"]))
    return dict(
        network=n["label"],
        degree=d,
        mesh=k,
        calls=c,
        derivative_calls=v.curvature_evaluations,
        L=str(l),
        U=str(u),
        D=str(ef(res["remainder_upper"])),
        ref_low=str(a),
        ref_high=str(b),
        U_over_mid=float(2 * u / (a + b)),
        decision=classify(l, u, F(1, 100000)),
        tight=l > 0 and 50 * u <= 51 * l,
        wall_ns=elapsed,
    )


tasks = list(product(nets, plan["degrees"], plan["matched_calls"]))
for t in tasks:
    solve(*t)
seq = list(product(tasks, range(3)))
random.Random(plan["shuffle_seed"]).shuffle(seq)
runs = []
for j, (t, i) in enumerate(seq):
    runs.append(dict(solve(*t), sequence=j, repeat=i))
save("equal_calls.json", runs)
agg = []
for n, d, c in tasks:
    group = [
        r for r in runs if (r["network"], r["degree"], r["calls"]) == (n["label"], d, c)
    ]
    assert len(group) == 3 and len({(r["L"], r["U"]) for r in group}) == 1
    agg.append(
        dict(
            {
                k: v
                for k, v in group[0].items()
                if k not in ["sequence", "wall_ns", "repeat"]
            },
            median_ns=statistics.median(r["wall_ns"] for r in group),
        )
    )
save("equal_calls_medians.json", agg)
print("Equal-call experiment complete", flush=True)
base = root / "results/2026-11-02/new_pinn_baselines/accuracy"
subprocess.run(
    [
        sys.executable,
        "scripts/151_new_pinn_matched_baselines_20261102.py",
        "--training",
        str(study / "training_metadata"),
        "--certificates",
        str(study / "certificates"),
        "--out",
        str(out / "matched"),
    ],
    check=True,
    stdout=subprocess.DEVNULL,
)
assert sha(out / "matched/records.json") == sha(base / "records.json")
print("144 records match", flush=True)
sf = root / "configs/frozen_networks_depth_2026-10-29.json"
sh = "58c6c7532f4bb61d9d6c715cb32be568a103ed2ea2fe249fee6d4bf9b5a910d8"
assert sha(sf) == sh
p = root / "results/2026-12-05/sine2nets_20261205_0900_d84b"
checks = []
with tempfile.TemporaryDirectory() as tmp:
    for old in load(p / "readback.json"):
        tag = old["tag"]
        label, ds, cs = tag.rsplit("_", 2)
        case = load(p / (label + ".json"))
        case["network"]["fixture"] = str(sf)
        cfg = Path(tmp) / "case.json"
        cfg.write_text(json.dumps(case))
        dest = Path(tmp) / tag
        cmd = [
            sys.executable,
            "scripts/certify.py",
            "--case",
            str(cfg),
            "--out",
            str(dest),
            "--degree",
            ds[1:],
            "--mesh",
            "uniform",
            "--goal",
            "decision",
            "--error-tolerance",
            "1e-3",
            "--max-intervals",
            cs[1:],
            "--max-attempts",
            "4",
            "--time-limit-seconds",
            "30",
        ]
        r = subprocess.run(cmd, stdout=subprocess.DEVNULL, timeout=75)
        if r.returncode not in (0, 2):
            r.check_returncode()
        result = load(dest / "result.json")
        e = result["enclosure"]
        l, u = [
            F(int(e[k]["numerator"]), int(e[k]["denominator"]))
            for k in ("lower", "upper")
        ]
        same = (str(l), str(u), result["accuracy_decision"], e["intervals"]) == (
            old["lower"],
            old["upper"],
            old["decision"],
            old["intervals"],
        )
        checks.append(
            dict(
                tag=tag,
                L=str(l),
                U=str(u),
                decision=result["accuracy_decision"],
                cells=e["intervals"],
                matches=same,
                returncode=r.returncode,
            )
        )
save("sine_caps.json", checks)
print("Sine matches", sum(r["matches"] for r in checks), flush=True)


# Reuse the archived derivative-splitting wrapper, without its old workspace paths.
class Wrapped:
    def __init__(self, base, parts):
        self.base = base
        self.parts = parts
        self.calls = 0

    def __getattr__(self, n):
        return getattr(self.base, n)

    def r_fourth(self, x):
        lo, hi = ef(x.lower()), ef(x.upper())
        vals = []
        for i in range(self.parts):
            l = lo + (hi - lo) * F(i, self.parts)
            r = lo + (hi - lo) * F(i + 1, self.parts)
            interval = arb(fmpq(l.numerator, l.denominator)).union(
                arb(fmpq(r.numerator, r.denominator))
            )
            vals.append(self.base.r_fourth(interval))
            self.calls += 1
        acc = vals[0]
        for v in vals[1:]:
            acc = acc.union(v)
        return acc


mode = []
for fname in ["deep", "shallow"]:
    for old in map(
        json.loads,
        (root / f"results/2026-12-09/mode_comparison/{fname}.jsonl")
        .read_text()
        .splitlines(),
    ):
        wrap = Wrapped(SixthOrderDeep(sf, old["network"], sh, 160), old["split"])
        ver = CubicVerifier(wrap, old["mode"])
        k = old["mesh"]
        res = ver.certify([F(i, k) for i in range(k + 1)])
        l, u, d = [ef(res[key]) for key in ["lower", "upper", "remainder_upper"]]
        assert wrap.calls == 64
        same = (l, u, d) == tuple(F(old[key]) for key in ("L", "U", "D"))
        mode.append(
            dict(
                network=old["network"],
                mode=old["mode"],
                mesh=k,
                split=old["split"],
                calls=wrap.calls,
                L=str(l),
                U=str(u),
                D=str(d),
                matches=same,
                decision=classify(l, u, F(1, 1000)),
            )
        )
save("sine_modes.json", mode)
print("Mode matches", sum(r["matches"] for r in mode), flush=True)
assert all(r["matches"] for r in checks + mode)

print(
    "Recomputing continuous reference intervals and signed certificates...", flush=True
)
subprocess.run(
    [
        sys.executable,
        "scripts/144_new_forcing_certify_20261102.py",
        "--training",
        str(study / "training_metadata"),
        "--out",
        str(out / "continuous"),
    ],
    check=True,
)
for task, output in [("profile_curve.py", out / "profile.csv"), ("verify.py", out)]:
    subprocess.run(
        [sys.executable, str(Path(__file__).resolve().with_name(task)), str(output)],
        check=True,
    )
