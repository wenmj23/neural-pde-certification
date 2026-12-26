import json, csv, math, statistics
from fractions import Fraction as F
from pathlib import Path

results = Path(__file__).resolve().parents[2] / "results"
supplement = results / "2026-12-25"
teal = "#087468"
navy = "#183951"
gold = "#b15b1c"
slate = "#627891"
grey = "#c9d8df"
purple = "#765b91"


def start(h):
    global A
    A = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="800" height="{h}" viewBox="0 0 800 {h}"><rect width="800" height="{h}" fill="#f5f8fa"/>'
    ]


def points(ps):
    return " ".join("%.2f,%.2f" % p for p in ps)


def line(ps, c=grey, w=1, dash=""):
    A.append(
        f'<polyline points="{points(ps)}" fill="none" stroke="{c}" stroke-width="{w}" '
        + (f'stroke-dasharray="{dash}"' if dash else "")
        + "/>"
    )


def fill(ps, c):
    A.append(f'<polygon points="{points(ps)}" fill="{c}"/>')


def dot(x, y, c=navy, r=3.5):
    A.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}"/>')


def txt(x, y, t, anchor="middle", c=navy, size=17):
    A.append(
        f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="Libertinus Serif" font-size="{size}" fill="{c}">{t}</text>'
    )


def end():
    return "".join(A) + "</svg>"


def qplot():
    start(170)
    X = lambda x: 50 + 563 * x
    Y = lambda y: 134 - 111 * y
    for v in [0, 49 / 90, 1]:
        line(
            [(50, Y(v)), (613, Y(v))],
            gold if 0 < v < 1 else slate,
            1.7,
            "6 5" if v != 0 else "",
        )
    for i in range(4):
        x = X(i / 3)
        line([(x, 23), (x, 134)])
        txt(x, 157, ["0", "1/3", "2/3", "1"][i])
    data = [
        (
            X(x / 360),
            Y(
                81
                * abs((x / 360) * (x / 360 - 1 / 3) * (x / 360 - 2 / 3) * (x / 360 - 1))
            ),
        )
        for x in range(361)
    ]
    fill(data, "#d6ebe7")
    line(data, teal, 3)
    line([(50, Y(49 / 90)), (613, Y(49 / 90))], gold, 2, "5 4")
    for i in range(4):
        dot(X(i / 3), Y(0), navy)
    txt(629, 28, "Constant = 1", "start", slate)
    txt(629, 78, "Mean = 49/90", "start", gold)
    txt(630, 117, "Profile q(t)", "start", teal)
    txt(37, 28, "1", "end")
    txt(37, 139, "0", "end")
    return end()


def convergence():
    rows = json.loads(
        (results / "2026-11-02/new_pinn_baselines/accuracy/records.json").read_bytes()
    )
    start(284)
    grids = (16, 32, 64)
    for j, ttl in enumerate(
        ["Median upper bound / reference midpoint", "Tolerance decisions out of 12"]
    ):
        txt(195 + j * 401, 25, ttl)
        for y in ([1, 3, 10, 30, 100, 200] if j == 0 else [0, 3, 6, 9, 12]):
            a = 51 + j * 397
            h = 219 - 165 * (math.log(y, 200) if j == 0 else y / 12)
            line([(a, h), (a + 313, h)])
            txt(a - 10, h + 5, str(y), "end")
        for i, x in enumerate(grids):
            txt(58 + 397 * j + 147 * i, 240, str(x))
    for i, (m, label, c) in enumerate(
        [
            ("global", "Global", slate),
            ("spatial", "Spatial", purple),
            ("signed_quadratic", "Signed quadratic", gold),
            ("signed_cubic", "Signed cubic", teal),
        ]
    ):
        a = [[], []]
        for j, n in enumerate(grids):
            g = [r for r in rows if r["method"] == m and r["intervals"] == n]
            v = statistics.median(
                [
                    float(
                        F(r["upper"])
                        * 2
                        / (F(r["reference_lower"]) + F(r["reference_upper"]))
                    )
                    for r in g
                ]
            )
            w = sum(
                F(r["upper"]) <= F(1, 10**5) or F(r["lower"]) > F(1, 10**5) for r in g
            )
            a[0].append((58 + 147 * j, 219 - 165 * math.log(v, 200)))
            a[1].append((455 + 147 * j, 219 - 165 * w / 12))
        for j, ps in enumerate(a):
            if i < 2 and j:
                continue
            line(ps, c, 3, "7 4" if i == 2 else "")
            for x, y in ps:
                dot(x, y, c, 4.2)
        x = [60, 212, 371, 607][i]
        line([(x, 265), (x + 28, 265)], c, 3, "7 4" if i == 2 else "")
        txt(x + 38, 270, label, "start", c)
    return end()


def profile():
    with (supplement / "profile.csv").open(newline="") as stream:
        data = list(csv.DictReader(stream))
    start(369)
    X = lambda x: 68 + 702 * x
    Y = lambda y: 125 - y * 24
    Z = lambda y: 277 - 475 * y
    for v in [-3, 0, 3]:
        txt(54, Y(v) + 5, str(v), "end")
        line([(68, Y(v)), (770, Y(v))])
    for v in [0.05, 0, -0.05, -0.1, -0.15]:
        txt(54, Z(v) + 5, "%g" % v, "end")
        line([(68, Z(v)), (770, Z(v))])
    for i in range(5):
        u = X(i / 4)
        txt(u, 224, "%g" % (i / 4))
        line([(u, 42), (u, 208)])
        line([(u, 250), (u, 352)])

    def xy(r, k, scale, off=0):
        return X(float(r["x"])), scale((float(r[k]) + off * float(r["D3"])) * 1e6)

    fill(
        [xy(r, "z3", Y, 1) for r in data] + [xy(r, "z3", Y, -1) for r in data[::-1]],
        "#c3e4dc",
    )
    line([xy(r, "z2", Y) for r in data], gold, 3, "8 4")
    line([xy(r, "signed_error", Y) for r in data], navy, 2.5)
    for r in data[::16]:
        dot(*xy(r, "z3", Y), teal, 3)
    line([xy(r, "error_minus_z2", Z) for r in data], gold, 2.8, "8 4")
    line([xy(r, "error_minus_z3", Z) for r in data], teal, 2.8)
    for x, label, c in [
        (66, "Error e", navy),
        (215, "Quadratic z₂", gold),
        (408, "Cubic z₃", teal),
        (565, "Cubic band z₃ ± D₃", teal),
    ]:
        if x == 565:
            fill([(x, 12), (x + 29, 12), (x + 29, 26), (x, 26)], "#c3e4dc")
        elif x == 408:
            for u in (3, 15, 27):
                dot(x + u, 19, c)
        else:
            line([(x, 19), (x + 29, 19)], c, 3, "6 4" if c == gold else "")
        txt(x + 38, 25, label, "start", c, 18)
    txt(65, 247, "Reconstruction difference", "start")
    txt(423, 247, "e − z₂", "start", gold)
    txt(524, 247, "e − z₃", "start", teal)
    return end()


def budgets():
    a = json.loads((supplement / "equal_calls_medians.json").read_bytes())
    start(197)
    for j, ttl in enumerate(["Decided cases (of 12)", "Median in-process time (ms)"]):
        txt(201 + j * 395, 23, ttl)
        for v in ([0, 4, 8, 12] if j == 0 else [0, 40, 80, 120]):
            u = 55 + 395 * j
            h = 160 - 105 * v / (12 if j == 0 else 120)
            txt(u - 10, h + 5, str(v), "end")
            line([(u, h), (u + 304, h)])
        for i, k in enumerate([49, 97, 193]):
            x = 105 + 395 * j + i * 102
            txt(x, 183, str(k))
            for d in [2, 3]:
                group = [z for z in a if z["calls"] == k and z["degree"] == d]
                val = (
                    sum(z["decision"] != "unknown" for z in group)
                    if j == 0
                    else statistics.median(z["median_ns"] for z in group) / 1e6
                )
                xx = x + (d - 2.5) * 37
                top = 160 - 105 * val / (12 if j == 0 else 120)
                fill(
                    [(xx - 16, 160), (xx - 16, top), (xx + 16, top), (xx + 16, 160)],
                    gold if d == 2 else teal,
                )
                txt(xx, top - 5, str(round(val)), size=15)
    return end()


if __name__ == "__main__":
    out = results / "generated/report_figures"
    out.mkdir(parents=True, exist_ok=True)
    print("Figures 3-6:", out)
    for j, make in enumerate((qplot, convergence, profile, budgets), 3):
        (out / f"figure{j}.svg").write_text(make(), encoding="utf-8")
