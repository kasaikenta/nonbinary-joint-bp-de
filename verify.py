"""Verify the archived density-evolution evidence. Run with Python 3.10 or later."""
import argparse
import hashlib
import importlib.util
import json
import math
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
FIG = ROOT / "figure/type_ii_onb_de_20261204"
if not __debug__:
    raise RuntimeError("Python assertions must be enabled.")


def read(path):
    return json.loads(path.read_text())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def check_run(run):
    data = read(ROOT / run["path"])
    assert (run["m"], run["p"], run["seed"]) == (data["e"], data["p"], data["seed"])
    hist = data["history"]
    last = data["iterations"]
    every = run["cadence"]
    assert [h["iteration"] for h in hist] == sorted({1, last, *range(every, last+1, every)})
    assert last <= run["cap"]
    t = data["target"]
    if run["method"] == "ordinary":
        assert (data["J"], data["L"], data["q"]) == (2, 6, 2**run["m"])
        assert run["cap"] == data["max_iterations"] and every == data["eval_every"] == 10
        assert t == 1e-7
        assert data["numerics"]["zero_normalizations"] == data["numerics"]["severe_negative_count"] == 0
        streak = 0
        for h in hist:
            p = h["posterior"]["wrong_bit_mass"]
            c = h["cavity"]["wrong_bit_mass"]
            assert 0 <= p <= 1 and 0 <= c <= 1
            streak = streak+1 if p <= t and c <= math.sqrt(t) else 0
            if streak == 3:
                assert h["iteration"] == last
        passed = streak >= 3
        assert passed == data["converged"]
        size = data["population"]
    else:
        for h in hist:
            for key in ("check_population", "variable_population"):
                assert abs(sum(b[1] for b in h[key]["bin_masses"])-1) < 1e-10
        passed = len(hist) >= 3 and all(0 < h["cavity"]["bhattacharyya"] < t for h in hist[-3:])
        size = data["proposals"]
    assert passed or last == run["cap"]
    return dict(run, passed=passed, size=size, target=t)


def check_rows(rows, runs):
    assert [r["m"] for r in rows] == list(range(1, 10))
    assert [r["m"] for r in rows if r["type_ii_available"]] == [1,2,3,5,6,9]
    with localcontext() as ctx:
        ctx.prec = 62
        binary = (9-6*Decimal(2).sqrt())/20
        assert abs(binary-Decimal(rows[0]["exact"])) < Decimal("1e-58")
    cert = read(ROOT/"proofs/type_ii/directional_stability.json")
    scalar = load_module("scalar_basin", ROOT/"proofs/all_nonzero/basin_certificate.py")
    for m in (2,3):
        row = rows[m-1]
        for family, key in (("type_ii","restricted"), ("all_nonzero","unrestricted")):
            lo, hi = row[key]
            points = [r for r in runs if r["family"]==family and r["m"]==m and r["p"]==lo]
            assert len({r["seed"] for r in points}) == len(points)
            assert all(r["passed"] for r in points)
            if family == "type_ii":
                assert sorted(r["size"] for r in points)==[100000,100000,100000,300000]
                block = cert[m-2]
                assert hi == block["certified_cap_bracket"][1]
                certificate = next(c for c in block["candidates"] if c["p"]==lo)
                assert all(r["target"] == certificate["target"] for r in points)
            else:
                assert len(points)==3 and all(r["size"]==100000 for r in points)
                assert abs(hi-float(scalar.exact_cap_decimal(m)))<3e-17
                certificate = scalar.certificate(m, Fraction(str(lo)))
                assert all(r["target"] == certificate["certified_basin_b"]/10 for r in points)
    for row in rows[3:]:
        m = row["m"]
        for family, key in (("type_ii","restricted"), ("all_nonzero","unrestricted")):
            if row[key] is None:
                continue
            tests = [r for r in runs if r["family"] == family and r["m"] == m]
            if family == "type_ii":
                stages = {5:{"gf32_iterations"}, 6:{"refinement"}, 9:{"refinement","production"}}[m]
                tests = [r for r in tests if r["stage"] in stages]
                # The successful lower m=9 endpoint at cap 500 is also successful within 600.
                if m==9:
                    tests = [r for r in tests if r["cap"]==600 or r["p"]<=row[key][0]]
            else:
                stages = {4:{"m4_iterations"},8:{"m8_sensitivity"},9:{"gf512_prior","refined"}}
                tests = [r for r in tests if r["stage"] in stages.get(m,{"refined"})]
                if m==9:
                    tests = [r for r in tests if r["size"]==60000]
            by_rate = defaultdict(list)
            for r in tests:
                by_rate[r["p"]].append(r)
            lo = max(p for p,t in by_rate.items() if all(r["passed"] for r in t))
            hi = min(p for p,t in by_rate.items() if not any(r["passed"] for r in t))
            assert [lo,hi] == row[key], (m,family,lo,hi)
            for p in (lo,hi):
                seeds = [r["seed"] for r in by_rate[p]]
                n = 2 if (m==9 and family=="all_nonzero" and p==lo) else 3
                assert len(seeds)==len(set(seeds))==n
            print(f"{family:12} m={m}  {100*lo:.6f}%–{100*hi:.6f}%  {len(by_rate[lo])}/{len(by_rate[lo])}, 0/{len(by_rate[hi])}")


def verify_certificates():
    root = ROOT/"proofs/type_ii"
    exact = load_module("directional",root/"directional_stability.py")
    for saved in read(root/"directional_stability.json"):
        m = saved["m"]
        new = exact.certify(m)
        assert new["certified_cap_bracket_exact"]==saved["certified_cap_bracket_exact"]
        actions,_ = exact.ratio_actions(m)
        for c in saved["candidates"]:
            b = exact.channel_upper(Fraction(c["p_exact"]))[1]
            scale = Fraction(c["scale_exact"])
            w = [Fraction(x) for x in c["weight"]]
            f = exact.vector_bound(m,actions,b,[Fraction(1)]+[scale*x for x in w])
            ratio = max(y/(scale*x) for x,y in zip(w,f))
            assert ratio == Fraction(c["max_ratio_exact"]) <= Fraction(c["gamma"]) < 1
    print("Directional spectral brackets and rational local boxes verified.")


def verify_figure():
    from PIL import Image, ImageChops
    with tempfile.TemporaryDirectory() as temp:
        dest = Path(temp)/"figure"
        shutil.copytree(ROOT/"figure",dest)
        img = dest/FIG.name/"type_ii_threshold_comparison.png"
        img.unlink()
        subprocess.run([sys.executable,str(img.parent/"plot_comparison.py")],check=True)
        with Image.open(img) as new, Image.open(FIG/img.name) as original:
            assert new.size==original.size
            diff = ImageChops.difference(new.convert("RGB"),original.convert("RGB"))
            assert diff.getbbox() is None, "Different pixels; compare Matplotlib/font versions."
        print("Figure 1 reproduced pixel for pixel.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificates", action="store_true", help="recompute the directional certificates (NumPy/SciPy)")
    parser.add_argument("--figure", action="store_true", help="render and compare Figure 1 (Matplotlib/Pillow)")
    args = parser.parse_args()
    for line in (ROOT/"SHA256SUMS").read_text().splitlines():
        value, name = line.split("  ",1)
        assert digest(ROOT/name)==value, name
    subprocess.run([sys.executable,str(ROOT/"proofs/binary/binary_contraction_certificate.py"),"--verify"],check=True)
    runs = [check_run(r) for r in read(ROOT/"raw/index.json")]
    check_rows(read(FIG/"summary.json")["rows"],runs)
    print(f"Verified {len(runs)} archived histories and all nine figure rows.")
    if args.certificates: verify_certificates()
    if args.figure: verify_figure()


if __name__ == "__main__":
    main()
