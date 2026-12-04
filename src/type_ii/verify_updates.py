#!/usr/bin/env python3
"""Verify type-II field operations and SPA against polynomial-coordinate oracles."""
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parents[1] / "validation"))
from oracle import butterfly_dense, multiply, normalize, xor_convolution


def polynomial_basis_map(m, polynomial):
    q = 1 << m
    for theta in range(1, q):
        beta = [0, theta]
        for j in range(1, m + 1):
            beta.append(multiply(theta, beta[j], polynomial) ^ beta[j - 1])
        if beta[m + 1] != beta[m]:
            continue
        convert = [0]
        for coefficient in beta[1:m + 1]:
            convert += [x ^ coefficient for x in convert]
        if len(set(convert)) == q:
            return theta, np.array(convert)
    raise AssertionError(f"No independent type-II basis in the polynomial model for m={m}")


def verify_check(fixture, multiply_type_ii, m):
    q = 1 << m
    f = fixture["check"]
    denominator = f["central_coefficient"]
    assert denominator.bit_count() == 1
    syndrome = int(multiply_type_ii[denominator, f["central_true_error"]])
    distribution = np.zeros(q)
    distribution[0] = 1
    for leaf in f["neighbors"]:
        a = leaf["coefficient"]
        assert a.bit_count() == 1
        syndrome ^= int(multiply_type_ii[a, leaf["true_error"]])
        scaled = np.zeros(q)
        scaled[multiply_type_ii[a]] = leaf["message_delta"]
        distribution = xor_convolution(distribution, scaled)
    assert syndrome == f["syndrome"]
    return float(np.max(np.abs(np.array(f["output_delta"]) - normalize(distribution[multiply_type_ii[denominator]]))))


def main():
    polynomials = {1:3, 2:7, 3:11, 5:37, 6:67, 9:529}
    eligible = []
    for m in range(1, 10):
        prime = 2*m+1
        if any(prime % d == 0 for d in range(2, math.isqrt(prime)+1)):
            continue
        orbit = {min(r,prime-r) for k in range(m) for r in [pow(2,k,prime)]}
        if len(orbit)==m:
            eligible.append(m)
    assert eligible==list(polynomials)
    rows = []
    with tempfile.TemporaryDirectory() as temp:
        folder = Path(temp)
        field = folder / "field_dump"
        subprocess.run(["clang++", "-std=c++17", "-O3", str(ROOT / "field_dump.cpp"), "-o", str(field)], check=True)
        for m, primitive in polynomials.items():
            q = 1 << m
            theta, convert = polynomial_basis_map(m, primitive)
            actual = np.fromstring(subprocess.check_output([str(field), str(m)], text=True), dtype=int, sep=" ").reshape(q,q)
            expected = np.array([[multiply(int(a), int(b), primitive) for b in convert] for a in convert])
            assert np.array_equal(convert[actual], expected)
            units = [1 << i for i in range(m)]
            for basis_label in units:
                row = actual[basis_label, units]
                assert sorted(int(x).bit_count() for x in row) == [1] + [2]*(m-1)
                matrix = np.array([[(x >> i) & 1 for x in row] for i in range(m)])
                assert np.array_equal(matrix, matrix.T)
            errors = []
            check_errors = []
            for seed in (11, 41, 71):
                fp = folder / "fixture.json"
                subprocess.run([str(ROOT / "de_engine"), "--e",str(m),"--p",".117","--seed",str(seed),
                                "--dump-test",str(fp),"--test-only"],check=True)
                fixture = json.loads(fp.read_text())
                check_errors.append(verify_check(fixture, actual, m))
                b = fixture["butterfly"]
                dense = butterfly_dense(b["cx"], b["cz"], m, .117, b["true_x"], b["true_z"])
                for key in ("vx_delta", "vz_delta", "posterior_x_delta", "posterior_z_delta"):
                    errors.append(float(np.max(np.abs(np.array(b[key]) - dense[key]))))
            assert max(check_errors) < 2e-13 and max(errors) < 2e-13
            rows.append(dict(m=m, product_checks=q*q, polynomial=primitive, theta=int(theta),
                             check_error=max(check_errors), variable_error=max(errors)))
    validation=dict(eligible_degrees_m1_through_m9=eligible, fields=rows, source_sha256={
        p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
        (ROOT/"type_ii.hpp",ROOT/"de_engine.cpp",ROOT/"weighted_shape_de.cpp",ROOT/"shape_de.cpp")
    })
    (ROOT/"validation.json").write_text(json.dumps(validation,indent=2)+"\n")
    print(rows)


if __name__ == "__main__":
    main()
