#!/usr/bin/env python3
"""Directional local SPA certificates for basis-restricted GF(4) and GF(8)."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent


def ratio_actions(m):
    q = 1 << m
    prime = 2 * m + 1

    def beta(i):
        i %= prime
        i = min(i, prime - i)
        return 1 << (i - 1) if i else 0

    inverse_actions = []
    for a in range(1, m + 1):
        images = [beta(a + d) ^ beta(a - d) for d in range(1, m + 1)]
        action = [0]
        for image in images:
            action.extend([u ^ image for u in action.copy()])
        inverse_actions.append(np.argsort(action).tolist())
    direct = [np.argsort(a).tolist() for a in inverse_actions]
    # For target b and input coefficient a, an output direction d
    # has preimage a^(-1)*b*d.
    actions = [[[a[b[d]] for d in range(q)] for a in inverse_actions] for b in direct]
    matrix = np.zeros((q - 1, q - 1), dtype=int)
    for target in actions:
        for action in target:
            for d in range(1, q):
                matrix[d - 1, action[d] - 1] += 1
    assert np.array_equal(matrix, matrix.T)
    reachable = {0}
    while True:
        grown = reachable | {j for i in reachable for j in range(q - 1) if matrix[i,j]}
        if grown == reachable:
            break
        reachable = grown
    assert len(reachable) == q - 1
    return actions, matrix


def channel_upper(p):
    product = p * (1 - p) / 3
    scale = 10**40
    y = isqrt(product.numerator * scale**2 // product.denominator)
    lower = F(y, scale)
    upper = lower + F(1, scale)
    assert lower**2 <= product < upper**2
    return 2 * lower + 2 * p / 3, 2 * upper + 2 * p / 3


def leading(m, matrix, B):
    weights = np.array([d.bit_count() for d in range(1, 1 << m)])
    d = float(B)**weights
    v, vectors = np.linalg.eig((5/m**2) * d[:, None] * matrix)
    j = np.argmax(v.real)
    return float(v[j].real), abs(vectors[:, j].real)


def rational_vector(m, matrix, B):
    _, v = leading(m, matrix, B)
    return [F(round(10**14 * x / min(v)), 10**14) for x in v]


def ratios(m, matrix, B, w):
    return [
        5 * B**(a.bit_count()) * sum(int(n) * v for n, v in zip(row, w)) / (m*m*w[a-1])
        for a, row in enumerate(matrix, 1)
    ]


def vector_bound(m, actions, B, bound):
    q = 1 << m
    c = [F(0)]*q
    for target in actions:
        incoming = [F(1)] + [sum(bound[act[d]] for act in target)/m for d in range(1, q)]
        current = [F(1)] + [F(0)]*(q-1)
        for _ in range(5):
            current = [F(1)] + [sum(current[e]*incoming[d^e] for e in range(q)) for d in range(1, q)]
        c = [a+b/m for a,b in zip(c,current)]
    return [
        c[d] * (B**d.bit_count() + sum(B**((d|e).bit_count()) * c[e]**2 for e in range(1,q)))
        for d in range(1,q)
    ]


def certify(m):
    actions, matrix = ratio_actions(m)
    cap = brentq(lambda p: leading(m, matrix, channel_upper(F(str(p)))[1])[0]-1, 0.01, 0.08, xtol=1e-15)
    scale = 10**10
    p_low = F(int(cap*scale),scale)
    p_high = p_low + F(1,scale)
    low_B = channel_upper(p_low)[1]
    high_B = channel_upper(p_high)[0]
    upper_low = max(ratios(m, matrix, low_B, rational_vector(m,matrix,low_B)))
    lower_high = min(ratios(m, matrix, high_B, rational_vector(m,matrix,high_B)))
    assert upper_low < 1 < lower_high
    rows = []
    for gap in (F(2,100000), F(1,10000)):
        p = p_low - gap
        B = channel_upper(p)[1]
        w = rational_vector(m,matrix,B)
        gamma = (1 + max(ratios(m,matrix,B,w))) / 2
        assert gamma < 1
        s = F(1,2)
        while True:
            result = vector_bound(m,actions,B,[F(1)] + [s*x for x in w])
            if all(u <= gamma*s*v for u,v in zip(result,w)):
                break
            s /= 2
        basin_average = s * min(w) / ((1 << m)-1)
        rows.append(dict(p=float(p), p_exact=str(p), gamma=str(gamma), weight=[str(x) for x in w],
                         max_ratio_exact=str(max(a/(s*b) for a,b in zip(result,w))),
                         scale_exact=str(s), basin_average=float(basin_average),
                         target=float(basin_average / 10)))
    return dict(m=m, cap=cap, certified_cap_bracket_exact=[str(p_low),str(p_high)],
                certified_cap_bracket=[float(p_low),float(p_high)], below_cap_rho_upper=str(upper_low),
                above_cap_rho_lower=str(lower_high), candidates=rows)


if __name__ == "__main__":
    result = [certify(m) for m in (2,3)]
    (ROOT/"directional_stability.json").write_text(json.dumps(result,indent=2)+"\n")
    for row in result:
        print(row["m"], row["certified_cap_bracket"],
              [(c["p"],c["target"],c["basin_average"]) for c in row["candidates"]])
