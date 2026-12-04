"""Independent dense/explicit oracles for the nonorthogonal CSS DE engine.

Uses polynomial convolution plus long division for field multiplication, direct
XOR convolution, and a dense q-by-q physical depolarizing prior. It does not
import or call the engine's numerical routines.
"""
from __future__ import annotations

import itertools
import math
import numpy as np


def multiply(a: int, b: int, polynomial: int) -> int:
    out = 0
    for j in range(b.bit_length()):
        if (b >> j) & 1:
            out ^= a << j
    degree = polynomial.bit_length() - 1
    while out.bit_length() - 1 >= degree:
        out ^= polynomial << (out.bit_length() - 1 - degree)
    return out


def multiplication_permutation(h: int, e: int, polynomial: int) -> np.ndarray:
    return np.array([multiply(h, a, polynomial) for a in range(1 << e)], dtype=int)


def transpose_permutation(h: int, e: int, polynomial: int) -> np.ndarray:
    """Adjoint to multiplication in the polynomial-coordinate binary dot product."""
    columns = [multiply(h, 1 << j, polynomial) for j in range(e)]
    return np.array([
        sum(((k & col).bit_count() % 2) << j for j, col in enumerate(columns))
        for k in range(1 << e)
    ], dtype=int)


def normalize(p: np.ndarray) -> np.ndarray:
    assert np.all(np.isfinite(p)) and np.min(p) >= -1e-14
    p = np.maximum(p, 0)
    return p / p.sum()


def xor_convolution(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    q = len(a)
    return np.array([sum(a[i] * b[i ^ k] for i in range(q)) for k in range(q)])


def hadamard_dense(v: np.ndarray) -> np.ndarray:
    return np.array([
        sum((-1 if ((i & j).bit_count() & 1) else 1) * x for i, x in enumerate(v))
        for j in range(len(v))
    ])


def check_direct(neighbors: list[dict], central_coefficient: int, central_truth: int,
                 syndrome: int, e: int, polynomial: int) -> np.ndarray:
    """Reconstruct absolute leaf messages and perform full nonzero-syndrome SPA."""
    q = 1 << e
    total = np.zeros(q)
    total[0] = 1
    for leaf in neighbors:
        m_delta = np.asarray(leaf["message_delta"], dtype=float)
        truth = leaf["true_error"]
        scaled = np.zeros(q)
        for value in range(q):
            scaled[multiply(leaf["coefficient"], value, polynomial)] = m_delta[value ^ truth]
        total = xor_convolution(total, scaled)
    absolute = np.array([
        total[syndrome ^ multiply(central_coefficient, value, polynomial)]
        for value in range(q)
    ])
    return normalize(absolute[np.arange(q) ^ central_truth])


def check_brute(neighbors: list[dict], central_coefficient: int, central_truth: int,
                syndrome: int, e: int, polynomial: int) -> np.ndarray:
    """Sum all q**(L-1) assignments, without convolution or Fourier identities."""
    q = 1 << e
    out = np.zeros(q)
    for values in itertools.product(range(q), repeat=len(neighbors)):
        mass = 1.0
        parity = 0
        for leaf, value in zip(neighbors, values):
            mass *= leaf["message_delta"][value ^ leaf["true_error"]]
            parity ^= multiply(leaf["coefficient"], value, polynomial)
        for value in range(q):
            if parity ^ multiply(central_coefficient, value, polynomial) == syndrome:
                out[value ^ central_truth] += mass
    return normalize(out)


def prior_dense(e: int, p: float, true_x: int = 0, true_z: int = 0) -> np.ndarray:
    q = 1 << e
    out = np.ones((q, q))
    for x in range(q):
        for z in range(q):
            for j in range(e):
                out[x, z] *= 1 - p if (((x ^ true_x) | (z ^ true_z)) >> j) & 1 == 0 else p / 3
    return out


def butterfly_dense(cx: list, cz: list, e: int, p: float,
                    true_x: int, true_z: int) -> dict[str, np.ndarray]:
    w = prior_dense(e, p, true_x, true_z)
    ax, az = np.prod(cx, axis=0), np.prod(cz, axis=0)
    joint = normalize(w * ax[:, None] * az[None, :])
    return {
        "vx_delta": normalize(np.asarray(cx[0]) * (w @ az)),
        "vz_delta": normalize(np.asarray(cz[0]) * (w.T @ ax)),
        "posterior_x_delta": joint.sum(axis=1),
        "posterior_z_delta": joint.sum(axis=0),
        "joint": joint,
    }


def kron_contract(v: np.ndarray, e: int, p: float, tx: int, tz: int) -> np.ndarray:
    """A separate tensor-factor implementation to check the dense prior itself."""
    out = np.asarray(v).copy()
    local = np.array([[1 - p, p / 3], [p / 3, p / 3]])
    for bit in range(e):
        stride = 1 << bit
        wt = local[np.arange(2) ^ ((tx >> bit) & 1)][:, np.arange(2) ^ ((tz >> bit) & 1)]
        for offset in range(0, 1 << e, stride * 2):
            for k in range(stride):
                i, j = offset + k, offset + stride + k
                out[i], out[j] = wt @ np.array([out[i], out[j]])
    return out


def binary_gamma(opposite_llr: float, p: float) -> float:
    return np.logaddexp(math.log(1 - p) + opposite_llr, math.log(p / 3)) - \
        np.logaddexp(math.log(p / 3) + opposite_llr, math.log(p / 3))


def binary_variable_llr(same_llr: float, opposite_llr: float, p: float,
                        target_truth: int, opposite_truth: int) -> float:
    """Convert centered LLRs to absolute, apply standard gamma, then recenter."""
    sign_x, sign_z = (-1) ** target_truth, (-1) ** opposite_truth
    return same_llr + sign_x * binary_gamma(sign_z * opposite_llr, p)
