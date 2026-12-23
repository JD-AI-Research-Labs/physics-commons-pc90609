"""Supplementary checks of low levels after rotation reduction. NumPy, Python 3.9+."""
from collections import Counter
from functools import lru_cache
from math import acosh, cos, gcd, pi, sin, sinh, tanh

import numpy as np


def require(test):
    if not test:
        raise ArithmeticError("finite check failed")


@lru_cache(None)
def excursions(q, n):
    if n == 0:
        return ("",)
    options = ["f"+x for x in excursions(q, n-1)] if q == 1 else []
    size = 2 if q == 1 else 1
    for i in range(n-size+1):
        for x in excursions(q, i):
            for y in excursions(q, n-size-i):
                options.append("u"+x+"d"+y)
    return tuple(options)


def lists(q, b, n):
    if b == 1:
        for x in excursions(q, n):
            yield (x,)
        return
    for k in range(n+1):
        for x in excursions(q, k):
            for suffix in lists(q, b-1, n-k):
                yield (x,)+suffix


def representative(words):
    return min(words[i:] + words[:i] for i in range(len(words)))


def transitions(q, s, words):
    unit = "f" if q == 1 else "ud"
    b = len(words)
    for i, x in enumerate(words):
        if x.startswith(unit):
            v = list(words)
            v[i] = x[q:]
            v[i-1] += unit
            yield tuple(v), 1, 1
        if x.endswith(unit):
            v = list(words)
            v[i] = x[:-q]
            v[(i+1) % b] = unit+v[(i+1) % b]
            yield tuple(v), -1, 1
        for j in range(len(x)-q):
            part = x[j:j+q+1]
            if q == 1 and part in ("ff", "ud"):
                move = "ud" if part == "ff" else "ff"
                mult = s if part == "ff" else 1
            elif part.startswith(unit):
                move = part[-1]+unit
                mult = 1
            elif part.endswith(unit):
                move = unit+part[0]
                mult = 1
            else:
                continue
            v = list(words)
            v[i] = x[:j]+move+x[j+q+1:]
            yield tuple(v), 0, mult


def scalar_root(q, s, b, theta):
    p = cos(theta)
    a, d = (1, 1) if q == 2 else (s/2, 1/2)
    lo, hi = 0.0, 2*(1-p)
    for _ in range(60):
        val = (lo+hi)/2
        x = acosh(max(1, (1-val/2)/p))
        if p*sinh(x)*tanh(b*x/2) > val*(0.5+a/(d-val)):
            lo = val
        else:
            hi = val
    return (lo+hi)/2


def energy(q, s, N, n, r):
    # Enumerate uncolored lists, retaining all color and rotation multiplicities.
    b = N-q*n
    g = gcd(q, N)
    theta = 2*pi*g*r/(N*b)
    weights = Counter()
    for words in lists(q, b, n):
        weights[representative(words)] += s**sum(x.count("u") for x in words)
    ix = {key: i for i, key in enumerate(weights)}
    H = np.zeros((len(ix), len(ix)), dtype=complex)
    for words, i in ix.items():
        current = 0
        for v, sign, mult in transitions(q, s, words):
            k = ix[representative(v)]
            H[i, i] += mult/2
            H[i, k] -= mult/2 * np.exp(1j*theta*sign)
            current += mult*sign
        if n <= 2:
            require(current == 0)
    root = np.sqrt(np.array(list(weights.values()), dtype=float))
    A = root[:, None]*H/root[None, :]
    require(np.max(np.abs(A-A.conj().T)) < 1e-12)
    minimum = np.linalg.eigvalsh(A)[0]
    trial = np.vdot(root, A@root).real/np.vdot(root, root)
    w = s if q == 2 else 1
    prev = sum(s**sum(x.count("u") for x in words) for words in lists(q, b, n-1))
    mean = b*w*prev / sum(weights.values())
    require(abs(trial-mean*(1-cos(theta))) < 1e-12)
    require(0 < minimum <= trial+1e-11)
    if n == 2:
        require(abs(minimum-scalar_root(q, s, b, theta)) < 1e-11)
    base = 2*sin(pi*g/(N*(N-q)))**2
    return minimum/base


if __name__ == "__main__":
    for q, s in ((2, 2), (1, 2), (1, 3)):
        for N in (19, 20):
            first = energy(q, s, N, 1, 2)
            pair = energy(q, s, N, 2, 1)
            energy(q, s, N, 2, N//(2*gcd(q, N)))
            triple = energy(q, s, N, 3, 1)
            fourth = energy(q, s, N, 4, 1)
            require((fourth > first) if q == 2 else (fourth < first))
            print(f"q={q} s={s} N={N}  j=4 ratios for n=1,4: {first:.6f}, {fourth:.6f}"
                  f"  n=2,3 at r=1: {pair:.6f}, {triple:.6f}")
    print("Twelve two-unit scalar roots and all sampled ordering checks passed")
