"""Finite cross-checks for the periodic Fredkin gap. Requires Python 3.9+ and NumPy."""
from collections import Counter
from itertools import product
from math import comb, gcd, pi, sin

import numpy as np


def require(condition):
    if not condition:
        raise ArithmeticError("finite check failed")


def count(b, n, s=1):
    return s**n * b * comb(2*n+b, n) // (2*n+b)


def check_splits():
    tested = 0
    for b in range(2, 20):
        for a in range(1, b):
            c = b-a
            prev = [1]
            for n in range(1, 41):
                curr = [count(a, i)*count(c, n-i) for i in range(n+1)]
                total, old = sum(curr), sum(prev)
                require(total == count(b, n))
                require(total*n*(b+n) == old*(2*n+b-1)*(2*n+b-2))
                left = right = 0
                for j in range(n):
                    left += curr[j]
                    right += prev[j]
                    require(left*old <= right*total <= (left+curr[j+1])*old)
                prev = curr
                tested += 1
    print(f"Exact split CDF and count checks: {tested}")


def peaks(w):
    return [i for i, x in enumerate(w) if x > 0 and w[(i+1) % len(w)] == -x]


def hop(w, i, step):
    v = list(w)
    k = (i if step == 1 else i-1) % len(w)
    u, r = (k+1) % len(w), (k+2) % len(w)
    if step == 1:
        v[k], v[u], v[r] = w[r], w[k], w[u]
    else:
        v[k], v[u], v[r] = w[u], w[r], w[k]
    return tuple(v)


def neighbors(w):
    for i in peaks(w):
        for step in (1, -1):
            yield hop(w, i, step)
        v = list(w)
        v[i], v[(i+1) % len(w)] = 3-w[i], w[i]-3  # two colors
        yield tuple(v)


def spectrum(N):
    # Direct graph and Hamiltonian. This calculation never uses a reduction label.
    unseen = set(product((1, 2, -1, -2), repeat=N))
    gap, zeros, sectors = np.inf, 0, 0
    while unseen:
        start = unseen.pop()
        queue = [start]
        edges = []
        for w in queue:
            row = list(neighbors(w))
            edges.append(row)
            for x in row:
                if x in unseen:
                    unseen.remove(x)
                    queue.append(x)
        sectors += 1
        H = np.zeros((len(queue), len(queue)))
        index = {x: j for j, x in enumerate(queue)}
        for j, (x, row) in enumerate(zip(queue, edges)):
            H[j, j] = len(row)/2 + sum(
                u > 0 > v and u != -v for u, v in zip(x, x[1:] + x[:1]))
            for y in row:
                H[j, index[y]] -= 0.5
        require(np.array_equal(H, H.T))
        eig = np.linalg.eigvalsh(H)
        require(eig.min() >= -1e-10)
        zeros += int(np.sum(eig < 1e-10))
        if eig[-1] > 1e-10:
            gap = min(gap, eig[eig > 1e-10].min())
    print(f"N={N}  components={sectors}  zero modes={zeros}  gap/gamma={gap/gamma(N):.6f}")


def gamma(N):
    return 2*sin(pi*gcd(2, N)/(N*(N-2)))**2


def survivors(w):
    indices = list(range(len(w)))
    while indices:
        for i, j in enumerate(indices):
            k = indices[(i+1) % len(indices)]
            if w[j] > 0 and w[k] == -w[j]:
                indices.remove(j)
                indices.remove(k)
                break
        else:
            break
    return indices


def check_slides():
    words = tours = 0
    for N in range(3, 9):
        loads = Counter()
        for w in product((1, 2, -1, -2), repeat=N):
            core = survivors(w)
            if not core or len(core) == N or not all(w[i] > 0 for i in core):
                continue
            words += 1
            for i in peaks(w):
                tours += 1
                x = w
                mark = core[0]
                for step in range(N-2):
                    k = (i+step) % N
                    loads[x, k] += 1
                    if mark == (k+2) % N:
                        mark = k
                    x = hop(x, k, 1)
                    require(mark in survivors(x))
                require(x == w[2:]+w[:2] and mark == (core[0]-2) % N)
        require(set(loads.values()) == {N-2})
    print(f"Peak tours on {words} mobile up-core words: {tours}, exact hop loads passed")


def two_pair_matrix(N, r, h=1):
    # The up core repeats h times, with the marked color-2 survivor at zero.
    # Restrict to functions independent of all colors on cancellable pairs.
    # Every shape has the same number of colorings. A hop bijects those
    # colorings and recoloring costs vanish, so this is an invariant block.
    b = N-4
    g = gcd(2, N)
    d = b//h
    require(d*h == b and d % g == 0)
    core = ([2]+[1]*(d-1))*h
    words = []
    for i in range(b):
        for j in range(i, b):
            w = []
            for t, x in enumerate(core):
                w.append(x)
                w.extend([1, -1] * ((t == i)+(t == j)))
            words.append(tuple(w))
        words.append(tuple(core[:i+1]+[1, 1, -1, -1]+core[i+1:]))
    idx = {x: i for i, x in enumerate(words)}
    require(len(idx) == len(words) == count(b, 2))
    H = np.zeros((len(words), len(words)), dtype=complex)
    phase = np.exp(2j*pi*gcd(2, N)*r/N)
    for i, w in enumerate(words):
        for k in peaks(w):
            for step in (1, -1):
                y = hop(w, k, step)
                crossed = (k+2 if step == 1 else k-1) % N
                t = (-2*step) % N if crossed == 0 else 0
                v = {0: 0, 2: 1, N-2: -1}[t]
                j = idx[y[t:]+y[:t]]
                H[i, i] += 0.5
                H[i, j] -= 0.5 * phase**v
    require(np.max(np.abs(H-H.conj().T)) < 1e-13)
    # Restrict to states unchanged by selecting the next equivalent mark.
    P = np.zeros_like(H)
    for i, w in enumerate(words):
        for t, x in enumerate(w):
            if x == 2:
                jumps = (t//g * pow(2//g, -1, N//g)) % (N//g)
                P[i, idx[w[t:]+w[:t]]] += phase**jumps/h
    require(np.max(np.abs(P@P-P)) < 1e-11)
    require(np.max(np.abs(P-P.conj().T)) < 1e-11)
    require(np.max(np.abs(P@H-H@P)) < 1e-11)
    # Shift the orthogonal complement above the spectrum of this block.
    # H has at most four hops per state and spectral norm at most four.
    minimum = np.linalg.eigvalsh(H + 10*(np.eye(len(words))-P))[0]
    require(0 < minimum < 5)
    label = f"N={N}  n=2  h={h}  r={r}  block minimum/gamma={minimum/gamma(N):.5f}"
    if r % h:
        print(label + "  h does not divide r")
        return
    # Independent check of the survivor-coordinate trial mode, including odd N.
    v = ((r//h)*pow(2//g, -1, N*d//g)) % (N*d//g)
    F = np.array([np.exp(2j*pi*((v*sum(survivors(w))) % (N*d))/(N*d)) for w in words])
    require(np.linalg.norm(F-P@F) < 1e-10)
    bound = 4*sin(pi*g*r/(N*b))**2
    energy = np.vdot(F, H@F).real/len(F)
    require(0 < minimum <= energy + 1e-11 and energy <= bound + 1e-11)
    print(label + f"  trial/gamma={energy/gamma(N):.5f}")


if __name__ == "__main__":
    check_splits()
    check_slides()
    for N in range(3, 8):
        spectrum(N)
    for N in (11, 12, 31, 32):
        for r in (1, 2):
            two_pair_matrix(N, r)

    for N, h in ((19, 3), (20, 2)):
        for r in (1, h):
            two_pair_matrix(N, r, h)
