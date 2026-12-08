"""Lower bounds for ||P^2|| on centred functions of the finite planes (Z/q)^2.

P g(z) = (g(G0 z) + g(G1 z))/2 with G0(x,y) = (-2y, 2x), G1(x,y) = (2x-2y, 2x+1).
Functions on (Z/q)^2 are the level-q functions on K = Z_3^2; this subspace is
invariant under P and P*, so every value printed is a lower bound for the norm
of P^2 on L^2_0(K).  Power iteration on (P^2)^* P^2; the Rayleigh quotient of
the final iterate is reported (a lower bound for the largest eigenvalue).
Run: python3 -I finite_level_norms.py [qmax] [iterations]
"""
import math
import random
import sys


def run(q, iters, rng):
    n = q * q
    idx = lambda x, y: (x % q) * q + (y % q)
    g0 = [0] * n; g1 = [0] * n
    for x in range(q):
        for y in range(q):
            g0[idx(x, y)] = idx(-2 * y, 2 * x)
            g1[idx(x, y)] = idx(2 * x - 2 * y, 2 * x + 1)
    i0 = [0] * n; i1 = [0] * n
    for z in range(n):
        i0[g0[z]] = z; i1[g1[z]] = z
    P = lambda v: [(v[a] + v[b]) * 0.5 for a, b in zip(g0, g1)]
    Ps = lambda v: [(v[a] + v[b]) * 0.5 for a, b in zip(i0, i1)]
    v = [rng.gauss(0, 1) for _ in range(n)]
    lam = 0.0
    for it in range(iters):
        m = sum(v) / n
        v = [t - m for t in v]
        nv = math.sqrt(sum(t * t for t in v))
        v = [t / nv for t in v]
        w = Ps(Ps(P(P(v))))
        lam = sum(a * b for a, b in zip(v, w))
        v = w
    return math.sqrt(lam)


if __name__ == "__main__":
    qmax = int(sys.argv[1]) if len(sys.argv) > 1 else 243
    iters = int(sys.argv[2]) if len(sys.argv) > 2 else 400
    rng = random.Random(20261208)
    q = 3
    while q <= qmax:
        print("q = %4d  states = %6d  ||P^2||_0 >= %.4f  (%d power iterations)"
              % (q, q * q, run(q, iters, rng), iters), flush=True)
        q *= 3
