"""Exact checks of the algebraic identities used in Sections 2 and 3.

Affine maps z -> Lz + c of Q^2 are stored as 3x3 homogeneous matrices with
Fraction entries; a product M N means "first N, then M".
Run: python3 -I check_identities.py
"""
from fractions import Fraction as Fr
from itertools import product
import math
import random


def mat(rows):
    return tuple(tuple(Fr(v) for v in r) for r in rows)


def mul(M, N):
    return tuple(tuple(sum(M[i][k] * N[k][j] for k in range(3)) for j in range(3))
                 for i in range(3))


def inv(M):
    # inverse of an affine homogeneous matrix
    (a, b, e), (c, d, f), _ = M
    det = a * d - b * c
    ia, ib, ic, id_ = d / det, -b / det, -c / det, a / det
    return mat([[ia, ib, -(ia * e + ib * f)], [ic, id_, -(ic * e + id_ * f)], [0, 0, 1]])


def word(*ms):
    out = I
    for m in ms:
        out = mul(out, m)
    return out


def trans(a, b):
    return mat([[1, 0, a], [0, 1, b], [0, 0, 1]])


I = trans(0, 0)
S = mat([[0, -2, 0], [2, 0, 0], [0, 0, 1]])          # S(x,y) = (-2y, 2x)
A = mat([[1, 1, 0], [0, 1, 1], [0, 0, 1]])           # A(x,y) = (x+y, y+1)
G0, G1 = S, mul(A, S)
C = word(S, A, inv(S))
assert C == mat([[1, 0, -2], [-1, 1, 0], [0, 0, 1]])  # C(x,y) = (x-2, y-x)
print("C = S A S^-1 : (x,y) -> (x-2, y-x)  ok")

# two-step maps relative to S^2:  G_b' G_b = H S^2 with H in {I, A, C, AC}
S2 = mul(S, S)
twostep = {(b, bp): mul(Gbp, Gb) for b, Gb in [(0, G0), (1, G1)] for bp, Gbp in [(0, G0), (1, G1)]}
rel = sorted(tuple(map(tuple, mul(M, inv(S2)))) for M in twostep.values())
assert rel == sorted(tuple(map(tuple, H)) for H in [I, A, C, mul(A, C)])
print("two-step maps are H S^2 with H in {I, A, C, AC}  ok")

D = word(A, C, A, A, C, A)
assert D == mat([[-1, 0, 1], [0, -1, 3], [0, 0, 1]])  # D(z) = -z + (1,3)
T_v = word(D, A, inv(D), inv(A))
T_w = word(A, T_v, inv(A))
assert T_v == trans(-3, -2) and T_w == trans(-5, -2)
# word lengths in A^{+-1}, C^{+-1}: D has 6 letters, T_v 14, T_w 16
lv, lw = 6 + 1 + 6 + 1, 1 + 14 + 1
assert (lv, lw) == (14, 16)
T4e1 = word(T_v, T_v, inv(T_w), inv(T_w))
T4e2 = word(T_w, T_w, T_w, inv(T_v), inv(T_v), inv(T_v), inv(T_v), inv(T_v))
assert T4e1 == trans(4, 0) and T4e2 == trans(0, 4)
L1, L2 = 2 * lv + 2 * lw, 5 * lv + 3 * lw
assert (L1, L2) == (60, 118)
print("D = -z+(1,3); T_v = (-3,-2) [14 letters]; T_w = (-5,-2) [16 letters];"
      " 4e1 in %d letters, 4e2 in %d letters  ok" % (L1, L2))

# F(x,y) = x - y(y-1)/2 is A-invariant (polynomial identity, checked on many points)
F = lambda x, y: x - Fr(y * (y - 1), 2)
rng = random.Random(20261208)
for _ in range(2000):
    x, y = rng.randint(-10**6, 10**6), rng.randint(-10**6, 10**6)
    assert F(x + y, y + 1) == F(x, y)
assert mul(S, inv(G1)) == inv(A) and mul(S, inv(G0)) == I
print("F(Az) = F(z); S G1^-1 = A^-1; S G0^-1 = I  ok")

# translation-difference formula used for separation
for _ in range(2000):
    x, y, x2, y2, r, s = (rng.randint(-999, 999) for _ in range(6))
    lhs = F(x + r, y + s) - F(x2 + r, y2 + s)
    rhs = (x - x2) - Fr((y - y2) * (y + y2 + 2 * s - 1), 2)
    assert lhs == rhs
print("F(z+(r,s)) - F(z'+(r,s)) = (x-x') - (y-y')(y+y'+2s-1)/2  ok")

# parity identification of the last letter: linear parts even, translations (0,0),(0,1)
assert all(v % 2 == 0 for r in G0[:2] for v in r[:2]) and all(v % 2 == 0 for r in G1[:2] for v in r[:2])
assert (G0[0][2], G0[1][2]) == (0, 0) and (G1[0][2], G1[1][2]) == (0, 1)
print("G0, G1 have even linear parts and translations (0,0), (0,1)  ok")

# distinct words of equal length give distinct affine maps (exhaustive, length <= 14)
total = 0
for n in range(1, 15):
    seen = set()
    for w in product((0, 1), repeat=n):
        # integer arithmetic version of the composed map (first letter acts first)
        L = ((1, 0), (0, 1)); c = (0, 0)
        for b in w:
            M = ((0, -2), (2, 0)) if b == 0 else ((2, -2), (2, 0))
            t = (0, 0) if b == 0 else (0, 1)
            L = tuple(tuple(sum(M[i][k] * L[k][j] for k in range(2)) for j in range(2)) for i in range(2))
            c = tuple(sum(M[i][k] * c[k] for k in range(2)) + t[i] for i in range(2))
        seen.add((L, c))
        total += 1
    assert len(seen) == 2 ** n
print("all %d words of length 1..14: distinct affine maps within each length  ok" % total)

# numerical constants of the contraction argument
delta = Fr(1, 3000)
e = 100 * (L1 ** 2 + L2 ** 2) * delta ** 2
print("e = 100(60^2+118^2) delta^2 =", e, "=", float(e))
margin = e + 20 * delta
assert margin < Fr(1, 2)
print("e + 20 delta =", margin, "=", float(margin), "< 1/2  ok")
assert 2 * math.sin(math.pi / 40) >= 0.1
print("2 sin(pi/40) = %.6f >= 1/10  ok" % (2 * math.sin(math.pi / 40)))
assert all((1 + k) / 40 < 0.5 for k in range(17))
gap2 = Fr(1, 16) * delta ** 2
print("||P^2||_0^2 <= 1 - delta^2/16 = 1 - %s" % gap2)
cval = 0.75 + 0.25 * math.sqrt(1 - float(gap2))
print("c = 3/4 + (1/4) sqrt(1 - 1/(16*3000^2)) = 1 - %.4e" % (1 - cval))
