"""Checks for the six-state quaternion construction (Section 7).

Quaternions are 4-tuples (a,b,c,d) = a + b i + c j + d k with integer entries.
Run: python3 -I check_quaternions.py [Lmax]
"""
import sys
from fractions import Fraction as Fr
from itertools import product


def qmul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    return (a1*a2 - b1*b2 - c1*c2 - d1*d2,
            a1*b2 + b1*a2 + c1*d2 - d1*c2,
            a1*c2 - b1*d2 + c1*a2 + d1*b2,
            a1*d2 + b1*c2 - c1*b2 + d1*a2)


ONE, I, J, K = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
assert qmul(I, J) == K and qmul(J, I) == (0, 0, 0, -1)
Q = [(1, 2, 0, 0), (1, 0, 2, 0), (1, 0, 0, 2)]          # sqrt5 * g_1, g_2, g_3

# reduction mod 5: i -> diag(2,-2), j -> [[0,1],[-1,0]], k -> ij
def m2(a, b):
    return tuple(tuple(sum(a[r][t] * b[t][c] for t in range(2)) % 5 for c in range(2)) for r in range(2))
Mi = ((2, 0), (0, 3)); Mj = ((0, 1), (4, 0)); Mk = m2(Mi, Mj); E = ((1, 0), (0, 1))
NEG = lambda M: tuple(tuple((-v) % 5 for v in r) for r in M)
assert m2(Mi, Mi) == NEG(E) and m2(Mj, Mj) == NEG(E) and m2(Mk, Mk) == NEG(E)
assert m2(Mj, Mi) == NEG(Mk)
def red(q):
    a, b, c, d = q
    return tuple(tuple((a*E[r][s] + b*Mi[r][s] + c*Mj[r][s] + d*Mk[r][s]) % 5 for s in range(2)) for r in range(2))
imgs = [red(q) for q in Q]
print("images of Q1,Q2,Q3 mod 5:", imgs)
assert imgs == [((0, 0), (0, 2)), ((1, 2), (3, 1)), ((1, 4), (4, 1))]

def line(v):  # normalised projective point of a nonzero vector over F_5
    x, y = v[0] % 5, v[1] % 5
    if x == 0:
        return (0, 1)
    inv = pow(x, 3, 5)
    return (1, (y * inv) % 5)
image, kernel = [], []
for M in imgs:
    det = (M[0][0] * M[1][1] - M[0][1] * M[1][0]) % 5
    assert det == 0 and M != ((0, 0), (0, 0))              # rank one
    col = (M[0][0], M[1][0]) if (M[0][0], M[1][0]) != (0, 0) else (M[0][1], M[1][1])
    image.append(line(col))
    ker = [line(v) for v in product(range(5), repeat=2) if v != (0, 0)
           and (M[0][0]*v[0] + M[0][1]*v[1]) % 5 == 0 and (M[1][0]*v[0] + M[1][1]*v[1]) % 5 == 0]
    kernel.append(ker[0])
print("image lines", image, "kernel lines", kernel)
assert len(set(image + kernel)) == 6
print("the six lines are distinct points of P^1(F_5)  ok")

Lmax = int(sys.argv[1]) if len(sys.argv) > 1 else 10
total = 0
for L in range(1, Lmax + 1):
    prods = set()
    for w in product(range(3), repeat=L):
        p = ONE
        for a in w:
            p = qmul(p, Q[a])
        assert any(t % 5 for t in p)                          # not divisible by 5
        prods.add(p)
        total += 1
    assert len(prods) == 3 ** L
print("all %d positive words of lengths 1..%d have distinct integral products, none = 0 mod 5  ok"
      % (total, Lmax))

# u = g1^{-1} g2, v = g1^{-1} g3: (5u, 5v) as integral quaternions
conj = lambda q: (q[0], -q[1], -q[2], -q[3])
u5, v5 = qmul(conj(Q[0]), Q[1]), qmul(conj(Q[0]), Q[2])
assert u5 == (1, -2, 2, -4) and v5 == (1, -2, 4, 2)
print("5u =", u5, " 5v =", v5, " trace(u) = trace(v) =", Fr(2 * u5[0], 5))
cross = (u5[2]*v5[3] - u5[3]*v5[2], u5[3]*v5[1] - u5[1]*v5[3], u5[1]*v5[2] - u5[2]*v5[1])
assert cross != (0, 0, 0)
print("imaginary parts are not parallel (cross product %s)  ok" % (cross,))
