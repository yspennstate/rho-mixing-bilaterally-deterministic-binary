"""Entropy rate h_eps = (1/2eps) int_{1/2-eps}^{1/2+eps} H2(s) ds (nats) and its expansion.

H2(s) = -s log s - (1-s) log(1-s).  An antiderivative of -s log s is
-s^2 log(s)/2 + s^2/4, which gives the integral in closed form.
Run: python3 -I entropy_rate.py
"""
import math


def prim(s):  # antiderivative of -s log s - (1-s) log(1-s)
    a = -s * s * math.log(s) / 2 + s * s / 4
    t = 1 - s
    b = -t * t * math.log(t) / 2 + t * t / 4
    return a - b


def h(eps):
    return (prim(0.5 + eps) - prim(0.5 - eps)) / (2 * eps)


def h_quad(eps, n=200000):  # midpoint rule, independent check
    lo = 0.5 - eps
    step = 2 * eps / n
    tot = 0.0
    for i in range(n):
        s = lo + (i + 0.5) * step
        tot += -s * math.log(s) - (1 - s) * math.log(1 - s)
    return tot / n


for eps in [0.01, 0.05, 0.1, 0.25]:
    exact, quad = h(eps), h_quad(eps)
    approx = math.log(2) - 2 * eps ** 2 / 3
    print("eps=%.2f  h=%.10f  (quadrature %.10f)  log2-(2/3)eps^2=%.10f  "
          "(h-approx)/eps^4=%.5f" % (eps, exact, quad, approx, (exact - approx) / eps ** 4))
print("limit of (h-approx)/eps^4 as eps->0 should be -4/15 = %.5f" % (-4 / 15))
