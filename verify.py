#!/usr/bin/env python3
"""Exact algebra and finite stress tests for the multispecies Keller–Segel paper. Python 3.8+, standard library.
No equation solver, external data, statistical tests or formal PDE verification.
"""
from fractions import Fraction as F
from itertools import product

counts = {}


def check(kind, truth):
    if not truth:
        raise ArithmeticError("failed: " + kind)
    counts[kind] = counts.get(kind, 0) + 1


# Polynomials, coefficient of x^i at position i. Rational identities are
# checked after clearing denominators; signs are certified for x >= 0.
def add(a, b):
    v = [F(0)] * max(len(a), len(b))
    for t in (a, b):
        for i, x in enumerate(t):
            v[i] += x
    return tuple(v)


def mul(a, b):
    v = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            v[i+j] += x*y
    return tuple(v)


def pos(t):
    return t[0] > 0 and min(t) >= 0


class R:
    def __init__(self, p, q=(1,)):
        self.p = p if isinstance(p, tuple) else (F(p),)
        self.q = q
        if not pos(self.q):
            raise ArithmeticError("denominator sign not certified")

    @staticmethod
    def cast(t):
        return t if isinstance(t, R) else R(t)

    def __add__(self, b):
        b = R.cast(b)
        return R(add(mul(self.p, b.q), mul(b.p, self.q)), mul(self.q, b.q))

    __radd__ = __add__

    def __neg__(self):
        return R(tuple(-i for i in self.p), self.q)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        b = R.cast(b)
        return R(mul(self.p, b.p), mul(self.q, b.q))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = R.cast(b)
        return self * R(b.q, b.p)

    def __rtruediv__(self, b):
        return R.cast(b) / self


def eq(a, b):
    check("identities for all d >= 3", not any(R.cast(a-b).p))


def gt(a):
    check("positive for all d >= 3", pos(R.cast(a).p))


def exponents():
    d = R((3, 1))
    m = 2 - 2/d
    th = m - 1
    al = m - F(1, 2)
    k = 2*al
    p = k*d/(d-2)
    hls = 2*d/(d+2)
    s = 3*d/(d+2)
    q = d*s/(d-s)
    # PDE scaling, height comparison, multiplier and support regularity
    eq(d*th, d-2)
    eq(2*(d-1)/d, m)
    eq(d+(2-d)/th, 0)
    eq(th-1, -2/d)
    eq(m/th-1, 1/th)
    eq(m - 1 + 2/d, 1)
    eq(m - (m+1), -1)  # volume power: P^2 and differentiated q^m
    eq(d*m+2, 2*d)  # mass-preserving dilation of both PDE terms
    eq(2*(al/th-1), 1/th)
    # High-level comparison and the short-time smoothing exponent
    a = 1/(1+th*(1-th))
    hpower = 1-th+1/th
    eq(1/(th*hpower), a)
    eq(1-(1-th)/hpower, a)
    eq(m-th*(m-1), 1/a)  # matching pure bump after volume doubling
    eq(1/hls, 1/d + F(1, 2))
    eq(1/d + m/2, 1)
    # Interior compactness and exterior interpolation
    eq(1/s+2/q, 1)
    eq(3/s, 3-k+k/p)
    eq(2*(d*al+1)-d, 2*d-2)
    eta = (p-m)/(p-1)
    beta = (m-1)*p/(k*(p-1))
    gamma = eta+beta-1
    eq(eta+beta*k, m)
    eq(eta+beta*k/p, 1)
    eq((2*d-2)*beta, d-2)
    eq(gamma, (d-2)/(d*(d-1)))
    eq((1-beta)/beta, d/(d-2))
    eq(beta*d/(d-2), 1-beta)  # integrated Young estimate
    eq((d-2)+d, 2*d-2)  # Rescaled dissipation
    for t in (th, 1-th, 1/th-1, m-hls, hls-1, hpower, a, 1-a,
              1-(d-1)/d, k-1, p-m, p-s, 1-1/s-1/q, 3-k,
              eta, beta, gamma, 1-eta, F(1, 2)-beta, (1-beta)/beta-1,
              1-beta/(1-beta), 2*d-(d-2), 2*d-beta*(d-1),
              2*d-beta/(1-beta), eta/(1-beta)-eta):
        gt(t)


def level_checks():
    # All lists, sets (including non-top sets) and levels. Unequal lists,
    # ties and a zero tail are allowed.
    for values in product(range(4), repeat=4):
        ordered = sorted(values, reverse=True)
        for size in range(5):
            direct = max(sum(x*b for x, b in zip(values, mask))
                         for mask in product((0, 1), repeat=4) if sum(mask) == size)
            costs = [sum(max(x-h, 0) for x in values) + h*size for h in range(5)]
            check("finite concentration duality", direct == min(costs)
                  == sum(ordered[:size]) == costs[(ordered+[0])[size]])
    # z optimization, including values on both sides of the minimizer.
    for P, curvature, trial in product(range(1, 8), range(1, 8), range(10)):
        curv = F(curvature, 3)
        z0 = P/curv
        z = F(trial, 4)
        cost = lambda x: x*x*curv - 2*x*P
        check("contact square identities", cost(z0) == -P*P/curv and
              cost(z)-cost(z0) == curv*(z-z0)**2 >= 0)


# First-order dual numbers at rational test points. Real powers in the
# deformation are taken only at base 1, so differentiation is exact.
class Jet:
    def __init__(self, x, dx=0):
        self.x, self.dx = F(x), F(dx)

    @staticmethod
    def cast(x):
        return x if isinstance(x, Jet) else Jet(x)

    def __add__(self, other):
        b = Jet.cast(other)
        return Jet(self.x+b.x, self.dx+b.dx)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.x, -self.dx)

    def __sub__(self, b):
        return self + (-Jet.cast(b))

    def __mul__(self, other):
        b = Jet.cast(other)
        return Jet(self.x*b.x, self.dx*b.x+self.x*b.dx)

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = Jet.cast(other)
        return self * Jet(1/b.x, -b.dx/b.x**2)

    def __pow__(self, exponent):
        if self.x != 1:
            raise ArithmeticError("unexpected fractional power")
        return Jet(1, exponent*self.dx)

    def exp(self):
        if self.x != 0:
            raise ArithmeticError("unexpected exponential")
        return Jet(1, self.dx)


def deformation():
    eps = Jet(0, 1)
    for d, y, i, drop, variation in product((3, 4, 5, 8, 17, 103),
            (F(1, 97), F(1), F(7, 3)), range(3), range(4), (-3, 0, 2)):
        m = 2 - F(2, d)
        # Sample independent values and slopes, including incoming plateaus.
        U = [F(3), F(7, 2), F(6)]
        v = [F(j+1, 10) if j < drop else F(0) for j in range(3)]
        chi = [F(2), F(1, 2), F(5, 4)]
        h = [F(1, 4), F(2), F(7, 9)]
        hp, hpp = F(variation, 5), F(variation+1, 6)
        z = [y*(eps*a).exp() for a in h]
        zp = (eps*h[i]).exp()*(1 + eps*y*hp)
        zpp = (eps*h[i]).exp()*(2*eps*hp + eps*y*hpp + y*(eps*hp)*(eps*hp))
        interp = lambda j, t: U[j]+v[j]*(t-y)
        incoming = sum(chi[j]*interp(j, z[j]) for j in range(3))
        shifted = sum(chi[j]*interp(j, z[i]) for j in range(3))
        base = sum(c*x for c, x in zip(chi, U))
        # a(z) abbreviates D K m y^m q_i(z)^theta, with arbitrary first jet.
        a = Jet(F(2, 5) if i < drop else 0, variation)
        test = (incoming - (y*zp/z[i])**m*shifted + a*zp**(m-2)*zpp)/y
        expected = (a.x*hpp + (2*a.x/y-m*base)*hp
                    + sum(chi[j]*v[j]*(h[j]-h[i]) for j in range(3)))
        check("directed first variations", test.x == 0 and test.dx == expected)
    # Sign outside the core in Section 5.1, using A/y >= sum chi q.
    for d, y, p, a, c, extra in product((3, 4, 12), (1, 2, 11), (4, 5, 9),
                                        (0, 1, 3), (0, 2), (0, 1, 10)):
        if c+extra == 0:
            continue
        m = 2 - F(2, d)
        A = y*(c+extra)
        val = F(p*a, (1+y)**2)*(p+1-2*F(1+y, y)) + m*p*A/(1+y)-c
        check("outer deformation signs", val > 0)


def cycle_checks():
    # Cycle in Section 1. Cube the pressure equations to remove theta = 1/3.
    # Scale total masses by rho = k^3. Then lambda = k^(-2).
    b = (1, 8, 27)
    diffusion = (F(27), F(1, 2), F(8, 3))
    for k in (F(1, 2), F(1), F(2)):
        t, lam = k**3, k**(-2)
        for i in range(3):
            check("one-way cycle equations", (lam*t*b[i-1])**3
                  == diffusion[i]**3*t*b[i])
        check("cycle threshold orientations", (t-1)*(lam-1) < 0
              or t == lam == 1)


def growth_checks():
    # R is the pure volume scale, v its derivative, b = kappa H/R.
    # w is the nonnegative correction a(t). Its derivative is -delta v w/R.
    # Test both residuals at every sampled input in [b(1-w), b].
    for d, radius, speed, rate, w, mix in product(
            (3, 5, 8, 17), (1, 3, 19), (F(1, 2), F(4)),
            (F(1, 9), F(1), F(7, 2)), (F(0), F(1, 7), F(3, 4)),
            (F(0), F(1, 3), F(1))):
        delta = F(2, d)
        b = rate*speed/radius
        dw = -delta*speed*w/radius
        neg_log_deriv_small = rate*speed/radius
        correction_deriv = -rate*dw/delta
        neg_log_deriv_large = neg_log_deriv_small - correction_deriv
        actual = b*(1-w*mix)
        check("matching growth comparisons", correction_deriv == b*w
              and 0 < neg_log_deriv_large <= actual <= neg_log_deriv_small)


def graph_checks():
    # All loop-free strongly connected labelled graphs through four vertices,
    # and the one-vertex loop. Rows receive the outgoing signal from columns.
    # Normalize the example core budget to e=1, C=10, c=1.
    for n in range(1, 5):
        vertices = range(n)
        edges = [(j, i) for j in vertices for i in vertices if i != j or n == 1]
        total = 0
        for mask in range(1, 1 << len(edges)):
            incoming = [set() for _ in vertices]
            for k, (j, i) in enumerate(edges):
                if mask >> k & 1:
                    incoming[i].add(j)
            distances = []
            for root in vertices:
                dist = {root: 0}
                for depth in range(1, n):
                    new = {i for i in vertices if i not in dist and
                           not incoming[i].isdisjoint(dist)}
                    if not new:
                        break
                    dist.update({i: depth for i in new})
                if len(dist) != n:
                    break
                distances.append(dist)
            if len(distances) != n:
                continue
            total += 1
            for root, dist in enumerate(distances):
                g = [F(1, 20**(1+dist[i])) for i in vertices]
                margins = [int(i == root) - 10*g[i] + sum(g[j] for j in incoming[i])
                           for i in vertices]
                check("directed graph and root margins", min(margins) > 0)
        check("graph counts", total == (1, 1, 18, 1606)[n-1])


def cutoff_checks():
    # Test indicator truncations of an odd coordinate exactly. Decreasing
    # radial cutoffs on a slice are mixtures of these truncations.
    for c, a, L, B in product(range(-8, 9), range(1, 8), range(11), range(1, 5)):
        left, right = max(c-a, -L), min(c+a, L)
        mean = F(right**2-left**2, 4*a) if right >= left else F(0)
        clip = max(-B, min(c, B))
        check("bounded interval tests", clip*mean >= 0
              and (abs(c)+a > L or mean == c))
    # Two radii r1 <= r2, cutoff fractions t1 >= t2. Test the one-sided
    # virial defect in Section 7 and the confinement sign in Section 9.
    for r1, r2, k, j, z in product(range(6), range(6), range(5), range(5),
                                    range(-4, 5)):
        if r1 > r2 or k < j:
            continue
        u, v = F(k, 4), F(j, 4)
        corr = ((u-1)*r1*r1 + (v-1)*r2*r2 - (u+v-2)*r1*r2*F(z, 4))
        check("pair and trap signs", corr <= 0 and u*u <= u and v*v <= v)
    # A nontrivial finite set of square completions including negative
    # cross terms. xg denotes sum X.sqrt(f)g.
    for d, x, g, X, E in product((3, 4, 9), range(-3, 4), range(-3, 4),
                                  range(-3, 4), (-2, 0, 3)):
        lhs = (d-2)*E - g*g - X*g - x*X
        rhs = -(g+X)**2 + (d-2)*E + X*g + X**2 - x*X
        check("energy completions", lhs == rhs)


if __name__ == "__main__":
    exponents()
    level_checks()
    deformation()
    cycle_checks()
    growth_checks()
    graph_checks()
    cutoff_checks()
    for key, number in counts.items():
        print("PASS", number, key)
    print("Scope: exact algebra and finite tests only. No PDE or priority claim is machine-checked.")
