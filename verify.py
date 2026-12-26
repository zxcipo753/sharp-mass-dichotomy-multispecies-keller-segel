#!/usr/bin/env python3
"""Algebra for instantaneous and diffusing Keller–Segel signals.

Python 3.8+ with the standard library. Coefficient tests on dimension
half-lines are distinct from the finite samples of the analytic formulas.
No equation solver, external data or formal PDE verification.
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


def identity(tag, x, y):
    check(tag + ' identities', not any(R.cast(x-y).p))


def margin(tag, x):
    check(tag + ' positive margins', pos(R.cast(x).p))


def dimensions():
    t = 'd>=3'
    d = R((3, 1))
    m = 2 - 2/d
    th = m-1
    alpha = m - F(1, 2)
    b = 2*d/(d+2)
    # Pressure, mass-preserving exponents, height cutoff and heat split.
    for x, y in [
        (d*th, d-2), (1-th, 2/d), (m/th-1, 1/th),
        (d*m+2, 2*d), (d*alpha+1, 3*d/2-1),
        (2*(d*alpha+1)-d, 2*d-2), (2*(d-1)-d, d-2),
        (1/b-1/d, F(1, 2)), (th+m/d-(1-m/d), 2*th/d),
        (-F(1, 2)*2*m/d+1, 1-m/d),
        (1/m+(1-d/m)/d, 1/d),
        (2*(1-1/d)-2/d, 2*th), ((1-d/2)*(-2/d), th),
        ((2-d)*(-2/d), 2*th), (1-2/d, th),
        (2-d+d-2, 0), (d-2+2, d),
        # Radial Hessian and harmonic coefficients.
        (1-d+(d-1), 0), ((2-d-th*d)*(-1), 2*(d-2)),
        # Energy & dissipation scales in heat and expanding time.
        ((2*d-2)-(d-2)-2, d-2), (2*d-d-2, d-2),
        (d-2+d, 2*d-2), (2*d-2-d, d-2),
        ((2-d/2)*2, 4-d),
        ((d-1)*th/m, (d-2)/2),
        (d+2*(1-d/2), 2),
        (2*(2-d)-(-2*(d-2)), 0),
        # Stationary far field and similarity advection coefficients.
        (1-1/d-(d-1)/d, 0), (2*d-d-1, d-1),
        # Heat split for the external signal and the pressure comparison on a shell.
        (F(1,2)-1/d, th/2), ((F(1,2)-d/4)*(-2/d), th/2),
        (1/th+1,m/th), (d*(m-1),d-2),
        ((d-1)*2/d,m), (d-1-2*(d-1)+(d-1),0),
        ((d-2)-(2*d-2)+d,0),
    ]:
        identity(t, x, y)
    for x in [th, 1-th, alpha/th-1, d-m, m-b, b-1, d-2,
              1-1/m, 1-th/m, th+m/d-(1-m/d),
              2-(4-d), d*b-d, 1/th-1, (d-1)*th/m,
              2*(d-1)-2, d/4-F(1,2), F(1,2)-1/(2*m),
              alpha*2*d/(d-2)-m, 1-1/d]:
        margin(t, x)
    check("critical input L1 time factor", d.p[0]==3 and (d-3).p==(0,1))

    t = 'd>=5'
    d = R((5, 1))
    m = 2-2/d
    b0 = (d-4)/2
    beta = b0/(d-2)
    a = (1/(d-2)+F(1, 2))/2
    gamma = (beta+F(1, 2))/2
    for x,y in [
        (2*(d-2)-d, 2*b0), (2-d/2, -b0),
        (2-2*beta, 1+2/(d-2)), (2*b0/(d-2), 2*beta),
        (2-2*d+2*b0, -d*m+2*b0),
        (d+(-d*m+2*b0)/m, 2*b0/m),
        (d+2*(2-d+2*b0/m), 2*(2*b0/m-b0)),
        (d+2*(2-d/2), 4),
        (d-2-2, 2*b0),
        (F(1, 2)-beta, 1/(d-2)),
        ((d-2)/(2*b0), 1/(2*beta)),
        (1-d+2*b0, -3),
    ]:
        identity(t,x,y)
    for x in [b0, beta, 2*b0/m-b0, d-2-2*b0/m,
              (1-d+b0/2)-(2-2*d+2*b0),
              a*(d-2)-1, F(1, 2)-a, 1-2*a, gamma-beta, 1-2*gamma,
              2-2*gamma-1, 1-2*beta, 1-1/m]:
        margin(t,x)


def wells():
    # d=3, a concrete choice for any U >= max(2,R).
    name = 'cycle well bounds U>=2'
    U = R((2,1))
    eta = 1/(64*U)
    p0 = 4
    C0 = F(3*4,p0)
    j = 64*U*U
    K = 2*j*j*j
    row = 1/(j*j)
    gap = 1/(8*U)
    H = 8*U*U
    separation = 256*K*U*U*U*U
    for x in [gap/4-eta, p0/4-eta, 1/(8*C0)-eta,
              eta/2-2*(H+1)*row, F(1,2)-2*C0*(H+1)*row,
              separation-4*U, 1-8*K*U*U*U/(3*separation),
              eta/2-K*U*U*U/(3*separation),
              F(4,3)*F(23,24)**3-1]:
        margin(name,x)
    for b, D, incoming in [(1,F(27),27),(8,F(1,2),1),(27,F(8,3),8)]:
        identity(name,(2*incoming/K)*(2*incoming/K)*(2*incoming/K),
           row*row*row*D**3*(2*b/K))
        check("cycle multiplier cubed", D**3*(2*b)/(2*incoming)**3 == F(1,4))
        rho,t=F(128,125),F(16,25)
        check("five-population row",
              (rho*incoming/2)**3==t**3*D**3*(rho*b/2) and
              0<t<1 and rho>1)
    # Lower bound for -16 p'(4), then integrate (1/A^2)'.
    A4=sum(F(c*4**(3+2*i),(3+2*i)*24**i)
           for i,c in enumerate((1,-3,3,-1)))
    check("explicit scalar radius",A4==F(49472,8505) and
          A4**-2 - 2*F(3,16)**3*4*F(2,3)<0)
    check("Young exponents on wells",F(3,4)+F(5,12)==1+F(1,6)
          and F(12,5)<3 and 2*F(3,4)+F(1,2)==2)
    # The single-well quadratic completion, with a general symmetric
    # bilinear pairing. U is a scalar unaffected by the completion.
    for U,gg,gF,FF in product((F(-1,5),F(0),F(5,3),F(2)),repeat=4):
        direct=U-t*gg/2-(1-t)*gF
        split=U-gg/2+(1-t)*(gg-2*gF+FF)/2-(1-t)*FF/2
        check("two-well scalar completion",direct==split)
    # The root in the discrete analogue of the offset map is monotone:
    # bracketing uses the same potential error at every grid point.
    grid = [F(i,4) for i in range(-3,4)]
    for values in product(grid, repeat=3):
        for increments in [(F(0),F(1,8),F(1,16)),(F(-1,8),F(0),F(1,8))]:
            delta=max(map(abs,increments))
            mass=sum(max(x,0)**3 for x in values)
            shifted=lambda c:sum(max(x+t-c,0)**3 for x,t in zip(values,increments))
            check("finite offset brackets",shifted(delta)<=mass<=shifted(-delta))


def hessian():
    # Exact Green jump for the harmonic radial equation.
    for d,j,k in product(range(3,13),range(1,8),range(1,6)):
        r=F(k,2)
        inner=F(1,2*j+d-2)*r**(2-d)
        jump=r**(d-1)*(j*inner/r-(2-d-j)*inner/r)
        check("harmonic Green jump",jump==1)
        ratio=F(2*j+d-2,2*j+d)*r/(r+1)
        check("harmonic kernel order",0<ratio<1)
    # Local/nonlocal ground-state differences on a weighted graph.
    edges=[(0,1,F(3)),(1,2,F(1,2)),(2,0,F(2)),(1,1,F(1))]
    for z in product((F(1),F(2),F(7,3)),repeat=3):
        for p in product((F(-1),F(0),F(1),F(2)),repeat=3):
            diagonal=[F(0)]*3
            cross=squares=F(0)
            for i,j,w in edges:
                diagonal[i]+=w*z[j]/z[i]
                diagonal[j]+=w*z[i]/z[j]
                cross+=2*w*z[i]*p[i]*z[j]*p[j]
                squares+=w*z[i]*z[j]*(p[i]-p[j])**2
            quadratic=sum(t*(u*v)**2 for t,u,v in zip(diagonal,z,p))-cross
            check("ground-state graph squares",quadratic==squares and
                  (quadratic==0)==(len(set(p))==1))


def signal_identities():
    # Test one coordinate of the energy derivative with the homogeneous heat solution b.
    # The transport term of d(int u b) is minus the flux times grad b.
    samples = (F(-4,3), F(-1,2), F(0), F(1,7), F(2))
    for G, B, ubt, heat in product(samples, samples, samples, (F(0), F(3,5))):
        energy_rate = -G*G - heat + G*B
        dub = -(G-B)*B + ubt
        check("free heat energy correction", energy_rate-dub == -(G-B)**2-heat-ubt)
    # Scalar radial monomials on [0,1], omitting sigma.
    # f=r^i, e=r^j, X=r^(k+1). Integrate the enclosed-source lag
    # and integrate e against T_X independently.
    for d,i,j,k in product(range(3,13),range(5),range(5),range(4)):
        lag=F(1,(j+d)*(d+i+j+k+2))
        paired=(F(1,d+j)-F(1,d+j+i+k+2))/(i+k+2)
        check("radial lag integrals",lag==paired)
        r=F(2,3)
        shell=r**(2+i)/(d+i)
        outer=(1-r**(2+i))/(2+i)
        pot=(shell+outer)/(d-2)
        derivative=-r**(1+i)/(d+i)
        check("radial dilation derivative",(d-2)*pot+r*derivative==outer)

    # Differentiate the modulated moment using a product rule, with
    # lambda derivative of the profile and translation orthogonal to Z.
    grid=[F(-2,3),F(0),F(1,2),F(2)]
    for e,ld,j,jd,z,hd,a in product((F(1,10),F(1,2),F(9,10)),
                                   grid,grid,grid,(F(-1),F(3)),grid,(F(1),F(2))):
        t=1-e
        g=a**-2
        dg=-2*g*ld
        js=3*a*a
        hs=F(2,7)
        dz=F(4,3)*ld
        dL=g*(e*2*js+t*z*z)*ld
        direct=(dL+e*(dg*(j-js)+g*(jd-2*js*ld))+
                t*((hd-z*ld)*g*z+hs*(dg*z+g*dz)))
        main=g*(e*jd+t*hd*z)
        errors=e*dg*(j-js)+t*hs*(dg*z+g*dz)
        check("scale correction product rule",direct==main+errors)
    for d,vel,trap,x,err in product((3,4),grid,grid,grid,grid):
        # V_R=-trap*vel=(d-2)*F-L_R+lag.
        E=F(7,5)
        defect=F(1,3)
        pe=E-defect
        vr=-trap*vel
        L=(d-2)*pe+err-vr
        lhs=(d-2)*E-vel*vel+vr-trap*x
        rhs=-(vel+trap)**2+(d-2)*defect+L-err+trap*trap-trap*x
        check("expanding virial signs",lhs==rhs)


def band():
    for d,l,Y,tau in product(range(5,18),(F(1,4),F(2,3),F(2)),
                             (F(2),F(7),F(19)), (F(1,5),F(1),F(4))):
        eps=l**(d-2)
        delta=eps*Y
        Bsq=l**(4-d)
        dt_dq=l*l/delta
        check("band clock",dt_dq==Bsq/Y)
        Du,ht2=F(7,3),F(3,8)
        Df=l**(2*d-2)*Du
        hq2=l**(d-4)*ht2*dt_dq**2
        check("band dissipation scaling",
              (Du+tau*ht2)*dt_dq/Y==Df/(eps*delta**2)+tau*hq2)
        speed=eps+tau
        e,t=eps/speed,tau/speed
        hs2=l**d*speed**2*ht2
        check("critical band dissipation scaling",
              eps*l*l*speed*(Du+tau*ht2)==Df/e+t*hs2)
        check("annular flux cancellation", (eps*delta)**2/eps**2==delta**2)
    for d,c1,c2,w1,w2 in product(range(5,25),range(-2,4),range(-2,4),
                                  (F(1),F(1,2),F(4)),(F(2),F(1,3))):
        b0=F(d-4,2)
        L=w1+w2
        A=c1*w1+c2*w2
        norm2=c1*c1*w1+c2*c2*w2
        check("two dilation rates", L*norm2-A*A==w1*w2*(c1-c2)**2)
        if A>0:
            P=A/(d-2)
            check("log growth bound",norm2/P >= (d-2)/(2*b0)*(2*b0*A/L))


def endpoints():
    # l=e^(s_n+q), l0=e^s_n, a=the fixed normalizing length.
    # Keep M*a^(d-4)*l0^2=1 without taking any irrational roots.
    for d,l0,r,a,tau in product(range(5,15),(F(2),F(3)),(F(1),F(3,2)),
                                (F(1,16),F(1,32)),(F(1,7),F(1),F(9,4))):
        M = a**(4-d)/l0**2
        l = l0*r
        clock = l**d
        ht2, h2, pair, Du = F(3,7), F(5,2), F(-7,5), F(1,3)
        w2 = tau*l**-2*clock**2*ht2
        Z = tau*l**-2*h2
        I = tau*l**-2*clock*pair
        z2 = tau**2*l**d*ht2
        check("expansion clocks", w2 == l**(d-2)*z2/tau and
              I == tau*l**d*l**(d-2)*l**(-d)*pair)
        scale = a**(d-2)*a**(d-2)/a**d
        check("endpoint normalization", M>=1 and
              Z/M == tau*scale*h2/r**2 and
              w2/M == tau*scale*clock**2*ht2/r**2 and
              I/M == tau*scale*clock*pair/r**2)
        Dn = a**(2*d-2)*Du
        sigma_q = clock/a**2
        check("unit interval dissipation",
              Dn*sigma_q/a**(d-2) == a**(d-2)*Du*clock and
              tau**2*scale*clock**2*ht2/sigma_q**2 == a**d*tau**2*ht2)
    # Two independently moving, orthogonal dilations. Differentiate
    # r^{-2} sum_j C_j a_j^{4-d} directly at r=e^q (da_j/dq=-c_j a_j).
    # The remaining sign must be strict even when the two rates cancel.
    for d,c1,c2,r,a1,a2 in product(range(5,14), range(-2,3), range(-2,3),
                                   (F(1),F(9,4)),(F(1,3),F(2)),(F(1),F(4))):
        b0 = F(d-4,2)
        tau = F(7,4)
        pieces = ((F(7,5),a1,c1),(F(3,8),a2,c2))
        B = sum(C*a**(4-d) for C,a,c in pieces)
        dB = sum(C*(4-d)*a**(3-d)*(-c*a) for C,a,c in pieces)
        lag = tau/r**2*sum(c*C*a**(4-d) for C,a,c in pieces)
        diff = tau/(2*b0)*(dB/r**2-2*B*r/r**3)
        check("endpoint cancellation",
              diff-lag == -tau*B/(b0*r**2) < 0)


def directed():
    # Uniform intervals on a line. Sample the odd force in even space
    # dimension, with a transverse distance h>0. The law of a difference
    # of centered integer grids is symmetric unimodal.
    for d,A,B,h,c in product((4,6,8),range(4),range(4),range(1,4),range(-3,4)):
        diff=[c+i-j for i in range(-A,A+1) for j in range(-B,B+1)]
        force=sum(F(x,(h*h+x*x)**(d//2)) for x in diff)/len(diff)
        bound=F(c,(h*h+(abs(c)+A+B)**2)**(d//2))
        check("directed interval force",c*force>=c*bound and
              (force==0)==(c==0))
    # Complementary energy clocks for a subcritical block. Check the actual scaled
    # coefficients independently of the choice of stopping time.
    for d,l,tau in product(range(3,14),(F(1,3),F(1),F(5)),(F(1,6),F(4))):
        D,ht2=F(4,7),F(7,3)
        eps=l**(d-2)
        Df=l**(2*d-2)*D
        z2=l**d*tau**2*ht2
        diss=D+tau*ht2
        check("forced component clocks",eps*l**d*diss==Df+eps*z2/tau and
              eps*l**2*diss==Df/eps+z2/tau)
    # For the annular lower comparison J_s=C*(3/2-r)^(1/theta),
    # use a rational parameter t with 3/2-r=t^(d-2), C=k^d.
    for d,t,k,D in product(range(3,14),(F(1,8),F(1,4),F(1,2)),
                           (F(1,5),F(1,7)), (F(1),F(3))):
        th=F(d-2,d)
        m=1+th
        r=F(3,2)-t**(d-2)
        P=r**(d-1)  # sphere area set to 1
        f=(k*t)**d
        dfm_dr=-d*m*k**(2*d-2)*t**(2*d-3)/((d-2)*t**(d-3))
        c=4*D*m*k**(d-2)/th
        rhs=D*P*dfm_dr+c*P*f/2
        check("stationary annular subsolution",rhs==c*P*f/4>0)
    # In the radial supporting plane with extra inward drift b,
    # directly differentiate B in the mass coordinate (sigma=1).
    for d,r,k,w,A,b,t in product(range(3,11),(F(1,4),F(3)),
                                  (F(1),F(2)),(F(1),F(3,2)),
                                  (F(0),F(1)),(F(1),F(4,3)),(F(1,2),F(2))):
        m=F(2*d-2,d)
        f=t**d
        fm=t**(2*d-2)
        dfr=-f*(A/r**(d-1)+w*b)/k
        Bz=k*((2*d-2)*r**(2*d-3)*fm+r**(2*d-2)*dfr)/(
            (d-2)*r**(d-1)*f)
        slope=k*m/(m-1)*t**(d-2)*r**(d-2)
        check("strict supporting plane",slope-Bz==(A+w*b*r**(d-1))/(d-2)
              > A/(d-2))


def run(group, batches):
    first = len(counts)
    for batch in batches:
        batch()
    results = list(counts.items())[first:]
    print(group)
    for name, n in results:
        print("PASS", n, name)
    print("Subtotal", sum(n for name, n in results), "checks in", len(results), "groups")


if __name__ == "__main__":
    run("Instantaneous signals", (exponents, level_checks, deformation,
         cycle_checks, growth_checks, graph_checks, cutoff_checks))
    run("Separated sources and diffusing signals", (dimensions, wells, hessian,
         signal_identities, band, endpoints, directed))
    print("Total", sum(counts.values()), "checks in", len(counts), "groups")
    print("Scope: exact algebra, coefficient signs and finite tests only.")
    print("The script does not verify the analytic arguments or solve the PDE.")
