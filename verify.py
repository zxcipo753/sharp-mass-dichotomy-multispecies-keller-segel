"""Exact algebra and finite examples for the multispecies Keller–Segel paper.

Run with python3 -I -B verify.py. SymPy is optional. Without it, the same
rational identities and sign certificates are checked by sparse polynomial
arithmetic, with the elementary differentiation rules given explicitly.
No PDE simulation, network access or file output is involved.
"""

from fractions import Fraction as Q
from itertools import product

try:
    import sympy as sp
except ModuleNotFoundError as exc:
    if exc.name != "sympy":
        raise
    sp = None


# A polynomial is a dict from sorted tuples of variable names to coefficients.
# The empty tuple is the constant monomial. No numerical sampling is used.

def poly_add(left, right):
    out = left.copy()
    for key, coeff in right.items():
        out[key] = out.get(key, 0) + coeff
    return {key: val for key, val in out.items() if val}


def poly_mul(left, right):
    out = {}
    for i, a in left.items():
        for j, b in right.items():
            key = tuple(sorted(i + j))
            out[key] = out.get(key, 0) + a * b
    return {key: val for key, val in out.items() if val}


class Rational:
    """A quotient of polynomials over Q. We need no common-factor removal."""

    def __init__(self, num, den=None):
        self.num = num
        self.den = {(): Q(1)} if den is None else den
        if not self.den:
            raise ZeroDivisionError("identically zero polynomial denominator")

    @staticmethod
    def coerce(value):
        if isinstance(value, Rational):
            return value
        if not isinstance(value, (int, Q)):
            raise TypeError(value)
        return Rational({(): Q(value)} if value else {})

    def __neg__(self):
        return Rational({key: -a for key, a in self.num.items()}, self.den)

    def __add__(self, other):
        b = self.coerce(other)
        return Rational(poly_add(poly_mul(self.num, b.den), poly_mul(b.num, self.den)),
                        poly_mul(self.den, b.den))

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        b = self.coerce(other)
        return Rational(poly_mul(self.num, b.num), poly_mul(self.den, b.den))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = self.coerce(other)
        return Rational(poly_mul(self.num, b.den), poly_mul(self.den, b.num))

    def __rtruediv__(self, other):
        return self.coerce(other) / self

    def __pow__(self, exponent):
        if not isinstance(exponent, int) or exponent < 0:
            raise ValueError(exponent)
        result = self.coerce(1)
        for _ in range(exponent):
            result = result * self
        return result


def symbols(names):
    if sp is not None:
        return sp.symbols(names, positive=True)
    return tuple(Rational({(name,): Q(1)}) for name in names.split())


x, y = symbols("x y")
if sp is not None:
    d, p = symbols("d p")
else:
    # Work in shifted variables throughout. Translation preserves identities.
    d, p = 3 + x, 8 + y

theta = (d - 2) / d
m = 1 + theta
alpha = m - Q(1, 2)
k = 2 * alpha
P = k * d / (d - 2)
s = 3 * d / (d + 2)
b = 2 * d / (d + 2)
counter = {"identities": 0, "signs": 0}


def require(condition, name):
    if not condition:
        raise AssertionError(name)


def identity(name, expr):
    if sp is None:
        value = Rational.coerce(expr).num
        require(not value, (name, value))
    else:
        value = sp.cancel(expr)
        require(value == 0, (name, value))
    counter["identities"] += 1


def positive(name, expr):
    # Sufficient certificate on d = 3 + x, p = 8 + y, x,y >= 0.
    if sp is None:
        for part in (expr.num, expr.den):
            require(part.get((), 0) > 0, (name, part))
            require(all(c >= 0 for c in part.values()), (name, part))
    else:
        value = sp.cancel(expr.subs({d: 3 + x, p: 8 + y}))
        for part in sp.fraction(value):
            poly = sp.Poly(part, x, y, domain=sp.QQ)
            require(poly.coeff_monomial(1) > 0, (name, poly))
            require(all(c >= 0 for c in poly.coeffs()), (name, poly))
    counter["signs"] += 1


def scaling_and_energy():
    identity("diffusion scaling", d * (m - 1) - (d - 2))
    identity("ray homogeneity", 2 - m - 2 / d)
    identity("tail at saturation", (2 - d) / theta + d)
    identity("flux chain", alpha - 1 + Q(1, 2) - (m - 1))
    identity("regularized gradient weight", 2 * (alpha - 1) - (2 * m - 3))
    identity("HLS", 2 / b + (d - 2) / d - 2)
    identity("HLS mass interpolation", 1 / d + m / 2 - 1)
    identity("HLS reciprocal interpolation", 1 / d + Q(1, 2) - 1 / b)
    positive("b>1", b - 1)
    positive("m>b", m - b)
    identity("virial diffusion coefficient", (d - 2) / theta - d)
    identity("force scaling", d * alpha + 1 - (d / 2 + d - 1))
    identity("force squared integral scaling", 2 * (d * alpha + 1) - d - (2 * d - 2))
    identity("level interval mass scaling", -1 + (1 - d) + d)
    identity("paired centers scaling", -2 + d - (d - 2))
    identity("weighted shell scaling", d * m - d - (d - 2))
    identity("moment kernel scaling", (d - 1) + 1 - d)
    U, W, D, I = symbols("U W D I")
    # D here denotes the unconfined dissipation at the dilated profile.
    cross = -d * theta * U + (d - 2) * W
    F_tau = (d - 2) * (U - W) - D
    half_I_tau = -I + d * theta * U - (d - 2) * W
    identity("confined energy derivative", F_tau + half_I_tau + D + 2 * cross + I)


def moment_bounds():
    # Test bounds after (21) and time conversion in Corollary 6.
    # For the annular field G(r) e_r the derivative eigenvalues
    # on the inner region are G'(r) and G(r)/r. The dropped cutoff
    # derivative has nonnegative sign.
    positive("inner radial power", d - 1)
    positive("dimension gap in the virial bound", d - 2)
    radius, cost, threshold, scale_d = symbols("radius cost threshold scale_d")
    # At a cutoff of the negative energy, use R^(2-d) = radius^2 / scale_d.
    after = 2 * cost * radius**2 / (2 * (d - 2) * radius**2 / scale_d)
    identity("virial remaining time", after - cost * scale_d / (d - 2))
    # Differentiate log(1+d*t)/d and the square root in the tail estimate.
    action, deriv = symbols("action deriv")
    if sp is not None:
        clock_rate = sp.diff(sp.log(1 + d * threshold) / d, threshold)
        root_rate = sp.diff(sp.sqrt(deriv), deriv) * 2 * sp.sqrt(deriv * action)
        root_action = sp.sqrt(action)
    else:
        clock_rate = (d / (1 + d * threshold)) / d
        # Here deriv and action represent the positive square roots.
        root_rate = (1 / (2 * deriv)) * 2 * deriv * action
        root_action = action
    identity("rescaled clock", clock_rate - 1 / (1 + d * threshold))
    identity("weighted tail Cauchy bound", root_rate - root_action)


def interpolation():
    q = d * s / (d - s)
    identity("fractional gradient target", q - 3 * d / (d - 1))
    identity("local Holder", 1 / s + 2 / q - 1)
    identity("local interpolation", 3 / s - (3 - k + k / P))
    identity("absorption power", 3 - k - 4 / d)
    identity("scaled local lower-order term", d * (k - 1) - (2 * d - 4))
    for name, expr in [("s>1", s - 1), ("s<d", d - s), ("P>s", P - s),
                       ("P>m", P - m), ("P>k", P - k), ("k>1", k - 1),
                       ("k<3", 3 - k), ("m>1", theta)]:
        positive(name, expr)
    eta = (P - m) / (P - 1)
    beta = (m - 1) * P / (k * (P - 1))
    identity("shell power of v", eta + beta * k - m)
    identity("shell Holder weights", eta + beta * k / P - 1)
    identity("shell gain", eta + beta - 1 - (d - 2) / (d * (d - 1)))
    positive("summability gain", eta + beta - 1)
    for fixed, base in [(True, m), (False, p / 2)]:
        h = p + m - 1
        endpoint = d * h / (d - 2)
        lam = (p + 1 - base) / (endpoint - base)
        zeta = lam * d / (d - 2)
        identity("continuation weights", base * (1 - lam) + h * zeta - p - 1)
        gap = h - theta * base - (p + 1 - base)
        if fixed:
            identity("fixed p gap", gap - 2 * (m - 1) / d)
            if sp is None:
                # The first iteration uses p=4, outside the shifted p-domain.
                endpoint4 = d * (4 + m - 1) / (d - 2)
                gap4 = 1 - (5 - m) / (endpoint4 - m) * d / (d - 2)
            else:
                gap4 = (1 - zeta).subs(p, 4)
            positive("fixed p absorption", gap4)
        else:
            identity("dyadic gap", gap - (p - 2) / d)
            identity("Young power", (1 - lam) / (1 - zeta) - 2 * p / (p - 2))
            positive("uniform gap", 1 - zeta - 1 / (d + 2))
            positive("dyadic interpolation", lam)
            positive("dyadic upper weight", 1 - lam)


def radial_coordinates():
    # Exponents of the physical radius after substituting s and s'.
    es, et = 2 - d, 2 - 2 * d
    identity("inverse mass derivative", (es - 1) - (d - 1) - et)
    identity("diffusion integrand", m * es - theta * et)
    identity("dual coefficient", m * (es - et) - (2 * d - 2))
    identity("lower boundary power", m - theta - 1)
    identity("pressure cancellation", (2 * d - 2) / (d - 2) - m / theta)
    # Hessian and Euler identity, up to the positive multiplicative constant.
    S, T = symbols("S T")
    if sp is not None:
        h = S**m * T**(-theta)
        grad = [sp.diff(h, var) / h for var in (S, T)]
        hess = sp.hessian(h, (S, T)) / h
    else:
        # Power rule, divided by the monomial h to cancel fractional powers.
        powers, variables = (m, -theta), (S, T)
        grad = [a / var for a, var in zip(powers, variables)]
        hess = {(i, j): grad[i] * (powers[j] - int(i == j)) / variables[j]
                for i, j in product(range(2), repeat=2)}
    identity("Euler identity", grad[0] * S + grad[1] * T - 1)
    vec = (1 / S, -1 / T)
    for i, j in product(range(2), repeat=2):
        identity("perspective Hessian", hess[i, j] - m * theta * vec[i] * vec[j])
    positive("convexity coefficient", m * theta)
    # Use r^d = Z, r^(2d-2) = Z^2/r^2. Differentiate B in (19).
    r, Z, u, sigma, K, mass, trap = symbols("r Z u sigma K mass trap")
    # The cancellation holds even treating the common u^theta as independent.
    u_power = u**theta if sp is not None else Rational({("u_power",): Q(1)})
    C0 = (d - 2) / sigma
    p_over_s = K * m * u_power * Z / (theta * r**2)
    derivative_um = -u * (mass * r / (sigma * Z) + trap * r) / K
    derivative_B = K / C0 * (
        (2*d - 2) * Z**2 * u * u_power / r**3
        + Z**2 * derivative_um / r**2
    ) / (sigma * Z * u / r)
    identity("stationary supporting plane",
             p_over_s - derivative_B - (mass / sigma + trap * Z) / (d - 2))


def interval_density(t, a, b):
    """Exact density of the difference of two centered uniforms."""
    return max(0, min(a, t + b) - max(-a, t - b)) / (4 * a * b)


def interval_witnesses():
    # For uniform intervals the weight in Lemma 3 is a piecewise quadratic.
    # Endpoint signs of the affine density difference suffice on each segment.
    cases = 0
    for aa, bb, vv in product(range(1, 7), range(1, 7), range(17)):
        a, b, v = Q(aa, 3), Q(bb, 4), Q(vv, 5)
        def delta(t):
            return interval_density(t - v, a, b) - interval_density(t + v, a, b)
        knots = sorted({Q(0), v + a + b} |
                       {abs(v + i*a + j*b) for i, j in product((-1, 1), repeat=2)})
        area = Q(0)
        for left, right in zip(knots, knots[1:]):
            middle = (left + right) / 2
            dl, dm, dr = map(delta, (left, middle, right))
            require(dl >= 0 and dr >= 0 and 2*dm == dl+dr, (a, b, v, left))
            # Exact integral of a quadratic by the three-point formula.
            area += (right-left) * (left*dl + 4*middle*dm + right*dr) / 6
        require(area == v, ("interval moment", a, b, v, area))
        cases += 1
    return cases


def shell_witnesses():
    # Check the selected-label bound, including order reversals.
    count = 0
    for a, b, c, e in product(range(1, 6), repeat=4):
        selected = Q(c) if a < b else Q(e) if b < a else Q(c + e, 2)
        require(selected >= min(c, e), ("shell selection", a, b, c, e))
        count += 1
    return count

if __name__ == "__main__":
    scaling_and_energy()
    moment_bounds()
    interpolation()
    radial_coordinates()
    ni, ns = interval_witnesses(), shell_witnesses()
    print("PASS", counter["identities"], "symbolic identities and",
          counter["signs"], "positive rational functions")
    print("PASS", ni, "exact interval tests and", ns, "shell selection tests")
    print("Scope: algebra and finite witnesses only. The PDE proof is analytic.")

