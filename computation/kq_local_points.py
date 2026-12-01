"""Certified truncated p-adic arithmetic for the moving-base elliptic orbit."""

from dataclasses import dataclass
from fractions import Fraction


class InsufficientPrecision(ArithmeticError):
    """The current ball does not determine a required valuation or residue."""


@dataclass(frozen=True)
class Ball:
    prime: int
    v: int
    unit: int
    cutoff: int

    @staticmethod
    def pack(prime, v, unit, cutoff):
        if v >= cutoff:
            return Ball(prime, cutoff, 0, cutoff)
        unit %= prime**(cutoff-v)
        if not unit:
            return Ball(prime, cutoff, 0, cutoff)
        while unit % prime == 0:
            unit //= prime
            v += 1
        return Ball(prime, v, unit, cutoff)

    @staticmethod
    def rational(prime, number, cutoff):
        f = Fraction(number)
        v, d = 0, f.denominator
        while d % prime == 0:
            d //= prime
            v -= 1
        modulus = prime**max(0, cutoff-v)
        return Ball.pack(prime, v, f.numerator*pow(d, -1, modulus), cutoff)

    def coerce(self, other):
        if isinstance(other, Ball):
            assert other.prime == self.prime
            return other
        return Ball.rational(self.prime, other, max(8, self.cutoff, self.cutoff-self.v))

    def __add__(self, other):
        other = self.coerce(other)
        p, v = self.prime, min(self.v, other.v)
        h = min(self.cutoff, other.cutoff)
        return self.pack(p, v, self.unit*p**(self.v-v)+other.unit*p**(other.v-v), h)

    __radd__ = __add__

    def __neg__(self):
        return self.pack(self.prime, self.v, -self.unit, self.cutoff)

    def __sub__(self, other):
        return self+(-self.coerce(other))

    def __rsub__(self, other):
        return self.coerce(other)+(-self)

    def __mul__(self, other):
        other = self.coerce(other)
        v = self.v+other.v
        h = min(self.cutoff+other.v, other.cutoff+self.v)
        return self.pack(self.prime, v, self.unit*other.unit, h)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        if not other.unit:
            raise InsufficientPrecision
        p, v = self.prime, self.v-other.v
        h = min(self.cutoff-other.v, other.cutoff+self.v-2*other.v)
        if h <= v:
            return self.pack(p, v, 0, h)
        return self.pack(p, v, self.unit*pow(other.unit, -1, p**(h-v)), h)

    def __rtruediv__(self, other):
        return self.coerce(other)/self

    def valuation(self):
        if not self.unit:
            raise InsufficientPrecision
        return self.v

    def residue(self, digits):
        if self.cutoff < digits or self.v < 0:
            raise InsufficientPrecision
        if self.v >= digits:
            return 0
        return self.unit*self.prime**self.v % self.prime**digits


def rational_multiple(curve, point, n):
    """Use the same formulas for exact fractions and balls, with known distinct indices."""
    A, B, _ = curve
    if n < 1:
        raise ValueError("positive index required")
    F, G = point
    x, y = point
    for bit in bin(n)[3:]:
        slope = (3*x*x+2*A*x+B)/(2*y)
        u = slope*slope-A-2*x
        x, y = u, slope*(x-u)-y
        if bit == "1":
            slope = (y-G)/(x-F)
            u = slope*slope-A-x-F
            x, y = u, slope*(F-u)-G
    return x, y


def signed_root(tau, curve, point, half_point):
    """Return a signed a from P+2R with R the supplied half_point."""
    A, B, _ = curve
    F, G = point
    x, y = half_point
    h = (x*x-B)/(2*y)
    X = h*h
    slope = (3*x*x+2*A*x+B)/(2*y)
    Y = slope*(x-X)-y
    intercept = (G*X-Y*F)/(X-F)
    return (intercept/(F*h))*tau


def local_root(tau, curve, point, n, prime, precision, anchor=None):
    lift = lambda x: Ball.rational(prime, x, precision)
    local_curve, local_point = tuple(map(lift, curve)), tuple(map(lift, point))
    R = rational_multiple(local_curve, local_point, (n-1)//2)
    data = lift(tau), local_curve, local_point if anchor is None else tuple(map(lift, anchor)), R
    return normalized_root(data), data


def normalized_root(data):
    a = signed_root(*data)
    if a.cutoff < 1:
        raise InsufficientPrecision
    one = Ball.rational(a.prime, 1, a.cutoff)
    return (a, one) if a.v >= 0 else (one, 1/a)


def preserving_depth(data, pair, digits):
    """Certify how deep a formal translate must be to fix the normalized residues."""
    tau, curve, point, R = data
    m = max(0, -R[0].v//2)
    offsets = 3*m, 4*m
    high = max(m+1, *(v.cutoff+s for v, s in zip(R, offsets)))
    try:
        expected = tuple(v.residue(digits) for v in pair)
    except InsufficientPrecision:
        return high
    low = m+1
    while low < high:
        mid = (low+high)//2
        narrowed = tuple(Ball.pack(v.prime, v.v, v.unit, min(v.cutoff, mid-s))
                         for v, s in zip(R, offsets))
        try:
            rebuilt = normalized_root((tau, curve, point, narrowed))
            enough = tuple(v.residue(digits) for v in rebuilt) == expected
        except InsufficientPrecision:
            enough = False
        if enough:
            high = mid
        else:
            low = mid+1
    return high


def formal_depth(curve, point, multiple, prime):
    for digits in (16, 32, 64, 128, 256):
        lift = lambda x: Ball.rational(prime, x, digits)
        try:
            x, _ = rational_multiple(tuple(map(lift, curve)), tuple(map(lift, point)), multiple)
            if x.valuation() >= 0:
                return 0
            assert x.v % 2 == 0
            return -x.v//2
        except InsufficientPrecision:
            continue
    raise InsufficientPrecision
