"""Outward-rounded interval arithmetic on 80-digit decimals (Appendix B.1.3).

Additions, subtractions, multiplications and divisions use the decimal module's
correctly rounded operations with ROUND_FLOOR for lower and ROUND_CEILING for upper
bounds.  Integer powers of positive intervals use repeated directed-rounded
multiplication.  exp and ln are correctly rounded (half-even) by the decimal module; their
results are widened by two units in the last place, which covers the rounding error.
Only the standard library is used."""
from decimal import Decimal, Context, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN

PREC = 80
DOWN = Context(prec=PREC, rounding=ROUND_FLOOR)
UP = Context(prec=PREC, rounding=ROUND_CEILING)
NEAR = Context(prec=PREC, rounding=ROUND_HALF_EVEN)


def D(x):
    """Exact decimal from a string or int (never from a float)."""
    if isinstance(x, float):
        raise TypeError('use strings for exact decimal parameters')
    return Decimal(x)


class Iv:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None):
        lo = lo if isinstance(lo, Decimal) else D(lo)
        hi = lo if hi is None else (hi if isinstance(hi, Decimal) else D(hi))
        if lo > hi:
            raise ValueError(f'empty interval [{lo}, {hi}]')
        self.lo, self.hi = lo, hi

    # ---- arithmetic ------------------------------------------------------------------
    def __add__(self, o):
        o = o if isinstance(o, Iv) else Iv(o)
        return Iv(DOWN.add(self.lo, o.lo), UP.add(self.hi, o.hi))

    __radd__ = __add__

    def __sub__(self, o):
        o = o if isinstance(o, Iv) else Iv(o)
        return Iv(DOWN.subtract(self.lo, o.hi), UP.subtract(self.hi, o.lo))

    def __rsub__(self, o):
        return Iv(o) - self

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __mul__(self, o):
        o = o if isinstance(o, Iv) else Iv(o)
        a, b, c, d = self.lo, self.hi, o.lo, o.hi
        lo = min(DOWN.multiply(a, c), DOWN.multiply(a, d), DOWN.multiply(b, c), DOWN.multiply(b, d))
        hi = max(UP.multiply(a, c), UP.multiply(a, d), UP.multiply(b, c), UP.multiply(b, d))
        return Iv(lo, hi)

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = o if isinstance(o, Iv) else Iv(o)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError('interval division by an interval containing zero')
        a, b, c, d = self.lo, self.hi, o.lo, o.hi
        lo = min(DOWN.divide(a, c), DOWN.divide(a, d), DOWN.divide(b, c), DOWN.divide(b, d))
        hi = max(UP.divide(a, c), UP.divide(a, d), UP.divide(b, c), UP.divide(b, d))
        return Iv(lo, hi)

    def __rtruediv__(self, o):
        return Iv(o) / self

    def powi(self, k):
        """Integer power k >= 0 of an interval with lo > 0."""
        if self.lo <= 0:
            raise ValueError('powi requires a positive interval')
        lo, hi = Decimal(1), Decimal(1)
        bl, bh = self.lo, self.hi
        while k:
            if k & 1:
                lo, hi = DOWN.multiply(lo, bl), UP.multiply(hi, bh)
            k >>= 1
            if k:
                bl, bh = DOWN.multiply(bl, bl), UP.multiply(bh, bh)
        return Iv(lo, hi)

    def powr(self, y):
        """Real power y > 0 (exact decimal) of an interval with lo > 0: exp(y ln x)."""
        y = y if isinstance(y, Decimal) else D(y)
        if y == y.to_integral_value():
            return self.powi(int(y))
        if self.lo <= 0 or y <= 0:
            raise ValueError('powr requires a positive base and exponent')
        lnlo = _down2(NEAR.ln(self.lo))
        lnhi = _up2(NEAR.ln(self.hi))
        a = DOWN.multiply(y, lnlo)
        b = UP.multiply(y, lnhi)
        return Iv(_down2(NEAR.exp(a)), _up2(NEAR.exp(b)))

    # ---- helpers ---------------------------------------------------------------------
    def mag(self):
        return max(abs(self.lo), abs(self.hi))

    def width(self):
        return UP.subtract(self.hi, self.lo)

    def contains(self, o):
        o = o if isinstance(o, Iv) else Iv(o)
        return self.lo <= o.lo and o.hi <= self.hi

    def hull(self, o):
        return Iv(min(self.lo, o.lo), max(self.hi, o.hi))

    def widen(self, r):
        r = r if isinstance(r, Decimal) else D(r)
        return Iv(DOWN.subtract(self.lo, r), UP.add(self.hi, r))

    def fmt(self, digits=20):
        """Outward-rounded string with the given number of significant digits."""
        dn = Context(prec=digits, rounding=ROUND_FLOOR)
        up = Context(prec=digits, rounding=ROUND_CEILING)
        return f'[{dn.plus(self.lo)}, {up.plus(self.hi)}]'

    def __repr__(self):
        return self.fmt(20)


def _down2(x):
    return NEAR.next_minus(NEAR.next_minus(x))


def _up2(x):
    return NEAR.next_plus(NEAR.next_plus(x))


def dist_sup(a: Iv, b: Iv):
    """Upper bound of |x - y| for x in a, y in b."""
    return max(UP.subtract(a.hi, b.lo), UP.subtract(b.hi, a.lo), Decimal(0))
