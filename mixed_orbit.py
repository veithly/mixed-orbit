"""Small-field, exact elliptic point orbits via mixed Jacobian addition."""
from dataclasses import dataclass
from math import isqrt

INF = (1, 1, 0)

def _natural(n):
    if type(n) is not int or n < 0:
        raise ValueError("nonnegative integer required")
    return n

def _point(pt, size):
    if type(pt) is not tuple or len(pt) != size or not all(type(t) is int for t in pt):
        raise ValueError(f"expected an integer tuple of length {size}")
    return pt

@dataclass(frozen=True)
class Curve:
    """A nonsingular short Weierstrass curve over a prime field of order > 3."""
    p: int
    a: int
    b: int

    def __post_init__(self):
        p = _natural(self.p)
        if p < 5 or any(p % d == 0 for d in range(2, isqrt(p)+1)):
            raise ValueError("field order must be prime and > 3")
        if type(self.a) is not int or type(self.b) is not int:
            raise ValueError("integer coefficients required")
        if (4 * self.a**3 + 27 * self.b**2) % p == 0:
            raise ValueError("singular cubic")

    def _affine(self, pt):
        x, y = _point(pt, 2)
        if (y*y - x**3 - self.a*x - self.b) % self.p:
            raise ValueError("affine point not on the curve")
        return x % self.p, y % self.p

    def _projective(self, pt):
        x, y, z = _point(pt, 3)
        p = self.p
        x, y, z = x % p, y % p, z % p
        if (x == y == z == 0 or
            (y*y - x**3 - self.a*x*z**4 - self.b*z**6) % p):
            raise ValueError("invalid projective point")
        return x, y, z

    def add(self, state, point):
        """Add an affine point (or None) to a Jacobian state without division."""
        x, y, z = self._projective(state)
        p = self.p
        if point is None:
            return INF if not z else (x, y, z)
        u, v = self._affine(point)
        if not z:
            return (u, v, 1)
        h = (u*z*z - x) % p
        r = (v*z**3 - y) % p
        if h == 0:
            if r or y == 0:
                return INF
            r, h = (3*x*x + self.a*z**4) % p, 2*y % p
            a = (r*r - 2*x*h*h) % p
        else:
            a = (r*r - h*h*(2*x+h)) % p
        return (a, (r*(x*h*h-a)-y*h**3) % p, h*z % p)

    def normalize(self, states):
        """Convert an iterable of projective states using at most one inversion."""
        p = self.p
        points = []
        acc = 1
        for pt in states:
            x, y, z = self._projective(pt)
            points.append((x, y, z, acc))
            if z:
                acc = acc * z % p
        inv = 1 if acc == 1 else pow(acc, -1, p)
        out = [None]*len(points)
        for i in range(len(points)-1, -1, -1):
            x, y, z, pref = points[i]
            if z:
                scale = inv * pref % p
                out[i] = (x * scale**2 % p, y * scale**3 % p)
                inv = inv * z % p
        return out

    def multiples(self, point, count):
        """Return [P, 2P, ..., count P], including None at the identity."""
        _natural(count)
        if point is not None:
            point = self._affine(point)
        state = INF
        steps = []
        for _ in range(count):
            state = self.add(state, point)
            steps.append(state)
        return self.normalize(steps)
