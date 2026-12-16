# mixed-orbit

Enumerate multiples on small finite-field curves with division-free mixed
Jacobian addition and a single batch normalization. Pure Python 3.10+.

    >>> from mixed_orbit import Curve, INF
    >>> c = Curve(17, 2, 2)
    >>> c.multiples((5, 1), 4)
    [(5, 1), (6, 3), (10, 6), (3, 1)]
    >>> c.normalize([INF, (20, 8, 2)])
    [None, (5, 1)]
    >>> c.multiples((5, 1), 19)[-1] is None
    True

For the cubic y² = x³ + ax + b modulo an odd prime p > 3, a state (X,Y,Z)
represents (X/Z², Y/Z³); Z = 0 represents the identity. An affine point
is an integer pair, or None for the identity. The constructor trial-divides
p to check primality, so intended for small fields. No external dependencies.

- add takes a projective state and one affine point, handling doubling,
  verticals and the identity. It uses no inversions.
- normalize validates all input triples and uses a prefix product and
  backward pass to normalize all nonidentity entries with at most one
  modular inverse. Output order and identity positions are preserved.
- multiples returns exactly the requested number of successive multiples,
  starting at the input point. Time and auxiliary memory are linear in the
  output length at fixed p.

For mathematical study and testing only. Not constant-time; do not use this implementation for cryptography.

    python -B -m unittest
    python -B -m doctest README.md

MIT licensed.
