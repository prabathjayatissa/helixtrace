"""A small, DNA-aware 3DI-style structural alphabet.

Foldseek's 3DI alphabet is trained on protein backbones.  There is no
official DNA 3DI model, so HelixTrace uses a transparent, deterministic
analogue instead: for every residue it measures two overlapping
pseudo-dihedrals along the C1' trace and quantises them into a
5 curvature bins x 4 twist bins = 20 state alphabet.

The result is a one-letter token per residue that describes local
backbone shape, in the same spirit as 3DI without pretending to be the
trained Foldseek model.
"""

from __future__ import annotations

import math
from collections import Counter

ALPHABET = "ABCDEFGHIJKLMNOPQRST"
MISSING = "-"

# Curvature (first pseudo-dihedral), five equal bins over [-180, 180].
D1_EDGES = (-180.0, -108.0, -36.0, 36.0, 108.0, 180.0)
# Twist (second pseudo-dihedral), four equal bins over [-180, 180].
D2_EDGES = (-180.0, -90.0, 0.0, 90.0, 180.0)

D1_LABELS = ("-180..-108", "-108..-36", "-36..36", "36..108", "108..180")
D2_LABELS = ("-180..-90", "-90..0", "0..90", "90..180")


def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _norm(a):
    return math.sqrt(_dot(a, a))


def dihedral(p0, p1, p2, p3) -> float:
    """Signed dihedral angle in degrees for four points."""
    b0 = _sub(p0, p1)
    b1 = _sub(p2, p1)
    b2 = _sub(p3, p2)
    length = _norm(b1)
    if length == 0:
        return 0.0
    b1 = (b1[0] / length, b1[1] / length, b1[2] / length)
    v = _sub(b0, tuple(_dot(b0, b1) * c for c in b1))
    w = _sub(b2, tuple(_dot(b2, b1) * c for c in b1))
    x = _dot(v, w)
    y = _dot(_cross(b1, v), w)
    return math.degrees(math.atan2(y, x))


def angle_between(a, b) -> float:
    na, nb = _norm(a), _norm(b)
    if na == 0 or nb == 0:
        return 0.0
    cosine = max(-1.0, min(1.0, _dot(a, b) / (na * nb)))
    return math.degrees(math.acos(cosine))


def _bin(value: float, edges: tuple[float, ...]) -> int:
    value = max(edges[0], min(edges[-1], value))
    for i in range(len(edges) - 1):
        if value < edges[i + 1]:
            return i
    return len(edges) - 2


def token_for(d1: float, d2: float) -> str:
    """Map a (curvature, twist) pair to a 20-state token."""
    b1 = _bin(d1, D1_EDGES)
    b2 = _bin(d2, D2_EDGES)
    return ALPHABET[b1 * len(D2_EDGES[:-1]) + b2]


def encode(points: list[tuple[float, float, float] | None]) -> list[str]:
    """Encode a trace of points into 3DI-style tokens."""
    n = len(points)
    tokens = [MISSING] * n
    for i in range(2, n - 2):
        window = points[i - 2 : i + 3]
        if any(point is None for point in window):
            continue
        tokens[i] = token_for(dihedral(*window[:4]), dihedral(*window[1:5]))
    return tokens


def bend_angles(points: list[tuple[float, float, float] | None]) -> list[float]:
    """Angle at each interior point (180 means a perfectly straight trace)."""
    angles: list[float] = []
    for i in range(1, len(points) - 1):
        a, b, c = points[i - 1], points[i], points[i + 1]
        if a is None or b is None or c is None:
            continue
        angles.append(angle_between(_sub(a, b), _sub(c, b)))
    return angles


def token_counts(tokens: list[str]) -> dict[str, int]:
    return dict(Counter(t for t in tokens if t in ALPHABET))


def legend(tokens: list[str]) -> list[dict]:
    """Describe every token type that actually occurs, with its bins."""
    counts = Counter(t for t in tokens if t in ALPHABET)
    items: list[dict] = []
    for token in sorted(counts, key=ALPHABET.index):
        index = ALPHABET.index(token)
        b1 = index // len(D2_EDGES[:-1])
        b2 = index % len(D2_EDGES[:-1])
        items.append(
            {
                "token": token,
                "count": counts[token],
                "curvature": [D1_EDGES[b1], D1_EDGES[b1 + 1]],
                "twist": [D2_EDGES[b2], D2_EDGES[b2 + 1]],
            }
        )
    return items
