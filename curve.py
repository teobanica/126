"""Sparse shape-preserving guide to the 4He excitation curve at SVP.

Python 3, standard library. Run 'python curve.py' for the comparison.
Source: H. Godfrin et al., Phys. Rev. B 103 (2021), 104516,
https://arxiv.org/abs/2012.09067, Tables II, III, V and VI. Units
are inverse angstrom for the wave number k and meV for the energy.
The two extrema are the fitted locations from Tables III and V.
The other points are selected from Table VI, with the origin imposed.
This small illustrative interpolant does not reproduce the authors' full
fit or quantify the uncertainty of the physical curve.
"""

KNOTS = (
    (0., 0.), (.25, .4092), (.50, .8040), (.55, .8701), (.60, .9279),
    (.65, .9812), (.70, 1.0267), (.80, 1.1002), (1.103, 1.1910),
    (1.25, 1.1698), (1.40, 1.1055), (1.50, 1.0381), (1.55, .9999),
    (1.65, .9113), (1.70, .8672), (1.80, .7877), (1.918, .7418),
    (2., .7681), (2.10, .8637), (2.15, .9374), (2.20, 1.0154),
    (2.30, 1.1701), (2.40, 1.2914),
)
K = [x for x, y in KNOTS]
E = [y for x, y in KNOTS]
H = [b-a for a, b in zip(K, K[1:])]
D = [(b-a)/h for a, b, h in zip(E, E[1:], H)]


def slopes():
    """Weighted harmonic means as in PCHIP, with physical endpoint choices."""
    # Convert dE/dk = hbar*c to meV angstrom using c=238.3 m/s, Table II.
    m = [6.582119569e-13 * 238.3 * 1.e10]
    for i in range(1, len(K)-1):
        a, b = D[i-1:i+1]
        left, right = H[i-1:i+1]
        w, v = 2*right+left, right+2*left
        m.append((w+v)/(w/a+v/b) if a*b > 0 else 0.)
    m.append(D[-1])
    # Each pair of slopes is in the monotonicity square for this segment.
    for i, d in enumerate(D):
        for g in m[i:i+2]:
            if not 0 <= g/d <= 3:
                raise ValueError("Check monotonicity on segment %d" % i)
    return m


M = slopes()


def energy(k, linear=False):
    """Piecewise monotone Hermite curve, or straight chords for comparison."""
    if not K[0] <= k <= K[-1]:
        raise ValueError("k outside the tabulated range")
    i = next(i for i, b in enumerate(K[1:]) if k <= b)
    h = H[i]
    t = (k-K[i])/h
    if linear:
        return (1-t)*E[i] + t*E[i+1]
    return ((1-t)**2*((1+2*t)*E[i] + h*t*M[i])
            + t**2*((3-2*t)*E[i+1] - h*(1-t)*M[i+1]))


def roots(level, linear=False):
    """Bisect each branch separately, excluding the two turning levels."""
    if not .7418 < level < 1.191:
        raise ValueError("Use a level between the roton and the maxon.")
    ans = []
    for lo, hi in [(0., 1.103), (1.103, 1.918), (1.918, 2.4)]:
        rising = energy(lo) < energy(hi)
        for _ in range(55):
            mid = (lo+hi)/2
            if (energy(mid, linear) < level) == rising:
                lo = mid
            else:
                hi = mid
        k = (lo+hi)/2
        if abs(energy(k, linear)-level) > 1.e-12:
            raise ArithmeticError("root residual")
        ans.append(k)
    return tuple(ans)


if __name__ == "__main__":
    for level in (.8, .9, 1., 1.1):
        for linear in (True, False):
            row = " ".join("%.9f" % x for x in roots(level, linear))
            print("%.1f %s %s" % (level, "linear " if linear else "Hermite", row))
