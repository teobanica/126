"""One horizontal slice of the saturated-vapour-pressure excitation curve.

Run with Python 3 (standard library). Source: H. Godfrin et al., Phys. Rev.
B 103 (2021), 104516, Table VI (arXiv:2012.09067). Inputs are k in inverse
angstroms and the tabulated energies and quoted uncertainties in meV.
Use affine interpolation separately on each bracket. The reported endpoint
variations treat the quoted errors as independent ranges. They omit systematic
correlations, uncertainty in k and all interpolation errors. These moments are
computed from the spectrum, not measured thermodynamic data.
"""
from fractions import Fraction as F
from itertools import product

# Integer units of 0.01 inverse angstrom for k and 0.0001 meV for E and dE.
BRACKETS = (((55, 8701, 15), (60, 9279, 16)),
            ((165, 9113, 15), (170, 8672, 15)),
            ((210, 8637, 15), (215, 9374, 16)))
LEVEL = 9000


def root(bracket, signs=(0, 0)):
    (a, ea, da), (b, eb, db) = bracket
    ea += signs[0] * da
    eb += signs[1] * db
    if not min(ea, eb) < LEVEL < max(ea, eb):
        raise ValueError("The chosen energy is outside the bracket.")
    return (a + (b-a)*F(LEVEL-ea, eb-ea))/100


def moments(roots):
    x, y, z = roots
    return tuple((x**n - y**n + z**n)/n for n in (3, 5, 7))


def show(label, baseline, trials):
    print(label, "centre %.10f   corners [%.10f, %.10f]" %
          (baseline, min(trials), max(trials)))


def main():
    roots = tuple(map(root, BRACKETS))
    data = moments(roots)
    choices = [[root(pair, s) for s in product((-1, 1), repeat=2)]
               for pair in BRACKETS]
    for i, x in enumerate(roots):
        show("k_%d" % (i+1), x, choices[i])
    trials = [moments(triple) for triple in product(*choices)]
    for j, value in enumerate(data):
        show("M_%d / hbar^%d" % (j, 2*j+3), value, [m[j] for m in trials])


if __name__ == "__main__":
    main()
