# Acoustic properties of superfluid helium-4

**Banica 2.2 and Codex 6.3** (December 2026)

[Read the paper](126.pdf) (60 pages) · [LaTeX source](126.tex) · [Code and numerical checks](code126/README.md)

## How much of the excitation spectrum can we hear?

In a metre of superfluid helium-4 at 1 K, a pressure pulse takes about 4.2 milliseconds to arrive. A temperature pulse takes about 53 milliseconds. Suppose we could measure both travel times at every temperature, together with the heat capacity and the normal density. Could we reconstruct the excitation spectrum?

In Landau's model with a fixed dispersion at each density, [Theorem A](126.pdf#page=3) gives infinitely many smooth spectra with identical readings. They can even agree near the phonon origin, the maxon and the roton minimum.

The difficulty is visible in the [dispersion curve](126.pdf#page=2). A horizontal line at 0.9 meV cuts it at 3 momenta. If we call them $p_1<p_2<p_3$, the radial volume below that energy is

$$
M_0=\frac{p_1^3-p_2^3+p_3^3}{3}.
$$

Heat capacity and normal density give access to 2 moments. We can move the 3 crossings while keeping both moments fixed.

## Which measurement resolves the ambiguity?

Keep the heat capacity and normal density, and add either of the following measurements at fixed density.

- The [cubic coefficient of the relative current](126.pdf#page=25) supplies a third moment.
- The [linear thermal conductance of an ideal ballistic aperture](126.pdf#page=44) supplies the sum $p_1^2+p_2^2+p_3^2$. The middle branch contributes with a plus sign because we count crossings of the aperture.

For a prescribed momentum domain, exact readings at $T_0/n$ for every positive integer $n$ suffice in either case. With only [finitely many temperatures](126.pdf#page=5), even exact measurements of heat capacity, normal density and cubic response leave the curvature at the roton minimum arbitrary. Under uniform regularity assumptions we obtain [sharp logarithmic bounds](126.pdf#page=39) for the roton parameters.

## What changes in a resonator?

The signed third harmonic and the frequency shift together separate the cubic current from the restoring force in an [ideal resonator](126.pdf#page=48). The thermal constraint matters. In our [calculation based on neutron data](126.pdf#page=55), the cubic coefficient at fixed entropy density changes sign near 0.922 K. This temperature is a prediction of the interpolated model.

## Reproducing the calculations

With Python 3 and NumPy installed, run the following from the repository root.

~~~sh
cd code126
python3 curve.py
python3 inverse.py
python3 transport.py
python3 constraint.py
~~~

The [computation guide](code126/README.md) lists all 10 scripts, their inputs and the tables and figures they reproduce. All numerical inputs are included. The TeX source contains the figures and bibliography and compiles independently with pdfLaTeX.

**MSC 2020** 82D50 (Statistical mechanics of superfluids), 44A60 (Moment problems).
 of interactions in interpreting an inverse calculation.
