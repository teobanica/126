# Acoustic properties of superfluid helium-4

Numerical companions for paper 126. Run these commands in this directory
with Python 3 and NumPy. Tested with Python 3.12 and NumPy 2.3. All inputs are
in the scripts. No network connection or external data files are needed.

    python curve.py
    python helium_slice.py
    python second_sound.py
    python inverse.py
    python thermal.py
    python lattice.py
    python figures.py > paths.txt
    python transport.py
    python resonator.py
    python constraint.py

## Reading the results

- curve.py interpolates a selection of published values with straight chords
  and a monotone piecewise cubic. It prints the three crossings at four energies.
- helium_slice.py evaluates the six-point example in Section 7, including
  the 64 corners of the energy uncertainty box.
- second_sound.py checks the small thermal expansion approximation against
  the recommended second sound velocities in Section 7.
- inverse.py reconstructs the radii from three supplied moments. It also
  varies one free coordinate at fixed first two moments and tests the
  two sharp constants in Section 6.
- thermal.py computes the forward thermal responses. The cubic coefficient
  of the current is D4/6. The code names the fourth derivative of the
  potential D4. It is D_2 in the paper. High wave numbers begin at the
  maxon. The program compares two quadrature orders and checks the acoustic
  limit.
- lattice.py uses simulated thermal responses at T = 1/n kelvin to check
  the truncated Möbius sums against direct Laplace integrals. It also
  computes the two kernel ratios in Proposition 7.1's example.
- figures.py prints coordinate lists for the dispersion, moment curve, sound
  speeds and spectral weights. It also checks the travel times and resonance
  spacings in Section 1. All plots and diagrams are embedded in the TeX file.
- transport.py reproduces the pair in Section 11. It checks the bounds
  on the branches, compares both models at four temperatures and prints
  the coordinates for the displacement plot. The final column of the table
  refers to a speed of 1 m/s with the normal component at rest. The first
  rows of output check the two low-temperature equivalents in Section 12
  after scaling out their common exponential.
- resonator.py integrates the model in Section 10 and reproduces the
  last table in Section 11. It compares two time steps for each amplitude
  and restoring force. This test uses simulated velocity measurements.
- constraint.py checks the fixed-entropy formula and the numerical table
  in Sections 10 and 11. It independently solves the entropy equation at
  two nonzero drift speeds, estimates the zero of the cubic term, and
  supplies the plot coordinates. The last column of the printed table is
  the independent check. The density scale uses a separate steady-flow
  model. The linewidth estimate uses B. Fåk et al., Phys. Rev. Lett.
  109, 155305 (2012), https://arxiv.org/abs/1206.1498.

The neutron dispersion inputs are from H. Godfrin et al., Phys. Rev. B 103,
104516 (2021), https://arxiv.org/abs/2012.09067. The sound tables are from
R. J. Donnelly and C. F. Barenghi, J. Phys. Chem. Ref. Data 27, 1217 (1998).
Individual sources and table numbers are recorded in the scripts.

The numerical dispersion uses wave numbers in inverse angstroms and energies
in meV. The radial moments are in wave-number units. The thermal calculation
converts to SI. The sparse interpolation stops at 2.4 inverse angstroms.

The alternative in Section 11 is a constructed dispersion. Its predicted
differences from the reference curve are model outputs. Neither ballistic
conductance nor nonlinear current data for the real liquid enter these
calculations. Sections 8 and 12 discuss the regularity assumptions and
the role of interactions in interpreting an inverse calculation.
