"""Approximate second sound using rounded thermodynamic tables at SVP.

Numerical cross-check of the weak thermal expansion approximation,
equations (5)-(7) of Hu, Yao and Liu, AAPPS Bull. 32 (2022), 26.
Columns T [K], S_m and C_V,m [J/(mol K)], rho and rho_n [g/cm^3],
then reference u_2 [m/s]. Columns 2-5 from Godfrin et al., Phys. Rev.
B 103 (2021), 104516, Tables VII, VIII (thermodynamic quantities computed
from the dispersion, total densities from the reference compilation).
The last column comes from Donnelly and Barenghi, J. Phys. Chem. Ref.
Data 27 (1998), 1217-1274, Table 4.3. See https://pages.uoregon.edu/rjd/vapor5.htm.
These are recommended values, not individual raw resonance observations.
"""
from math import sqrt

MOLAR_MASS = 0.00400260325  # kg/mol
DATA = [(0.60, .005736, .01837, .14514, 5.939e-6, 83.85),
        (0.80, .01774, .08812, .14513, 1.316e-4, 29.28),
        (1.00, .06397, .4018, .14512, .001002, 18.93),
        (1.20, .2022, 1.256, .14512, .003945, 18.51)]


if __name__ == "__main__":
    print("T [K]  estimate [m/s]  recommended [m/s]  relative difference [%]")
    for T, S, C, rho, rn, ref in DATA:
        u = sqrt((rho/rn-1)*T*S**2/(MOLAR_MASS*C))
        print("%.2f     %7.3f       %7.2f            %+.3f" %
              (T, u, ref, 100*(u/ref-1)))
