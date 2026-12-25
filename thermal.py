"""Frozen one-branch 4He guide. Run 'python thermal.py' next to curve.py.

All calculations use SI units after conversion. The cutoff is k=2.4 A^-1.
rho=145.14 kg/m^3 is the T=0 SVP density in Godfrin et al., Phys. Rev. B
103, 104516 (2021), Table VIII. This is a fixed-density calculation.
D4 = d^3 j/dw^3 at zero drift, so j = rho_n*w + (D4/6)*w^3 + O(w^5).
C_V and S are densities. Second sound neglects thermal expansion.
"""
import numpy as np
from curve import energy, K

KB = 1.380649e-23
HBAR = 6.62607015e-34/(2*np.pi)
MEV = 1.602176634e-22
C, RHO, W = 238.3, 145.14, 1.0   # m/s, kg/m^3, m/s
SPLIT = 1.103                     # inverse angstroms


def integrate(T, order, acoustic=False):
    """Rows: C_V/volume, rho_n, D4, S/volume. Columns: total, k>=SPLIT."""
    x, weights = np.polynomial.legendre.leggauss(order)
    out = np.zeros((4, 2))
    beta = 1/(KB*T)
    for a, b in zip(K, K[1:]):
        t = (1+x)/2
        if a == 0:  # Smooth the integrable entropy endpoint k^2 log k.
            k, dk = b*t*t, b*t*weights
        else:
            k, dk = a+(b-a)*t, (b-a)*weights/2
        q = k*1e10
        p = HBAR*q
        dnu = q*q*dk*1e10/(2*np.pi**2)
        E = C*p if acoustic else MEV*np.array([energy(t) for t in k])
        z = beta*E
        n = 1/np.expm1(z)
        f = n*(1+n)
        vals = np.array([KB*z*z*f, beta*p**2*f/3,
                         beta**3*p**4*f*(1+6*f)/5,
                         KB*(z*n-np.log(-np.expm1(-z)))]) @ dnu
        out[:, 0] += vals
        if a >= SPLIT:
            out[:, 1] += vals
    return out


def phonons(T):
    """Exact unbounded acoustic gas, E=c*p, one polarization."""
    pressure = np.pi**2*(KB*T)**4/(90*HBAR**3*C**3)
    return pressure*np.array([12/T, 4/C**2, 72/C**4, 4/T])


if __name__ == '__main__':
    if SPLIT not in K or K[-1] != 2.4:
        raise ValueError('Check wave-number intervals in curve.py.')
    print('T[K]  C_V[J/(m^3 K)]  rho_n/rho  D4[kg s^2/m^5]  D4/6  '
          'S[J/(m^3 K)]  c2[m/s]  guide/phonon(C,rho_n,D4,S)  '
          'high-k fractions(C,rho_n,D4,S)  D4*w^2/(6*rho_n)')
    err = check = 0.
    for T in (0.6, 0.8, 1., 1.2):
        data = integrate(T, 64)
        err = max(err, np.max(abs(integrate(T, 32)/data-1)))
        ref = phonons(T)
        check = max(check, np.max(abs(integrate(T, 64, True)[:, 0]/ref-1)))
        full, high = data.T
        cv, rn, d4, s = full
        c2 = np.sqrt((RHO-rn)/rn*T*s*s/(RHO*cv))
        row = (cv, rn/RHO, d4, d4/6, s, c2, *(full/ref), *(high/full), d4*W**2/(6*rn))
        print(f'{T:.1f}', *(f'{x:.9g}' for x in row))
    print(f'Max relative 32/64 change: {err:.3g}')
    print(f'Max relative acoustic check, cutoff vs infinite: {check:.3g}')
    if err > 1e-10 or check > 1e-7:
        raise ArithmeticError('Check quadrature, cutoff or SI conversion.')
