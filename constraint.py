"""Sections 7, 10 and 11. Two thermal constraints on the same liquid.

Use SI. Integrate in k and direction, solve for T at fixed entropy per
volume and independently evaluate the analytic cubic coefficient. The
density column is a steady-flow scale, with no density fit to the data.
"""
import numpy as np
from curve import K, energy
from thermal import KB, HBAR, MEV, C, RHO, phonons, integrate


def grid(order):
    x, w = np.polynomial.legendre.leggauss(order)
    a, b = np.array(K[:-1])[:, None], np.array(K[1:])[:, None]
    k = (a + (b-a)*(x+1)/2).ravel()
    weight = ((b-a)*w/2).ravel()
    p = HBAR*k*1e10
    e = MEV*np.array([energy(t) for t in k])
    dnu = 1e30*weight*k**2/(2*np.pi**2)
    return p, e, dnu


def values(nodes, T):
    p, e, dnu = nodes
    beta = 1/(KB*T)
    x = beta*e
    f = 1/np.expm1(x)
    g = f*(1+f)
    cv = KB*(x*x*g @ dnu)
    rn = beta/3*(p**2*g @ dnu)
    dr = beta/(3*T)*(p**2*g*(x*(1+2*f)-1) @ dnu)
    chi = beta**3/30*(p**4*g*(1+6*g) @ dnu)
    iso = chi-T*dr**2/(2*cv)
    assert -2*chi/3 < iso < chi
    return cv, rn, dr, chi, iso


def finite_drift(nodes, T0, w):
    p, e, dnu = nodes
    cosines, weights = np.polynomial.legendre.leggauss(16)
    q = np.outer(cosines, p)
    dm = np.outer(weights/2, dnu)
    def state(T, speed):
        x = (e-speed*q)/(KB*T)
        f = 1/np.expm1(x)
        s = KB*np.sum(dm*(x*f-np.log(-np.expm1(-x))))
        ds = KB/T*np.sum(dm*x*x*f*(1+f))
        return s, ds, np.sum(dm*q*f)
    target = state(T0, 0.)[0]
    T = T0
    for _ in range(10):
        s, ds, j = state(T, w)
        if abs(s-target) <= 2e-15*target:
            return j/w
        T -= (s-target)/ds
    raise ArithmeticError('Entropy constraint did not converge')


def root(nodes, left, right):
    assert values(nodes,left)[-1] > 0 > values(nodes,right)[-1]
    for _ in range(48):
        t = (left+right)/2
        if values(nodes,t)[-1] > 0:
            left=t
        else:
            right=t
    return (left+right)/2


if __name__ == '__main__':
    lo, hi = grid(32), grid(64)
    print('T  chi3  chi3S  ratio  rho/(2 c^2 chi3)  finite-drift check')
    for T in (0.6, 0.8, 1., 1.2):
        cv, rn, dr, chi, iso = values(hi, T)
        assert np.allclose(values(lo,T),values(hi,T),rtol=1.e-10,atol=0.)
        assert np.allclose((cv,rn,chi),integrate(T,64)[:3,0]/[1,1,6],rtol=1.e-11,atol=0.)
        # Cancel the quadratic error in [j0(w)/w - rho_n]/w^2.
        a, b = [(finite_drift(hi,T,w)-rn)/w**2 for w in (.25, .5)]
        check = (4*a-b)/3
        assert abs(check-iso) < 1.e-6*chi
        print(T,*(f'{v:.10g}' for v in (chi,iso,iso/chi,RHO/(2*C**2*chi),check)))
        if T == 1.:
            print('1 K, V=1 m/s, H/V for a linear spring',-chi/(32*(RHO-rn)),-iso/(32*(RHO-rn)))
    print('Zero bracketed by 0.8 and 1 K, orders 32 and 64',root(lo,.8,1.),root(hi,.8,1.))
    print('Heat capacity at 0.6 K, molar reference over acoustic',
          .01837*RHO/.00400260325/phonons(.6)[0])
    # Linewidth convention and parameters in Fak et al. PRL 109 (2012).
    width = 49.6*1.0603*np.exp(-8.622)*KB
    v = np.sqrt(KB/(.144*6.64648e-27))
    print('Width/kB, thermal velocity, length in micrometers',width/KB,v,1.e6*v*HBAR/width)
    print('Coordinates for the entropy plot')
    print(' '.join(f'({t:.3f},{values(hi,t)[-1]/values(hi,t)[-2]:.7f})'
                   for t in np.linspace(.20,1.20,101)))
