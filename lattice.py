"""Finite Mobius sums for data simulated from curve.py, never experimental data.

Use k in inverse angstrom, E in meV, and unit prefactors A,k_B,hbar in
the scaled equations. beta is in inverse meV (T0 = 1 kelvin).
Outputs normalized relative errors for H0,H1,H2 at beta. This script
does not invert a Laplace transform from rounded laboratory data.
"""
import numpy as np
from curve import energy, K

def mobius(N):
    mu = [0,1]+[0]*(N-1)
    for k in range(1,N+1):
        for l in range(2*k,N+1,k):
            mu[l] -= mu[k]
    return mu

def sample(nq):
    z,w = np.polynomial.legendre.leggauss(nq)
    p = np.concatenate([(b+a+(b-a)*z)/2 for a,b in zip(K,K[1:])])
    weight = np.concatenate([(b-a)*w/2 for a,b in zip(K,K[1:])])
    e = np.array([energy(t) for t in p])
    beta=1.602176634e-22/1.380649e-23
    moments=weight*np.array([e**2*p**2,p**4,p**6])
    ref=moments@np.exp(-beta*e)
    acc=np.zeros(3)
    output=[]
    for r,mu in enumerate(mobius(256)):
        if not mu: continue
        x=r*beta*e
        f=np.exp(-x)/(-np.expm1(-x))**2
        # The three scaled signals at temperature 1/r kelvin.
        C=(r*beta)**2*(moments[0]@f)
        rn=r*beta*(moments[1]@f)/3
        chi=(r*beta)**3*(moments[2]@(f*(1+6*f)))/30
        acc+=mu*np.array([C/(r*beta**2),3*rn/beta,30*chi/beta**3])
        output.append((r,acc.copy()))
    out=[]
    for N in [1,4,16,64,256]:
        val=[v for r,v in output if r<=N][-1]
        out.append(np.abs(val/ref-1))
    return np.array(out)

if __name__=='__main__':
    a,b=sample(96),sample(160)
    print('Difference between orders 96 and 160', np.max(np.abs(a-b)))
    assert np.max(np.abs(a-b))<1e-10
    for N,row in zip([1,4,16,64,256],b): print(N,*('%.5g'%x for x in row))
    for e in (.7418,.9,1.191):
        print('energy, x, 1/x',e,np.exp(-e/.08617333262),np.exp(e/.08617333262))
    # Fourth energy derivative of the Bose factor, up to beta^4.
    def kernel(e,T):
        u=1/np.expm1(e/(.08617333262*T))
        return u*(1+u)*(1+2*u)*(1+12*u*(1+u))
    for T in (1.,.6):
        print('T, fourth derivative ratio (0.8 / 1.1 meV)',T,kernel(.8,T)/kernel(1.1,T))
