"""Sections 11 and 12. Two spectra with the same M0,M1. Python 3 and NumPy.

Compare changes in thermal conductance and cubic response. The wave
number is in inverse angstroms. The energy variable e is in meV.
Convert to SI only in the forward quadratures. No fitted corrections.
"""
import numpy as np
from curve import K,E,H,M,D,roots,energy
from thermal import integrate,KB,MEV,HBAR,RHO
from inverse import moments, fiber

LO, HI = 0.8, 1.1
SCALE = 0.003
TEMPS = (0.6,0.8,1.0,1.2)


def slope(i,t):
    b = 3*D[i]-2*M[i]-M[i+1]
    c = M[i]+M[i+1]-2*D[i]
    return M[i]+t*(2*b+3*c*t)


def branches(e):
    q = roots(e)
    x,y,z = [k**3/3 for k in q]
    u = SCALE*np.sin(np.pi*(e-LO)/(HI-LO))**2
    m,a,b = moments(q)
    alt = fiber(m,a,K[-1],x+u)
    m1,a1,b1 = moments(alt)
    assert max(abs(m1-m),abs(a1-a)) < 3e-14
    assert 0 < alt[0] < alt[1] < alt[2] < K[-1]
    assert -1e-12 < alt[2]**3/3-z < 0.014
    return q,alt,b1-b,sum((s-r)*(s+r) for r,s in zip(q,alt))


def bounds():
    for i0,i1,mn,mx in [(1,7,.45,1.65),(10,15,.52,.92),(17,21,.47,1.62)]:
        for i in range(i0,i1):
            b = 3*D[i]-2*M[i]-M[i+1]
            c = M[i]+M[i+1]-2*D[i]
            pts = [0.,1.]
            if c and 0 < -b/(3*c) < 1:
                pts.append(-b/(3*c))
            for t in pts:
                assert mn < abs(slope(i,t)) < mx
    for level in (LO,HI):
        p,q,r=roots(level)
        assert .49 < p < .8 and 1.4 < q < 1.79 and 2.04 < r < 2.26
    gap = 2.04**2 - (1.79**3+3*.017)**(2/3)
    cost = 1.79**2*SCALE
    assert gap > .93 and gap*.014 > cost
    up = SCALE*np.pi/(HI-LO)
    xp, yp, zp = .8**2/.45, 1.79**2/.52, 2.26**2/.47
    vp = (2/.49*SCALE*xp+2/1.4*.017*yp+2/2.04*.014*zp+3.26*up)/gap
    assert vp < .46 and up < .49**2/1.65 and up+vp < 1.4**2/.92 and vp < 2.04**2/1.62
    print('gap lower bound, |u prime| and |v prime| upper bounds',gap,up,vp)


def quadrature(order):
    r,w = np.polynomial.legendre.leggauss(order)
    out = np.zeros((len(TEMPS),4))
    # G by integration over k on the original piecewise cubic.
    t=(r+1)/2
    for i,h in enumerate(H):
        k=K[i]+t*h
        e=np.array([energy(a) for a in k])
        area=w*h/2*abs(slope(i,t))*k*k
        for j,T in enumerate(TEMPS):
            x=e*MEV/(KB*T)
            f=1/np.expm1(x)
            contrib=(x*x*f*(1+f)) @ area
            out[j,0]+=contrib
            if i>=8:
                out[j,1]+=contrib
    # Difference integrals over energy, split at every interior knot.
    levels=sorted({LO, HI}|{a for a in E if LO<a<HI})
    for left,right in zip(levels,levels[1:]):
        e=left+(right-left)*t
        dm,db=np.array([branches(a)[2:] for a in e]).T
        for j,T in enumerate(TEMPS):
            x=e*MEV/(KB*T)
            f=1/np.expm1(x)
            g=f*(1+f)
            out[j,2]+=w @ (x*x*g*db)*(right-left)/2
            # Fourth energy derivative of the Bose function.
            out[j,3]+=w @ (g*(1+2*f)*(1+12*g)*dm)*(right-left)/2/(KB*T)**4
    out[:,:3]*=KB*MEV*1e20/(8*np.pi**2*HBAR)
    out[:,3]*=MEV*(HBAR*1e10)**7/(60*np.pi**2*HBAR**3)
    return out


def activation(beta):
    """Section 12. Ratios to both low-temperature equivalents.

    Work throughout in meV and inverse angstroms. The absolute SI constants
    cancel in the ratios. Removing exp(-beta*LO) before integrating avoids
    underflow. The integration variable is s = beta * (e-LO).
    """
    x,y,z = roots(LO)
    dv = (y*y-x*x)/(z*z-y*y)
    lead = SCALE*(np.pi/(HI-LO))**2
    b = 2*lead*(1/x+(1+dv)/y+dv/z)
    c = lead*(y*y-x*x)*(z*z-x*x)
    s,w = np.polynomial.laguerre.laggauss(40)
    e = LO+s/beta
    assert e[-1] < HI
    dm,db = np.array([branches(a)[2:] for a in e]).T
    denom = -np.expm1(-beta*e)
    n = np.exp(-beta*e)/denom
    g = beta**2*(w @ ((e/LO)**2*db/denom**2))/(2*b)
    chi = beta**2*(w @ (dm*(1+2*n)*(1+12*n*(1+n))/denom**2))/(2*c)
    return g,chi


if __name__=='__main__':
    print("Section 12. beta [1/meV], G and chi3 differences divided by leading terms")
    for beta in (1000., 10000., 100000.):
        g_ratio,c_ratio = activation(beta)
        print(beta, g_ratio, c_ratio)
    assert max(abs(1-g_ratio),abs(1-c_ratio)) < 0.001
    bounds()
    for e in (.85,.9,.95,1.,1.05):
        k,a,m,b=branches(e)
        print(e,'original',tuple(map(float,k)),'alternative',tuple(map(float,a)),'M2 and B differences',m,b)
    tab=quadrature(48)
    change=np.max(abs(quadrature(24)/tab-1))
    print('Max relative change 24/48',change)
    assert change < 1e-9
    print('T  G[W/m^2/K]  high_k[%]  deltaG  deltaChi3  relative gaps[ppm] G,chi3  deltaChi3*(1m/s)^2/rho_s')
    for T,(g,high,dg,dc) in zip(TEMPS,tab):
        _,rn,d4,_=integrate(T,64)[:,0]
        chi=d4/6
        print(T,*(f'{a:.9g}' for a in (g,100*high/g,dg,dc,1e6*dg/g,1e6*dc/chi,dc/(RHO-rn))))
    print('Coordinates for the branch displacement plot, k changes x 1000')
    Q=np.array([np.subtract(*branches(e)[1::-1])*1000 for e in np.linspace(LO,HI,61)])
    for col in Q.T:
        print(' '.join(f'({e:.3f},{v:.6f})' for e,v in zip(np.linspace(LO,HI,61),col)))
