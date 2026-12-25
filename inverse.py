"""Weighted moment inverse and a one-parameter family of alternatives.

Momenta in the script are wave numbers in inverse angstroms. The energy
unit is meV. Set hbar=1 for radial moments. All numerical tests are
floating point checks. This file does not use any thermodynamic observations.
"""
from curve import roots

def primitive(x,j):
    n = 2*j+3
    return (3*x)**(n/3)/n

def moments(q):
    a,b,c = q
    return tuple((a**n-b**n+c**n)/n for n in (3,5,7))

def bisect(func, y, lo, hi):
    assert func(lo) <= y <= func(hi)
    for _ in range(63):
        mid = (lo+hi)/2
        if func(mid) < y:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2

def upper(m,y,R):
    H = R**3/3-m
    def val(u):
        return primitive(u,1)+primitive(m+H,1)-primitive(u+H,1)
    return bisect(lambda u: -val(u), -y, 0.,m)

def fiber(m,y,R,u):
    def val(h):
        return primitive(u,1)+primitive(m+h,1)-primitive(u+h,1)
    H = R**3/3-m
    # Guard the right endpoint against one ulp in the outer bisection.
    if val(H)<y and val(H)>y-1e-12:
        h=H
    else:
        h=bisect(val,y,0.,H)
    return tuple((3*x)**(1/3) for x in (u,u+h,m+h))

def invert(m,y,z,R):
    # For strictly interior data only.
    limit=upper(m,y,R)
    u=bisect(lambda t: moments(fiber(m,y,R,t))[2],z,0.,limit)
    return fiber(m,y,R,u)

def sharp_ratio(a):
    """First inequality in Section 6 for N=3, R=1.

    In t=1-a+a*x choose the middle segment to carry half the mass
    and half the first moment for W(t)=(1+t)*sqrt(t)/2.
    The rescaled signed polynomial integral avoids subtractive loss.
    """
    import numpy as np
    nodes, weights = np.polynomial.legendre.leggauss(32)
    def t(x):
        return 1-a+a*x
    def quadrature(f, lo, hi):
        return (hi-lo)/2 * (weights @ f((lo+hi+(hi-lo)*nodes)/2))
    def omega(x):
        return np.sqrt(t(x))/2
    def W(x):
        return (1+t(x))*omega(x)
    def first(x):
        return x*W(x)
    def F(x):
        return quadrature(W,0,x)
    mass = F(1)
    def middle(u):
        return bisect(F,F(u)+mass/2,0.,1.)
    # For this short interval the two switches are near 1/4 and 3/4.
    u = bisect(lambda u: quadrature(first,u,middle(u)),
               quadrature(first,0.,1.)/2,.15,.35)
    v = middle(u)
    assert abs(quadrature(W,u,v)-mass/2) < 1.e-13
    assert abs(quadrature(first,u,v)-quadrature(first,0.,1.)/2) < 1.e-13
    def integrand(x):
        return np.abs((x-u)*(x-v))*omega(x)
    val = sum(quadrature(integrand,l,r) for l,r in [(0,u),(u,v),(v,1.)])
    return quadrature(omega,0.,1.)**3*(1+t(u))*(1+t(v))/(16*val)


def main():
    ratio=sharp_ratio(.01)
    print("Sharpness ratio, full bound, R=1, a=0.01",ratio)
    assert .9895<ratio<.9905
    R=2.4
    for level in (.8,.9,1.,1.1):
        for linear in (True,False):
            q=roots(level,linear)
            m,y,z=moments(q)
            inv=invert(m,y,z,R)
            err=max(abs(x-v) for x,v in zip(q,inv))
            assert err<1e-10
            print(level, 'chords' if linear else 'Hermite', 'M',tuple(round(v,9) for v in (m,y,z)),
                  'inverse',tuple(round(v,9) for v in inv),'error %.2g'%err)
    print('At 0.9 meV: different triples with identical M0,M1 (chords)')
    q=roots(.9,True)
    m,y,z=moments(q)
    umax=upper(m,y,R)
    print('u_max=',umax)
    for u in (0.,q[0]**3/3,.25,.5,umax):
        p=fiber(m,y,R,u)
        print('u=%.10g'%u, 'radii',tuple(round(x,8) for x in p),'M',tuple(round(v,8) for v in moments(p)))
    print('Sharp constant check, R=1, fixed M0 and M1')
    for h in (.2,.1,.05,.02,.01,.005):
        # sigma=+,-,+ on [lo,1] in t=p^2. Equal mass of middle half.
        lo=(1-h)**1.5/3
        hi=1/3
        step=(hi-lo)/2
        # Together, the two outside pieces match the middle in first moment.
        a=bisect(lambda v:2*(primitive(v+step,1)-primitive(v,1)),
                 primitive(hi,1)-primitive(lo,1),lo,hi-step)
        b=a+step
        d2=primitive(hi,2)-primitive(lo,2)-2*(primitive(b,2)-primitive(a,2))
        print(h,(hi-lo)**3/(4*d2))
if __name__ == '__main__':
    main()
