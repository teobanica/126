"""Section 11. Free oscillations with cubic current and restoring force.

Use dimensionless velocities with alpha=1, eta=-1, 0, 1 or 2. Integrate
a quarter period by RK4 and use symmetry for the Fourier coefficients.
The readout is the velocity, with time zero at its positive maximum.
"""
from math import cos, pi


def orbit(A, eta, length, steps):
    v,z=A,0.
    h=length/steps
    def rhs(v,z):
        return -z*(1+eta*z*z),v*(1-v*v)
    path=[v]
    for _ in range(steps):
        a,b=rhs(v,z)
        c,d=rhs(v+h*a/2,z+h*b/2)
        e,f=rhs(v+h*c/2,z+h*d/2)
        g,j=rhs(v+h*e,z+h*f)
        v+=h*(a+2*c+2*e+g)/6
        z+=h*(b+2*d+2*f+j)/6
        path.append(v)
    return path


def test(A,eta,steps):
    lo,hi=1.3,1.9
    assert orbit(A,eta,lo,steps)[-1]>0>orbit(A,eta,hi,steps)[-1]
    for _ in range(48):
        t=(lo+hi)/2
        if orbit(A,eta,t,steps)[-1]>0:
            lo=t
        else:
            hi=t
    omega=pi/(2*t)
    v=orbit(A,eta,t,steps)
    def fourier(n):
        return (v[0]+2*sum(v[k]*cos(n*pi*k/(2*steps))
                         for k in range(1,steps)))/steps
    V,H=fourier(1),fourier(3)
    d,h=(omega-1)/V**2,H/V**3
    return V,d,h,-2*d-8*h


if __name__=="__main__":
    print('eta peak V d h alpha_est')
    delta=0.
    for eta in (-1.,0.,1.,2.):
        for A in (.2,.1,.05,.025):
            row=test(A,eta,512)
            diff=max(abs(a-b) for a,b in zip(row,test(A,eta,256)))
            delta=max(delta,diff)
            print(eta,A,*(f'{x:.10g}' for x in row))
            assert abs(row[-1]-1)<8*A*A
    print('Maximum absolute change from 256 to 512 steps',delta)
    assert delta<1e-7
