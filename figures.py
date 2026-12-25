"""Generate the numerical TikZ paths embedded in the manuscript."""
from curve import KNOTS, energy, roots
from inverse import moments, upper, fiber

def path(label, points):
    print('%',label)
    print(' '.join('(%.6f,%.6f)'%p for p in points))

if __name__=="__main__":
    path('dispersion',[(i/100,energy(i/100)) for i in range(241)])
    path('knots',KNOTS)
    m,y,z=moments(roots(.9,True))
    U=upper(m,y,2.4)
    path('fiber',[(U*i/100,moments(fiber(m,y,2.4,U*i/100))[2]) for i in range(101)])
    # Selected recommended values at saturated vapor pressure.
    # Donnelly and Barenghi, J Phys Chem Ref Data 27, 1217 (1998)
    # https://pages.uoregon.edu/rjd/vapor4.htm and vapor5.htm
    T=[.6,.65,.7,.75,.8,.85,.9,.95,1,1.05,1.1,1.2,1.3,1.4,1.5,1.6,1.65,1.7,1.8,1.9,2,2.05,2.1,2.15]
    U1=[238.3,238.3,238.2,238.2,238.1,238.1,238,237.9,237.8,237.7,237.6,237.3,236.9,236.3,235.5,234.5,233.8,233.1,231.3,229,226.2,224.4,222.3,219.7]
    U2=[83.85,62.73,47.07,36.35,29.28,24.61,21.66,19.90,18.93,18.49,18.35,18.51,19.,19.56,20.03,20.33,20.37,20.33,19.90,18.83,16.78,15.11,12.69,8.492]
    path('first', zip(T,U1))
    path('second', zip(T,U2))

    # Section 1. Table entries in ms and Hz for a one-metre tube.
    print('% T, first and second arrival, first and second resonance spacing')
    for t, u, v in zip(T, U1, U2):
        if t in (.6, 1., 1.7, 2.15):
            print('%.2f & %.2f & %.2f & %.2f & %.3f' %
                  (t, 1000/u, 1000/v, u/2, v/2))

    # Section 9. Separate paths at the turns retain the one-sided limits.
    # B/hbar^2 and (3*M0)^(2/3)/hbar^2 agree in the single-root regions.
    from math import cos, pi

    def exterior(level, low, high):
        """One root on a specified increasing branch."""
        for _ in range(55):
            mid = (low+high)/2
            if energy(mid) < level:
                low = mid
            else:
                high = mid
        return (low+high)/2

    km, top = KNOTS[8]
    kr, gap = KNOTS[16]
    end = KNOTS[-1][0]
    left = exterior(gap, 0., km)
    right = exterior(top, kr, end)
    a, b = .50, 1.28
    path('one below', [(e, exterior(e, 0., km)**2)
                       for e in [a+(gap-a)*i/36 for i in range(37)]])
    intervals = [(gap, (left, kr, kr))]
    for i in range(1, 120):
        e = gap + (top-gap)*(1-cos(pi*i/120))/2
        intervals.append((e, roots(e)))
    intervals.append((top, (km, km, right)))
    path('flux', [(e, x*x+y*y+z*z) for e, (x, y, z) in intervals])
    path('volume', [(e, (x**3-y**3+z**3)**(2/3))
                    for e, (x, y, z) in intervals])
    path('one above', [(e, exterior(e, kr, end)**2)
                       for e in [top+(b-top)*i/22 for i in range(23)]])
    print('% Flux limits at the roton and maxon in inverse angstroms squared')
    print(left**2, left**2+2*kr**2, right**2+2*km**2, right**2)
