#!/usr/bin/env python3
"""Exact tests for the zero-gradient bound and the timelike open-set example.

The timelike model has axial symmetry and is invariant under a half-turn
about either transverse axis. For fixed speed the quartic on the unit sky
is a polynomial of degree at most two in the squared axial component.
Rational Bernstein coefficients certify its sign on the entire interval.
"""
from fractions import Fraction as F

from realization import (D, G, PAIRS, SLOTS, det, double_dual, epsilon, inertia,
                         matrix, metric_product, principal, quadratic, require)
from converse import ricci, trace

ALPHA = F(1,4)
AXIS = (0,1,1,-2)


def curvature(electric, spatial, magnetic):
    """Prescribe the independent (0i,0j), (ij,kl) and (0i,jk) blocks."""
    def value(i,j,k,l):
        if i == j or k == l:
            return F(0)
        if i > j:
            return -value(j,i,k,l)
        if k > l:
            return -value(i,j,l,k)
        if i > k:
            return value(k,l,i,j)
        if i == 0:
            if k == 0:
                return electric[j]*(j == l)
            return magnetic*epsilon((0,k,l,j))*AXIS[j]
        return spatial(i,j,k,l)

    r = {slot:value(*slot) for slot in SLOTS}
    require(all(r[i,j,k,l] == r[k,l,i,j] and
                r[i,j,k,l]+r[i,k,l,j]+r[i,l,j,k] == 0 for i,j,k,l in SLOTS),
            "pair symmetry and Bianchi identity")
    return r


def checked_quartic(r, a, h, m, expected_gb):
    n = matrix(4, lambda i,j: G[i][j]*(h if i else a))
    dual = double_dual(r)
    ric = ricci(r)
    gb = (sum((-1)**slot.count(0)*r[slot]**2 for slot in SLOTS)
          - 4*sum(G[i][i]*G[j][j]*ric[i][j]**2 for i,j in PAIRS) + trace(ric)**2)
    require(gb == expected_gb and (4-a-3*h)/(4*ALPHA)+ALPHA*gb == 0, "scalar equation")
    require(r[0,1,2,3] != 0, "nonzero magnetic Weyl component")
    for i,j in PAIRS:
        src = sum(dual[i,k,j,l]*n[k][l] for k,l in PAIRS)
        require(src == m*m*(i==j)/4, "metric equation")
    require(inertia(principal((-1,0,0,0),n,dual,ALPHA)) == (6,1,0), "kinetic inertia")

    def quartic(xi):
        q = -F(xi[0]**2)/a + sum(F(t*t) for t in xi[1:])/h
        nv = matrix(4, lambda i,j: -4*ALPHA*n[i][i]*
                    sum(dual[i,k,j,l]*xi[k]*xi[l] for k,l in PAIRS))
        value = (-a*h**3*q*quadratic(G,xi) +
                 2*sum(nv[i][j]*nv[j][i] for i,j in PAIRS) -
                 sum(nv[i][i] for i in D)**2)
        direct = det(principal(xi,n,dual,ALPHA))
        require(direct == -a*h**3*xi[0]**8*q*value/4, "direct temporal determinant")
        return value
    return quartic


def zero_gradient():
    for t in (F(1,48), -F(1,48)):
        electric = [t*x for x in AXIS]
        def spatial(i,j,k,l):
            return -sum(electric[u]*epsilon((0,i,j,u))*epsilon((0,k,l,u))
                        for u in range(1,4))
        r = curvature(electric,spatial,t)
        require(not any(map(any,ricci(r))), "Ricci flatness at zero gradient")
        quartic = checked_quartic(r,F(1),F(1),F(0),F(0))
        mu = 192*ALPHA**2*t*t
        # A total degree-four polynomial in three affine variables has 35 terms.
        count = 0
        for x in range(5):
            for y in range(5-x):
                for z in range(5-x-y):
                    s,rho = z*z-1,x*x+y*y
                    target = -(1-mu)*(s+rho)**2 - 6*mu*s*rho
                    require(quartic((-1,x,y,z)) == target, "pair quartic")
                    count += 1
        require(count == 35, "degree-four interpolation grid")
    print("Zero gradient: two signed examples and 70 quartic interpolation nodes.")


def timelike_gradient():
    h,m = F(101,100),F(1,10)
    w = m*m/(12*h)
    for delta in (F(1,100000),-F(1,100000)):
        a = (4-3*h-144*ALPHA**2*w**2-192*ALPHA**2*delta**2)/(1+48*ALPHA**2*w**2/h)
        t = (3*h+a)*w/(2*h)
        r = curvature([t]*4, lambda *slot:w*metric_product(G,*slot),delta)
        quartic = checked_quartic(r,a,h,m,-24*t*w-48*delta**2)
        vstar = F(99,100)
        require(0 < a/h < vstar**2 < 1, "pure speed")
        for v,sgn in ((-1,-1),(-vstar,1),(0,-1),(vstar,1),(1,-1)):
            def value(x,z):
                return sgn*quartic((-v,x,0,z))
            # Recover the three quadratic Bernstein coefficients in u = z^2.
            c0,c2 = value(1,0),value(0,1)
            u = F(9,25)
            c1 = (value(F(4,5),F(3,5))-(1-u)**2*c0-u**2*c2)/(2*u*(1-u))
            require(min(c0,c1,c2)>0, "strict all-sky quartic sign")
            u = F(144,169)
            require(value(F(5,13),F(12,13)) == (1-u)**2*c0+2*u*(1-u)*c1+u**2*c2,
                    "Bernstein evaluation")
    print("Timelike gradient: 10 strict quartic signs on the full sphere, both magnetic signs.")


if __name__ == "__main__":
    zero_gradient()
    timelike_gradient()
