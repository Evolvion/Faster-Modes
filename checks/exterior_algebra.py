#!/usr/bin/env python3
"""Rational checks of Paper B's exterior calculation.

Independently contract the unreduced 7x7 symbol for spherical curvature
data with r=1. Use exact arithmetic at regular points, on both sides of
the angular threshold and at multiple horizon parameters. These are
diagnostics of the identities, not a proof of continuation or inequalities.
"""
from itertools import product
from realization import (D, F, G, PAIRS, SLOTS, det, double_dual, matrix,
                         principal, quadratic, require)


def spherical(T,U,V,W):
    R = {x:F(0) for x in SLOTS}
    for i,j,r in ((0,1,T),(0,2,U),(0,3,U),(1,2,V),(1,3,V),(2,3,W)):
        R[i,j,i,j] = R[j,i,j,i] = r
        R[i,j,j,i] = R[j,i,i,j] = -r
    return R, double_dual(R)


def symbol(lam,T,U,V,W,a,b,h,sigma,c=None):
    R,dual = spherical(T,U,V,W)
    N = matrix(4,lambda i,j:(-b,a,h,h)[i]*(i==j))
    inv = matrix(4,lambda i,j:F(i==j)/N[i][i])
    Delta = a*b*h*h
    require(-sum(R[x]*dual[x] for x in SLOTS) == -8*(W*T+2*U*V), "GB")
    for i,j in PAIRS:
        require(sum(dual[i,k,j,l]*N[k][l] for k,l in PAIRS) ==
                (sigma,sigma,-sigma,-sigma)[i]*(i==j), "metric slots")
    D0 = 1-16*lam**2*W*(3*b*W+2*sigma)/h**2
    Dt = 1-16*lam**2*W*(3*a*W-2*sigma)/h**2
    def Q(w,x,z):
        xi = -w,x,0,z
        J = matrix(4, lambda i,j: sum(dual[i,k,j,l]*xi[k]*xi[l] for k,l in PAIRS))
        require(J[2][2]==V*w*w+U*x*x+T*z*z, "oblique component")
        NV = matrix(4,lambda i,j:-4*lam*N[i][i]*J[i][j])
        q = quadratic(inv,xi)
        value = (-Delta*q*quadratic(G,xi)+2*sum(NV[i][j]*NV[j][i] for i,j in PAIRS)
                 -sum(NV[i][i] for i in D)**2)
        if w:
            require(4*det(principal(xi,N,dual,lam))==-Delta*w**8*q*value,
                    "7 by 7 determinant")
        return value
    require(Q(1,0,0)==-a*h*h*Dt and Q(0,1,0)==-b*h*h*D0, "kinetic signs")
    for w in (F(0),F(1),F(2),F(-2,3)):
        sq = w*w
        require(Q(w,1,0)==-a*h*h*(sq-b/a)*(Dt*sq-D0), "radial polynomial")
        for x,z in [(F(0),F(1)),(F(3,5),F(4,5)),(F(4,5),F(3,5))]:
            if not w:
                slots = [-b*(W*x*x+V*z*z),h*(U*x*x+T*z*z),U*(h*x*x+a*z*z)]
                require(Q(0,x,z)==-b*h*(h*x*x+a*z*z)
                        +16*lam**2*(2*sum(k*k for k in slots)-sum(slots)**2),
                        "oblique spatial eigenvalues")
            if c is not None:
                v = sq-x*x
                require(Q(w,x,z)==(c-2)*v*v+c*(3*c-1)*v*z*z+c*c*(2*c-3)*z**4,
                        "boosted horizon polynomial")
            elif w==1:
                Q(w,x,z)
    if c is not None:
        require(D0==Dt==2/c-1, "horizon kinetic denominator")
        require((Q(0,0,1)>0)==(108*lam**2>1), "angular threshold")
    elif U == 1-W:
        # Photon sphere. Compare the compact angular expression in Paper A
        # with the original 7 by 7 time-gauge matrix at exact rational speeds.
        require(b==h,"sphere coefficients")
        z,j = a/b,3*U-1
        for v in (F(1,2),F(1),F(9,8),F(5,4),F(2)):
            w = v*v
            x = U+W*w
            factor = z*(1+3*x*x)-2*j*(w-1)*x
            require(Q(v,0,1)==b**3*z*(-(w-1)**2+16*lam**2*factor/b),
                    "angular splitting at a photon sphere")


def exterior(s,y,lam,do_symbol,mu=F(0),sphere_z=None):
    d,W,sig = 4*lam*y,1-s,s*y*y/4
    h = 1+d*s
    D = 2*h-d*W
    U = (W+sig)/D
    b = 1+d*U
    D0 = 1-16*lam**2*W*(3*b*W+2*sig)/h**2
    a = (1-d*(2*s+U)+d*d*s*(2*(h-b)*W-sig)/(4*h*h)-16*mu*sig)/D0
    V = (sig-a*W)/(2*h)
    T = (b*V-a*U-sig)/h
    B = -8*(W*T+2*U*V)
    dy = (lam*B-(s+U-V)*y)/s
    dd = 4*lam*(dy-2*y)-4*mu*y*y
    dsig = -V*y*y/2+s*y*dy/2
    dD = (2*s-W)*dd-6*d*V
    dU = (2*V+dsig-U*dD)/D
    L,e = y-24*lam*U,b-a
    dL = dy-24*lam*(dU-2*U)+24*mu*y*U
    require(a==1-4*lam*s*(y-dy)-d*V-16*mu*sig, "a from Hessian")
    require(T==dU-U+U*(U+V)/s, "differentiated curvature")
    require(e==2*d*(s+U)-4*lam*lam*B+16*mu*sig, "radial difference")
    require(2*h*(U+V)==2*sig+e*W, "U+V")
    require(B==-48*U*V+8*sig*(U+V+W)/h, "GB in comparison proof")
    require(s*dL==-(s+U-V)*L+8*lam*(sig*(U+V+W)/h-3*s*T)+24*s*mu*y*U,
            "L evolution")
    require(D0*e==2*d*s+8*lam*U*L+32*lam**2*sig*((3*b-h)*W+2*sig)/h**2+16*mu*sig,
            "gap comparison")
    require(dy/y==1+y*y/(4*h)-D*e/(2*h*d*s)+mu*y/lam, "slope equation")
    require(2*h*h*(V+T+a*(U+V)/(2*h))==(b-h)*sig-a*(h+2*b-e/2)*W,
            "all-angle inequality")
    if do_symbol:
        symbol(lam,T,U,V,W,a,b,h,sig)
    if sphere_z is not None:
        require(U==s and a==sphere_z*b,"reconstructed radial ratio")


def photon_symbols():
    """Choose local data using the scalar jet relation in Theorem 16."""
    for s,y,z in [(F(339,1000),F(113,250),F(941,1000)),
                  (F(17,50),F(1,2),F(47,50)),(F(7,20),F(4,5),F(9,10))]:
        j = 3*s-1
        m = s*y*y/(4*j)
        lam = (m-1)/(4*s*y)
        delta = 1-1/m
        C = ((1+3*s)*(1-s)*z-j*j)/(4*s*j)
        mu = (1-z-4*delta+C*delta**2)/(16*j)
        require(lam**2/m==delta**2/(64*s*j),"mixing coefficient")
        exterior(s,y,lam,True,mu,z)
    print("  Photon spheres: mixed polynomial agrees with 15 direct determinants.")


def barriers():
    # The quartic equality after clearing denominators has degree <= 5.
    for i in range(1,10):
        s = F(i,10)
        W = 1-s
        Z = 1+4*s-3*s*s
        p = 4-19*s+38*s*s-22*s**3+3*s**4
        require(1-2*W*s-W*(1+s/2)/Z-s*W**2/2==s*p/(2*Z), "a bound")
        z = s/W
        require((1+z)**4*p==4-3*z+5*z**2+13*z**3+4*z**4, "positive quartic")
        require(1-s*W-(1+s/2)**2/(1+3*s)==s*(1-9*s/4+3*s*s)/(1+3*s),
                "upper barrier")
        require(1-4*(1-s/4)/(4+6*s)==7*s/(4+6*s), "threshold barrier")
    for s in (F(0),F(1),F(25,86)):
        require(1-(1-s)*(F(1,2)+43*s/36)>F(3,8), "quadratic minimum")


def main():
    barriers()
    photon_symbols()
    for i,j,k in product(range(1,7),range(1,6),range(1,5)):
        exterior(F(i,8),F(j,3),F(k,50),j==1 and k==3)
        exterior(F(i,8),F(j,3),F(k,50),j==1 and k==3,mu=F(k,50))
    # Choose u=gamma*c rational. Then c=1+24u^2 on the lower branch.
    for i in (1,5,10,14,15,16,18,19,20):
        u = F(i,100)
        c = 1+24*u*u
        lam = u/c
        symbol(lam,-c*c,c/2,-c/2,F(1),c,c,F(1),F(0),c)
    print("  Exterior: 240 rational data sets, 12 exterior and 9 horizon symbol tests passed.")


if __name__ == "__main__":
    main()
