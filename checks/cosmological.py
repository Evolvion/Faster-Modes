#!/usr/bin/env python3
"""Exact check of four exceptional normals at zero gradient with Lambda."""
from itertools import product
from realization import (D, F, G, PAIRS, SLOTS, det, double_dual, inertia, matrix,
                         principal, quadratic, require)


def data():
    H = {x:F(0) for x in SLOTS}
    for i,j,k,l,v in [(0,1,0,1,-16), (0,2,0,2,2), (0,3,0,3,2),
                      (1,2,1,2,18), (1,3,1,3,18), (2,3,2,3,-9),
                      (0,2,1,3,6), (0,3,1,2,6)]:
        for a,b,p in ((i,j,1),(j,i,-1)):
            for c,d,q in ((k,l,1),(l,k,-1)):
                H[a,b,c,d] = H[c,d,a,b] = F(v*p*q)
    return H


def main():
    H = data()
    R = double_dual(H)
    require(double_dual(R)==H, "dual inverse")
    require(all(R[a,b,c,d]+R[a,c,d,b]+R[a,d,b,c]==0 for a,b,c,d in SLOTS),
            "first Bianchi")
    require(R[0,2,1,3] != 0, "nonzero Weyl")
    GB = -sum(R[x]*H[x] for x in SLOTS)
    require(GB == -2304, "Gauss-Bonnet density")
    delta = F(1,10)
    t = (4-delta**2)/90
    coupling = F(1)
    cosm = 15*t*delta/(2*coupling)
    factor = -delta/(96*coupling)
    N = matrix(4,lambda i,j: t*[-9,49,16,16][i]*(i==j))
    inv = matrix(4,lambda i,j: F(i==j)/N[i][i])
    dual = {x:y*factor for x,y in H.items()}
    for i,j in PAIRS:
        require(sum(dual[i,k,j,l]*N[k][l] for k,l in PAIRS)==-cosm*G[i][j],
                "metric equation")
    require((4-sum(G[i][i]*N[i][i] for i in D))/(4*coupling)
            +coupling*factor**2*GB == 0, "scalar equation")
    require(inertia(principal((-1,0,0,0),N,dual,coupling))==(6,1,0), "kinetic signs")
    Delta = -det(N)
    for i,j in product([-1,1],repeat=2):
        k = [-1,F(i,3),F(2*j,3),F(2*i*j,3)]
        require(quadratic(G,k)==0 and quadratic(inv,k)<0, "two cones")
        require(inertia(principal(k,N,dual,coupling))==(5,1,1), "luminal kernel")
        col = lambda x: matrix(4,lambda a,b:-4*coupling*sum(
            dual[a,c,b,d]*x[c]*x[d] for c,d in PAIRS))
        require(not any(any(row) for row in col(k)), "mixed column")
        def quartic(p):
            x = [k[0]-p,*k[1:]]
            B = col(x)
            nv = matrix(4,lambda a,b:N[a][a]*B[a][b])
            q = quadratic(inv,x)
            Q = (-Delta*q*quadratic(G,x)+2*sum(nv[a][b]*nv[b][a] for a,b in PAIRS)
                 -sum(nv[a][a] for a in D)**2)
            require(4*det(principal(x,N,dual,coupling))==-Delta*(1+p)**8*q*Q,
                    "determinant")
            return Q
        # Recover cubic coefficients from Q(p)/p using +/-1 and +/-2.
        a,b,c,d = (quartic(p)/p for p in (1,-1,2,-2))
        u2 = (c+d-a-b)/6
        u0 = (a+b)/2-u2
        u3 = ((c-d)/4-(a-b)/2)/3
        u1 = (a-b)/2-u3
        require(max(u0,u1,u2,u3)<0, "no faster root on a prescribed ray")
        require(quartic(3)==3*(u0+3*u1+9*u2+27*u3), "degree check")
    print("  Cosmological constant: both equations and four exceptional rays checked exactly.")


if __name__ == "__main__":
    main()
