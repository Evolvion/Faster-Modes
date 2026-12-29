#!/usr/bin/env python3
"""Check the vanishing-source example, including the full gauge determinant.

Everything is rational. The determinant test uses all spatial polynomial
coefficients as fixed by interpolation on a degree-14 simplex grid.
"""
from fractions import Fraction as F

from realization import (D, G, PAIRS, SLOTS, Z, det, double_dual, inertia, matrix,
                         metric_product, principal, quadratic, require)


def main():
    h = matrix(4, lambda i, j: G[i][j] - Z[i]*Z[j])
    w = (0, F(1, 2), 0, 1)
    n = matrix(4, lambda i, j: h[i][j] + 2*w[i]*w[j])
    hess = matrix(4, lambda i, j: G[i][j]-n[i][j])
    r = {p: (metric_product(n, *p)-3*metric_product(h, *p))/12 for p in SLOTS}
    require(all(r[a,b,c,d]+r[a,c,d,b]+r[a,d,b,c] == 0
                for a,b,c,d in SLOTS), "first Bianchi identity")
    ric = matrix(4, lambda i,j: sum(G[k][k]*r[k,i,k,j] for k in D))
    scal = sum(G[i][i]*ric[i][i] for i in D)
    gb = (sum(r[p]**2*(-1)**p.count(0) for p in SLOTS)
          - 4*sum(G[i][i]*G[j][j]*ric[i][j]**2 for i,j in PAIRS) + scal**2)
    weyl = {(a,b,c,d): r[a,b,c,d] -
            (ric[a][c]*G[b][d]-ric[b][c]*G[a][d]-ric[a][d]*G[b][c]+ric[b][d]*G[a][c])/2
            + scal*metric_product(G,a,b,c,d)/6 for a,b,c,d in SLOTS}
    require(sum(weyl[a,2,c,2] for a in (0,1) for c in (0,1)) == F(1,48),
            "nonzero Weyl projection")
    dual = double_dual(r)
    source = matrix(4, lambda i,j: sum(dual[i,k,j,l]*n[k][l] for k,l in PAIRS))
    require(all(source[i][j] == F(Z[i]*Z[j],2) for i,j in PAIRS), "metric equation")
    box = sum(G[i][i]*hess[i][i] for i in D)
    require(box == F(-3,2) and gb == F(-2,3) and
            box + F(4,3) - hess[3][3]/3 + gb/4 == 0, "scalar equation")

    def symbol(k):
        a = principal(k, n, dual, F(1,4))
        a[-1][-1] += F(k[3]*k[3], 3)  # P_XX = 1/3 and d phi = dz
        return a

    require(inertia(symbol((-1,0,0,0))) == (6,1,0), "kinetic inertia")
    count = 0
    for x in range(15):
        for y in range(15-x):
            for z in range(15-x-y):
                k = (-1,x,y,z)
                gk = quadratic(G,k)
                q = gk - x*z - F(z*z,4)
                scalar = -F(5,6)*gk - F(x*z,6) + F(z*z,8)
                a = symbol(k)
                require(det(a) == -q*q*scalar, f"metric-scalar determinant at {k}")
                require(det([row[:6] for row in a[:6]]) == -q*q, f"metric determinant at {k}")
                count += 1
    require(count == 680, "complete degree-14 simplex grid")
    print(f"Tilted example: field equations, Weyl projection, inertia, {count} determinant pairs.")


if __name__ == "__main__":
    main()
