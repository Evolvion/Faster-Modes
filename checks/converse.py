#!/usr/bin/env python3
"""All-sky examples for the fixed two-field Lagrangian of Paper B.

Run alongside realization.py. Exact tests concern data at one event.
The analytic realization argument and the proof for arbitrary placements
are in the manuscript.
"""
from fractions import Fraction as F

from realization import (BASIS, D, G, PAIRS, SLOTS, det, double_dual, inertia,
                         matrix, metric_product, principal, quadratic, require)


ALPHA, BETA = F(1, 4), F(1, 3)
DX, DY, DZ = (tuple(F(j == i) for j in D) for i in (1, 2, 3))
X, MX, Y, MY, Z, MZ = [tuple(sign*v for v in axis[1:])
                       for axis in (DX, DY, DZ) for sign in (1, -1)]
AXES = (X, MX, Y, MY, Z, MZ)
EQUATOR = (X, MX, Y, MY)
SMALL = tuple((F(3, 5)*x, F(3, 5)*y, F(4, 5)) for x, y, _ in EQUATOR)
CONTROLS = AXES + SMALL
IG = {slot: metric_product(G, *slot) for slot in SLOTS}


def null(normal):
    return (F(-1),) + normal


def plane(x, y):
    return matrix(4, lambda i, j: x[i]*y[j] - x[j]*y[i])


def section_product(p, q):
    sym = {(i, j, k, l): (p[i][j]*q[k][l] + p[k][l]*q[i][j])/2
           for i, j, k, l in SLOTS}
    return {(i, j, k, l): (2*sym[i, j, k, l] - sym[i, k, l, j] - sym[i, l, j, k])/3
            for i, j, k, l in SLOTS}


def circle(z):
    require(quadratic(G, z) == 1, "unit spacelike circle normal")
    h = matrix(4, lambda i, j: G[i][j] - z[i]*z[j])
    return {slot: metric_product(h, *slot) for slot in SLOTS}


def examples():
    diameter = plane(null(X), null(MX))
    empty = plane(DX, DY)
    yield "empty", (), section_product(empty, plane(DY, DZ)), True
    yield "one", (X,), section_product(plane(null(X), DY), empty), True
    yield "two", (X, MX), section_product(diameter, empty), True
    yield "three", (X, MX, Y), section_product(diameter, plane(null(Y), DZ)), True
    yield "four concyclic", EQUATOR, section_product(diameter, plane(null(Y), null(MY))), True
    yield "four nonconcyclic", (X, MX, Y, Z), section_product(diameter, plane(null(Y), null(Z))), True
    yield "great circle", EQUATOR, circle(DZ), False
    yield "small circle", SMALL, circle((F(-4, 3), 0, 0, F(5, 3))), False
    yield "whole sky", CONTROLS, {slot: F(0) for slot in SLOTS}, False


def trace(h):
    return sum(G[i][i]*h[i][i] for i in D)


def ricci(r):
    return matrix(4, lambda i, j: sum(G[k][k]*r[k, i, k, j] for k in D))


def background(y, t, nonzero_weyl):
    shift = trace(ricci(y))/12
    curvature = {slot: t*(y[slot] - shift*IG[slot]) for slot in SLOTS}
    require(all(curvature[i, j, k, l] + curvature[i, k, l, j] +
                curvature[i, l, j, k] == 0 for i, j, k, l in SLOTS), "Bianchi")
    ric = ricci(curvature)
    require(trace(ric) == 0, "vanishing scalar curvature")
    weyl = [curvature[i, j, k, l] - (G[i][k]*ric[j][l] - G[j][k]*ric[i][l]
            - G[i][l]*ric[j][k] + G[j][l]*ric[i][k])/2 for i, j, k, l in SLOTS]
    require(any(weyl) == nonzero_weyl, "physical Weyl test")
    gb = (sum((-1)**p.count(0)*curvature[p]**2 for p in SLOTS)
          - 4*sum(G[i][i]*G[j][j]*ric[i][j]**2 for i, j in PAIRS))
    dual = double_dual(curvature)
    a = 1 + ALPHA**2*gb
    require(a > 0, "positive effective coefficient")
    phi = matrix(4, lambda i, j: -ALPHA*gb*G[i][j]/4)
    psi = matrix(4, lambda i, j: a*ric[i][j]/BETA)
    n = matrix(4, lambda i, j: G[i][j] - 4*ALPHA*phi[i][j])
    require(trace(phi)+ALPHA*gb == trace(psi)+BETA*trace(ric) == 0,
            "both scalar equations")
    for i, j in PAIRS:
        first = sum(dual[i, k, j, l]*n[k][l] for k, l in PAIRS)
        second = BETA*(G[i][j]*trace(psi) - G[i][i]*G[j][j]*psi[i][j])
        require(first + second == 0, "metric equation")
    return n, dual


def coupled(xi, n, dual):
    block = principal(xi, n, dual, ALPHA)
    norm = quadratic(G, xi)
    # Spatial components of beta (xi^2 g^{-1} - xi^sharp tensor xi^sharp).
    column = [BETA*sum(norm*G[i][j] - xi[i]*xi[j] for i, j in row)
              for row in BASIS] + [F(0)]
    return [row + [v] for row, v in zip(block, column)] + [column + [-norm]]


def check_factor(normal, n, dual):
    """Compare the full matrix to the physical degree-eight factorization."""
    a = n[1][1]
    require(n == matrix(4,lambda i,j: a*G[i][j]), "N conformal to g")
    for omega in (F(-2), F(-1), F(-1,3), F(0), F(1,2), F(1), F(5,3)):
        xi = (-omega,)+tuple(normal)
        d = -quadratic(G,xi)
        P = matrix(4, lambda i,j: -4*ALPHA*sum(dual[i,k,j,l]*xi[k]*xi[l]
                                               for k,l in PAIRS))
        r = trace(P)
        u = 2*sum(G[i][i]*G[j][j]*P[i][j]*P[j][i] for i,j in PAIRS)-r*r
        H = (1+3*BETA**2/a)*(d*d-u/a)-BETA**2*r*r/a**2
        require(4*det(coupled(xi,n,dual)) == -a**6*omega**8*d*d*H,
                "two-field factorization")
        if not d:
            require(H <= 0, "null-screen sign")
        if not omega:
            require(H > 0, "spatial sign")


def interpolate(values):
    """Power coefficients from forward differences at consecutive integers."""
    result = [F(0)]*len(values)
    basis = [F(1)]
    for j in range(len(values)):
        for i, coeff in enumerate(basis):
            result[i] += coeff*values[0]
        values = [b-a for a, b in zip(values, values[1:])]
        basis = [(a-j*b)/(j+1) for a, b in zip([F(0)] + basis, basis + [F(0)])]
    return result


def certify(normal, n, dual):
    # p=1/omega=s/(1+s) covers [0,1) for s>=0. The temporal-gauge
    # determinant has degree at most 16 since the 8 entries in a product
    # are quadratic. Positive coefficients exclude every faster root.
    values = []
    for s in range(17):
        xi = null(tuple(F(s, 1+s)*x for x in normal))
        values.append(-det(coupled(xi, n, dual))*(1+s)**16)
    coeff = interpolate(values)
    require(all(c > 0 for c in coeff[:13]) and not any(coeff[13:]),
            "positive polynomial through degree 12")
    xi = null(tuple(x/3 for x in normal))
    require(sum(c*F(1, 2)**i for i, c in enumerate(coeff)) ==
            -det(coupled(xi, n, dual))*F(3, 2)**16, "interpolation check")


def main():
    models = targets = others = 0
    for name, normals, y, nonzero_weyl in examples():
        for t in (F(1, 32), F(-1, 32)):
            n, dual = background(y, t, nonzero_weyl)
            kinetic = coupled((-1, 0, 0, 0), n, dual)
            require(inertia(kinetic) == (7, 1, 0), f"{name} kinetic inertia")
            for direction in CONTROLS:
                xi = null(direction)
                require(quadratic(G, xi) == 0, "unit normal")
                check_factor(direction, n, dual)
                indices = inertia(coupled(xi, n, dual))
                if direction in normals:
                    require(indices == (3, 1, 4), f"{name} luminal kernel")
                    certify(direction, n, dual)
                    targets += 1
                else:
                    require(indices[1] >= 2, f"{name} extra negative direction")
                    others += 1
            models += 1
    require((models, targets, others) == (18, 64, 116), "counts")
    print(f"Verified {models} two-field examples, {targets} exact determinant "
          f"certificates, {others} faster directions and {models*len(CONTROLS)*7} matrix tests.")


if __name__ == "__main__":
    main()
