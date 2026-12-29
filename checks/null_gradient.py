#!/usr/bin/env python3
"""Check the null-gradient example in Paper B using exact rational arithmetic.

Ordering of spatial amplitudes: 11, 12, 13, 22, 23, 33, followed by the
scalar. Each off-diagonal amplitude fills both symmetric entries. The
curvature, its double dual and all equations use indices 0,1,2,3.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product


AXES = range(4)
PAIRS = list(product(AXES, repeat=2))
SLOTS = list(product(AXES, repeat=4))
G = (-1, 1, 1, 1)                # diagonal metric and inverse
N = (F(-1, 2), 1, 2, F(1, 2))   # effective metric, covariant diagonal
K = (1, 0, 0, 1)                 # raised scalar gradient
ALPHA = F(1, 4)
BASIS = [[(i, j)] if i == j else [(i, j), (j, i)]
         for i, j in combinations_with_replacement(range(1, 4), 2)]


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def epsilon(indices):
    if len(set(indices)) < 4:
        return 0
    return (-1) ** sum(a > b for pos, a in enumerate(indices)
                       for b in indices[pos + 1:])


# Pairs completing i,j to a permutation, together with the orientation.
COMPLEMENT = {(i, j): [(a, b, epsilon((i, j, a, b))) for a, b in PAIRS
                        if len({i, j, a, b}) == 4] for i, j in PAIRS}


def double_dual(tensor):
    # Both volume tensors use the same orientation. The same operation
    # takes a contravariant double dual back to a covariant curvature.
    return {(i, j, k, l): sum((s*t*tensor[a, b, c, d]
                              for a, b, s in COMPLEMENT[i, j]
                              for c, d, t in COMPLEMENT[k, l]), F(0)) / 4
            for i, j, k, l in SLOTS}


def wedge(i, j, a):
    return K[i]*(j == a) - K[j]*(i == a)


def make_curvature():
    dual = {(i, j, k, l): sum(F(wedge(i, j, a)*wedge(k, l, a), 4*N[a])
                              for a in (1, 2)) for i, j, k, l in SLOTS}
    curvature = double_dual(dual)
    check(double_dual(curvature) == dual, "double-dual inversion")
    for a, b, c, d in SLOTS:
        x = curvature[a, b, c, d]
        check(x == -curvature[b, a, c, d] == curvature[c, d, a, b],
              "pair symmetries")
        check(x + curvature[a, c, d, b] + curvature[a, d, b, c] == 0,
              "first Bianchi identity")
    return curvature, dual


def check_background(curvature, dual):
    ric = {(i, j): sum(G[a]*curvature[a, i, a, j] for a in AXES)
           for i, j in PAIRS}
    scal = sum(G[a]*ric[a, a] for a in AXES)
    gauss_bonnet = (sum((-1)**p.count(0)*curvature[p]**2 for p in SLOTS)
                    - 4*sum(G[i]*G[j]*ric[i, j]**2 for i, j in PAIRS) + scal**2)
    weyl = curvature[0, 1, 0, 1] - (ric[0, 0] - ric[1, 1])/2 - scal/6
    check(weyl == F(-1, 16), "Weyl component C_0101")
    check(sum(G[i]*K[i]**2 for i in AXES) == 0, "null scalar gradient")
    hessian = [(G[i] - N[i])/(4*ALPHA) for i in AXES]
    box = sum(G[i]*hessian[i] for i in AXES)
    check(box == gauss_bonnet == 0, "vanishing scalar terms")
    check(box + ALPHA*gauss_bonnet == 0, "scalar equation")
    for i, j in PAIRS:
        lhs = sum(dual[i, a, j, a]*N[a] for a in AXES)
        check(lhs == F(K[i]*K[j], 2), "metric equation")


def symbol(xi, dual):
    # Build the metric block directly from the alternating tensors.
    def metric(a, b, i, j):
        return -sum((s*t*xi[c]*xi[d]*N[r]
                     for c, r, s in COMPLEMENT[a, i]
                     for d, u, t in COMPLEMENT[b, j] if r == u), F(0)) / 2

    block = [[sum(metric(a, b, i, j) for a, b in row for i, j in col)
              for col in BASIS] for row in BASIS]
    mixed = [-4*ALPHA*sum(dual[a, c, b, d]*xi[c]*xi[d]
                          for a, b in row for c, d in PAIRS) for row in BASIS]
    scalar = -sum(G[i]*xi[i]**2 for i in AXES)
    return [row + [v] for row, v in zip(block, mixed)] + [mixed + [scalar]]


def determinant(matrix):
    rows = [row[:] for row in matrix]
    result = F(1)
    for i in range(len(rows)):
        j = next((j for j in range(i, len(rows)) if rows[j][i]), None)
        if j is None:
            return F(0)
        if i != j:
            rows[i], rows[j] = rows[j], rows[i]
            result = -result
        result *= rows[i][i]
        for j in range(i + 1, len(rows)):
            if rows[j][i]:
                scale = F(rows[j][i], rows[i][i])
                rows[j] = [x - scale*y for x, y in zip(rows[j], rows[i])]
    return result


def main():
    curvature, dual = make_curvature()
    check_background(curvature, dual)
    kinetic = symbol((-1, 0, 0, 0), dual)
    # The metric block is the Einstein kinetic form for N with inertia
    # (5,1), and the additional scalar has positive Schur complement.
    check(N[0] < 0 and min(N[1:]) > 0, "time orientation and slice")
    check(determinant(kinetic) == determinant([r[:6] for r in kinetic[:6]])
          == F(-1, 4), "kinetic scalar Schur complement")
    # The determinant is homogeneous of degree 14. With xi_0 = -1 it
    # becomes a degree-at-most-14 polynomial in x,y,z. The lattice simplex
    # below is unisolvent by the multivariate Newton binomial basis.
    count = 0
    for x in range(15):
        for y in range(15 - x):
            for z in range(15 - x - y):
                xi = (-1, x, y, z)
                q = -2 + x*x + F(y*y, 2) + 2*z*z
                gnorm = -1 + x*x + y*y + z*z
                matrix = symbol(xi, dual)
                check(determinant(matrix) == q*q*gnorm/16,
                      f"full determinant at {xi}")
                check(determinant([row[:6] for row in matrix[:6]]) == -q*q/16,
                      f"metric determinant at {xi}")
                count += 1
    check(count == 680, "complete degree-14 grid")
    print("Null gradient: both field equations, C_0101 = -1/16, kinetic "
          "inertia (6,1), both determinant identities at 680 exact nodes.")


if __name__ == "__main__":
    main()
