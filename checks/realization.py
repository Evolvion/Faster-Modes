#!/usr/bin/env python3
"""Exact arithmetic for the transverse realization theorem in Paper B.

Run with Python 3.10 or later. No third-party packages or input files.
The determinant checks use the unreduced metric-scalar block in temporal
gauge. Its 7 by 7 entries are quadratic in the covector. At xi_0=-1 a
triangular grid of 120 points certifies the degree-14 identity on the
entire transverse plane. Homogeneity then restores xi_0.

The constraint calculation also tests the full four-column Jacobian.
The analytic existence argument and arbitrary placements are in the paper.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product


D = range(4)
U = range(3)
PAIRS = list(product(D, repeat=2))
SLOTS = list(product(D, repeat=4))


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def matrix(n, entry):
    return [[F(entry(i, j)) for j in range(n)] for i in range(n)]


def det(a):
    rows = [r[:] for r in a]
    value = F(1)
    for i in range(len(rows)):
        if not rows[i][i]:
            p = next((j for j in range(i+1, len(rows)) if rows[j][i]), None)
            if p is None:
                return F(0)
            rows[i], rows[p] = rows[p], rows[i]
            value = -value
        value *= rows[i][i]
        for j in range(i+1, len(rows)):
            if rows[j][i]:
                c = rows[j][i] / rows[i][i]
                for k in range(i+1, len(rows)):
                    rows[j][k] -= c * rows[i][k]
    return value


def inverse3(a):
    def entry(i, j):
        minor = [[a[s][t] for t in U if t != i] for s in U if s != j]
        return (-1)**(i+j) * det(minor) / det(a)
    return matrix(3, entry)


def inertia(a):
    """Count positive, negative and zero directions by congruence."""
    block = [row[:] for row in a]
    pos = neg = 0
    while block:
        n = len(block)
        p = next((i for i in range(n) if block[i][i]), None)
        if p is None:
            ij = next(((i, j) for i in range(n) for j in range(i) if block[i][j]), None)
            if ij is None:
                return pos, neg, n
            p, j = ij
            # A nonzero off-diagonal entry gives a pivot on e_p + e_j.
            for k in range(n):
                block[p][k] += block[j][k]
            for k in range(n):
                block[k][p] += block[k][j]
        pivot = block[p][p]
        pos += int(pivot > 0)
        neg += int(pivot < 0)
        keep = [k for k in range(n) if k != p]
        block = [[block[i][j] - block[i][p]*block[p][j]/pivot
                  for j in keep] for i in keep]
    return pos, neg, 0


def quadratic(a, x):
    return sum(a[i][j]*x[i]*x[j] for i in range(len(a)) for j in range(len(a)))


def epsilon(items):
    if len(set(items)) < 4:
        return 0
    return (-1)**sum(a > b for i, a in enumerate(items) for b in items[i+1:])


def metric_product(a, i, j, k, l):
    return a[i][k]*a[j][l] - a[i][l]*a[j][k]


G = matrix(4, lambda i, j: (i == j) * (-1 if i == 0 else 1))
Z = (0, 0, 0, 1)
EPS = {(i, j): [(a, b, epsilon((i, j, a, b))) for a, b in PAIRS
                if epsilon((i, j, a, b))] for i, j in PAIRS}


def double_dual(r):
    return {(i, j, k, l): sum((e*f*r[a, b, c, d]
                               for a, b, e in EPS[i, j]
                               for c, d, f in EPS[k, l]), F(0))/4
            for i, j, k, l in SLOTS}


# The rational parametrization misses (-1,0), represented by None.
def normal(t):
    if t is None:
        return (F(-1), F(-1), F(0), F(0))
    t = F(t)
    return (F(-1), (1-t*t)/(1+t*t), 2*t/(1+t*t), F(0))


def line(group):
    """Build the line from its binary quadratic on the circle."""
    if not group:
        return (F(-1), F(0), F(0))
    factors = [(1, 0) if t is None else (-t, 1) for t in group]
    # Repeating the point gives its tangent. Empty groups use infinity.
    (a, b), (c, d) = factors[0], factors[-1]
    c0, c1, c2 = F(a*c), F(a*d+b*c), F(b*d)
    return (-(c0+c2)/2, (c0-c2)/2, c1/2)


def conic(points, scale):
    groups = (points[:2], points[2:])
    l, m = map(line, groups)
    form = matrix(3, lambda i, j: scale*(l[i]*m[j]+l[j]*m[i])/2)
    # Check the pulled-back polynomial against its prescribed factors.
    # Five values certify the quartic. Test the missing point separately.
    for t in range(5):
        val = F(scale)
        for group in groups:
            if not group:
                val *= 1+t*t
            else:
                for root in (group[0], group[-1]):
                    val *= 1 if root is None else t-root
        require(quadratic(form, normal(t))*(1+t*t)**2 == val, "conic quartic")
    require((quadratic(form, normal(None)) == 0) == (None in points), "infinity")
    return form


# Each off-diagonal metric amplitude has two entries in the symmetric
# basis. The last row and column of the symbol refer to the scalar.
BASIS = [[(i, i)] if i == j else [(i, j), (j, i)]
         for i, j in combinations_with_replacement(range(1, 4), 2)]


def principal(xi, n, dual, alpha):
    def gravity(a, b, i, j):
        return -sum((u*v*xi[c]*xi[d]*n[r][s]
                     for c, r, u in EPS[a, i] for d, s, v in EPS[b, j]), F(0))/2

    grav = [[sum(gravity(a, b, i, j) for a, b in left for i, j in right)
             for right in BASIS] for left in BASIS]
    mix = [-4*alpha*sum(dual[a, c, b, d]*xi[c]*xi[d]
                        for a, b in left for c, d in PAIRS) for left in BASIS]
    return [row+[v] for row, v in zip(grav, mix)] + [mix+[-quadratic(G, xi)]]


def polynomial_symbol(n, dual, alpha):
    """Recover all six coefficient matrices from the tensor formula."""
    def sample(i, j=None):
        xi = [F(k == i)+F(k == j) for k in D]
        return principal(xi, n, dual, alpha)
    coeff = {(i, i): sample(i) for i in U}
    for i, j in ((0, 1), (0, 2), (1, 2)):
        a = sample(i, j)
        coeff[i, j] = matrix(7, lambda r, s: a[r][s]-coeff[i, i][r][s]-coeff[j, j][r][s])
    sparse = [[[(i, j, a[r][s]) for (i, j), a in coeff.items() if a[r][s]]
               for s in range(7)] for r in range(7)]

    def evaluate(xi):
        return [[sum((c*xi[i]*xi[j] for i, j, c in element), F(0))
                 for element in row] for row in sparse]
    return evaluate


def boosted_checks(points, jform, b, delta, n, dual, alpha):
    """Use a second observer, boosted along z with cosh(rapidity)=5/3."""
    c, s = F(5, 3), F(4, 3)
    tau = (-c, 0, 0, s)

    def evaluate(xi):
        q = quadratic(jform, xi) + xi[3]**2/b
        v = matrix(4, lambda i, j: -4*alpha*sum(dual[i, k, j, l]*xi[k]*xi[l]
                                              for k, l in PAIRS))
        nv = matrix(4, lambda i, j: sum(n[i][k]*v[k][j] for k in D))
        tr = sum(nv[i][i] for i in D)
        tr2 = sum(nv[i][j]*nv[j][i] for i, j in PAIRS)
        return q, -delta*q*quadratic(G, xi) + 2*tr2 - tr**2

    require(all(v < 0 for v in evaluate(tau)), "boosted time direction")
    for t in points:
        _, x, y, _ = normal(t)
        # In the boosted frame these normals have coordinates (x/c,y/c,-s/c).
        spatial = (s*s/c, x/c, y/c, -s)
        require(quadratic(G, spatial) == 1, "unit boosted normal")
        line = [tuple(w*a+b0 for a, b0 in zip(tau, spatial)) for w in range(5)]
        require(line[1][3] == 0 and quadratic(G, line[1]) == 0, "transversality")
        values = [evaluate(xi) for xi in line]
        require(values[1] == (0, 0), "boosted common root")
        # For q/(w-1) and Q/(w-1)^2 interpolate at 0,2 and 0,2,3.
        # The factorizations are identities by testing at five distinct w.
        q0 = -values[0][0]
        q1 = (values[2][0]-q0)/2
        a0 = values[0][1]
        a2 = (values[3][1]/4-a0)/3 - (values[2][1]-a0)/2
        a1 = (values[2][1]-a0)/2 - 2*a2
        require(max(q0, q1, a0, a1, a2) < 0, "no other positive boosted root")
        for w, (q, quart) in enumerate(values):
            require(q == (w-1)*(q0+w*q1), "boosted gravity factor")
            require(quart == (w-1)**2*(a0+w*a1+w*w*a2), "boosted mixed factor")


def check(form, points, alpha, m, eps):
    jform = matrix(3, lambda i, j: G[i][j]+eps*form[i][j])
    bform = inverse3(jform)
    d = -det(bform)
    trace = sum(G[i][i]*bform[i][i] for i in U)
    sigma = alpha**2*m**4/3
    b = 4*d/(d+sigma)-trace
    a = -m*m/4
    kappa = m*m/(6*b*(d+sigma))
    n = matrix(4, lambda i, j: bform[i][j] if i < 3 and j < 3 else b*Z[i]*Z[j])
    delta = -det(n)
    require(delta == b*d and d > 0 and b > 0, "effective determinant")
    require(inertia([row[1:] for row in n[1:]]) == (3, 0, 0), "spatial positivity")

    ydual = matrix(3, lambda i, j: (a*G[i][j]+3*kappa*delta*jform[i][j])/b)
    y = {(i, j, k, l): sum((e*f*ydual[p][q] for p, r, e in EPS[i, j] if r == 3
                            for q, s, f in EPS[k, l] if s == 3), F(0))
         for i, j, k, l in SLOTS}
    curvature = {slot: kappa*metric_product(n, *slot)+y[slot] for slot in SLOTS}
    require(all(curvature[i, j, k, l] + curvature[i, k, l, j] +
                curvature[i, l, j, k] == 0 for i, j, k, l in SLOTS), "Bianchi")
    dual = double_dual(curvature)
    source = matrix(4, lambda i, j: sum(dual[i, k, j, l]*n[k][l] for k, l in PAIRS))
    require(all(source[i][j] == a*(G[i][j]-2*Z[i]*Z[j]) for i, j in PAIRS),
            "metric equation")

    ric = matrix(4, lambda i, j: sum(G[k][k]*curvature[k, i, k, j] for k in D))
    scalar = sum(G[i][i]*ric[i][i] for i in D)
    gb = (sum(curvature[p]**2*(-1)**p.count(0) for p in SLOTS)
          - 4*sum(G[i][i]*G[j][j]*ric[i][j]**2 for i, j in PAIRS) + scalar**2)
    require(gb == 8*kappa*a*b, "Euler density")
    require((4-b-trace)/(4*alpha)+alpha*gb == 0, "scalar equation")

    electric = matrix(3, lambda i, j: curvature[i, 3, j, 3]
                      - (ric[i][j]+ric[3][3]*G[i][j])/2 + scalar*G[i][j]/6)
    compare = matrix(3, lambda i, j: kappa*(b*bform[i][j]
                     - 2*d*G[i][i]*jform[i][j]*G[j][j])/2)
    tr = sum(compare[i][i]*G[i][i] for i in U)
    require(any(electric[i][j] for i, j in product(U, repeat=2)), "nonzero Weyl")
    require(all(electric[i][j] == compare[i][j]-tr*G[i][j]/3
                for i, j in product(U, repeat=2)), "Weyl formula")

    def quartic(q, r):
        return -delta*q*r+16*alpha**2*(2*kappa*delta*q+a*r)*(6*kappa*delta*q+a*r)

    evaluate = polynomial_symbol(n, dual, alpha)
    require(inertia(evaluate((-1, 0, 0))) == (6, 1, 0), "kinetic inertia")
    count = 0
    for i in range(15):
        for j in range(15-i):
            xi = (-1, i, j, 0)
            q, r = quadratic(jform, xi), quadratic(G, xi)
            mat = evaluate(xi)
            require(det([row[:6] for row in mat[:6]]) == -delta**2*q**2/4,
                    "gravity determinant")
            require(det(mat) == -delta*q*quartic(q, r)/4, "full determinant")
            count += 1
    require(count == 120, "degree-14 interpolation grid")
    probe = (-7, 2, 3, 0)
    require(evaluate(probe) == principal(probe, n, dual, alpha), "direct symbol")
    require(det(evaluate(probe)) == -delta*7**8*quadratic(jform, probe)
            * quartic(quadratic(jform, probe), quadratic(G, probe))/4,
            "homogeneous determinant")

    # q/r above and below unit speed on a prescribed normal lies in
    # [center-radius,center+radius]. At zero speed all directions satisfy
    # |q-1| <= spatial. Convexity reduces both checks to the endpoints.
    center = -jform[0][0]
    radius = 2*(abs(jform[0][1])+abs(jform[0][2]))
    spatial = sum(abs(jform[i][j]-G[i][j]) for i, j in product((1, 2), repeat=2))
    bounds = (center-radius, center+radius, 1-spatial, 1+spatial)
    require(all(c > 0 and quartic(c, 1) < 0 for c in bounds), "uniform sign")
    for t in points:
        xi = normal(t)
        require(quadratic(G, xi) == quadratic(jform, xi) == 0, "shared null normal")
        require(inertia(principal(xi, n, dual, alpha)) == (3, 1, 3), "luminal kernel")
    other = normal(F(-7))
    require(quartic(quadratic(jform, other), quadratic(G, other)) > 0,
            "nonexceptional direction")
    require(trace > 2*b and -a-2*kappa*d < 0, "off-circle exclusion")
    boosted_checks(points, jform, b, delta, n, dual, alpha)
    return count


def constraint_jacobian():
    """Linear in N. Check every allowed component, including the time-space ones."""
    variations = (((1,1),(3,3)), ((3,1),(0,3)), ((3,2),(0,3)), ((1,1),(0,3)))
    columns = []
    for pair, axes in variations:
        def metric(i,j,a,b):
            # gamma_ij,33 or gamma_ij,03 = 2 K_ij,3
            return (1 if axes[0] == 3 else 2)*int(
                sorted((i,j)) == sorted(pair) and sorted((a,b)) == sorted(axes))
        R = {(i,j,k,l):F(metric(i,l,j,k)+metric(j,k,i,l)
                         -metric(i,k,j,l)-metric(j,l,i,k),2)
             for i,j,k,l in SLOTS}
        columns.append(double_dual(R))
    for a,b in [(0,0),(0,1),(0,2),(0,3),(1,1),(2,2),(3,3)]:
        n = matrix(4,lambda i,j: sorted((i,j)) == [a,b])
        values = matrix(4,lambda i,j: -G[i][i]*sum(
            n[p][q]*columns[j][0,p,i,q] for p,q in PAIRS))
        n1,n2 = n[1][1],n[2][2]
        require(values==[[-n2/2,0,0,0],[0,n2,0,0],
                         [-n[0][2]/2,0,n1,0],[0,0,0,-n2]],"constraint Jacobian")
    print("Constraint Jacobian verified on the seven-dimensional coefficient space.")


def main():
    constraint_jacobian()
    cases = (
        ("none", (), 1),
        ("one", (F(1, 2),), 1),
        ("two", (F(1, 2), F(-2, 3)), 1),
        ("three", (0, None, F(1, 2)), 1),
        ("four axes", (0, None, 1, -1), -4),
        ("four oblique", (F(1, 2), F(-2, 3), 2, F(-1, 3)), 1),
    )
    examples = directions = grids = 0
    for label, points, scale in cases:
        form = conic(points, scale)
        if label == "four axes":
            require(form[1][2] == 1 and sum(abs(v) for row in form for v in row) == 2,
                    "the polynomial 2xy")
        for sign1, sign2 in product((-1, 1), repeat=2):
            grids += check(form, points, F(sign1, 4), F(1, 2),
                           F(sign2, 8 if label == "four axes" else 32))
            examples += 1
            directions += len(points)
        print(f"{label:13}  {len(points)} prescribed directions, both signs of alpha and epsilon")
    print(f"Verified {examples} pointwise vacuum examples, {directions} luminal kernels "
          f"and {grids} pairs of determinant evaluations on complete interpolation grids.")
    print(f"Also verified {directions} factor pairs for a circle of radius 3/5 offset by 4/5.")


if __name__ == "__main__":
    main()
