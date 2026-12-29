#!/usr/bin/env python3
"""Numerical scales for the matched exteriors (A) and the dilatonic branch (B).

Use r_h=1 and phi_h=0 with f'=g exp(k phi), k=0 or 1.  Integrate in
x=log r near the horizon and in u=1/r beyond r=2, all the way to u=0.
The numerical intersection and mass turning point are illustrative.
No floating-point calculation here is used in the crossing certificate.
"""
from functools import lru_cache
from math import exp, log, sqrt
from typing import NamedTuple


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


class Result(NamedTuple):
    g: float                   # horizon coupling
    F: float                   # F_c
    abar: float                # logarithmic deflection coefficient
    fast: float                # faster tangential mixed speed at the sphere
    M: float                   # ADM mass in horizon units
    mass: float                # M/sqrt(alpha) or M/sqrt(alpha_d)
    rc: float                  # r_c/M
    bc: float                  # b_c/M
    edge: float                # r_0/r_h, set to 1 if there is no negative horizon root


def local(k, g, u, s, W, y, phi):
    """Paper B, equations (24)-(27), with the nonlinear term of Sec. 6.6."""
    lam = g*u*u*exp(k*phi)
    d = 4*lam*y
    h = 1+d*s
    sig = s*y*y/4
    D = 2*h-d*W
    U = (W+sig)/D
    b = 1+d*U
    K = 1-16*lam*lam*W*(3*b*W+2*sig)/(h*h)
    a = (1-d*(2*s+U)-16*k*lam*sig+d*d*s*(2*(h-b)*W-sig)/(4*h*h))/K
    V = (sig-a*W)/(2*h)
    T = (b*V-a*U-sig)/h
    require(s > 0 and D > 0 and K > 0 and min(a, b, h) > 0, "regular sample")
    return lam, a, b, h, U, V, T, sig


def near(k, g, x, s, y, phi, nu):
    W = 1-s
    lam, a, b, h, U, V, T, sig = local(k, g, exp(-x), s, W, y, phi)
    return (1, -2*V, (-8*lam*(W*T+2*U*V)-(s+U-V)*y)/s, -y,
            (2*sig+(b-a)*W)/(2*h*s))


def far(k, g, u, m, Y, phi, nu):
    # m=(1-s)/(2u), Y=y/u, nu=log(A/s)/2. Limits follow by substituting
    # W=2mu and y=uY. Keep W separate from 1-s to avoid cancellation.
    if u == 0:
        return 1, -Y*Y/8, 2*m*Y, Y, 0
    W, y = 2*u*m, u*Y
    s = 1-W
    lam, a, b, h, U, V, T, sig = local(k, g, u, s, W, y, phi)
    return (1, -(sig+(h-a)*W)/(2*h*u*u),
            ((U-V)*y+8*lam*(W*T+2*U*V))/(s*u*u), Y,
            -(2*sig+(b-a)*W)/(2*h*s*u))


def step(rate, k, g, state, dx):
    def offset(v, delta):
        return tuple(j+delta*q for j, q in zip(state, v))
    a = rate(k, g, *state)
    b = rate(k, g, *offset(a, dx/2))
    c = rate(k, g, *offset(b, dx/2))
    d = rate(k, g, *offset(c, dx))
    return tuple(i+dx*(j+2*l+2*m+n)/6 for i, j, l, m, n in zip(state, a, b, c, d))


def events(k, g, state, speeds=False):
    x, s, y, phi, nu = state
    W = 1-s
    lam, a, b, h, U, V, T, sig = local(k, g, exp(-x), s, W, y, phi)

    def mix(i, j, l):
        return 16*lam*lam*(2*(i*i+j*j+l*l)-(i+j+l)**2)

    # The first zeros of U-s and Q(e^3) locate the photon sphere and r_0.
    C = -b*a*h+mix(-b*V, h*T, a*U)
    if not speeds:
        return U-s, C
    A = -a*h*h+mix(a*W, h*V, h*V)
    B = mix((h-b)*V, a*(W+U), h*(V+T))-A-C
    require(A < 0 and B*B > 4*A*C, "mixed angular roots at the sphere")
    require(abs(h-b) < 1.e-11 and abs(b/a+1/(T+V)) < 1.e-10, "optical identity")
    return sqrt(b/a), sqrt((-B-sqrt(B*B-4*A*C))/(2*A))


def locate(k, g, state, dx, slot):
    lo, hi = 0., dx
    for _ in range(42):
        mid = (lo+hi)/2
        if events(k, g, step(near, k, g, state, mid))[slot] > 0:
            lo = mid
        else:
            hi = mid
    return step(near, k, g, state, (lo+hi)/2)


@lru_cache(maxsize=512)
def solve(k, p, refine=1):
    """p=sqrt(1-96 g^2). The excluded singular endpoint is never sampled."""
    require(0 < p < 1 and k in (0, 1), "parameter")
    g = sqrt((1-p*p)/96)
    c = 2/(1+p)
    x0 = 1.e-8*p*p/refine
    y0 = 12*g*c
    state = (x0, c*x0, y0, -y0*x0, 0.)
    sphere = None
    edge = 1. if p >= 1/3 else None
    if edge is None:
        require(events(k, g, state)[1] > 0, "positive tangential constant term")
    split = log(2.)
    while state[0] < split:
        dx = min(.0012/refine, .05*state[0]/refine, split-state[0])
        nxt = step(near, k, g, state, dx)
        if sphere is None or edge is None:
            ph, C = events(k, g, nxt)
            if edge is None and C <= 0:
                edge = exp(locate(k, g, state, dx, 1)[0])
            if sphere is None and ph <= 0:
                sphere = locate(k, g, state, dx, 0)
        state = nxt
    require(sphere is not None and edge is not None, "radial events")
    abar, fast = events(k, g, sphere, True)
    xc, Fc, _, _, nuc = sphere
    _, s, y, phi, nu = state
    state = (.5, 1-s, 2*y, phi, nu)
    # Dyadic steps reach u=0 exactly.
    for _ in range(256*refine):
        state = step(far, k, g, state, -.5/(256*refine))
    u, mass, _, phi_inf, nu_inf = state
    require(u == 0 and mass > 0, "ADM limit")
    # For k=1 set Phi=phi_inf-phi. Then f=alpha_d exp(-Phi)/4.
    alpha = g if k == 0 else 4*g*exp(phi_inf)
    rc = exp(xc)/mass
    return Result(g, Fc, abar, fast, mass, mass/sqrt(alpha), rc,
                  rc*exp(nu_inf-nuc)/sqrt(Fc), edge)


def matched(refine):
    """Use the four certified horizon slopes to build a numerical secant matrix."""
    def at(k, t):
        return solve(k, (6-t*t)/(6+t*t), refine)

    def slope(k, lo, hi):
        left, right = at(k, lo), at(k, hi)
        return (right.F-left.F)/(hi-lo), (right.abar-left.abar)/(hi-lo)

    u0, u1 = 1.1979838682, 1.1979842254
    t0, t1 = 1.828379, 1.828381
    a, c = slope(0, u0, u1)
    b, d = slope(1, t0, t1)
    u, t = (u0+u1)/2, (t0+t1)/2
    for _ in range(5):
        lin, dil = at(0, u), at(1, t)
        df, da = dil.F-lin.F, dil.abar-lin.abar
        if max(abs(df), abs(da)) < 1.e-13:
            break
        u += (d*df-b*da)/(a*d-b*c)
        t += (c*df-a*da)/(a*d-b*c)
    require(max(abs(df), abs(da)) < 1.e-13, "matched optical data")
    require(t0 < t < t1 and 0 < u < sqrt(3), "matched slopes")
    require(lin.fast > 9/8 > dil.fast > 1, "separated coupled speeds")
    return lin, dil


def turning(refine):
    """Golden-section search around the sampled minimum, with no uniqueness claim."""
    lo, hi = .14, .19
    tau = (sqrt(5)-1)/2
    p, q = hi-tau*(hi-lo), lo+tau*(hi-lo)
    for _ in range(20):
        if solve(1, p, refine).mass < solve(1, q, refine).mass:
            hi, q = q, p
            p = hi-tau*(hi-lo)
        else:
            lo, p = p, q
            q = lo+tau*(hi-lo)
    mid = (lo+hi)/2
    return mid, solve(1, mid, refine)


def grid():
    return [i/240 for i in range(96, 0, -1)]+[.001, .0001]


def check_onset():
    gstar = 1/sqrt(108)
    for k in (0, 1):
        prediction = 27*sqrt(3)/(23+108*k*gstar)
        quotients = []
        for delta in (1.e-6, .5e-6):
            p = sqrt(1-96*(gstar+delta)**2)
            quotients.append((solve(k, p, 2).edge-1)/delta)
        estimate = 2*quotients[1]-quotients[0]
        require(abs(prediction-estimate) < 1.e-7, "near-onset expansion")
        print("Tangential zero slope, k, predicted, extrapolated", k, prediction, estimate)


def main():
    check_onset()
    coarse, fine = matched(1), matched(2)
    change = max(abs(a-b) for x, y in zip(coarse, fine) for a, b in zip(x, y))
    lin, dil = fine
    for name, result in zip(("linear", "exponential"), fine):
        print(name, result)
    ratio = dil.bc/lin.bc-1
    print("Relative difference in normalized shadow radii", ratio)
    require(abs(lin.F-.3390121470) < 5.e-11 and abs(lin.abar-1.0308106717) < 5.e-11,
            "common data")
    for sol, g, fast, rc, bc in ((lin, .080562, 1.13949, 2.88836, 5.10027),
                                 (dil, .097848, 1.11205, 2.90856, 5.12215)):
        require(abs(sol.g-g) < 5.e-7 and abs(sol.fast-fast) < 5.e-6 and
                abs(sol.rc-rc) < 5.e-6 and abs(sol.bc-bc) < 5.e-6, "matched table")
    require(abs(ratio-.00429) < 5.e-6 and abs(dil.edge-1.00218) < 5.e-6, "separation")
    require(abs(lin.M-.534573) < 5.e-7 and abs(dil.M-.538377) < 5.e-7, "mass in horizon units")
    p0, low = turning(1)
    pmin, minimum = turning(2)
    threshold = solve(1, 1/3, 2)
    end = solve(1, .0001, 2)
    print("At onset", threshold)
    print("Near the mass minimum", pmin, minimum)
    print("Near the regularity limit", end)
    print("Relative mass excesses, onset and crossing",
          threshold.mass/minimum.mass-1, dil.mass/minimum.mass-1)
    require(abs(pmin-p0) < 2.e-5 and abs(pmin-.1628) < .00005, "turning parameter")
    require(abs(threshold.mass-1.203599) < 5.e-7 and
            abs(minimum.mass-1.202664) < 5.e-7, "dilatonic masses")
    require(abs(end.edge-1.006753) < 5.e-7, "first tangential zero")
    change = max(change, abs(low.mass-minimum.mass))
    previous = None
    for p in grid():
        sol = solve(1, p)
        if previous is not None:
            require(sol.edge >= previous.edge, "sampled tangential zeros")
            if p >= .17:
                require(sol.mass < previous.mass, "sampled primary branch")
            if p <= .15:
                require(sol.mass > previous.mass, "sampled secondary branch")
        previous = sol
        require(sol.mass >= minimum.mass-1.e-9, "sampled masses")
        if p < 1/3:
            require(1 < sol.edge < 1.00676 and sol.mass < threshold.mass, "sampled layer")
        check = solve(1, p, 2)
        change = max(change, abs(check.mass-sol.mass), abs(check.edge-sol.edge))
    print("Maximum change in matched data, mass estimates and zero radii", change)
    require(change < 1.e-8, "joint refinement")
    print("Matched pair and dilatonic branch reproduced.")


if __name__ == "__main__":
    main()
