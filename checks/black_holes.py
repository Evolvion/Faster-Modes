#!/usr/bin/env python3
"""Independent radial integration for the two tables in Papers A and B.

Use r_h=1 and alpha>0. Integrate F, p=dphi/dr and log(A/F) in r.
Curvatures here have units of inverse length squared, unlike Paper B's
dimensionless variables. Solve linearly for Z=F phi'' instead of solving
the eliminated equation for a in logarithmic radius. No external modules.
The sign and exterior theorems do not rely on samples.
"""
from math import exp, expm1, log, pi, sqrt
from typing import NamedTuple


class Background(NamedTuple):
    fp: float
    Z: float
    U: float
    V: float
    T: float
    W: float
    b: float
    a: float
    h: float
    ring: float


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def horizon(g):
    c = 2/(1+sqrt(1-96*g*g))
    plus = c*(3*c-1+sqrt((c-1)*(c+23)))/(2*(2-c))
    minus = c*c*(3-2*c)/((2-c)*plus)
    return c, sqrt(plus), minus


def geometry(g, r, f, p):
    """Metric equations first yield V=V0+V1*Z and T=T0+T1*Z."""
    W = (1-f)/r**2
    h = 1-4*f*g*p/r
    source = f*p*p/4
    denom = 4*r*g*p*W+2*h
    U = (W+source)/denom
    b = 1-4*r*g*p*U
    v0, v1 = (source-W)/denom, 4*g*W/denom
    t0 = (-source-U+(b-4*r*g*p*U)*v0)/h
    t1 = (4*g*U+(b-4*r*g*p*U)*v1)/h
    Z = (-(2*f/r+r*U)*p+(r*p+16*g*U)*v0+8*g*W*t0) / (
         1-(r*p+16*g*U)*v1-8*g*W*t1)
    V, T = v0+v1*Z, t0+t1*Z
    a = 1-4*g*Z+4*r*g*p*V
    return Background(-2*r*V, Z, U, V, T, W, b, a, h, r*r*U-f)


def initial(g, eps):
    c = horizon(g)[0]
    p0 = -12*g*c
    # At the regular horizon F p' = Z vanishes. Differentiate once
    # to recover p'_h, evaluating the partials by complex steps.
    step = 1.e-24
    u = 1j*step
    along = geometry(g, 1+u, c*u, p0).Z.imag/step
    slope = geometry(g, 1, 0, p0+u).Z.imag/step
    ph1 = along/(c-slope)
    return (1+eps, c*eps, p0+eps*ph1, 0.0)


def derivative(g, state):
    r, f, p, _ = state
    v = geometry(g, r, f, p)
    return 1, v.fp, v.Z/f, 2*r*(v.U+v.V)/f


def shift(state, ds, step):
    return tuple(x+step*v for x, v in zip(state, ds))


def advance(g, state, step):
    a = derivative(g, state)
    b = derivative(g, shift(state, a, step/2))
    c = derivative(g, shift(state, b, step/2))
    d = derivative(g, shift(state, c, step))
    return shift(state, tuple((i+2*j+2*k+l)/6 for i, j, k, l in zip(a,b,c,d)), step)


def data(g, state):
    r, f, p, _ = state
    return geometry(g, r, f, p)


def slopes(g, state):
    """A positive rescaling of W' and the logarithmic derivative of W_T."""
    r, f, p, _ = state
    v = data(g, state)
    Up = (v.T-v.U-r*r*v.U*(v.U+v.V)/f)/r
    bp = -4*g*((p+r*v.Z/f)*v.U+r*p*Up)
    hp = -4*g*((v.fp*p+v.Z)/r-f*p/r**2)
    return v.ring, 2*v.ring/(r*f)+bp/v.b-hp/v.h


def event(g, state, step, index):
    lo, hi = 0., step
    for _ in range(45):
        mid = (lo+hi)/2
        if slopes(g, advance(g, state, mid))[index] > 0:
            lo = mid
        else:
            hi = mid
    return advance(g, state, (lo+hi)/2)


def angular(g, v):
    def mix(a,b,c):
        return 16*g*g*(2*(a*a+b*b+c*c)-(a+b+c)**2)
    a, b, h = v.a, v.b, v.h
    U,V,T,W = v.U, v.V, v.T, v.W
    A = -a*h*h+mix(a*W,h*V,h*V)
    C = -b*a*h+mix(-b*V,a*U,h*T)
    Qlight = mix((h-b)*V, a*(W+U), h*(V+T))
    B = Qlight-A-C
    require(A < 0 and B*B >= 4*A*C, "angular polynomial")
    w = (-B-sqrt(B*B-4*A*C))/(2*A)
    return sqrt(w), C/(A*w), Qlight


def inversion(s, speed):
    """Inputs only F_c and a_bar at the photon sphere on the linear branch."""
    z = 1/speed**2
    W = 1-s
    j = 3*s-1
    V = (j-z*W)/2
    T = -z-V
    B = -8*(W*T+2*s*V)
    C = B/(16*s*j)
    t = (1-z)/(2+sqrt(4-C*(1-z)))
    b = 1/(1-t)
    a = z*b
    y = sqrt(4*b*j/s)
    lam = (b-1)/(4*s*y)
    # All curvature slots in this call are scaled by r_c^2.
    v = Background(-2*V, 0, s, V, T, W, b, a, b, 0)
    return lam, a, b, y, *angular(lam, v)[:2]


def exterior_sample(g, state):
    r, s, p, _ = state
    v = data(g, state)
    y = -r*p
    a,b,h = v.a,v.b,v.h
    u,w = v.U*r*r,v.W*r*r
    lam = g/r**2
    d = 4*lam*y
    sigma = s*y*y/4
    D = 1-16*lam**2*w*(3*b*w+2*sigma)/h**2
    Dhat = 1-16*lam**2*w*(3*a*w-2*sigma)/h**2
    require(0 < s < 1 and 0 < d < w and 0 < a < b < 2, "exterior inequalities")
    require(b-a > 2*d*s and y > 24*lam*u and Dhat >= D > 0, "barriers")
    require(v.U+v.V > 0 and v.T < 0, "curvature signs")
    if g <= 1/sqrt(108):
        require(y < sqrt(3) and .375 < a < b <= 1.5, "small-coupling bound")
    if b <= h:
        # Exact extremum of the transverse component over q(k)<=0.
        tilt = a*(h-b)/(h*(b-a))
        require(v.V+v.T+tilt*(v.U+v.V) < 0, "oblique sign")
    require(abs(a*w+2*h*v.V*r*r-sigma)<2e-12, "time equation")
    require(abs(2*h*u-b*w-sigma)<2e-12, "radial equation")
    require(abs(h*v.T-b*v.V+a*v.U+s*p*p/4)<2e-12, "angular equation")
    require(abs(v.Z+(2*s/r+r*(v.U-v.V))*p-8*g*(v.W*v.T+2*v.U*v.V)) < 4e-11,
            "scalar equation")


class Orbit(NamedTuple):
    rc: float
    rt: float
    speed: float
    F: float
    lam: float
    gap: float
    capture: float
    fast: float
    lower: float


def solution(g, step=.0004, eps=1.e-6, frac=.05, extend=False):
    state = initial(g, eps)
    roots = [[], []]
    last = slopes(g, state)
    while state[0] < 2.2:
        exterior_sample(g, state)
        dr = min(step, frac*(state[0]-1))
        nxt = advance(g, state, dr)
        now = slopes(g, nxt)
        for i in range(2):
            if last[i] > 0 >= now[i]:
                roots[i].append(event(g, state, dr, i))
        state, last = nxt, now
    if extend:
        while state[0] < 100:
            state = advance(g, state, min(.002*state[0],100-state[0]))
            exterior_sample(g, state)
    require([len(a) for a in roots] == [1,1], "sampled barrier count")
    ph, gr = (a[0] for a in roots)
    rc, fc, _, lc = ph
    rt, ft, _, lt = gr
    c, t = data(g, ph), data(g, gr)
    fast, lower, Qlight = angular(g, c)
    require(abs(c.b-c.h)<1e-12 and abs(c.ring)<1e-12, "ring contact")
    require(abs(Qlight-64*g*g*c.a*c.a/rc**4)<2e-12, "angular product")
    # lambda_c^2/omega_c^2 = -r_c^2 (R0101+R1313).
    # Supply the inverse with metric data only. Compare the recovered
    # value to the principal symbol as a separate test.
    speed = 1/sqrt(-rc*rc*(c.T+c.V))
    require(abs(speed**2-c.b/c.a)<2e-12, "optical identity")
    log_ratio = (lc-lt+log(fc/ft)+2*log(rt/rc)+log(t.h/t.b))/2
    capture = -expm1(log_ratio)
    require(rt < rc and capture > 0 and speed > 1 and fast > 1, "ordering")
    reconstructed = inversion(fc, speed)
    actual = g/rc**2, c.a, c.b, -rc*ph[2], fast, lower
    require(max(abs(x-y) for x,y in zip(actual, reconstructed))<2.e-10, "two-data reconstruction")
    return Orbit(rc, rt, speed, fc, reconstructed[0], exp(-2*pi/speed), capture, fast, lower)


SAMPLES = (.001, .02, .05, .08, .095, 1/sqrt(108), .100)


def main():
    maximum = 0.
    print("gamma      sqrt(x+)        x-         v+(rc)       rc         rT       v_rad       gap ratio     1-bT/bc         F_c       alpha/rc^2")
    for g in SAMPLES:
        _, fast, slow = horizon(g)
        coarse = solution(g, .0008, 2.e-6, .08)
        fine = solution(g, .0004, 1.e-6, .04, True)
        maximum = max(maximum, *(abs(x-y) for x,y in zip(fine,coarse)))
        print(f"{g:5.3f}   {fast:12.9f} {slow:12.9f} {fine.fast:12.9f}"
              f" {fine.rc:11.8f} {fine.rt:11.8f} {fine.speed:11.8f}"
              f" {fine.gap:12.9f} {fine.capture:12.6e} {fine.F:12.9f} {fine.lam:12.9f}")
    print(f"  Maximum change under joint refinement: {maximum:.3g}")
    require(maximum<1.e-7, "refinement")
    solution(.1018, .0004, 1.e-7, .04, True)
    print("  Additional exterior samples at gamma=0.1018 passed.")


if __name__ == "__main__":
    main()
