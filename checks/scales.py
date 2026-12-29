#!/usr/bin/env python3
"""Independent radial integration in log(r/r_h) for both manuscripts.

Evolve F and y here. The other radial code evolves phi' and the lapse
as functions of areal radius. This code estimates masses by extrapolating
r(1-F)/2 linearly in 1/r. Floating-point comparisons are diagnostics.
"""
from math import exp, log, sqrt, pi
def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def rhs(g,x,s,y):
    lam=g*exp(-2*x)
    d=4*lam*y
    h=1+s*d
    W=1-s
    sig=s*y*y/4
    U=(W+sig)/(2*h-d*W)
    b=1+d*U
    K=1-16*lam*lam*W*(3*b*W+2*sig)/(h*h)
    a=(1-d*(2*s+U)+d*d*s*(2*(h-b)*W-sig)/(4*h*h))/K
    V=(sig-a*W)/(2*h)
    T=(b*V-a*U-sig)/h
    gb=-8*(W*T+2*U*V)
    return -2*V,(lam*gb-(s+U-V)*y)/s,U-s,1/sqrt(-T-V) if T+V<0 else None


def step(g,state,h):
    x,s,y=state
    a,b=rhs(g,x,s,y)[:2]
    c,d=rhs(g,x+h/2,s+a*h/2,y+b*h/2)[:2]
    e,f=rhs(g,x+h/2,s+c*h/2,y+d*h/2)[:2]
    j,k=rhs(g,x+h,s+e*h,y+f*h)[:2]
    return x+h,s+h*(a+2*c+2*e+j)/6,y+h*(b+2*d+2*f+k)/6


def solution(p,refine=1,mass=False):
    """p=sqrt(1-96 gamma^2), always positive. r_h=1."""
    g=sqrt((1-p*p)/96)
    c=2/(1+p)
    x=1.e-10*p*p/refine
    state=x,c*x,12*g*c
    while state[0]<1:
        h=min(.0004,.02*state[0])/refine
        after=step(g,state,h)
        if rhs(g,*after)[2]<=0:
            lo,hi=0,h
            for _ in range(44):
                mid=(lo+hi)/2
                if rhs(g,*step(g,state,mid))[2]>0:
                    lo=mid
                else:
                    hi=mid
            state=step(g,state,(lo+hi)/2)
            break
        state=after
    else:
        raise ArithmeticError("photon sphere not bracketed")
    speed=rhs(g,*state)[3]
    ring=(g,exp(state[0]),state[1],speed)
    if not mass:
        return ring
    values=[]
    for r in (2048.,4096.,8192.):
        end=log(r)
        while state[0]<end:
            state=step(g,state,min(.003/refine,end-state[0]))
        values.append(r*(1-state[1])/(2*sqrt(g)))
    m1,m2=[2*b-a for a,b in zip(values,values[1:])]
    require(abs(m1-m2)<2.e-7,"ADM extrapolation")
    return ring+((4*m2-m1)/3,)


def main():
    masses=[]
    for p in (1/3,.01,.001,.0001):
        coarse=solution(p,1,True)
        fine=solution(p,2,True)
        require(max(abs(a-b) for a,b in zip(coarse,fine))<2.e-8,"integration refinement")
        g,rc,F,speed,m=fine
        masses.append(m)
        print(f"p={p:.7f}   gamma={g:.10f}   rc={rc:.10f}   "
              f"F={F:.12f}   a_bar={speed:.12f}   ADM/sqrt(alpha)={m:.9f}")
        if p==1/3:
            require(1.043681333108<speed<1.043681333109,"optical enclosure")
            require(.341285160187<F<.341285160188,"metric enclosure")
            require(abs(exp(-2*pi/speed)-.00242915)<5.e-9,"gap")
    require(abs(masses[0]-1.77913)<5.e-6 and abs(masses[-1]-1.75334)<5.e-6,"masses")
    require(abs(masses[-1]-masses[-2])<5.e-6,"approach to endpoint")
    print("Mass scales and critical photon values reproduced.")


if __name__=="__main__":
    main()
