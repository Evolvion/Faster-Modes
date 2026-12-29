#!/usr/bin/env python3
"""Shoot the quartic example at its exact critical horizon, r_h=1.
Use the background equations only. No stability assumption enters.
"""
from math import exp, log, sqrt
from scales import require


def rate(eta,x,s,y,phi):
    k=eta*exp(-2*x)/4
    lam=k*phi*(1-.6*phi*phi)
    mu=k*(1-1.8*phi*phi)
    d=4*lam*y
    h=1+s*d
    W=1-s
    sig=s*y*y/4
    U=(W+sig)/(2*h-d*W)
    b=1+d*U
    K=1-16*lam*lam*W*(3*b*W+2*sig)/(h*h)
    require(K>0 and s>0,"regular exterior sample")
    a=(1-d*(2*s+U)+d*d*s*(2*(h-b)*W-sig)/(4*h*h)-16*mu*sig)/K
    V=(sig-a*W)/(2*h)
    T=(b*V-a*U-sig)/h
    gb=-8*(W*T+2*U*V)
    return 1,-2*V,(lam*gb-(s+U-V)*y)/s,-y


def step(eta,w,h):
    def offset(v,d):
        return tuple(j+d*k for j,k in zip(w,v))
    a=rate(eta,*w)
    b=rate(eta,*offset(a,h/2))
    c=rate(eta,*offset(b,h/2))
    d=rate(eta,*offset(c,h))
    return tuple(i+h*(j+2*k+2*l+m)/6 for i,j,k,l,m in zip(w,a,b,c,d))


def shoot(ph,fine,check=False):
    eta=4/(sqrt(108)*ph*(1-.6*ph**2))
    mu=eta*(1-1.8*ph**2)/4
    x=1.e-7/fine
    w=(x,1.5*x,sqrt(3)*(1-(95/12+36*mu)*x),ph-sqrt(3)*x)
    end=10+log(fine)
    limits=[]
    for goal in (end-log(2),end):
        while w[0]<goal:
            h=min(.045*w[0],.0009 if w[0]<.5 else .006)/fine
            w=step(eta,w,min(h,goal-w[0]))
            if check:
                require(w[2]>0 and w[3]>0,"nodeless samples")
        limits.append(w[3]-w[2])
    return (4*limits[1]-limits[0])/3,eta,mu


def solve(fine):
    lo,hi=.60,.65
    a=shoot(lo,fine)[0]
    b=shoot(hi,fine)[0]
    require(a*b<0,"shooting bracket")
    for _ in range(14):
        ph=(lo*b-hi*a)/(b-a)
        y,eta,mu=shoot(ph,fine)
        if abs(y)<1.e-12:
            break
        if a*y<0:
            hi,b=ph,y
        else:
            lo,a=ph,y
    y,eta,mu=shoot(ph,fine,True)
    require(abs(y)<1.e-11,"asymptotic scalar")
    return ph,eta,mu


def main():
    a=solve(1)
    b=solve(2)
    require(max(abs(x-y) for x,y in zip(a,b))<1.e-7,"quartic shooting refinement")
    print("Critical quartic example, phi_h, eta/r_h^2, mu_h", *b)
    print("Maximum change under refinement",max(abs(x-y) for x,y in zip(a,b)))


if __name__=="__main__":
    main()
