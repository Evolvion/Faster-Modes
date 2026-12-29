#!/usr/bin/env python3
"""Check the critical nonlinear horizon in the original metric equations.

Use x=log(r/r_h), r_h=1 and z=(phi_h-phi)/sqrt(3). A rational input
polynomial L(z) specifies f'(phi)/sqrt(3). The formal solution uses
V=(sigma-aW)/(2h) together with the radial Hessian entry, followed
by the scalar equation. No formula for the horizon response is used
in generating the data.
"""
from fractions import Fraction as F
from math import factorial


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


class Series(tuple):
    """Truncated power series with coefficients of x^j, no factorials."""
    def __new__(cls, data):
        vals = [F(data)] if isinstance(data, (int, F)) else list(map(F,data))
        return super().__new__(cls, (vals+[F(0)]*N)[:N])

    def __add__(self, other):
        return Series(a+b for a,b in zip(self, Series(other)))

    __radd__=__add__

    def __neg__(self):
        return Series(-v for v in self)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        if isinstance(other, (int,F)):
            return Series(v*other for v in self)
        return Series(sum(self[i]*other[j-i] for i in range(j+1)) for j in range(N))

    __rmul__=__mul__

    def __truediv__(self, other):
        out=[]
        for j in range(N):
            out.append((self[j]-sum(other[j-i]*v for i,v in enumerate(out)))/other[0])
        return Series(out)

    def derivative(self):
        return Series(j*self[j] for j in range(1,N))

    def integral(self):
        return Series([0]+[self[j]/(j+1) for j in range(N-1)])

    def at(self, z):
        ans=Series(0)
        for coeff in reversed(self):
            ans=ans*z+coeff
        return ans


def field(L,s,Y):
    e=Series(F((-2)**i,factorial(i)) for i in range(N))
    z=Y.integral()
    l=e*L.at(z)
    mu=-e*L.derivative().at(z)
    W=1-s
    d=12*l*Y
    h=1+d*s
    sig=F(3,4)*s*Y*Y
    U=(W+sig)/(2*h-d*W)
    b=1+d*U
    a0=1-12*l*s*(Y-Y.derivative())-16*mu*sig
    V=(sig-W*a0)/(2*h-d*W)
    a=a0-d*V
    T=(b*V-a*U-sig)/h
    gb=-8*(W*T+2*U*V)
    res=s*Y.derivative()-l*gb+(s+U-V)*Y
    return res,V,(W,U,V,T,a,b,h,l)


def solve(coeff):
    global N
    N=len(coeff)
    L=Series(coeff)
    s=Series(0)
    Y=Series(1)
    for i in range(1,N):
        res,V,_=field(L,s,Y)
        s=(-2*V).integral()
        s=Series(s[:i+1])
        x=Series([0]*i+[1])
        r0=field(L,s,Y)[0][i]
        r1=field(L,s,Y+x)[0][i]
        Y=Y-x*(r0/(r1-r0))
    res,V,items=field(L,s,Y)
    W,U,V,T,a,b,h,l=items
    require(not any(res) and s==(-2*V).integral(), "radial equations")
    # Independent curvature expression T=U'-U+U(U+V)/s.
    require(not any(s*(U.derivative()-U-T)+U*(U+V)), "angular curvature")
    def mix(x,y,z):
        p=x+y+z
        return 48*l*l*(2*(x*x+y*y+z*z)-p*p)
    A=-a*h*h+mix(a*W,h*V,h*V)
    C=-b*a*h+mix(-b*V,a*U,h*T)
    B=mix((h-b)*V,a*(U+W),h*(V+T))-A-C
    require((A[0],B[0],C[0])==(F(-1,2),F(21,4),0), "angular threshold")
    w=Series(0)
    for i in range(1,N):
        w=w-Series([0]*i+[(A*w*w+B*w+C)[i]/B[0]])
    require(not any(A*w*w+B*w+C), "slow angular root")
    return w,Y,a,b,C


def main():
    for mu in [F(-1),F(-1,4),-F(23,108),F(0),F(1,5)]:
        w,Y,a,b,C=solve([F(1,18),-mu,F(0)])
        require((w[1],Y[1],a[1],b[1],C[1])==
                ((92+432*mu)/7,-F(95,12)-36*mu,-F(93,4)-243*mu/2,
                 -F(35,4)-81*mu/2,-69-324*mu), "horizon slope")
    data=[F(1,18), F(23,108), F(0), F(-1,7), F(3,8), F(0), F(4,5)]
    w=solve(data)[0]
    require(w[1]==0 and w[2]==F(5723,168), "double contact")
    for j in range(1,len(data)):
        more=data.copy()
        more[j]+=F(1,3)
        v=solve(more)[0]
        require(w[:j]==v[:j] and v[j]-w[j]==-F(36,7)*(j+3), "response")
    print("Nonlinear critical horizon. Five slopes, double contact and orders 1 to 6 verified.")


if __name__=="__main__":
    main()
