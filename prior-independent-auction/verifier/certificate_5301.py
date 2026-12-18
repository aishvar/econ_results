
"""Rational lower certificate for two-bidder auctions. Standard Python >=3.8, no third-party dependencies."""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache

g,r,c,target = map(Q,('0.932','2.285','0.283','0.5301'))
a=1-2*c
D=(target-a)/(2*c)
qmax=Q(7,10)
assert g*r>1 and a+c*g>=2*c and a+c*g>=target*(2-qmax)
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
@lru_cache(None)
def base(q):
    y=1-q
    G=2*g*sum((q+y/(i+2))*((1-g)*y)**i for i in range(11))
    h=(r-1)/r
    K=2/r*sum(Q(i,i+1)*y*(h*y)**(i-1) for i in range(1,33))
    return a+c*(G+K)-target*(2-q)
def Bmin(lo,hi):
    h=lambda z:r*(1-hi)/(1+(r*z-1)*hi)**2
    return min(h(g),h(1)+g*g*lo/(g+(1-g)*hi)**2)
def bellman(B,N=512,T=10**12):
    b=floor(B*T); d=ceil(D*T)
    assert b>=d>=0
    h=g.numerator; k=g.denominator
    W=0
    for j in range(1,N+1):
        temp=T*(k-h)*(b*N*j - d*j*j + W*N*N)
        y=isqrt(temp//(h*j*j))
        if y<T:
            W+=-((-h*j*(T-y)**2)//(k*T*N*N))
    return Q(W,T)
def check(lo,hi):
    w=bellman(Bmin(lo,hi))
    test=min(base(u)-2*c*u*w for u in (lo,hi))-c*r*(r-1)*(hi-lo)**2/2
    if test>0:
        return 1, (test,lo,hi)
    assert hi-lo>Q(1,10**6),('unverified',lo,hi,float(test))
    mid=(hi+lo)/2
    m,f=check(lo,mid)
    n,e=check(mid,hi)
    return m+n,min(f,e)
if __name__=='__main__':
    n,(margin,lo,hi)=check(Q(0),qmax)
    print('Verified lower bound:', target, '=', float(target))
    print('Accepted boxes:',n,'Minimum certified surplus / q (display only):',float(margin))
    print('Least-margin interval:',lo,hi)

