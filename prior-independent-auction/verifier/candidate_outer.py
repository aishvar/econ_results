
"""Rational lower certificate for two-bidder auctions. Standard Python >=3.8, no third-party dependencies."""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache

if not __debug__:raise RuntimeError('enable assertions')
# Independent outward constants enclosing saddle_certificate.py's root.
g0,g,r,r1,c,c1,target=map(Q,('0.91354971197753','0.91354971197754','2.19698245506731','2.19698245506732','0.33117730405162','0.33117730405163','0.53213640314016'))
a=1-2*c1
D=(target-a)/(2*c)
qmax=Q(8,10)
assert g0*r>1 and a+c*g0>=2*c1*r1*qmax/(1+(r1-1)*qmax) and a+c*g0>=target*(2-qmax)
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
@lru_cache(None)
def base(q):
    y=1-q
    G=2*g0*sum((q+y/(i+2))*((1-g)*y)**i for i in range(11))
    h=(r-1)/r1
    K=2/r1*sum(Q(i,i+1)*y*(h*y)**(i-1) for i in range(1,33))
    return a+c*(G+K)-target*(2-q)
def Bmin(lo,hi):
    h=lambda z:r*(1-hi)/(1+(r1*z-1)*hi)**2
    return min(h(g),h(1)+g0*g0*lo/(g+(1-g)*hi)**2)
def bellman(B,N=1024,T=10**14):
    b=floor(B*T); d=min(ceil(D*T),b)
    assert b>=d>=0
    h=g.numerator; k=g.denominator
    W=0
    for j in range(1,N+1):
        temp=T*(k-h)*(b*N*j - d*j*j + W*N*N)
        y=isqrt(temp//(h*j*j))
        if y<T:
            W+=-((-h*j*(T-y)**2)//(k*T*N*N))
    return Q(W,T)+max(0,D-Q(d,T))
def check(lo,hi):
    w=bellman(Bmin(lo,hi))
    test=min(base(u)-2*c1*u*w for u in (lo,hi))-c1*r1*(r1-1)*(hi-lo)**2/2
    if test>0:
        return 1, (test,lo,hi)
    assert hi-lo>Q(1,10**6),('unverified',lo,hi,float(test))
    mid=(hi+lo)/2
    m,f=check(lo,mid)
    n,e=check(mid,hi)
    return m+n,min(f,e)
if __name__=='__main__':
    for lo,hi in [(Q(0),Q(1,20)),(Q(27,100),qmax)]:
        n, (gap, x, y) = check(lo,hi)
        print('PASS on',lo,hi,'leaves',n,'minimum certified slack (approximately)',float(gap))
    for i in range(22):
        lo=Q(5+i,100); hi=lo+Q(1,100)
        assert min(base(u)-2*c1*u*Q(1,20) for u in (lo,hi))>=c1*r1*(r1-1)*(hi-lo)**2/2
    print('PASS on 22 middle q-intervals: F>=1/20')
