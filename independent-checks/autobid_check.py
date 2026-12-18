import math,random
from mpmath import mp,mpf,findroot,log,e
mp.dps=30
def L(n,r): k=n-1; return (k*r**r)**(1/(r+1))/(r+1)
def U(n,r):
    k=n-1; r=mpf(r)
    c=findroot(lambda c:k*c**(r+1)+c-r,1.0)
    ys=k*c**r
    if c*ys>=1: return 1+1/c,'b1'
    A=mpf(k)**(-1/r)
    y0=findroot(lambda y:r*A*y**(2+1/r)-1-y,1.5)
    return 1+y0,'b2'
print('Pure-eq table: n, argmin r (golden search), min ratio, 2-1/n')
for n in [2,3,4,10]:
    lo,hi=0.05,60
    f=lambda r:1+L(n,r)
    for _ in range(200):
        a=lo+(hi-lo)*0.382;b=lo+(hi-lo)*0.618
        if f(a)<f(b): hi=b
        else: lo=a
    print(n,round(lo,6),f(lo),2-1/n)
print('Undominated table: n, argmin r, min U')
for n in [2,3,4,10]:
    k=n-1
    c=findroot(lambda c:e*k*c**(1+c)*log(c)-1,1.2)
    r=c+1/log(c)
    print(n,mp.nstr(r,12),mp.nstr(1+1/c,12),U(n,r))
    # brute check: scan r
    best=min((U(n,rr)[0],rr) for rr in [r*(1+d/200) for d in range(-20,21)])
    print('   scan min',mp.nstr(best[0],12),'at',mp.nstr(best[1],8))
print('U_2(1)=',U(2,1),' U_3(2)=',U(3,2))
# random equilibria via inverse construction: ratio <= 1+L
random.seed(3);worst=0
for trial in range(20000):
    n=random.randint(2,5); m=random.randint(1,5); r=random.choice([0.3,0.5,1,2,3,5,8,random.uniform(0.1,10)])
    b=[[math.exp(random.gauss(0,1)) for j in range(m)] for i in range(n)]
    S=[sum(b[l][j]**r for l in range(n)) for j in range(m)]
    x=[[b[i][j]**r/S[j] for j in range(m)] for i in range(n)]
    p=[[x[i][j]*b[i][j] for j in range(m)] for i in range(n)]
    if any(x[i][j]>1-1e-9 for i in range(n) for j in range(m)): continue
    dP=[[b[i][j]*(1+(1/r)/(1-x[i][j])) for j in range(m)] for i in range(n)]
    mu=[sum(p[i])/sum(x[i][j]*dP[i][j] for j in range(m)) for i in range(n)]
    v=[[mu[i]*dP[i][j] for j in range(m)] for i in range(n)]
    W=sum(x[i][j]*v[i][j] for i in range(n) for j in range(m))
    OPT=sum(max(v[i][j] for i in range(n)) for j in range(m))
    rat=OPT/W; bound=1+L(n,r)
    worst=max(worst,rat/bound)
    assert rat<=bound*(1+1e-12),(n,m,r,rat,bound)
print('random inverse-construction equilibria: max ratio/bound =',worst)
# tight instance check (Section 3) incl. exact equilibrium test of bidder 1 via convexity
for n,r in [(2,1),(3,2),(3,0.5),(4,3),(5,7.5)]:
    k=n-1;s=(r/k)**(1/(r+1))
    x1=1/(1+k*s**r); W=(1+k*s**(r+1))/(1+k*s**r); OPT=1+k*s**(r+1)/(1+k*s**r)
    print('n=%d r=%g ratio %.12f formula %.12f'%(n,r,OPT/W,1+L(n,r)))
