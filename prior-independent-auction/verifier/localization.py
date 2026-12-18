"""Verify localization of any violating minimizer. Run with python-flint 0.9.0."""
from functools import lru_cache
from fractions import Fraction as F
from saddle_certificate import R, ctx, root, obj, coeff
if not __debug__:raise RuntimeError("Enable assertions")
X=root()
g,l,w=X[:3]; r=1/l;rho=obj(X)
def inside(x,s,t):
    assert R(s)<x<R(t)
inside(g,'.91354971197753','.91354971197754')
inside(r,'2.19698245506731','2.19698245506732')
inside(w,'.33117730405162','.33117730405163')
inside(rho,'.53213640314015','.53213640314016')
D=(rho-1+2*w)/(2*w);h=g*g
def Rq(x):return R(x.numerator)/x.denominator
def interval(u,v):return Rq(u).union(Rq(v))
@lru_cache(None)
def base(x):
    q=Rq(x);y=1-q;e=g+(1-g)*q;b=1+(r-1)*q
    G=g*(q/e+(-e.log()-(1-g)*y)/y/(1-g)**2)
    K=r/(r-1)*(1/b-(r/b).log()/y/(r-1))
    Gp=g*(g/e**2+(-e.log()-(1-g)*y)/y**2/(1-g)**2-1/e)
    Kp=r/(r-1)*(-(r-1)/b**2+1/b/y-(r/b).log()/y**2/(r-1))
    A=(1-2*w-rho*(2-q))/(2*w)+G+K
    Ap=rho/(2*w)+Gp+Kp
    return A/q,Ap*q-A
def br(z,q):return r*(1-q)/(1+(r*z-1)*q)**2
def WQ(z,q,b):
    u=r*z-1; B=br(z,q)
    return B*(b+2*q*(u+1)/(1+u*q)),r*(1+(2-q)*u)/(1+u*q)**3
def top(q,C):
    def term(a,c,u,v,d,e,J,Jp):
        t=(C.lower()*a.lower()/c.upper()).union(C.upper()*a.upper()/c.lower())
        beta,bp=[x.union(y)for x,y in zip(coeff(t.lower()-1),coeff(t.upper()-1))][:2]
        Z=(1-g)/(a*c)
        B=d*C*(1-beta)+e*beta
        I=Z*J*B
        Iq=Z*((Jp-J*(u/a+v/c))*B+J*(e-d*C)*bp*t*(u/a-v/c))
        I2=Z*J*(B-(1-C)*(d*C*(1-beta)+(e-d*C)*bp*t))
        return I,Iq,I2
    A=term(1+(r*g-1)*q,1+(r-1)*q,r*g-1,r-1,1,1,r*(1-q),-r)
    B=term(g,g+(1-g)*q,0,1-g,g,1,g*q,g)
    return [x+y for x,y in zip(A,B)]
def sample(qa,qb,ca,cb):
    q=interval(qa,qb); C=interval(ca,cb)
    b=(1-C)/(C*(1-g))
    A,a=base(qa);B,c=base(qb)
    F=A.union(B)+R(0,'1.0')*(r*(r-1)*Rq(qb-qa)**2/(4*Rq(qa)))
    Fp=a.union(c)/q**2
    T,Tp,T2=top(q,C)
    f=Fp+Tp
    d=(1+2*b)*F-D-g*(1-C)/(1-g)+g*C*br(g,q)+(1+b)*T2+b*T
    W,Q=WQ(g,q,b)
    return q,C,b,f,d,W/Q

def test(q,C,b,f,d,L,t,N=16):
    zz=t;dz=(g-t)/N; v=R(0);w0=R(0)
    rem=d+L*f
    for i in range(N):
        zr=t+(i+1)*dz
        z=zz.union(zr)
        W,Q=WQ(z,q,b)
        f=f-dz*Q*v
        d=d+dz*W*v
        rem=rem+dz*(W-L*Q).max(R(0))*v
        if i<N-1:
            w0=w0+dz*(br(g*zr,q)-D/(1+b*(1-g*zr)))/zr
            v=w0.max(v*(N-i)/(N-i-1+v/C)).lower()
        zz=zr
    return f<0 or d>0 or rem>0
def run(qa,qb,ca,cb,t,depth=0):
    if t is None and qa>=F('.105') and qb<=F('.132') and ca>=F('.28') and cb<=F('.8'):return 0
    q,C,b,f,d,L=sample(qa,qb,ca,cb)
    if f<0 or d>0 or d+L*f>0:return 1
    if t is not None:
        if test(q,C,b,f,d,L,t):return 1
    if depth>28:
        print('miss',float(qa),float(qb),float(ca),float(cb),f,d);raise ValueError
    if 20*(qb-qa)>=cb-ca:
        qm=(qa+qb)/2
        return run(qa,qm,ca,cb,t,depth+1)+run(qm,qb,ca,cb,t,depth+1)
    cm=(ca+cb)/2
    return run(qa,qb,ca,cm,t,depth+1)+run(qa,qb,cm,cb,t,depth+1)
if __name__=="__main__":
    print(run(F('.05'),F('.27'),F('.05'),F('1'),None))
    print(run(F('.105'),F('.132'),F('.28'),F('.8'),R('.64')))
