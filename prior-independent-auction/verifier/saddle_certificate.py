"""
Outward-rounded replay for the unrestricted regular-bidder upper bound,
stationary point, and checks on its local stability.
Dependency: python-flint 0.9.0. Run with assertions enabled.
"""
from flint import arb as R, arb_mat as Mat, ctx
ctx.prec=224
def outer(u,v): return u*v.transpose()
class J:
    """Value, first derivatives and Hessian on a ball box."""
    def __init__(self,x,g,h):self.x=x;self.g=g;self.h=h
    def __add__(self,b):
        if type(b)!=J:return J(self.x+b,self.g,self.h)
        return J(self.x+b.x,self.g+b.g,self.h+b.h)
    __radd__=__add__
    def __neg__(self):return J(-self.x,-self.g,-self.h)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        if type(b)!=J:return J(self.x*b,self.g*b,self.h*b)
        s=outer(self.g,b.g)
        return J(self.x*b.x,self.g*b.x+b.g*self.x,self.h*b.x+b.h*self.x+s+s.transpose())
    __rmul__=__mul__
    def op(self,f,a,b):return J(f,self.g*a,self.h*a+outer(self.g,self.g)*b)
    def inv(self):
        r=1/self.x
        return self.op(r,-r*r,2*r*r*r)
    def __truediv__(self,b):return self*(b.inv() if type(b)==J else 1/R(b))
    def __rtruediv__(self,b):return self.inv()*b
def jets(X):
    n=len(X)
    return [J(R(x),Mat(n,1,[int(i==j)for j in range(n)]),Mat(n,n)) for i,x in enumerate(X)]
def val(a):return a.x if isinstance(a,J) else R(a)
def coeff(e):
    # Integral alpha = int_0^1 (1+e)u/(1+eu) du; alpha', alpha'' alternate.
    assert e>-1
    if e.abs_upper()<R('0.01'):
        v=R(0);f=R(0);g=R(0)
        for j in range(36,-1,-1):
            m=R(j+1);c=(-1)**j
            v=e*v-c/(m*(m+1))
            f=e*f+c*m/((m+1)*(m+2))
            g=e*g-c*m*(m+1)/((m+2)*(m+3))
        rem=R(0,'1.02e-74')
        return 1+v+rem,f+rem,g+rem
    A=e-e.log1p()
    H=(1+e)*A/(e*e)
    Hp=(e*e-(e+2)*A)/(e*e*e)
    Hpp=((2*e+6)*A-e*e*(2*e+3)/(1+e))/(e*e*e*e)
    return H,Hp,Hpp
def alpha(z):
    e=val(z)
    a,b,c=[i.union(j) for i,j in zip(coeff(e.lower()),coeff(e.upper()))]
    if isinstance(z,J):return z.op(a,b,c)
    return a
def integral(x,y,Ax,Ay,Dx,Dy):
    beta=alpha((Ay/Dy)*(Dx/Ax)-1)
    return (y-x)/(Dx*Dy)*((1-beta)*x/Ax+beta*y/Ay)
def shape(X):
    g,L,w,q,u,a,b,p=X
    h=1/u;v=1/a
    seg=[(1-q,q),(1+b,-b),(1+b+(p-b)*a,-p)]
    return h,v,seg
def kernel(X,t,markup=False,idx=None):
    """K_t/q for discount t; K_{1/t}/q for markup, left/right limits at 1."""
    g,L,w,q,u,a,b,p=X
    h,v,seg=shape(X)
    zero=R(0);one=R(1)
    if idx is None:idx=sum(val(t)>val(z) for z in (u,a,u/a))
    # partition endpoints at x=v_j and x=v_j/t
    cuts= [ [(zero,0,0),(one,1,0),(v,2,0),(h,0,0)],
            [(zero,0,0),(one,1,0),(v,2,0),(1/t,2,1),(h,0,0)] if idx==1 else [],
            [(zero,0,0),(one,1,0),(1/t,1,1),(v,2,1),(h,0,0)] if idx==2 else [],
            [(zero,0,0),(one,1,0),(1/t,1,1),(v,2,1),(v/t,2,2),(h,0,0)] if idx==3 else []][idx]
    result=0
    for (x,i,j),(y,_,_) in zip(cuts,cuts[1:]):
        di,ei=seg[i]
        dj,ej=seg[j]
        if markup:
            ax=di*x+ei;ay=di*y+ei;dx=dj*(t*x)+ej;dy=dj*(t*y)+ej
            result+=dj*integral(x,y,ax,ay,dx,dy)
        else:
            ax=dj*(t*x)+ej;ay=dj*(t*y)+ej;dx=di*x+ei;dy=di*y+ei
            result+=di*integral(x,y,ax,ay,dx,dy)
    if not markup:
        i=cuts[-2][-1]
        d,e=seg[i];dh,eh=seg[-1]
        result+=h/(dh*h+eh)/(d*(t*h)+e)
    return result*2*t*q
def unscaled(X):
    g,L,w,q,u,a,b,p=X
    d=1+b*(1-a)
    S=(a-u)/(d*(d+p*(a-u)))+(1-a)/d
    return 1+q*S,2-q+q*S
def obj(X):
    g,L,w,q,u,a,b,p=X
    spa,opt=unscaled(X)
    return ((1-2*w)*spa+(kernel(X,g)+kernel(X,L,True))*w)/opt
def pd(A):
    """Sylvester criterion checked by leading principal minors."""
    n=A.nrows()
    minors=[Mat([[A[i,j]for j in range(t)] for i in range(t)]).det() for t in range(1,n+1)]
    assert all(d>0 for d in minors),minors
    return minors
def root(verbose=False):
    X=list(map(R,['.913549712','.45516977','.331177304','.116095892','.73963652','.84371168','16.32105987','114.12898287']))
    for k in range(6):
        P=obj(jets(X))
        if verbose:print('resid',max(float(y.abs_upper()) for y in P.g.entries()),P.x)
        d=P.h.solve(P.g).entries()
        X=[(x-y).mid() for x,y in zip(X,d)]
    rad=R(0,'1e-35')
    box=[x+rad for x in X]
    A=obj(jets(X)); B=obj(jets(box))
    s=B.h.solve(A.g).entries()
    inner=[x-y for x,y in zip(X,s)]
    assert all(v.contains_interior(e) for v,e in zip(box,inner))
    assert not B.h.det().contains(0)
    g,L,w,q,u,a,b,p=box
    assert 0<L<u<a<u/a<g<1 and L<g and 0<q<1 and 0<b<p and 0<w<R('.5')
    pd(Mat([[B.h[i,j] for j in range(3,8)] for i in range(3,8)]))
    pd(Mat([[-B.h[i,j] for j in range(2)] for i in range(2)]))
    return inner


import time
def threshold(X):
    g,L,w,q,u,a,b,p=X
    limit1=kernel(X,g);limit2=kernel(X,L,True);spa,opt=unscaled(X)
    pivot=R(50)/53
    assert limit2<spa and kernel(X,R(1),True,3)<spa
    assert 0<L<u<a<u/a<g<pivot<1
    t0=time.time()
    def test(lo,hi,idx,mode):
        # mode=0 discount max, mode=1 markup max for t<=50/53, mode=2 increasing for t>=50/53
        ref=g if mode==0 else L
        goal=limit1 if mode==0 else limit2
        num=[0]*5
        def step(l,h,depth):
            assert depth<70,(l,h)
            x=l.union(h)
            if depth<5:
                t=(l+h)/2
                step(l,t,depth+1);step(t,h,depth+1)
                return
            try:
                H=kernel(X,J(x,Mat([[1]]),Mat([[0]])),mode!=0,idx)
                if mode==2:
                    if H.g[0,0]>0:num[4]+=1;return
                else:
                    if H.x<goal:num[0]+=1;return
                    if H.g[0,0]>0 and kernel(X,h,mode!=0,idx)<goal:num[1]+=1;return
                    if H.g[0,0]<0 and kernel(X,l,mode!=0,idx)<goal:num[2]+=1;return
                    if idx==(0 if mode==1 else 3) and H.h[0,0]<0 and (x.contains(ref) or kernel(X,J(x.union(ref),Mat([[1]]),Mat([[0]])),mode!=0,idx).h[0,0]<0):num[3]+=1;return
            except (AssertionError,ZeroDivisionError):pass
            t=(l+h)/2
            step(l,t,depth+1);step(t,h,depth+1)
        step(lo,hi,0)
        print('mode',mode,'idx',idx,'boxes',num,'time %.2f'%(time.time()-t0),flush=True)
    for i,(l,h) in enumerate(zip([R(0),u,a,u/a],[u,a,u/a,R(1)])):
        if i>0:test(l,h,i,0)
        test(l,pivot if i==3 else h,i,1)
    test(pivot,R(1),3,2)

def weights(X):
    g,L,w,q,u,a,b,p=X
    d=1+b*(1-a);A=d+p*a
    quantiles=[q*u/(A-p*u),q*a/d,q]
    slopes=[1/u,p/A,b/(1+b),-q/(1-q)]
    mass=[z*(1-z)*(x-y)/(q*unscaled(X)[0])for z,x,y in zip(quantiles,slopes,slopes[1:])]
    assert all(z>0 for z in mass) and sum(mass).contains(1)
    print('triangle quantiles:',quantiles)
    print('triangle weights:',mass)
def riemann(lo,hi,fun,n=512,positive=False,negpart=False):
    step=(hi-lo)/n
    ans=R(0)
    for j in range(n):
        t=(lo+j*step).union(lo+(j+1)*step)
        y=fun(t)
        if positive:assert y>0,(t,y)
        if negpart:y=(y-abs(y))/2
        ans+=y
    return ans*step
def local(X):
    g,lam,w,q,u,a,b,p=X
    rho=obj(X);r=1/lam
    al=1-2*w;D=(rho-al)/(2*w)
    t=R('.808');x=R('.742');c=R('.830');h=g*g
    assert 0<D and al+w*g>2*w*r*q/(1+(r-1)*q)
    assert lam<g*x<g*t<u<x<g*a<t<c<h<a<g<1 and u/g<c
    B=lambda z:r*(1-q)/(1+(r*z-1)*q)**2
    assert B(R(1))>2*D
    A=1+b+(p-b)*a
    T=lambda z:1/(1+b*(1-z))
    L=lambda z:1/(A-p*z)
    V=lambda z:1/((g-z)/(g-t)/L(t)+(z-t)/(g-t)/T(g))
    H1=lambda z:z/g*p*L(z/g)**2
    H2=lambda z:z/g*b*T(z/g)**2
    ph1=lambda z:B(z)-D*L(z)-H1(z)
    ph2=lambda z:B(z)-D*L(z)-H2(z)
    assert ph1(g*t)>0 and ph1(u).contains(0)
    reserve=riemann(g*x,g*t,ph1,positive=True)-g*x*L(x)
    assert reserve>R('.010')
    gap=riemann(u,g*a,lambda z:-ph1(z)*L(z))+riemann(g*a,t,lambda z:-ph2(z)*L(z),negpart=True)
    assert gap>R('.003')
    def E(z,U,W):
        return z/g*b*W(z/g)**2-B(z)+D*(U(z)+V(z))-g*A*L(g*z)**2
    def f(z,W):return (z-t)*L(z)*E(z,L,W)
    neg=riemann(t,c,lambda z:f(z,V),negpart=True)
    pos=riemann(c,h,lambda z:f(z,V),positive=True)+riemann(h,a,lambda z:f(z,T),positive=True)
    riemann(a,g,lambda z:E(z,T,T),positive=True)
    atom=u*L(u)*(u/g-t)*L(u/g)
    eps=pos+neg-atom
    assert eps>R('.000029')
    print('tail reserve lower > 0.010; interval',reserve)
    print('threshold competitor gap lower > 0.003; interval',gap)
    print('weighted projection reserve lower > 0.000029; interval',eps)
def main():
    assert __debug__,'do not disable assertions'
    X=root()
    print('candidate (g,1/r,w,q,u,a,b,p):', X)
    print('r:',1/X[1])
    print('ratio:',obj(X))
    weights(X)
    threshold(X)
    local(X)
    print('PASS: stationary point, local Hessians, threshold bounds and local projection inequalities.')
if __name__=='__main__':main()
