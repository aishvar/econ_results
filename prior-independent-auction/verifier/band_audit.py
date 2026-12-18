"""Independent numerical cross-check of Sections 35,36,39,42 vs band.cpp.
Optional, not part of the interval proof. Requires mpmath and g++ with C++20.
Evaluate the integrals as written, not via the verifier's analytic primitives.
Take complex-step derivatives and tanh-sinh quadrature. Inspect
the 10 value enclosures and all 40 partials at selected points.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,random
import mpmath as mp
mp.mp.dps=65
shim=Path("band.cpp").read_text().rsplit("int main(){",1)[0]+r"""
#include <iomanip>
int main(){
    double q,C,a,x,t;
    while(cin>>q>>C>>a>>x>>t){
        Rule v=build({I(q),I(C),I(a),I(x)},I(t));
        auto out=[](I x){cout<<setprecision(17)<<x.l<<" "<<x.r<<" ";};
        for(const Jet* j:{&v.roomleft,&v.partialCost,&v.lower,&v.capacity0,&v.capacity1,
                           &v.mslack,&v.zslack,&v.Wlo,&v.Whi,&v.Budget}){
            out(j->a);
            for(I a:j->d)out(a);
        }
        cout<<endl;
    }
    return 0;
}"""
g,r,w,rho=map(mp.mpf,['0.913549711977535526648','2.19698245506731715702',
       '0.331177304051620329825','0.532136403140150682971'])
D=(rho-1+2*w)/(2*w)
def F(q):
    e=g+(1-g)*q
    b=1+(r-1)*q
    G=2*g*(q/e+(-mp.log(e)-(1-g)*(1-q))/((1-q)*(1-g)**2))
    R=2*r/((1-q)*(r-1))*((1-q)/b-mp.log(r/b)/(r-1))
    return (1-2*w+w*(G+R)-rho*(2-q))/(2*w*q)
def integral(f,lo,hi):
    return mp.quad(f,[lo,hi])
def values(q,C,a,x,theta):
    k=1-g
    b=(1-C)/(k*C)
    K=g*a; L=g*K
    T=lambda z:1/(1+b*(1-z))
    v=T(a); u=x*v
    p=(1/u-1/v)/(a-K)
    V=lambda z:1/(1/u+p*(K-z))
    BR=lambda z:r*(1-q)/(1+(r*z-1)*q)**2
    B=lambda z:BR(z)+g*q*z/(q*z+(1-q)*g)**2
    Q=lambda z:r/(1+(r*z-1)*q)**2+2*(r*z-1)*BR(z)/(1+(r*z-1)*q)
    dB=lambda z:-Q(z)+g*z*(g-q*(z-g))/(g+q*(z-g))**3
    B1=lambda z:(1-z)*T(z)**2/(C*C*k)
    dT=lambda z:b*T(z)**2
    dB1=lambda z:(-T(z)**2+2*(1-z)*T(z)*dT(z))/(C*C*k)
    I=integral(lambda z:B(z)*T(z),g,1)
    J=integral(lambda z:BR(z)*T(z),a,g)
    IV=integral(lambda z:BR(z)*V(z),K,a)
    loss=D*integral(lambda z:T(z)**2,a,1)+g*integral(lambda z:z*T(g*z)*dT(z),a/g,1)
    TT=F(q)+I+J-loss
    Z=C*(1-C)*(integral(lambda z:(B(z)-2*D*T(z))*B1(z),g,1)
      +integral(lambda z:(BR(z)-2*D*T(z))*B1(z),a,g)
      -g*integral(lambda z:z*(B1(g*z)*dT(z)+T(g*z)*dB1(z)),a/g,1))
    f=mp.diff(F,q)+integral(lambda z:dB(z)*T(z),g,1)
    d0=(D+g*b*C-g*C*BR(g)+(1+b)*C*(1-C)*integral(lambda z:B(z)*B1(z),g,1)
        -q*(1-q)*f)/(1+2*b)
    Xmax=(d0-F(q)-I)*(1+2*b)/(b+q)
    n=f-integral(lambda z:Q(z)*T(z),a,g)-integral(lambda z:Q(z)*V(z),K,a)
    kappa=lambda z:BR(z)/Q(z)
    W=lambda j:K*u*v**j+integral(lambda z:z*V(z)*j*T(z/g)**(j-1)*dT(z/g)/g,K,a)
    W1,W2=W(1),W(2)
    Wtrue=lambda X:J-2*loss+2*d0+(1-2*q)*X/(1+2*b)
    left=J+IV+n*kappa(a)
    right=J+IV+n*kappa(mp.mpf('.58'))
    H=lambda z:z/g*dT(z/g)
    R=lambda z:BR(z)-D*V(z)-z/g*p*V(z/g)**2
    zeta=L+theta*(K-L)
    E0=TT+integral(lambda z:(BR(z)-D*V(z)-H(z))*V(z),K,a)+integral(lambda z:R(z)*V(z),zeta,K)
    return [Xmax-left,IV,E0,right-J-IV,Xmax-J-IV,n,W1-W2-Z,W1-Wtrue(left),
        Wtrue(right)-W1,TT+D*(a-K)*u*v-K*u*v]
def check(point,data):
    t=list(map(mp.mpf,point))
    ev=values(*t)
    diffs=[]
    for j in range(4):
        e=t[:];e[j]+=1j*mp.mpf('1e-25')
        diffs.append([mp.im(v)*mp.mpf('1e25') for v in values(*e)])
    v=[p for tpl in zip(ev,*diffs) for p in tpl]
    assert len(data)==2*len(v)==100
    for i,a in enumerate(v):
        lo,hi=data[2*i:2*i+2]
        assert lo<=a<=hi,(point,(i//5,i%5),lo,mp.nstr(a,30),hi)
if __name__=='__main__':
    pts=[(.11609589,.41459,.84371167,.299,.49),(.108,.32,.80,.0015,0.),
         (.121,.46,.90,1.,1.),(.114,.40,.88,.23,.2),(.118,.38,.81,.46,.95)]
    gen=random.Random(347)
    for i in range(5):
        pts.append(tuple(gen.uniform(*p) for p in [(.108,.121),(.32,.46),(.8,.9),(.0015,1.),(0.,1.)]))
    with TemporaryDirectory() as d:
        p=Path(d)/'shim.cpp'; p.write_text(shim)
        out=Path(d)/'audit'
        subprocess.run(['g++','-O2','-std=c++20','-x','c++','-ffp-contract=off','-I.',str(p),'-o',str(out)],check=True)
        s=''.join(' '.join(map(repr,pt))+'\n' for pt in pts)
        raw=subprocess.check_output([str(out)],input=s.encode()).decode().splitlines()
        assert len(raw)==len(pts)
        for i,(pt,line) in enumerate(zip(pts,raw)):
            check(pt,list(map(float,line.split())))
            print('PASS audit sample',i+1,'of',len(pts),flush=True)
