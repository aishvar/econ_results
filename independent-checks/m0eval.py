# Independent evaluator: revenue ratio of the SPA + random-favorite mixture M0
# on a regular law given by a piecewise-linear concave revenue curve R(u), u = quantile.
# R(0)=0; first piece through origin => top atom (V constant there).
import math
GAM=0.913549711977535526648; RR=2.19698245506731715702; W=0.331177304051620329825
ALPHA=1-2*W
# Gauss-Legendre nodes
def gl(n):
    xs=[];ws=[]
    for i in range(1,n+1):
        x=math.cos(math.pi*(i-0.25)/(n+0.5))
        for _ in range(100):
            p0,p1=1.0,x
            for k in range(2,n+1):
                p0,p1=p1,((2*k-1)*x*p1-(k-1)*p0)/k
            dp=n*(x*p1-p0)/(x*x-1)
            dx=p1/dp; x-=dx
            if abs(dx)<1e-16: break
        xs.append(x); ws.append(2/((1-x*x)*dp*dp))
    return xs,ws
GX,GW=gl(24)
def quad(f,a,b):
    if b<=a: return 0.0
    m=(a+b)/2;h=(b-a)/2
    return h*sum(w*f(m+h*x) for x,w in zip(GX,GW))
class Law:
    def __init__(s,us,Rs):
        # knots 0=us[0]<...<us[m]=1, Rs[i]=R(us[i]); Rs[0]=0; concave
        s.us=us; s.Rs=Rs; s.m=len(us)-1
        s.al=[];s.be=[]
        for i in range(s.m):
            be=(Rs[i+1]-Rs[i])/(us[i+1]-us[i]); al=Rs[i]-be*us[i]
            s.al.append(al); s.be.append(be)
        s.T=s.be[0]  # top value (atom of mass us[1])
        s.Vk=[s.T]+[Rs[i]/us[i] for i in range(1,s.m+1)]  # V at knots (V(us[i]) for i>=1)
    def V(s,u):
        for i in range(s.m):
            if u<=s.us[i+1]:
                return s.be[i]+(s.al[i]/u if u>0 else 0.0)
        return s.Rs[-1]
    def Q(s,v):
        # Pr[X>=v]
        if v>s.T: return 0.0
        if v<=s.Vk[-1]: return 1.0
        for i in range(1,s.m):
            # piece i covers values in [V(us[i+1]), V(us[i])]
            if v>=s.Vk[i+1]:
                if s.al[i]<=0: return s.us[i+1]
                return s.al[i]/(v-s.be[i])
        return s.us[1]
    def P(s,v): return v*s.Q(v)
    def K(s,t):
        # 2 E P(t Y) = 2 int_0^1 P(t V(u)) du, split at breakpoints
        bps={0.0,1.0}
        for u in s.us: bps.add(u)
        for vk in s.Vk:
            if t!=0:
                # u with t V(u) = vk  -> V(u)=vk/t -> u = Q(vk/t) (on continuous part)
                vv=vk/t
                if s.Vk[-1]<vv<s.T:
                    bps.add(s.Q(vv))
        b=sorted(bps)
        tot=0.0
        for x,y in zip(b,b[1:]):
            if y-x<1e-15: continue
            tot+=quad(lambda u:s.P(t*s.V(u)),x,y)
        return 2*tot
    def K1(s):
        return 2*sum(quad(lambda u:(s.al[i]+s.be[i]*u),s.us[i],s.us[i+1]) for i in range(s.m))
    def OPT(s):
        # monopoly quantile = argmax R (smallest)
        j=max(range(s.m+1),key=lambda i:(s.Rs[i],-i))
        q=s.us[j]
        Rq=s.Rs[j]
        integ=sum(quad(lambda u:(s.al[i]+s.be[i]*u),s.us[i],s.us[i+1]) for i in range(j))
        return 2*(1-q)*Rq+2*integ
    def ratio(s,g=GAM,r=RR,w=W):
        return ((1-2*w)*s.K1()+w*(s.K(g)+s.K(r)))/s.OPT()
def from_paper(q,u,a,b,p):
    # Section 6 law: Q(v)=q/(d_i v+e_i) on [0,1],[1,1/a],[1/a,1/u]; atom at 1/u
    d=1+b+(p-b)*a
    H=1/u
    QH=q/(d*H-p)            # mass of top atom
    Qa=q/((1+b)/a-b)        # Q(1/a)
    # knots in quantile: u0=0, QH (atom end), Qa, q, 1 ; R(u)=u V(u)
    us=[0.0,QH,Qa,q,1.0]
    Rs=[0.0,QH*H,Qa/a,q*1.0,0.0]
    return Law(us,Rs)
if __name__=='__main__':
    F0=from_paper(0.116095892159785,0.739636523176521,0.843711676543135,16.3210598682021,114.128983706694)
    print('knots',F0.us,'R',F0.Rs)
    print('ratio M0 on F0 = %.15f'%F0.ratio())
    K1=F0.K1();print('K1',K1,'Kg+Kr',F0.K(GAM)+F0.K(RR),'2K1',2*K1,'K1/OPT',K1/F0.OPT())
