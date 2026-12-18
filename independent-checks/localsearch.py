# Seed near F0 (4 pieces incl. atom), split pieces to add extra knots, perturb, minimize ratio.
import sys,math,random,time
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from m0eval import Law,from_paper
def nm(fun,x0,step=0.5,iters=3000,tol=1e-13):
    n=len(x0);pts=[list(x0)]
    for i in range(n):
        p=list(x0);p[i]+=step;pts.append(p)
    vals=[fun(p) for p in pts]
    for it in range(iters):
        order=sorted(range(n+1),key=lambda i:vals[i]);pts=[pts[i] for i in order];vals=[vals[i] for i in order]
        if vals[-1]-vals[0]<tol and it>50: break
        c=[sum(p[j] for p in pts[:-1])/n for j in range(n)]
        xr=[c[j]+(c[j]-pts[-1][j]) for j in range(n)];fr=fun(xr)
        if fr<vals[0]:
            xe=[c[j]+2*(c[j]-pts[-1][j]) for j in range(n)];fe=fun(xe)
            if fe<fr: pts[-1],vals[-1]=xe,fe
            else: pts[-1],vals[-1]=xr,fr
        elif fr<vals[-2]: pts[-1],vals[-1]=xr,fr
        else:
            xc=[c[j]+0.5*(pts[-1][j]-c[j]) for j in range(n)];fc=fun(xc)
            if fc<vals[-1]: pts[-1],vals[-1]=xc,fc
            else:
                for i in range(1,n+1):
                    pts[i]=[pts[0][j]+0.5*(pts[i][j]-pts[0][j]) for j in range(n)];vals[i]=fun(pts[i])
    i=min(range(n+1),key=lambda i:vals[i]);return pts[i],vals[i]
RHO0=0.53213640314015068
F0=from_paper(0.116095892159785,0.739636523176521,0.843711676543135,16.3210598682021,114.128983706694)
def params_from(us,Rs):
    return list(us[1:-1])+list(Rs[1:])
def law_from(th,m):
    us=[0.0]+list(th[:m-1])+[1.0]
    Rs=[0.0]+list(th[m-1:])
    if any(b-a<1e-9 for a,b in zip(us,us[1:])): return None
    if Rs[-1]<0 or any(r<=0 for r in Rs[1:-1]): return None
    sl=[(Rs[i+1]-Rs[i])/(us[i+1]-us[i]) for i in range(m)]
    if any(sl[i+1]>sl[i]+1e-14 for i in range(m-1)): return None   # concavity
    return Law(us,Rs)
def f(th,m):
    L=law_from(th,m)
    if L is None: return 10.0
    try: return L.ratio()
    except Exception: return 10.0
random.seed(int(sys.argv[2])); budget=float(sys.argv[1]); t0=time.time(); best=9;n=0
while time.time()-t0<budget:
    us=list(F0.us); Rs=list(F0.Rs)
    # add k extra knots by splitting random pieces (keeps the law identical), then perturb
    for _ in range(random.randint(0,5)):
        i=random.randrange(len(us)-1); u=us[i]+(us[i+1]-us[i])*random.uniform(0.1,0.9)
        Rv=Rs[i]+(Rs[i+1]-Rs[i])*(u-us[i])/(us[i+1]-us[i]); us.insert(i+1,u); Rs.insert(i+1,Rv)
    m=len(us)-1; th=params_from(us,Rs)
    eps=10**random.uniform(-4,-1.5)
    th=[x*(1+eps*random.gauss(0,1)) for x in th]
    # restore concavity by lowering interior R slightly if needed
    if f(th,m)>5: continue
    x,v=nm(lambda t:f(t,m),th,step=eps*0.05,iters=2500,tol=1e-15)
    n+=1
    if v<best:
        best=v; print('run %d m=%d eps=%.1e ratio=%.15f gap=%.3e'%(n,m,eps,v,v-RHO0),flush=True)
print('done runs',n,'best gap %.3e'%(best-RHO0))
