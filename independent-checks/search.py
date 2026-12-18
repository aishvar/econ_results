import sys,math,random,time
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from m0eval import Law,from_paper
RHO0=0.53213640314015068
def build(th,m):
    # th: m-1 knot logits, m slope-drop logs, 1 lower-end fraction
    raw=[1/(1+math.exp(-x)) for x in th[:m-1]]
    us=[0.0]+sorted(raw)+[1.0]
    for i in range(1,len(us)):
        if us[i]-us[i-1]<1e-7: return None
    drops=[math.exp(min(x,30)) for x in th[m-1:2*m-1]]
    # slopes s0=1, s_i = s_{i-1}-drop_i ; last slope may be negative
    s=[1.0]
    for d in drops[1:]: s.append(s[-1]-d)
    Rs=[0.0]
    for i in range(m): Rs.append(Rs[-1]+s[i]*(us[i+1]-us[i]))
    if Rs[-1]<-1e-12: return None
    # interior R must be positive
    if any(r<=0 for r in Rs[1:-1]): return None
    Rs[-1]=max(Rs[-1],0.0)
    return Law(us,Rs)
def f(th,m):
    L=build(th,m)
    if L is None: return 10.0
    try: return L.ratio()
    except Exception: return 10.0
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
random.seed(int(sys.argv[2]) if len(sys.argv)>2 else 1)
budget=float(sys.argv[1]) if len(sys.argv)>1 else 600
t0=time.time();best=(9,None,None);trials=0
while time.time()-t0<budget:
    m=random.choice([2,3,4,4,5,5,6,7,8,10])
    th=[random.gauss(-1.5,1.5) for _ in range(m-1)]+[random.gauss(0,2) for _ in range(m)]
    v0=f(th,m)
    if v0>5: continue
    x,v=nm(lambda t:f(t,m),th,step=0.7,iters=1500)
    x,v=nm(lambda t:f(t,m),x,step=0.1,iters=1500)
    trials+=1
    if v<best[0]:
        best=(v,m,x);L=build(x,m)
        print('trial %d m=%d ratio=%.12f gap=%.3e knots=%s R=%s'%(trials,m,v,v-RHO0,[round(u,6) for u in L.us],[round(r,6) for r in L.Rs]),flush=True)
print('done trials',trials,'best %.13f gap %.3e'%(best[0],best[0]-RHO0))
