from saddle_certificate import *
Y=root()
g,r,w,rho=Y[0],1/Y[1],Y[2],obj(Y)
D=(rho-1+2*w)/(2*w)
def coordinates(Y):
 g,L,w,q,u,A,b,p=Y
 t=u/g; C=1/(1+b*(1-g));n=1/(1+b*(1-A));m=1/(1/n+p*(A-t))
 return (q,C,A,m/n,t*p*m*m)
def ll(x):
 return x.op(x.x.log(),1/x.x,-1/x.x**2) if isinstance(x,J) else x.log()
def base(q):
 e=g+(1-g)*q; c=1+(r-1)*q;y=1-q
 G=g*(q/e+(-ll(e)-(1-g)*y)/y/(1-g)**2)
 K=r/(r-1)*(1/c-ll(r/c)/y/(r-1))
 return ((1-2*w-rho*(2-q))/(2*w)+G+K)/q
def one(Z):
 q,C,A,x,X=Z
 b=(1-C)/C/(1-g)
 rA=1+(r*A-1)*q
 n=1/(1+b*(1-A))
 N=1/(1+b*(1-A/g))
 m=x*n
 t=A/(1+x*(1-x)*n/X)
 ell=g*t;re=1+(r*ell-1)*q
 u=m*m/(m+(1-g)*X)
 l=m*m/(x*x*n+(1-g)*A*X/t)
 B=alpha(u*re/(n*rA)-1)
 I=(A-ell)*r*(1-q)/(rA*re)*(u+B*(n-u))
 S=D*(A-ell)*u*n
 B=alpha(u/(x*l)-1)
 J1=g*(n-m)*(t*u+B*(A*l-t*u))
 B=alpha(l*N/(n*n)-1)
 J2=(N-n)*(g*A*l+B*(A*n-g*A*l))
 B=alpha(n/(C*N)-1)
 J3=(1-N)*(A*n+B*(g*C-A*n))
 B=alpha(n*rA/(1+(r-1)*q)-1)
 Iplus=(1-A)*r*(1-q)/(rA*(1+(r-1)*q))*(n+B*(1-n))-D*(1-A)*n
 e=g+(1-g)*q
 B=alpha(C*g/e-1)
 Iplus+=(1-g)*q/e*(g*C+B*(1-g*C))
 return base(q)+I+Iplus-S-J1-J2-J3
Z=coordinates(Y)
scale=list(map(R,['.01','.1','.05','.25','.1']))
if __name__=='__main__':
 if not __debug__: raise RuntimeError('Assertions must be enabled')
 center=one(jets(Z))
 assert center.x.contains(0) and all(x.contains(0)for x in center.g.entries())
 for z,want in zip((g,r,w,rho,R(2).log()),('.91354971197753553','2.19698245506731716','.33117730405162033','.532136403140150683','.69314718055994530942')):
  assert abs(z-R(float(want)))<R('2e-16')*z
 ref=('.11609589215978486','.41477248258059715','.84371167654313457','.4772190602571360','1.66904264925622293')
 for z,v in zip(Z,ref):
  assert abs(z-R(float(v)))<R('1e-15')
 box=one(jets([v+R(0,d/8192) for v,d in zip(Z,scale)]))
 print('PASS Hessian principal minor lower bounds:',[float(v.lower()) for v in pd(box.h)])

