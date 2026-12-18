// Localization by the terminal knot moments, C++20, binary64 nearest, no FMA.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <cassert>
#include <limits>
using namespace std;
static_assert(std::numeric_limits<double>::is_iec559);
#ifdef NDEBUG
#error enable assertions
#endif
using R=double;

inline R up(R a){return a+0x1p-51*fabs(a)+1.e-300;}
inline R dn(R a){return a-0x1p-51*fabs(a)-1.e-300;}
struct I{
 R l,r;
 I():l(0),r(0){}
 I(R a):l(a),r(a){}
 I(R x,R y):l(x),r(y){assert(x<=y&&x>-1.e125&&y<1.e125);}
 R mid()const{return (l+r)*.5;}
 R size()const{return r-l;}
 R absmax()const{return max(fabs(l),fabs(r));}
 bool zero()const{return l<=0&&r>=0;}
 I pos()const{return I(max(0.,l),max(0.,r));}
};
I hull(I a,I b){return I(min(a.l,b.l),max(a.r,b.r));}
I cut(I a,I b){return I(max(a.l,b.l),min(a.r,b.r));}
I operator+(I a,I b){return I(dn(a.l+b.l),up(a.r+b.r));}
I operator-(I a,I b){return I(dn(a.l-b.r),up(a.r-b.l));}
I operator-(I a){return I(-a.r,-a.l);}
I operator*(I a,I b){
 if(a.l>=0&&b.l>=0)return I(dn(a.l*b.l),up(a.r*b.r));
 return I(dn(min({a.l*b.l,a.l*b.r,a.r*b.l,a.r*b.r})),up(max({a.l*b.l,a.l*b.r,a.r*b.l,a.r*b.r})));
}
I inv(I b){assert(b.l>0);return I(dn(1/b.r),up(1/b.l));}
I operator/(I a,I b){return a*inv(b);}
I sq(I x){return x*x;}
I exact(R a){return I(dn(a),up(a));}
I sym(R a){return I(-a,a);}
ostream& operator<<(ostream&o,I a){return o<<"["<<a.l<<","<<a.r<<"]";}
const I g=exact(.91354971197753553),r=exact(2.19698245506731716),w=exact(.33117730405162033),rho=exact(.532136403140150683);
const I D=(rho-1+2*w)/(2*w),k=1-g;
I BR(I z,I q){return r*(1-q)/sq(1+(r*z-1)*q);}
struct Ret{I v,d,h;};
Ret base1(R xx){
 static unordered_map<R,Ret> cache;
 auto it=cache.find(xx);if(it!=cache.end())return it->second;
 I q=xx,y=1-q,l=(r-1)/r,z=0,d=0,h=0,u=1,v=1;
 for(int i=1;i<=62;i++){
    I a=(I(i)*v/r/(i+1)-g*(g-I(1)/(i+1))*u);
    z=z+a;d=d-I(i)*a;h=h+I(i*(i-1))*a;
    u=u*k*y;v=v*l*y;
 }
 I A=(1-2*w-rho*(2-q))/(2*w)+g+y*z+sym(2.e-17);
 I Ap=rho/(2*w)+d+sym(1.e-15);
 I App=h/y+sym(1.e-13);
 return cache[xx]={A/q,Ap*q-A,App};
}
Ret base(I q){
 auto a=base1(q.l),b=base1(q.r);
 I F=hull(a.v,b.v)+sym((r*(r-1)*sq(I(up(q.size())))/(4*q.l)).r);
 I fp=hull(a.d,b.d)/sq(q);
 return {F,fp,(hull(a.h,b.h)-2*fp)/q};
}
// derivatives of beta(t)=integral [t*u/(1+(t-1)*u)]du
Ret beta1(R v){
 assert(v>0);

 if(fabs(v-1)<.25){
   I e=I(1)-v,a=0,d=0,h=0;
   for(int j=28;j>=0;j--){
    I m=j+1;
    a=e*a-1/(m*(m+1));d=e*d+m/((m+1)*(m+2));h=e*h-m*(m+1)/((m+2)*(m+3));
   }
   return {I(1)+a+sym(1e-17),d+sym(1e-17),h+sym(1e-17)};
 }
 int ie;
 I v0=frexp(v,&ie)*2;
 I x=(v0-1)/(v0+1);
 I t=x*x,acc=0;
 for(int j=17;j>=0;j--)acc=t*acc+I(1)/(2*j+1);
 I logv=2*x*acc+sym(1e-18)+(ie-1)*exact(.69314718055994530942);
 I e=I(v)-1,j=e-logv;
 return {v*j/(e*e),(e*e-(e+2)*j)*inv(sq(sq(e)))*e,((2*e+6)*j-e*e*(2*e+3)/v)/sq(sq(e))};
}
Ret beta(I t){
 auto a=beta1(t.l),b=beta1(t.r);
 return {hull(a.v,b.v),hull(a.d,b.d),hull(a.h,b.h)};
}
I bt(I t){if(t.l<=0)return I(0,beta1(t.r).v.r);return beta(t).v;}
struct Jet {
 I a,d[3],h[6];
 Jet(){}explicit Jet(I u):a(u){}
};
bool Hess=true;
Jet operator+(const Jet&x,const Jet&y){
 Jet z(x.a+y.a);
 for(int i=0;i<3;i++)z.d[i]=x.d[i]+y.d[i];
 if(Hess)for(int i=0;i<6;i++)z.h[i]=x.h[i]+y.h[i];
 return z;
}
Jet operator-(const Jet&x,const Jet&y){
 Jet z(x.a-y.a);
 for(int i=0;i<3;i++)z.d[i]=x.d[i]-y.d[i];
 if(Hess)for(int i=0;i<6;i++)z.h[i]=x.h[i]-y.h[i];
 return z;
}
Jet operator*(const Jet&x,const Jet&y){
 Jet z(x.a*y.a);
 for(int i=0;i<3;i++)z.d[i]=x.d[i]*y.a+x.a*y.d[i];
 if(Hess)for(int i=0,k=0;i<3;i++)for(int j=0;j<=i;j++,k++)
   z.h[k]=x.h[k]*y.a+x.a*y.h[k]+x.d[i]*y.d[j]+x.d[j]*y.d[i];
 return z;
}
Jet comp(const Jet&x,Ret a){
 Jet z(a.v);
 for(int i=0;i<3;i++)z.d[i]=x.d[i]*a.d;
 if(Hess)for(int i=0,k=0;i<3;i++)for(int j=0;j<=i;j++,k++)
   z.h[k]=x.h[k]*a.d+a.h*x.d[i]*x.d[j];
 return z;
}
Jet inv(const Jet&x){I v=inv(x.a);return comp(x,{v,-sq(v),2*sq(v)*v});}
Jet operator/(const Jet&x,const Jet&y){return x*inv(y);}
Jet bt(const Jet&x){return comp(x,beta(x.a));}
Jet b0(const Jet&x){return comp(x,base(x.a));}
I b0(I x){return base(x).v;}

#define DECL(OP) Jet operator OP(const Jet&x,I y){return x OP Jet(y);} Jet operator OP(I x,const Jet&y){return Jet(x) OP y;}
DECL(+) DECL(-) DECL(*) DECL(/)

using B=array<I,3>;
int ii(int i,int j){if(i<j)swap(i,j);return i*(i+1)/2+j;}
Jet partial(const Jet&x,int i){
 Jet j(x.d[i]);
 for(int a=0;a<3;a++)j.d[a]=x.h[ii(i,a)];
 return j;
}
Jet b2(Jet x){
 // x >=1 denotes (1+b)b A (1-g)^2 U N/g + 1.
 auto b2e=[](I z){return (z/2-bt(z))/(z-1);};
 return comp(x,{hull(b2e(x.a.l),b2e(x.a.r)),I(0,up(1./12)),I(0)});
}
struct Rule{
 Jet shape,m0,m1,m2,Xlo,Xhi,Xmax,Wlo,Whi,Hlo,Hhi,rlo,rhi;
};
Rule build(B box){
 Jet q(box[0]),C(box[1]),a(box[2]);q.d[0]=C.d[1]=a.d[2]=1;
 Jet b=(1-C)/(C*k);
 Jet K=g*a;
 Jet req=1+(r*a-1)*q;
 Jet rg=1+(r*g-1)*q, rz=1+(r-1)*q;
 Jet v=1/(1+b*(1-a)), N=1/(1+b*(1-a/g)),U=1/(1+b*(1-K));
 // More stable N-v and v-g U:
 Jet dv=b*k*a/g*v*N;
 Jet G=v-g*U;
 Jet tau=1+(1+b)*b*a*k*k*U*N/g;
 Jet H=bt(tau),H2=b2(tau); 
 Jet M1=K*U*v+dv*a*(g*U+H*G);
 Jet M2=K*U*v*v+dv*a*((v+N)*g*U+2*G*(v*H+dv*H2));
 Jet J3=(1-N)*(a*v+bt(v/(C*N))*(g*C-a*v));
 Jet e=g+k*q;
 Jet I1=k*r*(1-q)/(rg*rz)*(C+bt(C*rg/rz)*(1-C))
          +k*q/e*(g*C+bt(C*g/e)*(1-g*C));
 Jet J=(g-a)*r*(1-q)/(req*rg)*(v+bt(v*req/(C*rg))*(C-v));
 Jet F=b0(q),L=D*(1-a)*v+J3;
 Jet A0=F+I1+J-L;
 Jet f=partial(F+I1,0), n=partial(F+I1+J,0);
 Jet d=(D+g*b*C-g*C*r*(1-q)/(rg*rg)+(1+b)*C*(1-C)*partial(I1,1)-q*(1-q)*f)/(1+2*b);
 Jet Xlo=J+n*(1-q)*req/(1+(2-q)*(r*a-1));
 Jet Xhi=J+n*(1-q)*(1+(r*exact(.58)-1)*q)/(1+(2-q)*(r*exact(.58)-1));
 Jet Xmax=(d-F-I1)*(1+2*b)/(b+q);
 Jet W=J-2*L+2*d;
 Jet px=(1-2*q)/(1+2*b);
 Jet wl=W+px*Xlo,wh=W+px*Xhi;
 Jet Z=C*(1-C)*partial(A0,1);
 Rule ans={A0,n,M1,M2,Xlo,Xhi,Xmax,wl,wh,(1-v)*wl-Z,(1-v)*wh-Z,((wl-Z)*M1-M2*wl),((wh-Z)*M1-M2*wh)};
 return ans;
}
long long nodes=0,accepted=0,drop[24]={};
int maxdep=0;
bool test(B x){
 auto [q,C,a]=x;
 if(q.l>=up(.108)&&q.r<=dn(.121)&&C.l>=up(.32)&&C.r<=dn(.46)&&a.l>=up(.8)&&a.r<=dn(.9)){accepted++;return 1;}
 Rule h=build(x);
 if(h.m0.a.r<0 || h.Xlo.a.l>h.Xmax.a.r || h.Wlo.a.l>h.m1.a.r || h.Whi.a.r<0 || h.Hhi.a.r<0 || (h.rlo.a.r<0&&h.rhi.a.r<0))return 1;
 auto m=B{q.mid(),C.mid(),a.mid()};
 Rule c=build(m);
 auto eval=[&](Jet i,Jet j){
  I z=j.a;
  for(int d=0;d<3;d++)z=z+i.d[d]*(x[d]-m[d]);
  return cut(i.a,z);
 };
 auto v=1/(1+(1-C)/(C*k)*(1-a));
 I lo=eval(h.Wlo,c.Wlo),hi=eval(h.Whi,c.Whi);
 if(eval(h.m0,c.m0).r<0 || eval(h.Xlo-h.Xmax,c.Xlo-c.Xmax).l>0 || eval(h.Wlo-h.m1,c.Wlo-c.m1).l>0 || hi.r<0 || eval(h.Hhi,c.Hhi).r<0)return 1;
 if(eval(h.rlo,c.rlo).r<0 && eval(h.rhi,c.rhi).r<0)return 1;
 if(eval(h.Hlo,c.Hlo).l>(eval(h.m2,c.m2)-v*eval(h.m1,c.m1)).r)return 1;
 if((hi-eval(h.shape,c.shape)).r<0)return 1;
 return 0;
}
void solve(B b,int depth){
 nodes++;maxdep=max(depth,maxdep);
 if(test(b))return;
 if(depth>55||nodes%200000==0){
  cerr<<nodes<<" "<<depth<<" ";for(auto t:b)cerr<<t<<" ";cerr<<endl;
  if(depth>55)exit(1);
 }
 int j=0;const R scale[3]={.014,.14,.1};
 for(int i=1;i<3;i++)if(b[i].size()/scale[i]>b[j].size()/scale[j])j=i;
 B lo=b;lo[j].r=b[j].l=b[j].mid();
 solve(lo,depth+1);solve(b,depth+1);
}
int main(){
 B x={I(dn(.105),up(.132)),I(dn(.28),up(.8)),I(dn(.64),g.r)};
 auto orig=build({.11609589215978486,.41477248258059715,.84371167654313457});
 cout<<"candidate W1 intervals: "<<orig.Wlo.a<<" "<<orig.Whi.a<<"  M1 "<<orig.m1.a<<" M2 "<<orig.m2.a<<endl;
 solve(x,0);cout<<"PASS terminal localization: "<<nodes<<" nodes; max depth "<<maxdep<<" accepted "<<accepted<<endl;
}

