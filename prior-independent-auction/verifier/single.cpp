// Interval enclosure for one-kink critical profiles, C++20, binary64 nearest, no FMA.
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
 I a,d[5],h[15];
 Jet(){}explicit Jet(I u):a(u){}
};
bool Hess=false,tailonly=false;
Jet operator+(const Jet&x,const Jet&y){
 Jet z(x.a+y.a);
 for(int i=0;i<5;i++)z.d[i]=x.d[i]+y.d[i];
 if(Hess)for(int i=0;i<15;i++)z.h[i]=x.h[i]+y.h[i];
 return z;
}
Jet operator-(const Jet&x,const Jet&y){
 Jet z(x.a-y.a);
 for(int i=0;i<5;i++)z.d[i]=x.d[i]-y.d[i];
 if(Hess)for(int i=0;i<15;i++)z.h[i]=x.h[i]-y.h[i];
 return z;
}
Jet operator*(const Jet&x,const Jet&y){
 Jet z(x.a*y.a);
 for(int i=0;i<5;i++)z.d[i]=x.d[i]*y.a+x.a*y.d[i];
 if(Hess)for(int i=0,k=0;i<5;i++)for(int j=0;j<=i;j++,k++)
   z.h[k]=x.h[k]*y.a+x.a*y.h[k]+x.d[i]*y.d[j]+x.d[j]*y.d[i];
 return z;
}
Jet comp(const Jet&x,Ret a){
 Jet z(a.v);
 for(int i=0;i<5;i++)z.d[i]=x.d[i]*a.d;
 if(Hess)for(int i=0,k=0;i<5;i++)for(int j=0;j<=i;j++,k++)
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
using Box=array<I,5>;
using B4=array<I,4>;
template<class T>T objective(T q,T C,T a,T x,T X){
 T b=(1-C)/(C*k);
 T ra=1+(r*a-1)*q;
 T n=1/(1+b*(1-a)),N=1/(1+b*(1-a/g));
 if(tailonly){
   T B=bt(n/(C*N));
   T J3=(1-N)*(a*n+B*(g*C-a*n));
   T r1=1+(r-1)*q;
   B=bt(n*ra/r1);
   T P=(1-a)*r*(1-q)/(ra*r1)*(n+B*(1-n))-D*(1-a)*n;
   T e=g+k*q;
   B=bt(C*g/e);
   P=P+k*q/e*(g*C+B*(1-g*C));
   return b0(q)+P-J3;
 }
 T m=x*n,tt=x*(1-x)*n;
 T t=a/(1+tt/X),ell=g*t,re=1+(r*ell-1)*q;
 T u=m*m/(m+k*X);
 T l=m*m/(x*m+k*(X+tt));
 T B=bt(u*re/(n*ra));
 T L=(a-ell)*r*(1-q)/(ra*re)*(u+B*(n-u));
 T S=D*(a-ell)*u*n;
 B=1-bt(x*(m+k*X)/(x*m+k*(X+tt)));
 T J1=g*n*(1-x)*(t*u+B*(a*l-t*u));
 B=bt(l*N/(n*n));
 T J2=(N-n)*(g*a*l+B*(a*n-g*a*l));
 B=bt(n/(C*N));
 T J3=(1-N)*(a*n+B*(g*C-a*n));
 T r1=1+(r-1)*q;
 B=bt(n*ra/r1);
 T P=(1-a)*r*(1-q)/(ra*r1)*(n+B*(1-n))-D*(1-a)*n;
 T e=g+k*q;
 B=bt(C*g/e);
 P=P+k*q/e*(g*C+B*(1-g*C));
 return b0(q)+L+P-S-J1-J2-J3;
}
Jet obj(Box b){
 Jet z[5];
 for(int i=0;i<5;i++){z[i].a=b[i];z[i].d[i]=1;}
 return objective(z[0],z[1],z[2],z[3],z[4]);
}
bool valid(Box&v){
 auto [q,C,a,x,X]=v;
 I b=(1-C)/(C*k),n=1/(1+b*(1-a)),m=x*n,tt=x*(1-x)*n;
 I t;
 for(int j=0;j<6;j++){
  t=a/(1+tt/X); if(t.r<.6399999999)return false;
  I u=m*m/(m+k*X);
  I F=BR(g*t,q)-D*u;
  if(X.l>F.r||X.r<F.l)return false;
  X=cut(X,F);
 }
 v[4]=X;
 if((t*b*m*m).l>X.r)return false;
 return true;
}
const R root[5]={.11609589215978486,.41477248258059715,.84371167654313457,.4772190602571360,1.66904264925622293};
const R scale[5]={.01,.1,.05,.25,.1};
int ij(int i,int j){if(i<j)swap(i,j);return i*(i+1)/2+j;}
long long nodes=0,drops[30]={};

bool test(Box &b,int depth){
 if(!tailonly&&!valid(b)){drops[0]++;return true;}
 auto [q,C,a,x,X]=b;
 if(!tailonly && depth<8){
  if(objective(q,C,a,x,X).l>0){drops[1]++;return true;}

 }
 Hess=false;
 Jet z=obj(b);
 if(z.a.l>(tailonly?up(.0015):0)){drops[1]++;return true;}
 if(!tailonly)for(int i=0;i<5;i++)if(!z.d[i].zero()){drops[2+i]++;return true;}
 Box m,dx;
 R maxr=0;
 for(int i=0;i<5;i++){
    m[i]=b[i].mid();dx[i]=b[i]-m[i];
    maxr=max(maxr,(b[i]-root[i]).absmax()/scale[i]);
 }
 if(!tailonly && maxr<.000121){drops[11]++;return true;}
 Jet c=obj(m);
 I mov=c.a;
 for(int i=0;i<5;i++)mov=mov+dx[i]*z.d[i];
 if(mov.l>(tailonly?up(.0015):0)){drops[7]++;return true;}
 if(tailonly || depth<16)return false;
 Hess=true;
 Jet h=obj(b);
 for(int i=0;i<5;i++){
    I d=c.d[i];for(int j=0;j<5;j++)d=d+h.h[ij(i,j)]*dx[j];
    if(!d.zero()){drops[12+i]++;return true;}
 }
 mov=c.a;
 for(int i=0;i<5;i++)for(int j=0;j<=i;j++)
  mov=mov-(i==j?I(0,0.5):I(1))*dx[i]*dx[j]*h.h[ij(i,j)];
 if(mov.l>0){drops[8]++;return true;}
 return false;
}
int maxdepth=0;
void printb(Box b){
 for(I v:b)cerr<<" "<<v;
 cerr<<" :: ";for(auto v:drops)if(v)cerr<<v<<" ";cerr<<endl;
}
void solve(Box b,int depth){
 nodes++;maxdepth=max(maxdepth,depth);
 if(nodes%500000==0){cerr<<nodes<<","<<depth<<",max "<<maxdepth<<" ";printb(b);}
 if(test(b,depth))return;
 if(depth>=90){cerr<<"failed at "<<depth<<endl;printb(b);exit(1);}
 int j=0;for(int i=1;i<4;i++)if(b[i].size()/scale[i]>b[j].size()/scale[j])j=i;
 Box v=b;R t=b[j].mid();v[j].r=t;b[j].l=t;
 solve(v,depth+1);solve(b,depth+1);
}
int main(){
 cout.precision(16);
 tailonly=true;
 Box tail={I(dn(.105),up(.132)),I(dn(.28),up(.8)),I(dn(.58),g.r),I(.5),I(1)};
 solve(tail,0);
 cout<<"PASS tail: "<<nodes<<" nodes, maxdepth "<<maxdepth<<endl;
 I x=1./512,betaMax=bt(sq(x)/k);
 // For x<=1/512, u,l<=x^2 n^2/k and tau2<=x^2/k.
 I small=(D+2)*sq(x)/k+betaMax;
 assert(small.r<dn(.0015));
 cout<<"small x cost cap: "<<small.r<<endl;
 nodes=0;maxdepth=0;for(auto&v:drops)v=0;
 tailonly=false;
 Box start={I(dn(.105),up(.132)),I(dn(.28),up(.8)),I(dn(.64),g.r),I(1./512,1),I(1,2)};
 solve(start,0);
 cout<<"PASS single: "<<nodes<<" nodes, maxdepth "<<maxdepth<<"; ";for(auto v:drops)cout<<v<<" ";cout<<endl;
}
