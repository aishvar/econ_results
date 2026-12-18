// Final shifted-band exclusion, C++20, binary64 nearest, no FMA.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <cassert>
#include <vector>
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
 static thread_local unordered_map<R,Ret> cache;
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
 I a,d[4],h[10];
 Jet(){}explicit Jet(I u):a(u){}
};
thread_local bool Hess=true;
Jet operator+(const Jet&x,const Jet&y){
 Jet z(x.a+y.a);
 for(int i=0;i<4;i++)z.d[i]=x.d[i]+y.d[i];
 if(Hess)for(int i=0;i<10;i++)z.h[i]=x.h[i]+y.h[i];
 return z;
}
Jet operator-(const Jet&x,const Jet&y){
 Jet z(x.a-y.a);
 for(int i=0;i<4;i++)z.d[i]=x.d[i]-y.d[i];
 if(Hess)for(int i=0;i<10;i++)z.h[i]=x.h[i]-y.h[i];
 return z;
}
Jet operator*(const Jet&x,const Jet&y){
 Jet z(x.a*y.a);
 for(int i=0;i<4;i++)z.d[i]=x.d[i]*y.a+x.a*y.d[i];
 if(Hess)for(int i=0,k=0;i<4;i++)for(int j=0;j<=i;j++,k++)
   z.h[k]=x.h[k]*y.a+x.a*y.h[k]+x.d[i]*y.d[j]+x.d[j]*y.d[i];
 return z;
}
Jet comp(const Jet&x,Ret a){
 Jet z(a.v);
 for(int i=0;i<4;i++)z.d[i]=x.d[i]*a.d;
 if(Hess)for(int i=0,k=0;i<4;i++)for(int j=0;j<=i;j++,k++)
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

using B=array<I,4>;
int ii(int i,int j){if(i<j)swap(i,j);return i*(i+1)/2+j;}
Jet partial(const Jet&x,int i){
 Jet j(x.d[i]);
 for(int a=0;a<4;a++)j.d[a]=x.h[ii(i,a)];
 return j;
}

Jet b2(Jet x){
 // beta2(x)=integral_0^1 u x u/(1+(x-1)u)du.
 auto b2e=[](R vv){
   I v=vv;
   if(fabs(vv-1)>.125)return vv>1?(v/2-bt(v))/(v-1):(bt(v)-v/2)/(1-v);
   I s=0;
   for(int i=20;i>=0;--i)s=s*(1-v)-I(1)/((i+2)*(i+3));
   return I(.5)+s+sym(1e-18);
 };
 return comp(x,{hull(b2e(x.a.l),b2e(x.a.r)),I(0,(1/(12*sq(I(min(1.,x.a.l))))).r),I(0)});
}
I opmin(I x,I y){return I(min(x.l,y.l),min(x.r,y.r));}
I opmax(I x,I y){return I(max(x.l,y.l),max(x.r,y.r));}
I sc(I x) {return I(dn(sqrt(max(0.,x.l))),up(sqrt(max(0.,x.r))));}
struct Rule{
 Jet roomleft,partialCost,lower,capacity0,capacity1,mslack,zslack,Wlo,Whi,Budget;
};
Rule build(B box,I theta){
 Hess=true;
 Jet q(box[0]),C(box[1]),a(box[2]),x(box[3]);q.d[0]=C.d[1]=a.d[2]=x.d[3]=1;
 Jet b=(1-C)/(C*k), K=g*a;
 Jet req=1+(r*a-1)*q, rk=1+(r*K-1)*q;
 Jet rg=1+(r*g-1)*q, rz=1+(r-1)*q;
 Jet v=1/(1+b*(1-a)), N=1/(1+b*(1-a/g)),u=v*x;
 Jet dv=b*k*a/g*v*N;
 Jet G=v-g*u;
 Jet tau=x*N/v;
 Jet H=bt(tau),H2=b2(tau); 
 Jet J2=dv*a*(g*u+H*G);
 Jet M1=K*u*v+J2;
 Jet M2=K*u*v*v+dv*a*((v+N)*g*u+2*G*(v*H+dv*H2));
 Jet J3=(1-N)*(a*v+bt(v/(C*N))*(g*C-a*v));
 Jet e=g+k*q;
 Jet I1=k*r*(1-q)/(rg*rz)*(C+bt(C*rg/rz)*(1-C))
          +k*q/e*(g*C+bt(C*g/e)*(1-g*C));
 Jet J=(g-a)*r*(1-q)/(req*rg)*(v+bt(v*req/(C*rg))*(C-v));
 Jet I2=k*a*r*(1-q)/(req*rk)*(u+bt(x*rk/req)*(v-u));
 Jet F=b0(q),L=D*(1-a)*v+J3;
 Jet A0=F+I1+J-L;
 Jet f=partial(F+I1,0), n=partial(F+I1+J+I2,0);
 Jet d=(D+g*b*C-g*C*r*(1-q)/(rg*rg)+(1+b)*C*(1-C)*partial(I1,1)-q*(1-q)*f)/(1+2*b);
 Jet Z=C*(1-C)*partial(A0,1);
 Hess=false;
 Jet cap0=n*(1-q)*(1+(r*exact(.58)-1)*q)/(1+(2-q)*(r*exact(.58)-1));
 Jet cap1=(d-F-I1)*(1+2*b)/(b+q)-J-I2;
 Jet W=J-2*L+2*d;
 Jet px=(1-2*q)/(1+2*b);
 Jet wl=W+px*(J+I2+n*(1-q)*req/(1+(2-q)*(r*a-1)));
 Jet wh=W+px*(J+I2+cap0);
 Jet z=K*(g+k*theta),rzx=1+(r*z-1)*q;
 Jet m=1-(1-x)*theta;
 Jet h=1+g*(1-x)*(1-theta);
 Jet Vz=u/h,Yz=u/m;
 Jet I3=(1-g*(g+k*theta))*a*r*(1-q)/(req*rzx)*(Vz+bt(x/h*rzx/req)*(v-Vz));
 Jet J1=(v-Yz)*(z*Vz+bt(m/(h*x))*(K*u-z*Vz));
 Jet Hmin=A0+I3-D*(a-z)*Vz*v-J1-J2;
 Rule ans={cap1-n*(1-q)*req/(1+(2-q)*(r*a-1)),I2,Hmin,cap0,cap1,n,M1-M2-Z,M1-wl,wh-M1,A0+D*k*a*u*v-K*u*v};
 return ans;
}
thread_local long long nodes=0,drop[20]={};
thread_local int maxdep=0;
struct Xview{
 I q,C,a,x,v,u,K,l;
 Xview(B bx){
  q=bx[0];C=bx[1];a=bx[2];x=bx[3];K=g*a;l=g*K;
  v=1/(1+(1-C)/(C*k)*(1-a));u=x*v;
 }
 I V(I t){return u/(1+g*(1-x)*(1-t));}
 I Y(I t){return u/(1-(1-x)*t);}
 I zz(I t){return K*(g+k*t);}
 I R0(I t){
  I den=(1-t)+x*t;if(den.l<=0)den.l=x.l;
  return BR(zz(t),q)-D*V(t)-(g+k*t)*u*(1-x)/(k*sq(den));
 }
 I theta(){
   I Z;
   if(x.l==0)return I(0,1);
   if(R0(0).r<=0)return I(0);
   if(R0(1).l>=0)return I(1);
   R lo=0,hi=1;
   for(int j=0;j<12;j++){R p=(lo+hi)/2;if(R0(p).l>0)lo=p;else hi=p;}
   Z.l=lo; hi=1;
   for(int j=0;j<12;j++){R p=(lo+hi)/2;if(R0(p).r<0)hi=p;else lo=p;}
   Z.r=hi;
   return Z;
 }
 I plus(I th){
  R a0=th.l;
  I Z=zz(a0),ll=l,dz=K*k*a0;
  I t=V(a0),sl=V(0);
  I c1=dz*r*(1-q)/((1+(r*Z-1)*q)*(1+(r*ll-1)*q));
  I c2=D*dz*t;
  if(x.l>0)c2=opmin(c2,D*dz*(sl+bt(sl/t)*(t-sl)));
  I c3=(Y(a0)-u)*(ll+bt(1/(1-I(a0)+x*a0))*dz);
  return (c1-c2-c3).pos();
 }
 R loss(I th,I hu,int N){
  I P=plus(th),A=BR(l,q)-D*hu;
  I P0=(g*(K*u-(K-l)*A)-P).pos();
  R best=(P0.r==0?0:(P0*hu).r);
  I num=g*K;
  for(int j=0;j<=N;j++){
   I t=1-(1-th)*(N-j)/N;t.r=min(1.,t.r);t.l=max(0.,t.l);
   I P1=(g*K*(u-k*(1-t)*A)-P).pos();
   if(P1.r==0||(P1*hu).r<=best)continue;
   I tl=j<1?th:1-(1-th)*(N-j+1)/N;tl.l=max(0.,tl.l); I d=A*(k*tl)/(g+k*tl);
   if(d.l<=1e-15){best=max(best,(P1*hu).r);continue;}
   // monotonic in P1 (upper), decreasing in d and num.
   I c=num.l,Q=P1.r,dc=d.l;
   I jj=3*c*dc-Q;
   I mstar=(sc(jj*jj+16*c*Q*dc)-jj)/(4*c);
   I mcap=(hu.r+sc(I(hu.r)*hu.r+4*hu.r*dc))/2;
   mstar=opmin(mstar.pos(),mcap);
   I mhi=Q/c;
   
   I mass=0,neg=0;
   if(j>1){
    for(int i=1;i<6;i++){
     I z0=1-(1-th)*(N*6-(j-1)*i)/(N*6);
     I Z=I(min(1.,max(0.,z0.l)));
     I a1=K*k*(1-th)*(j-1)/(N*6);
     I w=a1*(I(0)-R0(Z)).pos();
     mass=mass+w;neg=neg+w*V(Z);
    }
   }
   const int L=(j>1?12:1);
   for(int i=0;i<L;i++){
    I m0=mhi*i/L,m1=mhi*(i+1)/L,mm=opmax(m0,opmin(mstar,m1));
    I psi=opmin(I(hu.r),sq(mm)/(mm+dc))*(Q-c*mm);
    I z0=(psi-(neg-mass*m1).pos());
    best=max(best,z0.r);
   }
  }
  return best;
 }
};
bool test(B b,bool show=false){
 Xview X(b);auto [q,C,a,x]=b;
 I K=X.K,v=X.v,u=X.u;
 if(u.l>(1/(1+(1-C)/(C*k)*(1-K))).r){drop[1]++;return 1;}

 I th=X.theta();
 
 if(th.r-th.l>.6&&x.size()>.15)return 0;
 Rule f=build(b,th);
 if(f.roomleft.a.r<0||f.mslack.a.r<0||f.capacity1.a.r<0||f.Whi.a.r<0||f.Budget.a.l>0){drop[3]++;return 1;}
 B m={q.mid(),C.mid(),a.mid(),x.mid()};I t0=th.mid();
 Rule c=build(m,t0);
 auto bound=[&](Jet i,Jet j,I extra=I(0)){
  I z=j.a+extra;
  for(int d=0;d<4;d++)z=z+i.d[d]*(b[d]-m[d]);
  return cut(i.a,z);
 };
 I spare=bound(f.roomleft,c.roomleft);
 if(spare.r<0||bound(f.mslack,c.mslack).r<0||bound(f.Whi,c.Whi).r<0||bound(f.Budget,c.Budget).l>0){drop[4]++;return 1;}
 I cap1=bound(f.capacity1,c.capacity1), cap0=bound(f.capacity0,c.capacity0);
 I room=opmin(cap0,cap1);
 I b0=(1-C)/(C*k), Nt=1/(1+b0*(1-a/g)), HT=a/g*b0*sq(Nt);
 I dw=bound(f.Whi,c.Whi)-(cap0-cap1).pos()*(1-2*q)/(1+2*b0);
 I sm=-bound(f.Wlo,c.Wlo);
 if(dw.r<0||room.r<0||sm.l>dw.r){drop[5]++;return 1;}
 I z0=bound(f.zslack,c.zslack);
 I dx(max(0.,sm.l),dw.r);
 I r0=I((2*v-1).l,(2*Nt-1).r);
 I zexp=dx*r0;
 if(zexp.l>z0.r||zexp.r<z0.l){drop[9]++;return 1;}
 I add=sm.pos();
 if(z0.l>0 && r0.r>0)add=opmax(add,I(z0.l)/r0.r);
 if(z0.r<0 && r0.l<0)add=opmax(add,I(-z0.r)/(-r0.l));
 room=room-add*BR(a,q)/HT;
 if(room.r<0){drop[10]++;return 1;}
 I avg=room.pos()/(K*k*BR(K,q));
 I hu=opmin(X.V(0),avg);
 if(avg.r<u.l) hu=opmin(hu,I(avg.r)*u.l/(2*I(u.l)-avg.r));


 Xview cm(m);
 I rtI=hull(cm.R0(th.r),cm.R0(th.l));
 I err=(t0-th)*cm.K*k*cm.V(th)*rtI;
 I low=bound(f.lower,c.lower,err);
 R pen=x.l>=up(.27)?0:x.l>=up(.24)?.0001:x.l>=up(.20)?.0005:x.l>=up(.15)?.0015:x.l>=up(.10)?.004:x.l>=up(.04)?.008:.01;
 if(pen>0)low=low-exact(pen)*a*v*v;
 low=low+D*sq(I(add.l))/(HT*(b0*k*a/g*v*Nt)*a);
 if((pen==0||low.l>0)&&X.plus(th).l>(g*K*u).r){drop[6]++;return 1;}
 if(low.l>(hu*g*K*u).r){drop[7]++;return 1;}
 for(int n:{7,18,50,120}){
  R loss=X.loss(th,hu,n);
  if((loss<=0&&pen==0)||low.l>loss){drop[8]++;return 1;}
  if(show)cerr<<"th "<<th<<" room "<<room<<" hu "<<hu<<" low "<<low<<" loss "<<loss<<" plus "<<X.plus(th)<<endl;
  if((low.l<=0 || loss>1.6*low.l)&&th.size()>.012)break;
 }
 return 0;
}
void solve(B b,int depth){
 nodes++;maxdep=max(depth,maxdep);
 if(test(b))return;
 if(depth>74){
  cerr.precision(10);cerr<<nodes<<" "<<depth<<" ";for(auto t:b)cerr<<t<<" ";cerr<<endl;
  if(depth>74){test(b,true);exit(1);}
 }
 int j=0;const R scale[4]={.009,.15,.09,1.};
 for(int i=1;i<4;i++)if(b[i].size()/scale[i]>b[j].size()/scale[j])j=i;
 B lo=b;lo[j].r=b[j].l=b[j].mid();
 solve(lo,depth+1);solve(b,depth+1);
}
void init(B b,int depth,vector<B>&seeds){
 if(depth==0){seeds.push_back(b);return;}
 int j=0;const R scale[4]={.009,.15,.09,1.};
 for(int i=1;i<4;i++)if(b[i].size()/scale[i]>b[j].size()/scale[j])j=i;
 B lo=b;lo[j].r=b[j].l=b[j].mid();
 init(lo,depth-1,seeds);init(b,depth-1,seeds);
}
int main(){
 B x={I(dn(.108),up(.121)),I(dn(.32),up(.46)),I(dn(.80),up(.90)),I(dn(.0015),1)};
 vector<B> seeds; const int d=10; init(x,d,seeds);
 long long count=(1<<d)-1,dr[20]={};
 int md=0,invocations=0;
 #pragma omp parallel for schedule(dynamic,1)
 for(int j=0;j<int(seeds.size());j++){
   int jj=0;for(int i=0;i<d;i++)jj=2*jj+((j>>i)&1);
   nodes=0;maxdep=0;for(auto &i:drop)i=0;
   solve(seeds[jj],d);
   #pragma omp critical
   {
    count+=nodes;md=max(md,maxdep);
    for(int i=0;i<20;i++)dr[i]+=drop[i];
    invocations++;
    if(invocations%128==0||nodes>40000)cerr<<"completed "<<invocations<<" of "<<seeds.size()<<" branches: "<<count<<" nodes, depth "<<md<<endl;
   }
 }
 cout<<"PASS terminal band: "<<count<<" nodes; max depth "<<md<<endl;
 for(auto i:dr)cout<<i<<" ";cout<<endl;
}

