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


using Box=array<I,4>;
long long nodes=0,drop[16]={};
int dep=0;
I cap(I a,I b){return I(min(a.l,b.l),min(a.r,b.r));}
I peak(I a,I b){return I(max(a.l,b.l),max(a.r,b.r));}
bool test(Box x){
 auto [C,z,e,G]=x;
 const I q=I(dn(.108),up(.121));
 I b=(1-C)/(C*k);
 auto T=[&](I t){return 1/(1+b*(1-t));};
 auto HH=[&](I t){return t/g*b*sq(T(t/g));};
 I zk=cap(z,g*z*(1+e)),H=HH(z),B=BR(z,q),v=T(z);
 if(HH(zk).r<(BR(zk,q)-2*D*T(zk)).l){drop[1]++;return 1;}
 I y=cap(v,(B+G-H)/(2*D));
 if(y.r<0){drop[2]++;return 1;}
 y=y.pos();
 I h=z/g*b*T(z/g),d=r*q*z/(1+(r*z-1)*q);
 I U=H*(1+2*h)+2*B*d,V=H*(4*h+6*h*h)-6*B*d*d;
 I S=2*G-U*e;
 if(S.r<0 || (G*e).l>(g*T(g*z)*(1+e)).r){drop[3]++;return 1;}
 S=S.pos();
 if((k*G*S).l>(2*D*y*(g*y*(1+e)-G*e)).r){drop[4]++;return 1;}
 I O=6*G-V*e*e;
 if(O.l>0 && (k*D*sq(O)*G).l>(2*g*(1+e)*S*S*S).r){drop[5]++;return 1;}
 return 0;
}
void solve(Box x,int depth){
 nodes++;dep=max(depth,dep);
 if(test(x))return;
 if(depth>75||nodes%10000000==0){
  cerr.precision(12);cerr<<nodes<<" "<<depth<<" ";for(auto t:x)cerr<<t<<" ";cerr<<endl;
  if(depth>75)exit(1);
 }
 int j=0;const R scale[4]={.5,.1,.15,1.5};
 for(int i=1;i<4;i++)if(x[i].size()/scale[i]>x[j].size()/scale[j])j=i;
 Box lo=x;lo[j].r=x[j].l=x[j].mid();
 solve(lo,depth+1);solve(x,depth+1);
}
int main(){
 Box x={I(dn(.32),up(.46)),I(dn(.72),up(.9)),I(0,1),I(0,1024)};
 solve(x,0);cout<<"PASS smooth peaks excluded: "<<nodes<<" nodes, max depth "<<dep<<endl;
 for(auto i:drop)cout<<i<<" ";cout<<endl;
}

