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



using Box=array<I,3>; // x, d, y
I itz(I d,I a,I u0,int n) {
 I acc=0,h=u0/n;
 for(int j=0;j<n;j++){
  I t=h*I(j,j+1);
  acc=acc+t*(1-t)*((1-d)*sq(t)-sq(1-t))/(sq(1-d*t)*sq(1-(1-a)*t));
 }
 return acc*h;
}
long long nodes=0;
int maxd=0;
bool check(Box b, R cost){
 auto [x,d,y]=b;
 I a=g*(x.l+I(y.l));
 if(sq(a).l>=(1-d).r)return 1;
 I h=y.r/(I(x.l)*d.l+y.r);
 I t=(1-I(x.l))*h;
 if(((1-d)*sq(t)-sq(I(x.l))).r<=0)return 1;
 I upper=t/(x.l+t);
 I factor=x*d*sq(g)*y;
 for(int n:{16,64,256,1024}){
  if((factor*itz(d,a,upper,n).pos()).r<dn(cost))return 1;
  if(n>1 && max({x.size()*8,d.size(),y.size()})*n>8)break;
 }
 return 0;
}
void solve(Box b,R cost,int depth=0){
 nodes++;maxd=max(maxd,depth);
 if(check(b,cost))return;
 if(depth>52){for(auto t:b)cerr<<t<<" ";cerr<<endl;exit(1);}
 int j=0;R scale[3]={.17,1,1};
 for(int i=1;i<3;i++)if(b[i].size()/scale[i]>b[j].size()/scale[j])j=i;
 Box lo=b;lo[j].r=b[j].l=b[j].mid();
 solve(lo,cost,depth+1);solve(b,cost,depth+1);
}
int main(){
 I supremum=itz(I(0),g*exact(.27),exact(.73),4096);
 cout<<"x >= .27: "<<supremum<<endl;
 assert(supremum.r<0);
 R pr=.04;
 for(auto [xc,cost]:array<array<R,2>,5>{{{.10,.008},{.15,.004},{.20,.0015},{.24,.0005},{.27,.0001}}}){
  solve({I(dn(pr),up(xc)),I(0,1),I(0,up(1.1))},cost);
  cout<<"x "<<pr<<" to "<<xc<<" : "<<cost<<"  PASS "<<nodes<<" max depth "<<maxd<<endl;pr=xc;
 }
}
