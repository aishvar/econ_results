// Auction lower-bound certificate: compact region. C++20 + __int128, assertions ON.
// Every proof comparison uses integer enclosure. Floating values only for diagnostic output.
#ifdef NDEBUG
#error enable assertions
#endif
#include <iostream>
#include <cmath>
#include <cstdint>
#include <array>
#include <algorithm>
#include <unordered_map>
#include <map>
#include <cassert>
using namespace std;
using Z=int64_t;
using B=__int128_t;
constexpr Z F=Z(1)<<36;
Z lower(B n,Z d) {
    assert(d>0);
    B k=n>=0?n/d:-((-n+d-1)/d);
    assert(-B(1LL<<59)<k&&k<B(1LL<<60));
    return Z(k);
}
Z upper(B n,Z d){return -lower(-n,d);}
Z mlo(Z a,Z b){B k=(B(a)*b)>>36; assert(-B(1LL<<59)<k&&k<B(1LL<<59));return Z(k);}
Z mhi(Z a,Z b){return -mlo(-a,b);}
struct I {
    Z l,r;
    I():l(0),r(0){}
    I(int n):l(Z(n)*F),r(l){}
    I(Z a,Z b):l(a),r(b){assert(a<=b&&-B(1LL<<58)<a&&b<B(1LL<<58));}
    I lo() const{return I(l,l);}
    I hi() const{return I(r,r);}
    Z size() const{return r-l;}
};
I point(Z a){return I(a,a);}
I Q(int n,int d){return I(lower(B(n)*F,d),upper(B(n)*F,d));}
I operator+(I a,I b){return I(a.l+b.l,a.r+b.r);}
I operator-(I a,I b){return I(a.l-b.r,a.r-b.l);}
I operator-(I a){return I(-a.r,-a.l);}
I operator*(I a,I b){
    if(a.l>=0&&b.l>=0)return I(mlo(a.l,b.l),mhi(a.r,b.r));
    return I(min({mlo(a.l,b.l),mlo(a.l,b.r),mlo(a.r,b.l),mlo(a.r,b.r)}),
             max({mhi(a.l,b.l),mhi(a.l,b.r),mhi(a.r,b.l),mhi(a.r,b.r)}));
}
I operator/(I a,I b){
    assert(b.l>0);
    return I(lower(B(a.l)*F,a.l>=0?b.r:b.l), upper(B(a.r)*F,a.r>=0?b.l:b.r));
}
I sq(I a){return a*a;}
I pos(I a){return I(max(Z(0),a.l),max(Z(0),a.r));}
I shape(I z){return I(z.l,z.r);}
const I g=Q(905,1000),r=Q(223,100),w=Q(324,1000),rho=Q(5317,10000),al=1-2*w;
const I D=(rho-al)/(2*w),h=g*g,k=g-h;
I BR(I z,I q){return r*(1-q)/sq(1+(r*z-1)*q);}
I t1(I b,I z){return 1/(1+b*(1-z));}
// The mean weight f(A_y D_x/(A_x D_y)-1) in the two-endpoint integration formula.
I beta(I v){
    if(v.l>F)return 1-beta(1/v);
    if(v.r>=F){
        assert(v.size()<F/1000);
        return Q(1,2)+I(v.l-F,v.r-F);
    }
    assert(v.l>0);
    I z=1-v,u=1,s=0;
    for(int j=0;j<=1024;j++){
        s=s+u/Q((j+1)*(j+2),1); u=u*z;
        if(u.r<64||j==1024){
            I tail=u/Q((j+2)*(j+3),1)/v;
            return 1-s-I(0,tail.r);
        }
    }
    assert(false);return 0;
}
I int_eps(I x,I y,I gx,I gy,I ax,I ay,I dx,I dy) {
    I f=beta(ay*dx/(ax*dy));
    return (y-x)/(dx*dy)*((1-f)*gx/ax+f*gy/ay);
}
Z callsZ=0,callsA=0;
unordered_map<Z,Z> Ac;
map<pair<Z,Z>,Z> Zc;
I Acalc(I q){
    assert(!q.size());
    auto it=Ac.find(q.l);if(it!=Ac.end())return point(it->second);
    callsA++;
    I G=0,K=0,z=1-q,t1=z*(1-g),t2=z*(r-1)/r;
    for(int j=16;j>=0;j--)G=G*t1+q+z/(j+2);
    for(int j=48;j>=1;j--)K=K*t2+z*Q(j,j+1);
    I ans=al+w*(2*g*G+2*K/r)-rho*(2-q);
    Ac[q.l]=ans.l;return ans.lo();
}
Z boundF(I q,I C){
    assert(!q.size()&&!C.size());
    auto key=make_pair(q.l,C.l);
    auto it=Zc.find(key);if(it!=Zc.end())return it->second;
    callsZ++;
    I b=(1-C)/(C*(1-g)),Th=C/(1+g*(1-C));
    I R=int_eps(h,1,r*(1-q),r*(1-q),1/Th,1,1+(r*h-1)*q,1+(r-1)*q);
    I L=int_eps(g,1,g*g*q,g*q,1/C,1,g,g+(1-g)*q);
    I S=int_eps(g,1,g*g*b,g*b,1/Th,1/C,1/C,1);
    I val=Acalc(q)/(2*w*q)+R+L-D*(1-h)*Th-S;
    Zc[key]=val.l;
    return val.l;
}
I bil(I q,I C){
    Z U=min({boundF(q.lo(),C.lo()),boundF(q.hi(),C.lo()),boundF(q.lo(),C.hi()),boundF(q.hi(),C.hi())});
    return point(U)-(r*(r-1)+(1-g)/g)*sq(point(q.size()))/(4*q.lo())-(4+4/C.lo())*sq(point(C.size()))/8;
}
I penalty(I q,I C,I M,int N){
    I d0=1+g*(1-C),theta=C/d0,u=M/d0,m=C*u;
    I P=(1-u)/k,b=(1-C)/(C*(1-g));
    I A=2,W=Q(91021,1000000);
    if((2*m).r>BR(h,q).l){A=1;W=Q(165704,1000000);}
    assert((A*m).r<=BR(h,q).l);
    I pen=g*h*sq(theta)*M*(1-M)/(1+g*(1-u))+h*sq(m)*W;
    // Credits and excess in the middle band. X_+ times L has trapezoid upper bound.
    I L0=m/(1+g*(1-u)),T0=theta;
    I pad=6*r*r*r*sq(q)*sq(g*k/N)/8;
    I val0=L0*pos(h*b*T0*T0+A*m-BR(g*h,q)+pad);
    I sum=0,extra=0;
    for(int i=1;i<=N;i++){
        I x=Q(i,N),z=h+k*x;
        I T1=C/(1+g*(1-C)*(1-x)),L1=m/(1+g*(1-u)*(1-x));
        I val=L1*pos(z*b*sq(T1)+A*m-BR(g*z,q)+pad);
        sum=sum+val0+val;val0=val;
        // Integrate the possible difference from using the chord instead of T.
        I T=I(T0.l,T1.r),L=I(L0.l,L1.r);
        T0=T1;L0=L1;
        I xx=Q(i-1,N);
        I V0=m/(1-(1-u)*xx);
        I Z=I((h+k*xx).l,z.r);
        I Hmin=(h+k*xx)/g*b*sq(C/(1-(1-C)*xx));
        I Gmax=g*(1+P*h)*m/sq(1+g*(1-u)*(1-x));
        I extra_slope=0;
        if((T+V0).l<C.r)extra_slope=g*L*Z*b*T;
        I err=pos(BR(Z,q)-Hmin+Gmax-D*(T+V0)+extra_slope)*pos(T-V0);
        extra=extra+err;
    }
    return pen+g*k*sum/(2*N)+k*extra/N;
}
Z boxes=0,passed=0,minpass=F,sumN=0;
int maxdepth=0;
void check(I q,I C,I M,int depth){
    boxes++;maxdepth=max(maxdepth,depth);
    I v=bil(q,C);
    int N=(depth<17?12:depth<23?24:48);
    I gap=v-penalty(q,C,M,N);
    sumN+=N;
    if(gap.l>0){passed++;minpass=min(minpass,gap.l);return;}
    if(depth>=44){
        cerr<<"unresolved "<<double(q.l)/F<<" "<<double(C.l)/F<<" "<<double(M.l)/F<<" gap "<<double(gap.l)/F<<endl;exit(1);
    }
    if((boxes%1000000)==0)cerr<<"boxes "<<boxes<<endl;
    if(5*q.size()>=max(2*C.size(),M.size())){
        Z t=(q.l+q.r)/2;check(I(q.l,t),C,M,depth+1);check(I(t,q.r),C,M,depth+1);
    }else if(2*C.size()>=M.size()){
        Z t=(C.l+C.r)/2;check(q,I(C.l,t),M,depth+1);check(q,I(t,C.r),M,depth+1);
    }else{
        Z t=(M.l+M.r)/2;check(q,C,I(M.l,t),depth+1);check(q,C,I(t,M.r),depth+1);
    }
}
int main(){
    check(I(F/20,F/4),I(F/20,F),I(0,F),0);
    cout<<"PASS: boxes "<<boxes<<", leaves "<<passed<<", minimum positive units "<<minpass<<" of "<<F<<", max depth "<<maxdepth<<", quadrature cells "<<sumN<<", endpoint calls "<<callsZ<<"/"<<callsA<<endl;
}
