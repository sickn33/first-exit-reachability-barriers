// Build with -ffp-contract=off and without fast-math. Endpoints enclose each primitive operation.
#include <cmath>
#include <iostream>
#include <iomanip>
#include <vector>
#include <algorithm>
#include <limits>
#include <cstdlib>
using namespace std;
struct I{ double l,h; I(double v=0):l(v),h(v){} I(double a,double b):l(a),h(b){} };
static double dn(double x){return nextafter(x,-INFINITY);} static double up(double x){return nextafter(x,INFINITY);}
I operator+(I a,I b){return {dn(a.l+b.l),up(a.h+b.h)};}
I operator-(I a,I b){return {dn(a.l-b.h),up(a.h-b.l)};}
I operator*(I a,I b){double v=a.l*b.l,w=a.l*b.h,y=a.h*b.l,z=a.h*b.h;return {dn(min(min(v,w),min(y,z))),up(max(max(v,w),max(y,z)))};}
I operator/(I a,I b){if(b.l<=0)abort();return a*I(dn(1/b.h),up(1/b.l));}
I sq(I a){return {a.l*a.h<=0?0:dn(min(a.l*a.l,a.h*a.h)),up(max(a.l*a.l,a.h*a.h))};}
I rt(I a){if(a.l<0)abort();return {dn(sqrt(a.l)),up(sqrt(a.h))};}
struct Poly{ I p[3][3]; };
struct F{I u,ux,uz;};
F field(const Poly& p,I a,I t,I dx,I dz){
  I f[3],df[3];
  for(int k=0;k<3;k++){f[k]=(p.p[k][2]*t+p.p[k][1])*t+p.p[k][0];df[k]=2*p.p[k][2]*t+p.p[k][1];}
  return {(f[2]*a+f[1])*a+f[0],(2*f[2]*a+f[1])*2/dx,((df[2]*a+df[1])*a+df[0])*2/dz};
}
Poly make(const vector<double>& V,int i,int j,int cols){
  I tmp[3][3];Poly c;
  for(int k=0;k<3;k++){
    I a=V[(2*i+k)*cols+2*j],b=V[(2*i+k)*cols+2*j+1],d=V[(2*i+k)*cols+2*j+2];
    tmp[k][0]=b;tmp[k][1]=(d-a)*.5;tmp[k][2]=(a+d)*.5-b;
  }
  for(int l=0;l<3;l++){c.p[0][l]=tmp[1][l];c.p[1][l]=(tmp[2][l]-tmp[0][l])*.5;c.p[2][l]=(tmp[0][l]+tmp[2][l])*.5-tmp[1][l];}
  return c;
}

struct J{
 I v,g[3];
 J(double n=0):v(n){} J(I v):v(v){}
 static J variable(double l,double h,int k){J out(I(l,h));out.g[k]=1;return out;}
};
J operator+(const J&a,const J&b){J c(a.v+b.v);for(int i=0;i<3;i++)c.g[i]=a.g[i]+b.g[i];return c;}
J operator-(const J&a,const J&b){J c(a.v-b.v);for(int i=0;i<3;i++)c.g[i]=a.g[i]-b.g[i];return c;}
J operator*(const J&a,const J&b){J c(a.v*b.v);for(int i=0;i<3;i++)c.g[i]=a.g[i]*b.v+a.v*b.g[i];return c;}
J operator/(const J&a,const J&b){J c(a.v/b.v);for(int i=0;i<3;i++)c.g[i]=(a.g[i]-c.v*b.g[i])/b.v;return c;}
J jsq(const J&a){J c(sq(a.v));for(int i=0;i<3;i++)c.g[i]=I(2)*a.v*a.g[i];return c;}
J jrt(const J&a){J c(rt(a.v));for(int i=0;i<3;i++)c.g[i]=a.g[i]/(I(2)*c.v);return c;}
struct JF{J u,ux,uz;};
JF jf(const Poly&p,J a,J t,I dx,I dz){
 J f[3],df[3];for(int k=0;k<3;k++){f[k]=(J(p.p[k][2])*t+p.p[k][1])*t+p.p[k][0];df[k]=J(I(2)*p.p[k][2])*t+p.p[k][1];}
 return {(f[2]*a+f[1])*a+f[0],(J(2)*f[2]*a+f[1])*2/J(dx),((df[2]*a+df[1])*a+df[0])*2/J(dz)};
}

struct Box{double a,b,t,u,d,e;int depth;};
struct Check{
 Poly base,diff;I x0,z0,dx,dz,span,acc,exh;long long count=0; int bad=0;
 I eval(Box v,int mode){
   I a(v.a,v.b),t(v.t,v.u),d(v.d,v.e);
   I X=x0+(a+1)*.5*dx,Z=z0+(t+1)*.5*dz;
   F f=field(base,a,t,dx,dz),h=field(diff,a,t,dx,dz);
   I U=f.u+d*h.u,ux=f.ux+d*h.ux,uz=f.uz+d*h.uz,w=U+2/X;
   if(w.l<=0)return {-INFINITY,INFINITY};
   I sn=1-sq(Z);sn.l=max(0.,sn.l);sn.h=min(1.,sn.h);
   I drift=I(0)-ux*Z-uz*sn*((X*w-1)/(sq(X)*w));
   if(mode==0)return drift;
   I force=rt(4+sq(uz/w)*sn)/(1+d*span);
   if(mode==1)force=force+h.u/(span*exh*rt(w));
   return drift+acc*force;
 }
 // Split the variable that minimizes the largest enclosure of the two child boxes.
 bool verify(int i,int j,int mode){
   vector<Box> st={{-1,1,-1,1,0,1,0}};
   if(mode==2)st[0].d=1;
   while(!st.empty()){
     Box v=st.back();st.pop_back();I r=eval(v,mode);count++;
     if(r.h<0)continue;
     double ac=(v.a+v.b)/2,tc=(v.t+v.u)/2,dc=(v.d+v.e)/2;
     Box center{ac,ac,tc,tc,dc,dc,v.depth};
     if(r.l>0||eval(center,mode).l>0||v.depth>65){
       cout<<"FAIL "<<i<<" "<<j<<" "<<mode<<" "<<(ac+1)/2<<" "<<(tc+1)/2<<" "<<dc<<" "<<eval(center,mode).l<<"\n";return false;
     }
     int axis=0; double width[3]={v.b-v.a,v.u-v.t,v.e-v.d};
     J aa=J::variable(v.a,v.b,0),tt=J::variable(v.t,v.u,1),dd=J::variable(v.d,v.e,2);
     J X=J(x0)+(aa+1)*.5*J(dx),Z=J(z0)+(tt+1)*.5*J(dz);
     JF ff=jf(base,aa,tt,dx,dz),hh=jf(diff,aa,tt,dx,dz);
     J w=ff.u+dd*hh.u+2/X;
     if(w.v.l>0){
       J ux=ff.ux+dd*hh.ux,uz=ff.uz+dd*hh.uz,sn=1-jsq(Z);
       sn.v.l=max(0.,sn.v.l);sn.v.h=min(1.,sn.v.h);
       J rhs=J(0)-ux*Z-uz*sn*((X*w-1)/(jsq(X)*w));
       if(mode!=0){
         J force=jrt(4+jsq(uz/w)*sn)/(1+dd*J(span));
         if(mode==1)force=force+hh.u/(J(span)*J(exh)*jrt(w));
         rhs=rhs+J(acc)*force;
       }
       I centered=eval(center,mode);
       double largest=-1;
       const double mids[]={ac,tc,dc}, lows[]={v.a,v.t,v.d}, highs[]={v.b,v.u,v.e};
       for(int k=0;k<3;k++){
         I off=I(lows[k],highs[k])-mids[k];centered=centered+rhs.g[k]*off;
         double influence=max(abs(rhs.g[k].l),abs(rhs.g[k].h))*width[k];
         if(width[k]>0 && influence>largest){axis=k;largest=influence;}
       }
       if(centered.h<0)continue;
     }else axis=width[0]>=width[1]?0:1;
     Box bestl=v,besth=v;bestl.depth=besth.depth=v.depth+1;
     if(axis==0){bestl.b=ac;besth.a=ac;}else if(axis==1){bestl.u=tc;besth.t=tc;}else{bestl.e=dc;besth.d=dc;}
     st.push_back(besth);st.push_back(bestl);
   }
   return true;
 }
};
int main(int argc,char**argv){
 int n,m;double span,bl,bh,cl,ch;cin>>n>>m>>span>>bl>>bh>>cl>>ch;
 vector<double>x(n+1),z(m+1),u((2*n+1)*(2*m+1)),h(u.size());for(auto p:{&x,&z,&u,&h})for(auto&v:*p)cin>>v;
 int i0=argc>1?atoi(argv[1]):0,i1=argc>2?atoi(argv[2]):n;long long ct=0;int bad=0;
 cout<<setprecision(15);
 for(int i=i0;i<i1;i++)for(int j=0;j<m;j++){
   Check ck;ck.base=make(u,i,j,2*m+1);ck.diff=make(h,i,j,2*m+1);
   for(int k=0;k<3;k++)for(int l=0;l<3;l++)ck.diff.p[k][l]=ck.diff.p[k][l]-ck.base.p[k][l];
   ck.x0=x[i];ck.z0=z[j];ck.dx=I(x[i+1])-x[i];ck.dz=I(z[j+1])-z[j];ck.span=span;ck.acc=I(bl,bh);ck.exh=I(cl,ch);
   for(int mode=0;mode<3;mode++)if(!ck.verify(i,j,mode))bad++;
   ct+=ck.count;
 }
 cout<<"TOTAL "<<i0<<" "<<i1<<" "<<ct<<" "<<bad<<endl;
}
