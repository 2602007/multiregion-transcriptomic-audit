// Supplementary NB2 random-intercept fits on joint donor subsets.
// Scores and observed information by posterior integration (Louis identity).
#include <cmath>
#include <algorithm>
#include <vector>
using namespace std;
constexpr int P=18;
struct Rec{double y,off,x[P],mu,dg,tg;int id;};
void psi(double x,double &v,double &t){
 v=t=0;
 while(x<10){v-=1/x;t+=1/(x*x);x++;}
 double a=1/x,b=a*a;
 v+=log(x)-.5*a-b*(1./12-b*(1./120-b*(1./252-b*(1./240-b/132))));
 t+=a+.5*b+a*b*(1./6-b*(1./30-b*(1./42-b*(1./30-b*5./66))));
}
bool chol(int p,double h[][P],double *g){
 for(int i=0;i<p;i++){
  for(int j=0;j<=i;j++){double s=h[i][j];for(int k=0;k<j;k++)s-=h[i][k]*h[j][k];
   if(i==j){if(!(s>1e-10))return false;h[i][i]=sqrt(s);}
   else h[i][j]=s/h[j][j];}
  for(int j=0;j<i;j++)g[i]-=h[i][j]*g[j];g[i]/=h[i][i];}
 for(int i=p-1;i>=0;i--){for(int j=i+1;j<p;j++)g[i]-=h[j][i]*g[j];g[i]/=h[i][i];}
 return true;
}
struct Model{
 int n,p;Rec r[520];double *quad;
 bool score(double *th,const unsigned char *mask,int k,double *g,double H[][P],bool info){
  double phi=exp(th[p]),prec=exp(-2*th[p+1]),v,w;psi(phi,v,w);
  for(int i=0;i<n;i++){
   Rec &a=r[i];if(!mask[a.id])continue;
   double m=a.off;for(int j=0;j<p;j++)m+=a.x[j]*th[j];a.mu=exp(m);
   psi(phi+a.y,a.dg,a.tg);a.dg-=v;a.tg-=w;
  }
  double *node=quad+(k==9?0:18),*add=node+k;
  for(int lo=0,hi;lo<n;lo=hi){
   hi=lo+1;while(hi<n&&r[hi].id==r[lo].id)hi++;
   if(!mask[r[lo].id])continue;
   double b=0,h=0;
   for(int it=0;it<30;it++){
    double e=exp(b),u=-b*prec;h=prec;
    for(int i=lo;i<hi;i++){auto &a=r[i];double m=a.mu*e,rr=1/(m+phi);u+=phi*(a.y-m)*rr;h+=(a.y+phi)*phi*m*rr*rr;}
    if(abs(u/h)<1e-11)break;if(it==29)return false;b+=clamp(u/h,-2.,2.);
   }
   double sc=1/sqrt(h),G[18][P]={},L[18],W[18],mx=-1e300,den=0;
   double diag[18][6],mix[18][6],pp[18]={},ss[18],E[P]={};
   for(int q=0;q<k;q++){
    double z=b+node[q]*sc,e=exp(z);L[q]=add[q]-.5*prec*z*z;
    ss[q]=2*prec*z*z;G[q][p+1]=prec*z*z-1;
    for(int i=lo;i<hi;i++){
     auto &a=r[i];double m=a.mu*e,rr=1/(m+phi),t=m*rr,eta=phi*(a.y-m)*rr,f=log1p(m/phi),lp=phi*(a.dg-f);
     L[q]+=a.y*z-(phi+a.y)*f;
     for(int j=0;j<p;j++)G[q][j]+=eta*a.x[j];
     G[q][p]+=lp-eta;
     if(info){diag[q][i-lo]=(a.y+phi)*t*phi*rr;mix[q][i-lo]=-eta*t;pp[q]-=lp+phi*phi*a.tg+phi*t-eta*t;}
    }mx=max(mx,L[q]);
   }
   for(int q=0;q<k;q++){W[q]=exp(L[q]-mx);den+=W[q];}
   for(int q=0;q<k;q++){W[q]/=den;for(int j=0;j<p+2;j++)E[j]+=W[q]*G[q][j];}
   for(int j=0;j<p+2;j++)g[j]+=E[j];
   if(!info)continue;
   for(int i=lo;i<hi;i++){
    double d=0,m=0;for(int q=0;q<k;q++){d+=W[q]*diag[q][i-lo];m+=W[q]*mix[q][i-lo];}
    for(int j=0;j<p;j++){double x=r[i].x[j];H[p][j]+=m*x;for(int t=0;t<=j;t++)H[j][t]+=d*x*r[i].x[t];}
   }
   for(int q=0;q<k;q++){
    H[p][p]+=W[q]*pp[q];H[p+1][p+1]+=W[q]*ss[q];
    for(int j=0;j<p+2;j++){double d=W[q]*(G[q][j]-E[j]);for(int t=0;t<=j;t++)H[j][t]-=d*(G[q][t]-E[t]);}
   }
  }return true;
 }
 int fit(double *th,const unsigned char *m,int k,bool init=false){
  for(int it=0;it<18;it++){
   double g[P]={},h[P][P]={};if(!score(th,m,k,g,h,true))return 2;
   if(init)for(int j:{1,p,p+1}){g[j]=0;for(int i=0;i<p+2;i++)h[max(i,j)][min(i,j)]=i==j;}
   double err=0;for(int i=0;i<p+2;i++){if(!isfinite(g[i]))return 3;err=max(err,abs(g[i]));}
   if(!chol(p+2,h,g))return 4;
   if(err<1e-5){
    if(init||k==17)return 0;
    double hi[P]={};if(!score(th,m,17,hi,h,false))return 5;
    for(int j=0;j<p+2;j++)if(!isfinite(hi[j])||abs(hi[j])>9e-5)return 6;
    return 0;
   }
   double fac=1;
   if(!init)fac=max({1.,abs(g[p])/.8,abs(g[p+1])/.6});
   for(int i=0;i<p+2;i++)th[i]+=g[i]/fac;
   if(th[p]>14||th[p]<-9||th[p+1]<-9.21||th[p+1]>3)return 7;
  }return 8;
 }
};
extern "C" void run(int n,int p,int nd,double *x,long *ids,double *off,double *y,double *init,double *quad,unsigned char *masks,double *out){
 Model f;f.n=n;f.p=p;f.quad=quad;unsigned char all[84];fill(all,all+84,1);
 for(int i=0;i<n;i++){auto &a=f.r[i];a.id=ids[i];a.y=y[i];a.off=off[i];copy(x+i*p,x+i*p+p,a.x);}
 int e=f.fit(init,all,9,true);
 for(int j=0;j<nd;j++){
  double th[P];copy(init,init+p+2,th);int st=e?10+e:f.fit(th,masks+j*84,9);
  if(st==6)st=f.fit(th,masks+j*84,17);
  out[j*2]=st?NAN:th[1];out[j*2+1]=st;
 }
}
