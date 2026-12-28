// Supplementary NB2 random-intercept fits on joint donor subsets.
// Scores and observed information by posterior integration (Louis identity).
#include <cmath>
#include <algorithm>
#include <vector>
using namespace std;
constexpr int P=20;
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
 double se=0;double beta=0; bool equal=false;
 int fit(double *th,const unsigned char *m,int k,bool init=false){
  for(int it=0;it<25;it++){
   double g[P]={},h[P][P]={};if(!score(th,m,k,g,h,true))return 2;
   if(init)for(int j:{1,p,p+1}){g[j]=0;for(int i=0;i<p+2;i++)h[max(i,j)][min(i,j)]=i==j;}
   double err=0;for(int i=0;i<p+2;i++){if(!isfinite(g[i]))return 3;err=max(err,abs(g[i]));}
   double orig[P][P],bg[P];copy(g,g+p+2,bg);
   for(int l=0;l<p+2;l++)copy(h[l],h[l]+p+2,orig[l]);
   if(!chol(p+2,h,g)){
    if(err<1e-5)return 4;
    bool ok=false;
    for(double lambda:{.05,.2,1.,5.,25.}){
     for(int r=0;r<p+2;r++){copy(orig[r],orig[r]+p+2,h[r]); h[r][r]+=lambda*(abs(orig[r][r])+10);g[r]=bg[r];}
     if(chol(p+2,h,g)){ok=true;break;}
    } if(!ok)return 4;
   }
   if(err<1e-5){
    double w[P]={};w[1]=1.;beta=th[1];se=0;
    if(equal)for(int j=p-5;j<p;j++){w[j]=1./6;beta+=th[j]/6;}
    for(int i=0;i<p+2;i++){for(int j=0;j<i;j++)w[i]-=h[i][j]*w[j];w[i]/=h[i][i];se+=w[i]*w[i];}
    se=sqrt(se);if(!isfinite(se)||se<1e-10)return 3;
    if(init||k==17)return 0;
    double hi[P]={};if(!score(th,m,17,hi,h,false))return 5;
    for(int j=0;j<p+2;j++)if(!isfinite(hi[j])||abs(hi[j])>9e-5)return 6;
    return 0;
   }
   double fac=1;
   if(!init){fac=max({1.,abs(g[p])/.7,abs(g[p+1])/.45});for(int j=0;j<p;j++)fac=max(fac,abs(g[j])/.8);}
   for(int i=0;i<p+2;i++)th[i]+=g[i]/fac;
   if(th[p]>14||th[p]<-9||th[p+1]<-9.21||th[p+1]>3)return 7;
  }return 8;
 }
};
// Synthetic-only solver. Equal target is the mean of six fitted region slopes.
extern "C" void simfit(int n,int p,int nd,int eq,int del,double cut,double *x,long *id,double *off,double *y,double *quad,double *out){
 Model a;a.n=n;a.p=p;a.quad=quad;a.equal=eq;
 unsigned char m[84];fill(m,m+84,1);
 double base[P]={};double tot=0,lib=0;
 for(int j=0;j<n;j++){auto &r=a.r[j];r.id=id[j];r.y=y[j];r.off=off[j];copy(x+j*p,x+j*p+p,r.x);tot+=y[j];lib+=exp(off[j]);}
 base[0]=log(tot/lib);base[p]=log(60.);base[p+1]=log(.15);
 auto solve=[&](double* t){
  int st=a.fit(t,m,9);if(st==6)st=a.fit(t,m,17);
  if(st){for(int j=0;j<3;j++){copy(base,base+p+2,t);t[p]=log(j==0?20.:(j==1?120.:8.));t[p+1]=log(j==0?.25:(j==1?.09:.18));
    st=a.fit(t,m,17); if(!st)break;}}
  return st;
 };
 double th[P];copy(base,base+p+2,th);
 int state=solve(th);out[0]=state;if(state)return;
 out[1]=a.beta;out[2]=a.se;double b=a.beta;
 if(del && abs(b)>=cut*a.se){
  out[3]=1;out[4]=0;
  for(int i=0;i<nd;i++){
   double r[P];copy(th,th+p+2,r);m[i]=0;state=solve(r);m[i]=1;out[4]++;
   if(state){out[3]=-1;out[5]=state;break;}
   if(a.beta*b<=0||abs(a.beta)<cut*a.se){out[3]=0;break;}
  }
 }
}
