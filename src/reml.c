#include <math.h>
#include <float.h>
static double score(int n,int m,const double*d,const double*v,double a,double h) {
 double s=0,b=0;
 for(int j=0;j<n;j++){
  double k=1/(1+h*d[j]),dk=d[j]*k;
  s+=dk;a+=v[j]*k;b+=dk*v[j]*k;
 }
 return s-m*b/a;
}
static double val(int n,int m,const double*d,const double*v,double a,double h){
 double s=0;
 for(int j=0;j<n;j++){double k=1+h*d[j];s+=log(k);a+=v[j]/k;}
 return s+m*log(a);
}
void fit(int g,int n,int m,const double*d,const double*vv,const double*e,double*out){
 for(int i=0;i<g;i++){
  const double*v=vv+i*n; double best=0,lo=0,sl=score(n,m,d,v,e[i],0),small=val(n,m,d,v,e[i],0);
  for(double hi=0.0001;hi<1.e7;hi*=2.5){
   double sh=score(n,m,d,v,e[i],hi);
   if(sl<0 && sh>=0){
    double a=lo,b=hi;
    for(int j=0;j<38;j++){double c=(a+b)/2;if(score(n,m,d,v,e[i],c)<0)a=c;else b=c;}
    double x=(a+b)/2,z=val(n,m,d,v,e[i],x);
    if(z<small){best=x;small=z;}
   }
   sl=sh;lo=hi;
  }
  out[i]=sl<0?NAN:best;
 }
}
