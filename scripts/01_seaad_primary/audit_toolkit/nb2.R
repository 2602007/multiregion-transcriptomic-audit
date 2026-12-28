# N13 analytic NB2 likelihood, Phase 1 copy. Requires statmod.
validate_fit=function(conv,err,sd,phi,H){
 why=c(if(conv!=0)'optimizer',if(!is.finite(err)||err>1e-3)'score',
 if(!is.finite(sd)||sd<=1e-4)'singular_intercept',
 if(sd>=exp(3-1e-6)||phi<=exp(-9+1e-6)||phi>=exp(14-1e-6))'boundary',
 if(any(!is.finite(H))||min(eigen(H,symmetric=TRUE,only.values=TRUE)$values)<=0)'Hessian')
 if(length(why))paste(why,collapse=';') else 'OK'
}
engine=function(X,y,off,id,k=25){
 ii=order(id);id=as.integer(factor(id[ii]));y=y[ii];off=off[ii];X=X[ii,,drop=FALSE]
 n=length(id);m=max(id);p=ncol(X);ag=function(x)rowsum(x,id,reorder=FALSE)
 gh=statmod::gauss.quad.prob(k,"normal");nodes=gh$nodes
 add=matrix(rep(log(gh$weights)+nodes^2/2,each=m),m)
 y0=pmax(y,1);last=NULL;ans=NULL
 calc=function(th,info=FALSE){
  if(identical(th,last)&&(!info||!is.null(ans$H)))return(ans)
  phi=exp(th[p+1]);s=exp(th[p+2]);prec=1/s^2
  mu=exp(off+drop(X%*%th[1:p]));b=numeric(m)
  for(i in 1:40){
   u=mu*exp(b[id]);a=phi/(u+phi)
   g=drop(ag(a*(y-u)))-b*prec
   h=drop(ag((y+phi)*a*(u/(u+phi))))+prec
   if(max(abs(g/h))<1e-12)break
   b=b+pmin(2,pmax(-2,g/h))
  }
  if(i==40)stop('mode')
  sc=1/sqrt(h);z=b+tcrossprod(sc,nodes);u=mu*exp(z[id,,drop=FALSE])
  a=phi/(u+phi);t=u/(u+phi)
  # The two log ratios avoid subtracting O(y log y) terms.
  center=dnbinom(y,mu=y0,size=phi,log=TRUE)
  dev=-phi*log1p((u-y0)/(y0+phi))+y*log1p(a*((u-y0)/y0))
  L=ag(dev)+drop(ag(center))-.5*prec*z^2+log(sc/s)+add
  peak=do.call(pmax,as.data.frame(L));W=exp(L-peak);den=rowSums(W);W=W/den
  w=W[id,,drop=FALSE]
  eta=a*(y-u)
  lp=phi*(digamma(y+phi)-digamma(phi)-log1p(u/phi))
  gp=lp-eta;gs=z^2*prec-1
  grad=c(crossprod(X,rowSums(w*eta)),sum(w*gp),sum(W*gs))
  H=NULL
  if(info){
   # Louis: posterior average of complete negative Hessian minus
   # within-donor posterior covariance of complete scores.
   H=matrix(0,p+2,p+2);j=seq_len(p)
   H[j,j]=crossprod(X,X*rowSums(w*(y+phi)*t*a))
   H[j,p+1]=H[p+1,j]=-drop(crossprod(X,rowSums(w*eta*t)))
   H[p+1,p+1]=-sum(w*(lp+phi^2*(trigamma(y+phi)-trigamma(phi))+phi*t-eta*t))
   H[p+2,p+2]=2*sum(W*(gs+1))
   S=cbind(vapply(j,function(i)as.vector(ag(X[,i]*eta)),numeric(m*k)),as.vector(ag(gp)),as.vector(gs))
   E=rowsum(S*as.vector(W),rep(1:m,k),reorder=FALSE)
   H=H-crossprod((S-E[rep(1:m,k),,drop=FALSE])*sqrt(as.vector(W)))
   H=(H+t(H))/2
  }
  last<<-th;ans<<-list(f=-sum(peak+log(den)),g=-grad,H=H);ans
 }
 calc
}
bounds=function(p)list(lo=c(rep(-Inf,p),-9,-14),hi=c(rep(Inf,p),14,3))
precon=function(X,id){
 p=ncol(X);D=diag(p+2);a=rowsum(X,id)
 J=40*crossprod(X)-crossprod(a,a*(40^2/(25+40*as.numeric(table(id)))))
 D[1:p,1:p]=solve(chol(J));D[p+1,p+1]=D[p+2,p+2]=.1;D
}
fit2=function(dat,f,D,algo,start,scale){
 X=dat$X;y=dat$y;off=dat$off;id=dat$id;p=ncol(X);lim=bounds(p)
 init=if(start=='A')c(log(sum(y)/sum(exp(off))),rep(0,p-1),log(10),log(.25)) else
  c(qr.solve(X,log(y+.5)-off),log(100),log(.12))
 if(!scale)D=diag(p+2)
 tr=function(z)as.vector(init+D%*%z)
 fn=function(z){
  th=tr(z);if(any(th<lim$lo|th>lim$hi))return(Inf)
  tryCatch({out=f(th)$f;if(is.finite(out))out else Inf},error=function(e)Inf)
 }
 gr=function(z)as.vector(crossprod(D,f(tr(z))$g))
 zero=numeric(p+2)
 if(algo=='nlminb'){
  a=nlminb(zero,fn,gradient=gr,lower=(lim$lo-init)/diag(D),upper=(lim$hi-init)/diag(D),
   control=list(rel.tol=1e-12,x.tol=1e-10,iter.max=450,eval.max=750))
  it=a$iterations
 }else{
  a=optim(zero,fn,gr,method='BFGS',control=list(reltol=1e-13,maxit=450))
  it=unname(a$counts[1])
 }
 th=tr(a$par);r=f(th,TRUE);before=max(abs(r$g));steps=0
 if(a$convergence==0)for(j in 1:3){
  if(max(abs(r$g))<=1e-5||min(eigen(r$H,symmetric=TRUE,only.values=TRUE)$values)<=0)break
  step=drop(solve(r$H,r$g));nt=th-step
  if(max(abs(step))>.1||any(nt<=lim$lo|nt>=lim$hi)||f(nt)$f>r$f+1e-7||max(abs(f(nt)$g))>=max(abs(r$g)))break
  th=nt;r=f(th,TRUE);steps=j
 }
 list(th=th,exit=a$convergence,msg=if(is.null(a$message))'BFGS' else a$message,iterations_or_fn=it,initial_score=before,polish=steps)
}
spread=function(H){
 ev=eigen(H,symmetric=TRUE,only.values=TRUE)$values
 if(min(ev)<=0)return(rep(NA_real_,ncol(H)))
 sqrt(diag(solve(H)))
}
