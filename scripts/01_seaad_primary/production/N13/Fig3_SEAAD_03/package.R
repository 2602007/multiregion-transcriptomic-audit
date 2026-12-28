library(GLMMadaptive)
ga=function(d,k,start=1){
 X=d$X;p=ncol(X);ord=order(d$id)
 z=data.frame(y=d$y,X[,-1,drop=FALSE],off=d$off,g=factor(d$id),check.names=FALSE)[ord,]
 nm=colnames(X)[2]
 fm=reformulate(c(colnames(X)[-1],'offset(off)'),response='y')
 init=list(betas=as.numeric(qr.solve(X,log(d$y+.5)-d$off)),D=matrix(c(.18,.12,.28)[start]^2),phis=log(c(40,100,20)[start]))
 ctl=list(nAGQ=k,iter_EM=0,optimizer='optim',optim_method='BFGS',iter_qN_outer=30,
  iter_qN=12,iter_qN_incr=5,parscale_betas=.01,parscale_D=.08,parscale_phis=.08,
  tol3=1e-15,numeric_deriv='cd',max_coef_value=40,max_phis_value=exp(14))
 wr=character()
 # Fixed number of package-native fits, recenter adaptive nodes at the
 # package's preceding solution. Only the last fit supplies estimates.
 for(i in 1:3){
  fit=withCallingHandlers(mixed_model(fixed=fm,random=~1|g,data=z,family=GLMMadaptive::negative.binomial(),
   initial_values=init,control=ctl,penalized=FALSE),warning=function(w){wr<<-c(wr,conditionMessage(w));invokeRestart('muffleWarning')})
  init=list(betas=unname(fit$coefficients),D=matrix(as.numeric(fit$D)),phis=unname(fit$phis))
 }
 stopifnot(fit$control$nAGQ==k,identical(as.numeric(fit$offset),as.numeric(z$off)),
  identical(as.vector(model.matrix(fit$Terms$termsX,fit$model_frames$mfX)),as.vector(X[ord,])),
  identical(names(fit$coefficients),colnames(X)),identical(as.numeric(model.response(fit$model_frames$mfX)),as.numeric(z$y)),
  identical(as.character(fit$id[[1]]),as.character(z$g)),nrow(fit$post_modes)==nlevels(z$g),
  ncol(fit$post_modes)==1,identical(colnames(fit$post_modes),'(Intercept)'))
 H=fit$Hessian;ev=min(eigen((H+t(H))/2,symmetric=TRUE,only.values=TRUE)$values)
 sc=fit$score_vect_contributions
 g=max(abs(c(colSums(as.matrix(sc$score.betas)),sum(sc$score.D),sum(sc$score.phis))))
 stopifnot(ncol(as.matrix(sc$score.betas))==p,length(sc$score.D)==nlevels(z$g),length(sc$score.phis)==nrow(z))
 sd=sqrt(as.numeric(fit$D));phi=exp(as.numeric(fit$phis));b=unname(fit$coefficients[nm]);s=sqrt(diag(vcov(fit)))[nm];s=unname(s)
 fail=c(if(!isTRUE(fit$converged))'optimizer',if(!is.finite(g)||g>.001)'score',if(ev<=0)'Hessian',
  if(!is.finite(s)||s<=0)'SE',if(sd<=1e-4||sd>=exp(3-1e-6)||phi<=exp(-9+1e-6)||phi>=exp(14-1e-6))'boundary')
 data.frame(software='GLMMadaptive',software_version=packageDescription('GLMMadaptive')$Version,
 integration_method='adaptive Gauss-Hermite ML',quadrature_points=k,beta=b,SE=s,CI_lower=b-qnorm(.975)*s,CI_upper=b+qnorm(.975)*s,
 rate_ratio=exp(b),RR_lower=exp(b-qnorm(.975)*s),RR_upper=exp(b+qnorm(.975)*s),P=2*pnorm(-abs(b/s)),direction=ifelse(b>0,'U','D'),
 convergence=fit$converged,warnings=if(length(wr))gsub('[\n\t]',' ',paste(unique(wr),collapse=' | ')) else 'none',
 dispersion=phi,donor_random_SD=sd,logLik=as.numeric(logLik(fit)),max_abs_score=g,min_eigen=ev,
 intercept=unname(fit$coefficients[1]),matrix_offset_groups_checked=TRUE,valid=if(length(fail))paste(fail,collapse='+') else 'OK')
}
