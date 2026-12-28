options(stringsAsFactors=FALSE)
tab=function(f){z=read.delim(paste0(f,".tsv"),quote="",check.names=FALSE);z[]=lapply(z,function(k)if(is.character(k)&&all(k%in%c("True","False")))as.logical(k) else k);z}
x=tab("results/comparisons"); y=tab("supplement/row_contrasts")
sl=tab("results/slopes");cv=tab("results/regional_cov")
r=c("AnG","DFC","HIP","LEC","MEC","MTG")
stopifnot(!anyDuplicated(y$idx),setequal(x$idx[x$status==0],y$idx))
s=split(sl,sl$idx);cv=cv[match(y$idx,cv$idx),];u=x[match(y$idx,x$idx),]
vnames=as.vector(outer(r,r,paste,sep="_"))
cells=tab("source_data/V5_availability")
check=t(vapply(seq_len(nrow(y)),function(i){
 d=s[[as.character(y$idx[i])]]
 d=d[match(r,d$region),]
 a=cells[cells$cell==u$cell[i],]
 n=a$eligible[match(r,a$region)]
 stopifnot(all(n==d$n))
 w=n/sum(n); B=rep(1/6,6); V=matrix(as.numeric(cv[i,vnames]),6)
 stopifnot(max(abs(V-t(V)))<1e-10)
 L=rbind(w,B,w-B)
 c(weighted.mean(d$slope,n),mean(d$slope),sqrt(diag(L%*%V%*%t(L))))
},numeric(5)))
err=abs(check-cbind(y$A,y$B,y$A_se,y$B_se,y$diff_se))
print(apply(err,2,max));stopifnot(max(err)<1e-10,max(abs(check[,2]-u$beta))<1e-10,max(abs(check[,4]-u$se))<1e-10)
stopifnot(max(abs(y$lo-(check[,1]-check[,2]-qnorm(.975)*check[,5])))<1e-10,max(abs(y$hi-(check[,1]-check[,2]+qnorm(.975)*check[,5])))<1e-10)
a=abs(check[,1]); b=abs(check[,2]);m=abs(u$M1_beta);t=u$strict
large=function(l,r) l<.7*r|l>1.3*r
h=large(b,m)&t; j=h&!large(a,m)&!large(b,a)
stopifnot(all(y$compound[t]==j[t]),sum(j)==20,sum(h)==23,all((a-m)[h]*(b-a)[h]>0))
sm=tab("supplement/row_summary");k=0
for (z in list(a/m,b/a,b/m)){
 k=k+1;v=z[t];stopifnot(sum(v<.7)==sm$lower[k],sum(v>1.3)==sm$higher[k],abs(median(abs(v-1))-sm$median_abs[k])<1e-12)
}
stopifnot(all(check[t,1]*check[t,2]>0),all(check[t,1]*u$M1_beta[t]>0))
cat("PASS | independent linear algebra over",nrow(y),"fits including",sum(t),"strict. A, B, SE(A), SE(B), SE(A-B), interval, ratios, 20/23 stacked and 23/23 aligned.\n")
d=x[x$strict,]; g=abs(d$M3_beta)<.7*abs(d$M2_beta);k=abs(d$M4_beta)<.7*abs(d$M1_beta)
stopifnot(sum(g,na.rm=T)==169,sum(k)==131,sum(g&k,na.rm=T)==105,sum(g|k,na.rm=T)==195,sum((g|k)&(abs(d$M3_beta)<.7*abs(d$M1_beta)|k),na.rm=T)==192)
p=tab("source_data/P0_locked");p$group=interaction(p$cell,p$axis,p$event)
Sys.setlocale("LC_COLLATE","C")
o=ave(seq_len(nrow(p)),p$group,FUN=function(i)rank(p$key[i]))<=6
stopifnot(sum(o)==97,sum(o&p$event)==37,all((o|p$gene%in%c("FSD1","ENTPD1","ELAVL4"))==p$panel),sum(p$panel)==99,sum(p$event&p$panel)==38)
f=tab("source_data/S8_eligibility")
ii=match(paste(x$gene,x$cell),paste(f$gene,f$cell));a=!(x$gene%in%f$gene);miss=is.na(ii)
stopifnot(sum(f$zero[ii],na.rm=T)==989,all(f$complete[ii[!miss]]))
for (ax in unique(x$axis)){
 t=x$axis==ax; print(c(ax,sum(t),sum(t&a),sum(t&miss&!a),sum(t&!miss)))
 stopifnot(all(c(sum(t),sum(t&a),sum(t&miss&!a),sum(t&!miss))==if(grepl("pTau",ax))c(3864,40,1235,2589) else c(661,7,178,476)))
}
cat("PASS | panel, branches, matching.\n")
