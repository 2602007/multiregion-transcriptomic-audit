options(digits=15)
read=function(n)read.delim(paste0("results/",n,".tsv"),stringsAsFactors=FALSE,na.strings="")
write=function(z,n)write.table(z,paste0("results/",n,".tsv"),sep="\t",quote=FALSE,row.names=FALSE)
a=read("filter_sample");a$pass=as.logical(a$pass)
s=read("sample_files");stopifnot(nrow(s)==370,nrow(a)==2220)
N=c(bridge=nrow(read('draw_order')),other=nrow(read('complement_order')))
# Equal-tailed finite-population confidence set obtained by hypergeometric inversion.
interval=function(y,n,N,tail){
 z=y:(N-n+y)
 lo=min(z[phyper(y-1,z,N-z,n,lower.tail=FALSE)>=tail])
 hi=max(z[phyper(y,z,N-z,n)>=tail])
 c(lo=lo,hi=hi)
}
est=function(d){
 lev=d$stratum[1]; y=sum(d$pass); n=nrow(d);pop=unname(N[lev])
 data.frame(cell=d$cell[1],stratum=lev,pop=pop,n=n,pass=y,estimate=pop*y/n,t(interval(y,n,pop,.025)),t(setNames(interval(y,n,pop,.0125),c("lo975","hi975"))))
}
x=do.call(rbind,lapply(split(a,list(a$cell,a$stratum)),est))
write(x,"stratum_estimates")
rows=do.call(rbind,lapply(unique(a$cell),function(c){
 b=x[x$cell==c&x$stratum=="bridge",];o=x[x$cell==c&x$stratum=="other",]
 data.frame(cell=c,bridge_N=b$pop,bridge_pass=b$pass,bridge_n=b$n,bridge_est=round(b$estimate),bridge_lo=b$lo,bridge_hi=b$hi,other_pass=o$pass,other_n=o$n,all_N=b$pop+o$pop,all_est=round(b$estimate+o$estimate),all_lo=b$lo975+o$lo975,all_hi=b$hi975+o$hi975)
}))
write(rows,'universe')
