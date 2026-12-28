o=do.call(rbind,lapply(1:80,function(j){
 u=z[z$j==j,];pass=u[u$valid=='OK',];r=if(nrow(pass))pass[which.min(pass$score),] else u[which.min(replace(u$score,is.na(u$score),Inf)),]
 x=a[j,]
 data.frame(test=j,cell=x$cell,gene=x$gene,axis=x$axis,initial_grad=x$GA_grad,fast_beta=x$beta,fast_SE=x$SE,
 starts=nrow(u),passed=nrow(pass),start=r$start,grad=r$score,status=r$valid,GA_beta=r$beta,GA_SE=r$SE,
 abs_db=abs(r$beta-x$beta),rel_SE=abs(r$SE/x$SE-1),flip=sign(r$beta)!=sign(x$beta),max_db_all_valid=if(nrow(pass))max(abs(pass$beta-x$beta))else NA)
}))
write.table(o,'phase1_precheck_ga80.tsv',sep='\t',row.names=F,quote=F)
print(table(o$status));print(summary(o[,c('abs_db','rel_SE','flip','grad')]))
stopifnot(all(o$status=='OK'),all(o$max_db_all_valid<1e-4),!any(o$flip))
writeLines('PASS','results/ga_gate.txt')
