for (i in c("nb2","models","equal_region","joint_masks")) source(paste0("audit_toolkit/",i,".R"))
t=read.delim("results/comparisons.tsv")
k=read.delim("results/cases.tsv")
for(i in unique(k$idx)){
 a=t[t$idx==i,]
 stopifnot(nrow(a)==1)
 d=read.delim(paste0("private/",a$cell,".tsv"))
 d$y=d[[paste0("y",i)]]
 f=equal_region(d,a$axis)
 stopifnot(f$status=="OK",max(abs(c(f$beta-a$beta,f$se-a$se,f$p-a$p)))<1e-6)
 cat(a$gene,"PASS",f$beta,f$se,"\n")
}
eligible=matrix(TRUE,8,3)
complete=eligible
complete[2:4,1:2]=FALSE
complete[4:5,3]=FALSE
m=joint_masks(eligible,complete,20)
stopifnot(all(vapply(seq_len(dim(m)[1]),function(i)all(crossprod(m[i,,])==crossprod(complete)),logical(1))))
cat("joint_masks overlap PASS\n")
