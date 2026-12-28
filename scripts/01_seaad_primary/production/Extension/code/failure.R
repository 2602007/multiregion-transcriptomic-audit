options(digits=16)
for(f in c('nb2','models'))source(paste0('../v0.6_final/audit_toolkit/',f,'.R'))
z=as.matrix(read.table("private/fail_raw.tsv",header=TRUE))
d=as.data.frame(z[,c("id","age","sex","pmi","multi","lib","y","CPS_Global_pTau","CPS_Global_ABeta")])
d$region=c("DFC","MEC","MTG")[z[,"r"]]
axis=readLines("private/fail_axis.txt")
h=audit_design(d,axis,type='interaction')
f=audit_fast(h)
cat("Extra boundary check\n",f$status,f$sigma,f$phi,"\n")
