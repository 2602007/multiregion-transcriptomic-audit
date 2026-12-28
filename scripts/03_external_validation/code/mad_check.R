suppressPackageStartupMessages(library(data.table))
x=fread('results/MADRC_coverage.tsv',colClasses=c(stage='character'))
p=fread('../admission/private/GSE268599_linkage.tsv',colClasses=c(Braak='character'))
p=p[gsm!='GSM8295050']
stopifnot(nrow(p)==145,uniqueN(p$isolate)==32)
k=p[,.(stage=unique(Braak),full=uniqueN(region)==5),by=Donor.ID]
stopifnot(sum(k$full)==22)
t=fread('results/MADRC_fisher.tsv')
source("code/exclusions.R")
excluded <- read_exclusions(k$Donor.ID)
for(i in 1:2){
 a=if(i==1)k else k[!Donor.ID%in%excluded]
 m=table(a$stage%in%c('0','I'),a$full)[2:1,2:1]
 f=fisher.test(m)
 stopifnot(abs(f$p.value-t$fisher_two[i])<1e-12,abs(f$conf.int[2]-t$upper[i])<1e-4)
 print(m);cat('P=',f$p.value,'OR CI',f$conf.int,'\n')
}
stopifnot(all(sort(rowSums(as.matrix(x[,.(EC,BA20,BA46,V2,V1)])))==sort(p[,.N,by=isolate]$N)))
cat('PASS | MADRC R independent linkage, Fisher exact tests and odds intervals.\n')
