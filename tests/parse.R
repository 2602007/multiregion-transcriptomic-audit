q=list.files(c("scripts","tests","code"),pattern="[.]R$",recursive=TRUE,full.names=TRUE)
q=c(q,"R_requirements.R")
for (f in q) parse(file=f)
cat("PASS R syntax",length(q),"\n")
