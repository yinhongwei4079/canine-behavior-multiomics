hlist<-fixed<-all20<-list()
for(k in names(Y)){
 hlist[[k]]<-data.frame(matrix=k,fit(Y[[k]]))
 fixed[[k]]<-data.frame(matrix=k,fit(Y[[k]],fixed=TRUE),ptest(Y[[k]]))
 all20[[k]]<-data.frame(matrix=k,fit(prep(inputs[[k]]),dd))
}
main<-bind(hlist);fx<-bind(fixed);met20<-bind(all20)
tab("S05_main",main);tab("S06_fixed_perm",fx);tab("S07_all20",met20)
tab("T2_behavior",bind(lapply(names(Y),function(k){
 v<-hlist[[k]];f<-fixed[[k]];a20<-all20[[k]]
 data.frame(matrix=k,N=nrow(v),nominal=sum(v$p<.05),FDR=sum(v$q<.05),min_q=min(v$q),
 fixed_FDR=sum(f$q<.05),perm_FDR=sum(f$perm_q<.05),min_perm_q=min(f$perm_q),FDR20=sum(a20$q<.05),min_q20=min(a20$q))})))
secondary<-bind(lapply(traits[-1],function(t)data.frame(trait=t,fit(Y$Strict,tr=t))))
secondary$q_joint<-bh(secondary$p)
tab("S08_secondary",secondary)
tab("S09_processing",bind(lapply(c("median","logonly"),function(k)data.frame(method=k,fit(prep(inputs$Strict[id,],k))))))
gt<-fit(C)
tab("S10_genus",gt)
tab("S11_genus_fixed",data.frame(fit(C,fixed=TRUE),ptest(C)))
slices<-c(setNames(lapply(id,function(i)id!=i),paste0("dog_",id)),
 setNames(lapply(levels(d$litter),function(i)d$litter!=i),paste0("litter_",levels(d$litter))))
del<-bind(lapply(names(slices),function(k){
 i<-slices[[k]]
 v<-prep(inputs$Strict[id[i],])
 bind(lapply(c(FALSE,TRUE),function(b)data.frame(omit=k,fixed_litter=b,fit(v,d[i,],fixed=b))))
}))
tab("S12_deletions",del)
# Pathway and class evidence: only single-label profiles, strict unique KEGG assignment.
ann<-annot[solo,]
ks<-ann[!is.na(ann$KEGG)&grepl("^C[0-9]{5}$",ann$KEGG),]
ks<-ks[!duplicated(ks$KEGG)&!duplicated(ks$KEGG,fromLast=TRUE),]
e<-strsplit(as.character(ks$maps),",",fixed=TRUE)
mem<-unique(data.frame(AP=rep(ks$AP,lengths(e)),set=trimws(unlist(e))))
mem<-subset(mem,grepl("^ko[0-9]{5}$",set))
groups<-list(KEGG=split(mem$AP,mem$set),Class1=split(ann$AP,ann$class1),Class2=split(ann$AP,ann$class2))
sets<-members<-coverage<-list()
for(fam in names(groups)){
 for(n in names(groups[[fam]])){
  g<-unique(groups[[fam]][[n]])
  pass<-length(g)>=(if(fam=="Class1")5 else 3) && !n%in%c("","-","--","NA","ko01100")
  sn<-paste(fam,n,sep="|")
  coverage[[sn]]<-data.frame(family=fam,set=n,size=length(g),tested=pass)
  if(!pass)next
  m<-Y$Strict[,g,drop=FALSE]
  pc<-prcomp(m,center=FALSE,scale.=FALSE)
  sgn<-if(sum(pc$rotation[,1])<0)-1 else 1
  sets[[sn]]<-pc$x[,1]*sgn
  members[[sn]]<-data.frame(feature=sn,AP=g,loading=pc$rotation[,1]*sgn,explained=pc$sdev[1]^2/sum(pc$sdev^2))
 }
}
scores<-do.call(cbind,sets)
rownames(scores)<-id
ss<-data.frame(size=unname(sapply(members,nrow)),fit(scores))
tab("S13_sets",ss)
tab("S14_sets_fixed",data.frame(fit(scores,fixed=TRUE),ptest(scores)))
tab("S15_members",bind(members));tab("S16_coverage",bind(coverage))
matout("set_PC1",scores)
