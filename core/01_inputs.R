a<-excel("input/ALL_sample_data.xlsx");b<-excel("input/A_vs_B_info.xlsx")
dd<-readt("input/dogs20.tsv");d<-readt("input/behavior_metadata.tsv")
dd$dog<-dd$sample_label;d$dog<-d$sample_label
dd$age<-dd$age_days;d$age<-d$age_days
d$sex<-factor(d$sex);dd$sex<-factor(dd$sex_cn)
dd$litter<-factor(dd$litter_id);d$litter<-factor(d$litter_id)
d$group<-factor(d$behavior_group,levels=c("Low","High"))
id<-d$dog
stopifnot(nrow(dd)==20,nrow(d)==19,!anyDuplicated(dd$dog),!anyDuplicated(id),all(id %in% dd$dog),length(setdiff(dd$dog,id))==1,all(d$sample_id==paste0(id,"_1")),all(is.finite(d$age)),nlevels(d$litter)==7,
 all(dd$total_score==dd$object_score+dd$sound_score),nrow(a)==600,nrow(b)==600,!anyDuplicated(a$Index),!anyDuplicated(b$Index),setequal(a$Index,b$Index))
for(k in c("age_days","sex_cn","litter_id","object_score","sound_score","total_score"))stopifnot(all(dd[[k]][match(id,dd$dog)]==d[[k]]))
bio<-paste0(dd$dog,"-2"); qc<-sprintf("mix%02d",1:3)
area<-as.matrix(a[,c(bio,qc)])
stopifnot(all(area>0),sum(area[,bio]==9)==406,all(area[,qc]!=9),all(area[,bio]==as.matrix(b[match(a$Index,b$Index),bio])))
key<-apply(area,1,function(x)paste(sprintf("%.17g",x),collapse="|"))
u<-match(key,unique(key));ap<-sprintf("AP%04d",u);sz<-tabulate(u)[u]
area[area==9]<-NA_real_
cv<-apply(area[,qc],1,sd)/rowMeans(area[,qc])
det<-rowMeans(!is.na(area[,bio]))
keep<-cv<=.30&det>=.80
dup<-function(z)duplicated(z)|duplicated(z,fromLast=TRUE)
v<-a$Compounds; cid<-a$cpd_ID
bad_name<-is.na(v)|grepl("isomer|unknown| or |[?*/;|]|unidentified|mixture|^X-|putative|tentative| and |^DL-",v,ignore.case=TRUE)|dup(tolower(trimws(v)))
bad_cid<-is.na(cid)|!grepl("^C[0-9]{5}$",cid)|dup(cid)
f<-a$Formula;q1<-a[["Q1 (Da)"]];ion<-a[["Ionization model"]]
bad_f<-is.na(f)|f%in%c("-","")|dup(f)
bad_q<-is.na(q1)|is.na(ion)|dup(paste(round(q1,5),substr(ion,nchar(ion),nchar(ion))))
chem<-!(bad_name|bad_cid|bad_q|bad_f)
checks<-readt("checks.tsv")
matched<-a$Index %in% checks$vendor[checks$match=="True"]
chem<-chem&matched
sel<-solo<-keep & sz==1 & chem
audit<-data.frame(vendor=a$Index,AP=ap,shared_profile=sz>1,fail_QC=!keep,ambiguous_name=bad_name,no_unique_KEGG=bad_cid,formula_flag=bad_f,precursor_flag=bad_q,matched,chem,retained=sel)
tab("QC_screen",audit)
print(colSums(audit[,3:ncol(audit)]));print(audit[ap=="AP0278",])
annot<-data.frame(AP=ap,candidates=sz,pass_QC=keep,cv,det,vendor=a$Index,candidate=a$Compounds,
 formula=a$Formula,Q1=a[["Q1 (Da)"]],ion=a[["Ionization model"]],class1=a[["Class I"]],class2=a[["Class II"]],KEGG=a$cpd_ID,maps=a$kegg_map)
tab("S01_annotations",annot[sel,])
tab("S02_dogs",data.frame(dd,paired=dd$dog%in%id,missing_before_QC=colMeans(is.na(area[,bio])),missing_strict=colMeans(is.na(area[sel,bio]))))
tab("T1_design",bind(lapply(split(d,d$group),function(x)data.frame(group=x$group[1],dogs=nrow(x),female=sum(x$sex=="Female"),litters=length(unique(x$litter)),mean_days=mean(x$age),sd_days=sd(x$age),min_score=min(x$total_score),max_score=max(x$total_score)))))
tab("S03_litter",data.frame(litter=levels(d$litter),as.data.frame.matrix(table(d$litter,d$group))))
Q<-qr(nuis(d));P<-perm(d$litter)
stopifnot(Q$rank==9L,all(apply(P,1,function(i)all(d$litter==d$litter[i]))))
saveRDS(P,file.path(out,"data","own_permutations.rds"))
traits<-c("total_score","object_score","sound_score")
tab("S04_score_dependence",data.frame(trait=traits,raw=cor(as.matrix(d[traits]),d$total_score)[,1],conditional=cor(qr.resid(Q,as.matrix(d[traits])),qr.resid(Q,d$total_score))[,1]))
suite<-list(Strict=sel)
inputs<-lapply(suite,function(ix){
 m<-t(area[ix,bio]);rownames(m)<-dd$dog;colnames(m)<-ap[ix];m})
raw<-read.delim("input/genus_counts.tsv",skip=1,check.names=FALSE,quote="",comment.char="")
lab<-sub("^.*;","",raw[[1]])
ok<-grepl("^g__.+",lab)&!grepl("incertae|unclassified|uncultured|unknown",lab,ignore.case=TRUE)
stopifnot(setequal(names(raw)[-1],d$sample_id),!anyDuplicated(names(raw)))
ct<-t(rowsum(as.matrix(raw[ok,d$sample_id]),sub("^g__","",lab[ok])))
rownames(ct)<-id
rel<-ct/rowSums(ct)
rel<-rel[,colMeans(rel>0)>=.2 & colMeans(rel)>=1e-4]
ct<-ct[,colnames(rel)]
C<-clr(rel+min(rel[rel>0])/2)
stopifnot(ncol(C)==71,all(is.finite(C)))
matout("own_CLR",C)
Y<-lapply(inputs,function(x)prep(x[id,]))
for(k in names(inputs)){
 matout(paste0("area_",k),inputs[[k]])
 matout(paste0("scaled_",k),Y[[k]])
}
