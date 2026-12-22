options(stringsAsFactors=FALSE,warn=1,digits=15)
use_excel<-TRUE
out<-commandArgs(TRUE)[1]
if(is.na(out)||!nzchar(out)||file.exists(out)||!dir.create(out,recursive=TRUE))stop("Specify new output directory")
for(v in c("tables","main","supp","data"))dir.create(file.path(out,v))
saveTSV<-function(x,path) write.table(x,path,sep="\t",row.names=FALSE,quote=FALSE,fileEncoding="UTF-8",na="NA")
tab<-function(n,x,dir="tables"){
 stopifnot(nrow(x)>0,!anyDuplicated(names(x)))
 saveTSV(x,file.path(out,dir,paste0(n,".tsv")))
}
readt<-function(f)read.delim(f,check.names=FALSE,fileEncoding="UTF-8",comment.char="")
excel<-function(f,s=1){
 if(use_excel)return(as.data.frame(readxl::read_excel(f,sheet=s,.name_repair="minimal"),check.names=FALSE))
 read.delim(file.path("cache",paste0(basename(f),".",s,".tsv")),check.names=FALSE,comment.char="",na.strings="__NA__",fileEncoding="UTF-8")
}
matout<-function(n,x)tab(n,data.frame(sample=rownames(x),x,check.names=FALSE),"data")
B<-9999L
set.seed(20261216)
bh<-function(p)p.adjust(p,"BH")
bind<-function(x)do.call(rbind,unname(x))
std<-function(x)as.numeric(scale(x))
clr<-function(x)log(x)-rowMeans(log(x))
prep<-function(x,method="default"){
 for(j in seq_len(ncol(x)))x[is.na(x[,j]),j]<-if(method=="median")median(x[,j],na.rm=TRUE) else min(x[,j],na.rm=TRUE)/2
 y<-log2(x)
 if(method!="logonly")y<-y-apply(y,1,median)
 z<-scale(y)
 stopifnot(all(is.finite(z)))
 z
}
nuis<-function(m,fixed=TRUE){
 m<-droplevels(m)
 if(fixed)model.matrix(~scale(age)+sex+litter,m) else model.matrix(~scale(age)+sex,m)
}
fit<-function(y,m=d,tr="total_score",fixed=FALSE){
 stopifnot(identical(rownames(y),m$dog))
 z<-scale(y)
 D<-cbind(nuis(m,fixed),score=std(m[[tr]]))
 j<-ncol(D);q<-qr(D); df<-nrow(D)-j
 stopifnot(q$rank==j,df>0)
 beta<-qr.coef(q,z)[j,]
 se<-sqrt(colSums(qr.resid(q,z)^2)/df*solve(crossprod(D))[j,j])
 p<-2*pt(-abs(beta/se),df)
 stopifnot(all(is.finite(p)))
 data.frame(feature=colnames(y),n=nrow(D),df,beta,se,lo=beta-qt(.975,df)*se,hi=beta+qt(.975,df)*se,p,q=bh(p),row.names=NULL)
}
perm<-function(block){
 g<-split(seq_along(block),block)
 t(replicate(B,{a<-seq_along(block);for(i in g)a[i]<-i[sample.int(length(i))];a}))
}
# Nuisance-residual permutations, re-project after each shuffle.
ptest<-function(y){
 e<-qr.resid(Q,y); xr<-qr.resid(Q,d$total_score)
 stat<-function(h)abs(drop(crossprod(xr,h)))/sqrt(colSums(h^2))
 s<-stat(e);h<-numeric(length(s))
 for(i in 1:B)h<-h+(stat(qr.resid(Q,e[P[i,],,drop=FALSE]))>=s-1e-12)
 p<-(h+1)/(B+1)
 data.frame(perm_p=p,perm_q=bh(p))
}
source("01_inputs.R",encoding="UTF-8")
# PMC11748496.1, supplemental Tables S3 and S5. Do not infer subject IDs from order.
s3<-"external/msystems.00452-24-s0004.xlsx";s5<-"external/msystems.00452-24-s0006.xlsx"
t3<-excel(s3)
em<-excel(s3,2)[,1:6];names(em)<-c("mg","met","animal","food","sex","age")
s5data<-excel(s5,2)
stopifnot(nrow(em)==226,nrow(s5data)==226,ncol(s5data)==821,
          !anyDuplicated(em$mg),!anyDuplicated(em$met),!anyDuplicated(s5data[[1]]),
          !anyDuplicated(names(t3)[-1]),setequal(names(t3)[-1],em$mg),
          setequal(s5data[[1]],em$met),!anyNA(em),length(unique(em$animal))==18)
s5data<-s5data[match(em$met,s5data[[1]]),]
stopifnot(all(em$animal==s5data[[2]]),all(em$food==s5data[[3]]),
 all(tapply(em$sex,em$animal,function(z)length(unique(z)))==1))
em$sex<-factor(em$sex)
isgen<-grepl("[|]g__[^|]+$",t3[[1]])
ex<-t(as.matrix(t3[isgen,em$mg]))
colnames(ex)<-sub("^.*[|]g__","",t3[[1]][isgen])
stopifnot(!anyDuplicated(colnames(ex)),all(is.finite(ex)),min(ex)>=0,all(rowSums(ex)>0))
ex<-ex/rowSums(ex)
ey<-as.matrix(s5data[,-(1:3)])
amb<-grepl("isomer|unknown| or |[?*/;|]|unidentified|mixture|^X-|putative|tentative| and |^DL-|^unnamed",colnames(ey),ignore.case=TRUE)
amb<-amb|grepl("[(][0-9]+[)]$|[(]RS[)]|[±]|degradation product|unidentified|unresolved|^X[0-9]",colnames(ey),ignore.case=TRUE)
du<-duplicated(t(ey))|duplicated(t(ey),fromLast=TRUE)
ok<-!amb&!du
tab("External_screen",data.frame(column=seq_along(ok),name_flag=amb,shared=du,retained=ok))
ey<-ey[,ok];print(dim(ey))
stopifnot(all(is.finite(ey)),min(ey)>0,!anyDuplicated(colnames(ey)))
rownames(ey)<-em$met
tab("S21_public_pairs",em)
cnt<-table(em$animal,em$food)
tab("S22_public_diets",data.frame(animal=rownames(cnt),as.data.frame.matrix(cnt)))
stopifnot(all(cnt[,"HSLF_Con"]==2),all(cnt[,colnames(cnt)!="HSLF_Con"]<=1))
# Each diet separately. Control is preselected because every dog has two visits.
# Use supplied scaled/imputed features. Log2 then center each specimen, aggregate per dog, z-scale.
logY<-log2(ey); logY<-logY-apply(logY,1,median)
