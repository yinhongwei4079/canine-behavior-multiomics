options(stringsAsFactors=FALSE,warn=1,digits=15)
for(n in c("ggplot2","vegan","permute","writexl")) if(!requireNamespace(n,quietly=TRUE))stop("Missing ",n)
use_excel<-Sys.getenv("USE_TSV_CACHE")!="1"&&requireNamespace("readxl",quietly=TRUE)
message(if(use_excel)"Source: XLSX" else "Source: UTF-8 cache")
if(!capabilities("tiff"))stop("R lacks TIFF support")
if(identical(commandArgs(TRUE),"--check")){cat("PRECHECK_OK\n");quit(save="no")}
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
for(stage in c("01_inputs.R","02_models.R","03_joint.R","04_external.R")){
 message(format(Sys.time()),"  ",stage)
 source(stage,local=globalenv(),encoding="UTF-8")
}
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
fl<-list.files(out,recursive=TRUE,full.names=TRUE)
stopifnot(all(file.size(fl)>0))
saveTSV(data.frame(file=substring(fl,nchar(out)+2),bytes=file.size(fl),md5=unname(tools::md5sum(fl))),file.path(out,"output_inventory.tsv"))
writeLines("ANALYSIS_COMPLETE",file.path(out,"COMPLETE.ok"))
message("ANALYSIS_COMPLETE  ",out)
