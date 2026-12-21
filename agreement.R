# Rscript --vanilla agreement.R ratings.csv [Supplementary_tables.xlsx | S02_dogs.tsv] [output_directory]
# Read only independently recorded integer ratings, never reconstruct ratings from means.
args<-commandArgs(TRUE)
kappa2<-function(x,y){
 z<-table(factor(x,levels=0:5),factor(y,levels=0:5))
 W<-outer(0:5,0:5,"-")^2/25
 expected<-outer(rowSums(z),colSums(z))/sum(z)
 if(sum(W*expected)==0)return(NA_real_)
 1-sum(W*z)/sum(W*expected)
}
stopifnot(kappa2(0:5,0:5)==1,abs(kappa2(0:5,5:0)+1)<1e-12,is.na(kappa2(1,1)))
if(identical(args,"--test")){cat("Toy checks passed\n");quit(save="no")}
stopifnot(length(args)>=1)
x<-read.csv(args[1],check.names=FALSE,fileEncoding="UTF-8-BOM",stringsAsFactors=FALSE)
path<-if(length(args)>1)args[2] else "Supplementary_tables.xlsx"
ref<-if(grepl("[.]tsv$",path))read.delim(path,fileEncoding="UTF-8") else as.data.frame(readxl::read_excel(path,sheet="S02_dogs"))
stopifnot(identical(names(x),c("dog","object_r1","object_r2","sound_r1","sound_r2")),
 nrow(x)==20,!anyDuplicated(x$dog),setequal(x$dog,ref$dog))
if(!all(as.matrix(x[,-1])%in%0:5))stop("All 80 original ratings must be integers between 0 and 5.")
x<-x[match(ref$dog,x$dog),]
bad<-x$dog[(x$object_r1+x$object_r2)/2!=ref$object_score | (x$sound_r1+x$sound_r2)/2!=ref$sound_score]
if(length(bad))stop("Original ratings disagree with stored means. Review source records for ",paste(bad,collapse=", "))

stopifnot(sum(ref$paired)==19)
rows<-counts<-list()
for(s in c("all20","paired19")){
 z<-if(s=="paired19")x[ref$paired,] else x
 for(t in c("object","sound")){
  a<-z[[paste0(t,"_r1")]]; b<-z[[paste0(t,"_r2")]]
  idx<-paste(s,t)
  rows[[idx]]<-data.frame(sample=s,test=t,n=nrow(z),exact_n=sum(a==b),
    exact_fraction=mean(a==b),rater2_higher=sum(b>a),rater1_higher=sum(a>b),
    max_abs_gap=max(abs(b-a)),mean_r1=mean(a),mean_r2=mean(b),
    mean_gap_r2_r1=mean(b-a),quadratic_weighted_kappa=kappa2(a,b))
  h<-table(rater1=factor(a,0:5),rater2=factor(b,0:5))
  counts[[idx]]<-data.frame(sample=s,test=t,as.data.frame(h,responseName="dogs"))
 }
}
out<-list(S25_agreement=do.call(rbind,rows),S26_rating_counts=do.call(rbind,counts))
print(out$S25_agreement,row.names=FALSE)
if(length(args)>2){
 dir.create(args[3],recursive=TRUE,showWarnings=FALSE)
 options(digits=16)
 for(k in names(out))write.table(out[[k]],file.path(args[3],paste0(k,".tsv")),
    sep="\t",quote=FALSE,row.names=FALSE,fileEncoding="UTF-8")
}
