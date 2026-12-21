# Build model inputs from the supplied workbooks.
stopifnot(requireNamespace("readxl",quietly=TRUE))
dir.create("cache",showWarnings=FALSE)
options(digits=17,scipen=999)
for(f in list.files(c("input","external"),pattern="[.]xlsx$",full.names=TRUE)){
 for(i in if(grepl("external",f))1:2 else 1){
  if(grepl("s0006",f)&&i==1)next
  x<-as.data.frame(readxl::read_excel(f,sheet=i,.name_repair="minimal"),check.names=FALSE)
  stopifnot(!anyDuplicated(names(x)))
  write.table(x,file.path("cache",paste0(basename(f),".",i,".tsv")),quote=TRUE,sep="\t",row.names=FALSE,
    na="__NA__",fileEncoding="UTF-8",qmethod="double")
 }
}
