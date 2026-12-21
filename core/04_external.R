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
agg<-function(x,grp) {
 z<-rowsum(x,grp);z/as.numeric(table(factor(grp,levels=rownames(z))))
}
set.seed(10242026)
public<-list();pubcheck<-list()
for(food in c("HSLF_Con",setdiff(colnames(cnt),"HSLF_Con"))){
 i<-em$food==food;m<-em[i,]
 x<-agg(ex[i,,drop=FALSE],m$animal);y<-agg(logY[i,,drop=FALSE],m$animal)
 z<-m[match(rownames(x),m$animal),]
 z$age<-as.numeric(agg(matrix(m$age),m$animal))
 stopifnot(identical(z$animal,rownames(y)),nrow(z)==length(unique(m$animal)))
 x<-x[,colMeans(x>0)>=.20&colMeans(x)>=.0001,drop=FALSE]
 x<-clr(x+min(x[x>0])/2)
 y<-scale(y[,apply(y,2,sd)>1e-12,drop=FALSE])
 q<-qr(nuis(z,FALSE)); stopifnot(q$rank==3,all(is.finite(y)))
 pp<-perm(rep("dog",nrow(z)))
 public[[food]]<-data.frame(diet=food,samples=nrow(m),dogs=nrow(z),genera=ncol(x),profiles=ncol(y),rho=mant(y,x),mantel_p=mantP(y,x,pp),rv(y,x,q,pp))
 if(food=="HSLF_Con"){
  matout("external_control_CLR",x);matout("external_control_scaled",y)
  tab("S23_control_dogs",z[,c("animal","sex","age")])
  saveRDS(pp,file.path(out,"data","public_control_permutations.rds"))
  pubcheck<-bind(lapply(seq_len(nrow(z)),function(j){
    u<-qr(nuis(z[-j,],FALSE))
    a1<-tcrossprod(qr.resid(u,x[-j,]));a2<-tcrossprod(qr.resid(u,scale(y[-j,])))
    data.frame(omit=z$animal[j],rv=sum(a1*a2)/sqrt(sum(a1*a1)*sum(a2*a2)))
  }))
 }
}
ext<-bind(public);ext$q_12_diets<-bh(ext$p)
ext$mantel_q_12<-bh(ext$mantel_p)
tab("T6_external",ext);tab("S24_control_omit",pubcheck)
print(ext)
