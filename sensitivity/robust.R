# R >=4.2, base + standard R packages. No fitting by selecting the smallest P across methods.
args<-commandArgs(TRUE)
stopifnot(length(args)==2L)
root<-normalizePath(args[1],mustWork=TRUE)
out<-args[2]
if(file.exists(out)||!dir.create(out,recursive=TRUE))stop("Use an unused output directory")
options(stringsAsFactors=FALSE,digits=15)
rd<-function(f)read.delim(f,quote="",comment.char="",check.names=FALSE,fileEncoding="UTF-8")
g<-function(s)rd(Sys.glob(file.path(root,"tables",paste0(s,"*.tsv"))))
dat<-function(s){
 z<-rd(file.path(root,"data",paste0(s,".tsv")))
 stopifnot(!anyDuplicated(z[[1]]),!anyDuplicated(names(z)))
 m<-as.matrix(z[,-1]);rownames(m)<-z[[1]];stopifnot(all(is.finite(m)));m
}
saveT<-function(n,z)write.table(z,file.path(out,paste0(n,".tsv")),row.names=FALSE,quote=FALSE,sep="\t",fileEncoding="UTF-8")
bh<-function(x)p.adjust(x,"BH")
holm<-function(x)p.adjust(x,"holm")
stopifnot(file.exists(file.path(root,"COMPLETE.ok")))
M<-dat("scaled_Strict");C<-dat("own_CLR");S<-dat("set_PC1")
stopifnot(identical(rownames(M),rownames(C)),identical(rownames(M),rownames(S)),ncol(M)>0,ncol(C)==71,ncol(S)>0)
d<-g("S02");d<-d[match(rownames(M),d$dog),];d$litter<-factor(d$litter);d$sex<-factor(d$sex)
stopifnot(all(d$paired),nrow(d)==19,all(d$dog==rownames(M)),nlevels(d$litter)==7)
parts<-list(Profile=M,Genus=C,Set=S)
Z<-do.call(cbind,parts)
fam<-rep(names(parts),sapply(parts,ncol))
groups<-split(seq_len(ncol(Z)),factor(fam,levels=names(parts)))
iid<-subset(g("S05"),matrix=="Strict")
B0<-rbind(iid[,c("feature","beta","lo","hi","p","q")],g("S10")[,c("feature","beta","lo","hi","p","q")],g("S13")[,c("feature","beta","lo","hi","p","q")])
B1<-do.call(rbind,lapply(list(subset(g("S06"),matrix=="Strict"),g("S11"),g("S14")),function(v)v[,c("feature","beta","lo","hi","p","q","perm_p","perm_q")]))
stopifnot(identical(colnames(Z),B0$feature),identical(B0$feature,B1$feature),!anyDuplicated(colnames(Z)))
ann<-g("S01")
nm<-ifelse(ann$candidates==1,ann$candidate,"unresolved")
nm<-nm[match(B0$feature,ann$AP)]
sumv<-function(z,model){
 do.call(rbind,lapply(names(groups),function(f){
  i<-groups[[f]]
  data.frame(model,family=f,tests=length(i),expected_under_global_null=.05*length(i),p05=sum(z$p[i]<.05),
             q05=sum(z$q[i]<.05),minimum_p=min(z$p[i]),minimum_q=min(z$q[i]),holm_min=min(holm(z$p[i])))
 }))
}
saveT("01_multiplicity",rbind(sumv(B0,"age_sex"),sumv(B1,"age_sex_litter"),sumv(data.frame(p=B1$perm_p,q=B1$perm_q),"within_litter_permutation")))
# Independent verification of parameter estimates. HC3 adjusts for leverage in the age/sex model.
D<-model.matrix(~scale(age)+sex+scale(total_score),d)
qrD<-qr(D);Qd<-qr.Q(qrD);lev<-rowSums(Qd^2)
jj<-ncol(D);df<-nrow(D)-jj
W<-solve(crossprod(D),t(D))[jj,]
E0<-qr.resid(qrD,scale(Z))
beta<-qr.coef(qrD,scale(Z))[jj,]
se<-sqrt(colSums((E0*(W/(1-lev)))^2))
stopifnot(max(abs(beta-B0$beta))<1e-8)
p3<-2*pt(-abs(beta/se),df)
Bhc<-data.frame(family=fam,B0,label=nm,HC3_se=se,HC3_low=beta-qt(.975,df)*se,HC3_high=beta+qt(.975,df)*se,HC3_p=p3,HC3_q=ave(p3,fam,FUN=bh))
saveT("02_HC3",Bhc)
# All within-litter index permutations. Permute reduced-model feature residuals synchronously.
# Litter means remain zero, so only the age and sex directions must be re-projected.
A<-model.matrix(~litter+scale(age)+sex,d)
Q<-qr(A)
stopifnot(Q$rank==9)
U<-qr.Q(Q)[,8:9,drop=FALSE]
x<-qr.resid(Q,d$total_score);x<-x/sqrt(sum(x^2))
E<-qr.resid(Q,Z)
ss<-colSums(E^2); stopifnot(min(ss)>0)
F<-sweep(E,2,sqrt(ss),"/")
r<-drop(crossprod(x,F))
df1<-nrow(d)-Q$rank-1
stopifnot(max(abs(2*pt(-abs(r)*sqrt(df1/(1-r^2)),df1)-B1$p))<1e-8)
# Equal-weight blocks after scaling residual sum of squares within each omics layer.
omega<-numeric(ncol(Z))
for(ii in groups[1:2])omega[ii]<-.5*ss[ii]/sum(ss[ii])
obs<-sum(omega*r^2)
perms<-function(i){
 if(length(i)==1)return(matrix(i,1,1))
 do.call(rbind,lapply(i,function(j)cbind(j,perms(i[i!=j]))))
}
blocks<-split(seq_len(nrow(d)),d$litter)
ord<-lapply(blocks,perms)
n<-prod(sapply(ord,nrow))
stopifnot(n==691200)
# Cache per-litter cross-products, one column per local permutation.
cross<-function(v)lapply(seq_along(blocks),function(j){
 b<-blocks[[j]];o<-ord[[j]]
 wt<-vapply(seq_len(nrow(o)),function(i)v[b][order(o[i,])],numeric(length(b)))
 crossprod(F[b,,drop=FALSE],matrix(wt,nrow=length(b)))
})
wx<-cross(x);wa<-cross(U[,1]);wb<-cross(U[,2])
stride<-cumprod(c(1,head(sapply(ord,nrow),-1)))
null_joint<-numeric(n)
null_max<-matrix(0,n,length(groups),dimnames=list(NULL,names(groups)))
null_count<-null_max
rowMax<-function(m)m[cbind(seq_len(nrow(m)),max.col(m,ties.method="first"))]
hits<-numeric(ncol(F));cut<-qt(.975,df1)^2/(df1+qt(.975,df1)^2)
for(start in seq(1,n,by=1536)){
 ii<-start:min(n,start+1535)
 map<-lapply(seq_along(ord),function(j)as.integer(((ii-1)%/%stride[j])%%nrow(ord[[j]])+1))
 proj<-function(wx){
  h<-wx[[1]][,map[[1]],drop=FALSE]
  for(j in 2:length(map))h<-h+wx[[j]][,map[[j]],drop=FALSE]
  h
 }
 a<-proj(wa);b<-proj(wb);s<-proj(wx)^2
 denom<-1-a*a-b*b
 stopifnot(min(denom)>1e-12)
 val<-s/denom
 if(start==1)stopifnot(max(abs(val[,1]-r*r))<1e-9)
 hits<-hits+rowSums(val>=r*r-1e-12)
 null_joint[ii]<-drop(crossprod(omega,s)/crossprod(omega,denom))
 for(f in names(groups)){
  v<-val[groups[[f]],,drop=FALSE]
  null_max[ii,f]<-rowMax(t(v))
  null_count[ii,f]<-colSums(v>cut)
 }
 if((start-1)%%(1536*75)==0)message("Processed ",max(ii),"/",n)
}
# Count ties conservatively. Identity included, so no Monte Carlo +1 adjustment.
tailp<-function(z,obs)1-findInterval(obs-1e-12,sort(z),left.open=TRUE)/length(z)
adj<-numeric(length(hits))
for(k in names(groups))adj[groups[[k]]]<-tailp(null_max[,k],r[groups[[k]]]^2)
allmax<-tailp(rowMax(null_max),r^2)
stopifnot(all(hits>=1),all(adj>=hits/n-1e-10),all(allmax>=adj-1e-10))
res<-data.frame(family=fam,B1,label=nm,partial_r=r,enumerated_P=hits/n,enumerated_BH=ave(hits/n,fam,FUN=bh),maxT_family=adj,maxT_all=allmax)
saveT("03_within_litter_full",res)
tails<-do.call(rbind,lapply(names(groups),function(k){
 i<-groups[[k]];v<-null_count[,k];a<-sum(B1$p[i]<.05)
 data.frame(family=k,arrangements=n,observed_nominal=a,permuted_mean=mean(v),null_025=unname(quantile(v,.025)),null_975=unname(quantile(v,.975)),count_tail=mean(v>=a),
  min_raw=min(res$enumerated_P[i]),min_BH=min(res$enumerated_BH[i]),min_maxT=min(adj[i]),min_all_maxT=min(allmax[i]))
}))
saveT("04_perm_summary",tails)
joint<-data.frame(partial_R2=obs,permutations=n,mean_null=mean(null_joint),p=mean(null_joint>=obs-1e-12))
saveT("05_joint_score",joint)
print(tails);print(joint)

area<-rd(file.path(root,"data","area_Strict.tsv"))
stopifnot(!anyDuplicated(area$sample),all(d$dog%in%area$sample))
a<-as.matrix(area[,-1]);rownames(a)<-area$sample
a<-a[d$dog,,drop=FALSE]
stopifnot(all(is.finite(a[!is.na(a)])),all(a[!is.na(a)]>0),identical(colnames(a),colnames(M)))
prepcheck<-function(mode){
 h<-a
 for(j in 1:ncol(h))h[is.na(h[,j]),j]<-if(mode=="median")median(h[,j],na.rm=TRUE)else min(h[,j],na.rm=TRUE)/2
 h<-log2(h)
 if(mode!="logonly")h<-h-apply(h,1,median)
 scale(h)
}
stopifnot(max(abs(prepcheck("main")-M))<1e-8)
effect<-function(y,fixed){
 z<-if(fixed)cbind(A,scale(d$total_score)) else D
 q<-qr(z);j<-q$rank;df<-nrow(z)-j
 b<-qr.coef(q,y)[j,];se<-sqrt(colSums(qr.resid(q,y)^2)*solve(crossprod(z))[j,j]/df)
 pv<-2*pt(-abs(b/se),df);crit<-qt(.975,df)
 data.frame(feature=colnames(y),fixed_litter=fixed,beta=b,lo=b-crit*se,hi=b+crit*se,p=pv,q=bh(pv))
}
zz<-do.call(rbind,lapply(c("main","median","logonly"),function(method){
 y<-prepcheck(method)
 data.frame(method,rbind(effect(y,FALSE),effect(y,TRUE)))
}))
saveT("08_all_processing",zz)
az<-subset(zz,feature=="AP0278")
leave<-subset(g("S12"),feature=="AP0278")
saveT("09_AP0278_deletions",leave)
saveT("10_AP0278_processing",az)
