# Run from core with a new output directory. No network required.
source("prepare_ecology.R", encoding="UTF-8")
set.seed(181209)
normed<-function(a) a/sqrt(sum(a^2))
rv<-function(x,y)sum(normed(tcrossprod(x))*normed(tcrossprod(y)))
summ<-function(label,n,k,g,m,obs,w){
 data.frame(test=label,dogs=n,rows=k,genera=g,features=m,estimate=obs,mean_null=mean(w),
 null025=unname(quantile(w,.025)),null975=unname(quantile(w,.975)),P=(1+sum(w>=obs-1e-12))/(1+length(w)))
}
own<-function(extra=FALSE){
 design<-nuis(d)
 if(extra) design<-cbind(design,d$total_score)
 U<-qr.resid(qr(design),diag(nrow(d)))
 x<-U%*%C;y<-U%*%Y$Strict
 if(!extra)stopifnot(abs(rv(x,y)-.716119553062534)<1e-8)
 keep<-outer(as.character(d$litter),as.character(d$litter),"!=")
 a<-normed(tcrossprod(x)[keep]);b<-tcrossprod(y)
 score<-function(z)sum(a*normed(z[keep]))
 w<-apply(P,1,function(j)score(U%*%b[j,j]%*%U))
 print(c(fullRV=rv(x,y),cross_pairs=sum(keep)/2))
 summ(if(extra)"Puppies_plus_score" else "Puppies",nrow(x),nrow(x),ncol(x),ncol(y),score(b),w)
}
ownRes<-rbind(own(),own(TRUE))
# Descriptive variation. Each term is added last. No interpretation as inheritance.
vpart<-function(x,layer){
 f<-c("age","sex","litter","total_score")
 ss<-function(z){
 a<-model.matrix(reformulate(z),d); q<-qr(a)
 c(sse=sum(qr.resid(q,x)^2),df=nrow(x)-q$rank)
 }
 total<-sum(scale(x,scale=FALSE)^2)
 all<-ss(f)
 do.call(rbind,lapply(f,function(t){
 z<-ss(setdiff(f,t))
 data.frame(layer=layer,term=t,df=z[2]-all[2],marginal=(z[1]-all[1])/total,partial=1-all[1]/z[1],
 df_adjusted_partial=1-(all[1]/all[2])/(z[1]/z[2]),row.names=NULL)
 }))
}
vp<-rbind(vpart(C,"Genera"),vpart(Y$Strict,"Metabolic"))
tab("Ecology_terms",vp);print(vp)
stopifnot(ncol(ey)==633)
visit<-as.character(em$food)
i<-which(visit=="HSLF_Con")
visit[i]<-paste0("Control_",ave(em$age[i],em$animal[i],FUN=rank))
tt<-table(em$animal,visit)
stopifnot(max(tt)==1, ncol(tt)==13)
pick<-function(a){
 j<-which(a)
 j[order(em$animal[j],visit[j])]
}
complete<-pick(em$animal%in%rownames(tt)[rowSums(tt)==13])
shared<-pick(visit%in%colnames(tt)[colSums(tt)==18])
stopifnot(length(complete)==195,length(shared)==126)
tab("Ecology_visits",data.frame(em,period=visit,complete15=seq_len(nrow(em))%in%complete,shared18=seq_len(nrow(em))%in%shared))
# Double centering projects out stable dog and shared visit terms.
# Permute whole trajectories. With a balanced panel the permutation commutes with this projection.
panel<-function(j,label,draws=B){
 g<-ex[j,,drop=FALSE];g<-g[,colMeans(g>0)>=.20&colMeans(g)>=1e-4]
 X<-clr(g+min(g[g>0])/2); Z<-scale(logY[j,])
 dog<-factor(em$animal[j]);period<-factor(visit[j])
 n<-nlevels(dog);t<-nlevels(period)
 stopifnot(all(table(dog,period)==1),all(is.finite(Z)),all(as.integer(period)==rep(seq_len(t),n)))
 q<-qr(model.matrix(~dog+period))
 x<-qr.resid(q,X);y<-qr.resid(q,Z)
 A<-normed(tcrossprod(x));H<-normed(tcrossprod(y))
 obs<-sum(A*H)
 if(draws==0)return(obs)
 pos<-matrix(seq_along(j),nrow=t)
 w<-replicate(draws,{z<-as.vector(pos[,sample.int(n)]);sum(A*H[z,z])})
 summ(label,n,length(j),ncol(X),ncol(Z),obs,w)
}
res<-rbind(ownRes,panel(complete,"All_periods"),panel(shared,"All_dogs"))
res$q4<-bh(res$P)
print(res);tab("Ecology_concordance",res)
loo<-do.call(rbind,lapply(sort(unique(visit)),function(k){
 jj<-complete[visit[complete]!=k]
 data.frame(drop=k,RV=panel(jj,"",0))
}))
print(loo);tab("Ecology_omit",loo)
# Complementary two-visit and primary analysis checks
jj<-i[order(em$animal[i],em$age[i])];g<-ex[jj,];g<-g[,colMeans(g>0)>=.20&colMeans(g)>=1e-4]
g<-clr(g+min(g[g>0])/2);z<-scale(logY[jj,])
odd<-seq(1,35,2);m<-em[jj[odd],]
stopifnot(all(m$animal==em$animal[jj[odd+1]]))
u<-qr(model.matrix(~age+sex,m))
change<-function(x)qr.resid(u,x[odd+1,]-x[odd,])
stopifnot(abs(rv(change(g),change(z))-.676552319748)<1e-8)
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
cat("VERIFIED\n")
# Secondary family of broad chemical classes, minimum size five.
cls<-annot$class1[match(colnames(Y$Strict),annot$AP)]
stopifnot(!anyNA(cls))
nameset<-sort(names(which(table(cls)>=5)))
u<-qr.resid(Q,diag(nrow(C)))
mask<-outer(as.character(d$litter),as.character(d$litter),"!=")
X<-normed(tcrossprod(u%*%C)[mask])
classes<-do.call(rbind,lapply(nameset,function(k){
 yy<-Y$Strict[,cls==k];h<-tcrossprod(u%*%yy)
 f<-function(b)sum(X*normed(b[mask]))
 w<-apply(P,1,function(j)f(u%*%h[j,j]%*%u))
 z<-summ(k,nrow(C),nrow(C),ncol(C),ncol(yy),f(h),w)
 y0<-prep(inputs$Strict[id,cls!=k])
 z$omit_est<-f(tcrossprod(u%*%y0))
 z
}))
classes$q_class<-bh(classes$P)
print(classes);tab("Ecology_class",classes)
# Retain only similarities involving different dogs and periods.
# This removes self-comparisons and all same-animal and same-period cells.
strictPanel<-function(j,nm){
 g<-ex[j,];g<-g[,colMeans(g>0)>=.20&colMeans(g)>=1e-4]
 dog<-factor(em$animal[j]);period<-factor(visit[j]);n<-nlevels(dog)
 q<-qr(model.matrix(~dog+period))
 keep<-outer(as.integer(dog),as.integer(dog),"!=")&outer(as.integer(period),as.integer(period),"!=")
 A<-normed(tcrossprod(qr.resid(q,clr(g+min(g[g>0])/2)))*keep)
 H<-normed(tcrossprod(qr.resid(q,scale(logY[j,])))*keep)
 pos<-matrix(seq_along(j),ncol=n)
 w<-replicate(B,{z<-as.vector(pos[,sample.int(n)]);sum(A*H[z,z])})
 summ(nm,n,length(j),ncol(g),ncol(ey),sum(A*H),w)
}
restricted<-rbind(strictPanel(complete,"All_periods"),strictPanel(shared,"All_dogs"))
restricted$q2<-bh(restricted$P);print(restricted);tab("Ecology_restricted",restricted)
stopifnot(length(nameset)==6)
cat("ECOLOGY_COMPLETE\n")
