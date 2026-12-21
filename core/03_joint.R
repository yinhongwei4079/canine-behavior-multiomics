# Residual RV, restricted Freedman-Lane-type randomization. Reproject after shuffling.
rv<-function(y,x,q,p){
 stopifnot(identical(rownames(x),rownames(y)),nrow(y)==ncol(p))
 a<-tcrossprod(qr.resid(q,y));b<-tcrossprod(qr.resid(q,x));b<-b/sqrt(sum(b*b))
 u<-qr.resid(q,diag(nrow(y)))
 stat<-function(m)sum(m*b)/sqrt(sum(m*m))
 obs<-stat(a)
 null<-apply(p,1,function(i)stat(u%*%a[i,i]%*%u))
 data.frame(rv=obs,perm_mean=mean(null),null_lo=unname(quantile(null,.025)),null_hi=unname(quantile(null,.975)),
            p=(1+sum(null>=obs-1e-12))/(1+nrow(p)))
}
mant<-function(y,x)cor(c(dist(y)),c(dist(x)),method="spearman")
mantP<-function(y,x,p){
 a<-as.matrix(dist(y));k<-lower.tri(a)
 a[k]<-scale(rank(a[k]));a[upper.tri(a)]<-t(a)[upper.tri(a)]
 z<-scale(rank(c(dist(x))))
 stat<-function(m)sum(z*m[k])/(length(z)-1)
 obs<-stat(a)
 stopifnot(abs(obs-mant(y,x))<1e-9)
 (1+sum(apply(p,1,function(i)stat(a[i,i]))>=obs-1e-12))/(nrow(p)+1)
}
glob<-disp<-list()
for(k in names(c(Y,list(Genera=C)))){
 v<-if(k=="Genera") C else Y[[k]]
 dst<-dist(v)
 set.seed(20261216)
 aa<-vegan::adonis2(dst~age+sex+litter+total_score,data=d,by="margin",permutations=permute::how(nperm=B,blocks=d$litter))
 bd<-vegan::betadisper(dst,d$group,type="median",bias.adjust=TRUE)
 bb<-vegan::permutest(bd,permutations=permute::how(nperm=B,blocks=d$litter))$tab
 glob[[k]]<-data.frame(layer=k,R2=aa["total_score","R2"],pseudoF=aa["total_score","F"],p=aa["total_score","Pr(>F)"])
 disp[[k]]<-data.frame(layer=k,Fstat=bb[1,"F"],p=bb[1,"Pr(>F)"])
}
# Keep both primary and all-specification multiplicity scopes explicit.
addq<-function(x){
 x$q_all<-bh(x$p);x$q_primary<-NA_real_;i<-x$layer%in%c("Strict","Genera");x$q_primary[i]<-bh(x$p[i]);x}
global<-addq(bind(glob));tab("T3_global",global)
tab("S17_dispersion",addq(bind(disp)))
mics<-list(primary=C,half_count=clr(ct+.5),common=clr(ct[,colMeans(ct>0)>=.5]+.5),Hellinger=sqrt(ct/rowSums(ct)))
results<-list()
for(k in names(Y))for(m in if(k=="Strict")names(mics) else "primary"){
 y<-Y[[k]];z<-mics[[m]]
 results[[paste(k,m)]]<-data.frame(matrix=k,method=m,dogs=nrow(y),genera=ncol(z),rho=mant(y,z),mantel_p=mantP(y,z,P),rv(y,z,Q,P))
}
joint<-bind(results);joint$q_sensitivity<-bh(joint$p)
tab("T4_own_RV",joint)
infl<-bind(lapply(names(slices),function(k){
 i<-slices[[k]]; x<-rel[i,,drop=FALSE]; x<-x[,colSums(x)>0];x<-clr(x+min(x[x>0])/2)
 y<-prep(inputs$Strict[id[i],])
 q<-qr(nuis(d[i,]))
 A<-tcrossprod(qr.resid(q,x));H<-tcrossprod(qr.resid(q,y))
 data.frame(omit=k,n=sum(i),rho=mant(y,x),rv=sum(A*H)/sqrt(sum(A*A)*sum(H*H)))
}))
tab("S18_influence",infl)
# Rank residual correlations. t approximation, BH over every pair for one specification.
pairs<-function(x,y,m=d,block=TRUE){
 u<-qr(nuis(m,block))
 rr<-function(a)scale(qr.resid(u,apply(a,2,rank)))
 r<-crossprod(rr(x),rr(y))/(nrow(x)-1)
 df<-nrow(y)-u$rank-1
 p<-2*pt(-abs(c(r))*sqrt(df/pmax(1-c(r)^2,1e-15)),df)
 stopifnot(all(is.finite(p)))
 data.frame(r=c(r),p=p,q=bh(p))
}
sp<-list()
for(k in names(Y)){
 y<-Y[[k]]
 r<-pairs(C,y,block=FALSE);z<-pairs(C,y)
 a<-expand.grid(genus=colnames(C),feature=colnames(y),stringsAsFactors=FALSE)
 a<-data.frame(a,r,r_litter=z$r,p_litter=z$p,q_litter=z$q,
    genus_score_q=gt$q[match(a$genus,gt$feature)],met_score_q=hlist[[k]]$q[match(a$feature,hlist[[k]]$feature)])
 a$triad<-with(a,q_litter<.05 & genus_score_q<.05 & met_score_q<.05)
 sp[[k]]<-a
 tab(paste0("S19_pairs_",k),a)
}
ptab<-bind(lapply(names(sp),function(k){
 a<-sp[[k]]
 data.frame(matrix=k,pairs=nrow(a),age_sex_FDR=sum(a$q<.05),plus_litter_FDR=sum(a$q_litter<.05),best_q_litter=min(a$q_litter),triads=sum(a$triad))}))
tab("T5_pairs",ptab)
