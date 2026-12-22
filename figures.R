args<-commandArgs(TRUE)
root<-if(length(args))args[1] else "."
dir.create(file.path(root,"Figures"),showWarnings=FALSE,recursive=TRUE)
getd<-function(n){
 x<-file.path(root,"Supplementary_tables.xlsx")
 if(length(args)<2 && file.exists(x))return(as.data.frame(readxl::read_excel(x,sheet=n,na="NA",guess_max=50000)))
 input<-if(length(args)>1)args[2] else file.path(root,"tables")
 read.delim(file.path(input,paste0(n,".tsv")),fileEncoding="UTF-8",quote="",check.names=FALSE)
}
navy<-"#192F47";blue<-"#336899";orange<-"#AE4D21";teal<-"#007B71";muted<-"#718299";light<-"#DFE7EB"
start<-function(rows=1,cols=2){
 par(mfrow=c(rows,cols),mar=c(3.5,3.5,2.5,1),mgp=c(2.12,.61,0),tcl=-.17,las=1,fg=navy,col=navy,col.axis=navy,col.lab=navy,bty="l",cex=1,cex.lab=.94,cex.axis=.88,xaxs='i',yaxs='i')
}
top<-function(txt)mtext(txt,3,line=.95,adj=0,font=2,cex=1.02,col=navy)
make<-function(n,fn,h=3.6){
 p<-file.path(root,"Figures",n)
 for(fmt in c("pdf","png")){
 f<-paste0(p,".",fmt)
 if(fmt=="pdf")pdf(f,7.2,h,pointsize=10,useDingbats=FALSE)
 if(fmt=="png")png(f,7.2,h,units='in',res=600,pointsize=10,type='cairo')
 fn();dev.off()
 }}
make("Fig1",function(){
 start()
 d<-subset(getd("S02_dogs"),paired)
 l<-getd("S03_litter")
 stopifnot(nrow(d)==19,all(d$total_score==d$object_score+d$sound_score))
 cl<-ifelse(d$total_score<6,blue,orange)
 ages<-sort(unique(d$age))
 x<-match(d$age,ages)
 dx<-ave(x,x,d$total_score,FUN=function(v)(seq_along(v)-(length(v)+1)/2)*.39)
 y<-d$total_score
 par(mar=c(3.6,3.5,2.5,.5))
 plot(x,y,xlim=c(.25,length(ages)+.75),ylim=c(2.35,10.65),type="n",ylab="Total score",xlab="Age group (days)",xaxt="n",yaxt="n")
 axis(1,seq_along(ages),labels=ages,cex.axis=.82)
 axis(2,c(3:5,8,8.5,9,10),labels=c("3","4","5","8","8.5","9","10"),cex.axis=.8)
 abline(h=c(3:5,8,8.5,9,10),col=light)
 points(x+dx,y,pch=ifelse(d$sex_cn=="\u6bcd",21,24),bg=cl,col=cl,cex=1.02)
 legend("center",c("Female","Male"),pch=c(21,24),col=navy,pt.bg=navy,horiz=TRUE,bty="n",cex=.88)
 top("A   Scores by age")
 par(mar=c(3.6,3.5,2.5,1))
 barplot(t(as.matrix(l[,2:3])),names.arg=l$litter,col=c(blue,orange),border=NA,ylim=c(0,7.4),ylab="Number of dogs",xlab="Litter ID",yaxs='i')
 legend("topright",c("Lower (3-5)","Higher (8-10)"),fill=c(blue,orange),border=NA,bty='n',cex=.88)
 top("B   Score bands within litters")
})
interval<-function(a,labs,txt){
 i<-rev(seq_len(nrow(a)));par(mar=c(3.6,8,2.5,.75))
 plot(1,type="n",xlim=c(.15,.98),ylim=c(.4,max(i)+.7),xlab="Residual RV",ylab="",yaxt="n",bty="n")
 axis(2,i,labs,las=1,tick=FALSE,cex.axis=.82)
 abline(v=seq(.2,.9,.2),col=light)
 segments(a$null_lo,i,a$null_hi,i,col=muted,lwd=2.5)
 points(a$perm_mean,i,pch=3,cex=.85)
 points(a$rv,i,pch=19,col=teal,cex=1.18)
 top(txt)
}
make("Fig2",function(){
 start();d<-getd("S29_distances")
 plot(d$genus,d$met,xlab="Genus distance",ylab="Metabolic distance",xaxs='r',yaxs='r',pch=16,cex=.84,col=adjustcolor(blue,.68))
 top("A   All 171 dog pairs")
 interval(getd("T4_own_RV"),c("Primary","Count offset","Common genera","Hellinger"),"B   Model checks")
})
make("Fig3",function(){
 start();a<-getd("T6_external");interval(a,a$diet,"A   By diet")
 b<-rbind(getd("External_repeat"),getd("External_robustness"))
 par(mar=c(3.6,7.4,2.5,1))
 plot(1,type='n',xlim=c(.27,.85),ylim=c(.3,6.7),xlab="Residual RV",ylab="",yaxt="n",bty='n')
 i<-6:1;axis(2,i,c("Change","Earlier visit","Later visit","Hellinger","Visit interval","Ranks"),tick=FALSE,cex.axis=.84)
 abline(v=seq(.3,.8,.1),col=light);abline(h=3.5,col=muted,lty=3)
 segments(b$mean_null,i,b$RV,i,col=light,lwd=3)
 points(b$mean_null,i,pch=3)
 points(b$RV,i,pch=19,col=teal,cex=1.18)
 top("B   Repeated control diet")
},4.45)
make("FigS3",function(){
 start()
 x<-getd("Rank_Profile");y<-getd("Rank_Genus")
 plot(1,type='n',xlim=c(-.96,.96),ylim=c(-.08,4.2),xlab="Adjusted rank correlation",ylab=expression(-log[10](italic(P))))
 abline(h=-log10(.05),col=muted,lty=2);abline(v=0,col=light)
 points(x$rank_r,-log10(x$rank_perm_P),pch=16,col=adjustcolor(blue,.54),cex=.83)
 points(y$rank_r,-log10(y$rank_perm_P),pch=17,col=orange,cex=.86)

 legend("topright",c("Profile","Genus"),pch=c(16,17),col=c(blue,orange),bty='n',cex=.82)
 top("A   Score associations")
 m<-getd("CV_summary");k<-c("age_sex","Genus","Profile","Both")
 plot(1,type='n',xlim=c(.8,4.25),ylim=c(1.95,2.87),ylab="Held-out RMSE (points)",xlab="Predictor set",xaxt="n")
 axis(1,1:4,c("Base","+ G","+ M","+ G + M"),cex.axis=.85)
 abline(h=seq(2,2.6,.2),col=light)
 colors<-c(teal,blue,orange)
 for(j in 1:3){
  tmp<-m[m$model==c("RF","Ridge","XGB")[j],]
  lines(1:4,tmp$RMSE[match(k,tmp$layer)],type="b",lwd=1.4,col=colors[j],pch=c(15,16,17)[j],cex=1)
 }
 legend("topleft",c("RF","Ridge","XGB"),col=colors,pch=c(15,16,17),horiz=TRUE,bty='n',cex=.8)
 top("B   Leave one litter out")
})
make("FigS1",function(){
 start(); d<-getd("S18_influence");z<-getd("External_influence")
 for(i in 1:2){
  x<-if(i==1)d$rv else z$RV
  plot(seq_along(x),x,ylim=if(i==1)c(.68,.9) else c(.64,.75),xaxs='r',type='n',xlab="Omission index",ylab="Residual RV")
  abline(h=if(i==1)getd("T4_own_RV")$rv[1] else getd("External_repeat")$RV[1],lty=2,col=muted)
  points(x,pch=19,col=if(i==1)ifelse(seq_along(x)>19,orange,blue) else teal)
  if(i==1)legend("topleft",c("Dog","Litter"),col=c(blue,orange),pch=19,bty="n",cex=.84)
  top(if(i==1)"A   German Shepherds" else "B   Control-diet changes")
 }
})
make("FigS2",function(){
 start()
 d<-getd("S01_annotations");d<-d[!duplicated(d$AP),]
 plot(d$det,100*d$cv,xlim=c(.77,1.01),ylim=c(0,32),xaxs="r",yaxs='r',xlab="Fraction detected",ylab="Pooled QC CV (%)",pch=16,col=adjustcolor(teal,.52),cex=.78)
 abline(v=.8,h=30,col=navy,lty=2)
 top("A   Retained profiles")
 d<-getd("10_AP0278_processing")
 par(mar=c(3.6,7,2.5,1))
 plot(1,type='n',xlim=c(-1.58,.62),ylim=c(.45,6.55),xlab="Standardized slope",ylab="",yaxt="n",bty='n')
 i<-6:1;axis(2,i,c("Primary","+ litter","Median","+ litter","Log only","+ litter"),tick=FALSE)
 abline(v=0,col=muted,lty=2);abline(h=c(2.5,4.5),col=light)
 segments(d$lo,i,d$hi,i,col=muted,lwd=1.6);points(d$beta,i,pch=19,col=c(blue,orange),cex=1.2)
 top("B   AP0278 sensitivity")
})
make("Fig5",function(){
 start()
 d<-getd("S19_pairs_Strict")
 k<-d$q<.05
 plot(d$r,d$r_litter,type='n',xlab="Adjusted for age and sex",ylab="Also adjusted for litter",xlim=c(-1,1),ylim=c(-1,1))
 abline(v=0,h=0,col=light);abline(0,1,col=muted,lty=2)
 points(d$r,d$r_litter,pch=16,col=adjustcolor(blue,.17),cex=.42)
 points(d$r[k],d$r_litter[k],pch=16,col=adjustcolor(orange,.68),cex=.6)
 top("A   Partial rank correlations")
 plot(1,type="n",xlab="Absolute partial correlation",ylab="Cumulative fraction",xlim=c(0,1),ylim=c(0,1.03))
 for(j in 1:2){
 a<-sort(abs(d[[c("r","r_litter")[j]]]))
 lines(a,seq_along(a)/length(a),col=c(blue,orange)[j],lty=j,lwd=2)
 }
 legend("bottomright",c("Age and sex","Plus litter"),lty=1:2,col=c(blue,orange),bty="n",lwd=2,cex=.86)
 top("B   All 7,597 pairs")
})
make("Fig4",function(){
 start(2,1)
 r<-getd("Ecology_concordance");c1<-getd("Ecology_class");c2<-getd("Ecology_restricted")
 panel<-function(z,labs,lim,xlab,title){
 par(mar=c(3.1,13.4,2.35,5.5))
 y<-rev(seq_len(nrow(z)))
 plot(1,type="n",ylim=c(.4,length(y)+.75),xlim=lim,yaxt='n',ylab='',xlab=xlab,bty="n")
 abline(v=axTicks(1),col=light)
 axis(2,y,labs,tick=FALSE,cex.axis=.90)
 segments(z$null025,y,z$null975,y,col=muted,lwd=3)
 points(z$mean_null,y,pch=3,cex=.8,col=navy)
 points(z$estimate,y,pch=19,col=teal,cex=1.12)
 text(lim[2],y,sprintf("%.3f",z$estimate),pos=4,xpd=NA,cex=.92,col=teal)
 mtext(title,3,.86,adj=0,font=2,cex=.93)
 }
 fields<-c("mean_null","null025","null975","estimate")
 panel(rbind(r[1:2,fields],c1[,fields]),c("All features (107)","Also adjusted for score","Alcohols and amines (6)","Amino acid related (22)","Cofactors and vitamins (8)","Heterocyclic (7)","Nucleotide related (21)","Organic acid related (24)"),c(-.2,.8),"Cross-litter similarity","A   Puppies from different litters")
 abline(h=6.5,lty=3,col=muted)
 panel(rbind(r[3:4,fields],c2[,fields]),c("15 dogs, 13 periods","18 dogs, 7 periods","15 dogs, restricted","18 dogs, restricted"),c(-.05,.45),"Profile concordance","B   After removing dog and period means")
 abline(h=2.5,lty=3,col=muted)
},6.35)
