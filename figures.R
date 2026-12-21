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
 cl<-ifelse(d$total_score<6,blue,orange)
 x<-d$age
 y<-d$total_score+ave(d$age,d$age,d$total_score,FUN=function(x)(seq_along(x)-mean(seq_along(x)))*.38)
 plot(x,d$total_score,xlim=c(154,198),ylim=c(2.2,10.7),type="n",ylab="Total score",xlab="Age (days)",yaxt='n')
 axis(2,c(3:5,8:10));abline(h=c(3:5,8:10),col=light)
 points(x,y,pch=ifelse(d$sex_cn=="\u6bcd",21,24),bg=cl,col=cl,cex=1.07)
 legend(158,7.35,c("Female","Male"),pch=c(21,24),col=navy,pt.bg=navy,horiz=TRUE,bty="n",cex=.89)
 top("A   Age and response score")
 x<-barplot(t(as.matrix(l[,2:3])),names.arg=l$litter,col=c(blue,orange),border=NA,ylim=c(0,7.4),ylab="Number of dogs",xlab="Litter ID",yaxs='i')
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
make("Fig5",function(){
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
make("Fig4",function(){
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
