invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
source("paper_common.R",encoding="UTF-8")
metrics_device=tempfile(fileext=".pdf")
grDevices::cairo_pdf(metrics_device,width=183/25.4,height=211/25.4,family="Arial")
u=file.path(out,"Source_Data"); sd=file.path(out,"Supplementary_Figures")
rd=function(k)fread(file.path(u,"sensitivity",paste0(k,".csv")),encoding="UTF-8")
e=rd("S1_eligibility_33"); H=rd("S2_head_to_head")[minimum==5 & gate==50 & proxy=="IFNi" & model=="mutual_adj"]
t=rd("S2_iCAF_depletion_clinical_models")[minimum==20 & gate==50 & model=="adj"]
theme_set(base+theme(axis.title=element_text(size=7.6),axis.text=element_text(size=6.8),plot.margin=margin(5,9,5,7),plot.subtitle=element_text(size=7),legend.text=element_text(size=7)))
tbl=theme_void(base_family="Arial")+theme(plot.title=element_text(size=8,face="bold",colour=ink,margin=margin(b=4)),plot.margin=margin(5,10,6,8))
tx=function(x,y,lab,j=0,sz=2.37,cl=ink,bold=FALSE)geom_text(data=data.frame(xx=x,yy=y,ll=lab),aes(x=xx,y=yy,label=ll),hjust=j,colour=cl,size=sz,family="Arial",fontface=if(bold)"bold" else "plain")
seg=function(x,y,x2,y2,cl=ink,w=.25,lt=1)annotate("segment",x=x,y=y,xend=x2,yend=y2,linewidth=w,colour=cl,linetype=lt)
fmt=function(x)chartr("-","−",sprintf("%.3f",x))
pval=function(x)sprintf("%.4f",x)
residualplot=function(m,lab,title,xx,col,key){
 z=fread(file.path(u,paste0(key,".csv")))
 stopifnot(nrow(z)==m$n,abs(cor(z$x,z$y)-m$rho)<1e-8)
 ttl(ggplot(z,aes(x,y))+geom_hline(yintercept=0,colour="#D8DFE3",linewidth=.21)+
  geom_smooth(method="lm",formula=y~x,colour=col,fill=col,linewidth=.52,alpha=.17)+
  geom_point(shape=21,size=1.9,colour="white",fill=col,stroke=.12)+
  labs(x=xx,y="Regression rank residual",subtitle=sprintf("n = %d     Partial ρ = %s     P = %s",m$n,fmt(m$rho),pval(m$P))),lab,title)
}
tabforest=function(d,lab,title,first,gate=FALSE){
 n=nrow(d); y=n:1; x0=56; j=if(gate)22 else 19
 cl=ifelse(d$hi>=0,gray,ifelse(y==n,navy,green))
 p=ggplot()+tbl+coord_cartesian(xlim=c(0,100),ylim=c(-.54,n+1.6),expand=FALSE)
 if(gate)p=p+annotate('rect',xmin=0,xmax=100,ymin=n-1.5,ymax=n+.5,fill='#EEF5F6')
 p=p+seg(x0,.33,x0,n+.45,gray,.25,2)+seg(0,n+.53,100,n+.53,gray,.15)+
 tx(1,n+1,if(gate)"CAF minimum" else if(lab=="d" && n==6)"Adjustment" else "Cell definition",bold=TRUE)+tx(1,y,first)+
 tx(26,n+1,"n",.5,bold=TRUE)+tx(26,y,d$n,.5)+tx(45,n+1,"Partial correlation",.5,bold=TRUE)+
 tx(66,n+1,"ρ   [95% CI]",bold=TRUE)+tx(66,y,paste0(fmt(d$rho),"   [",fmt(d$lo),", ",fmt(d$hi),"]"))+
 tx(98,n+1,"P",1,bold=TRUE)+tx(98,y,pval(d$P),1)
 p=p+seg(x0-.91*j,.33,x0+.24*j,.33,slate,.20)
 for(vv in c(-.8,-.4,0,.2))p=p+seg(x0+j*vv,.34,x0+j*vv,.15,slate,.22)+tx(x0+j*vv,-.15,chartr("-","−",sprintf("%.1f",vv)),.5,2.29)
 if(gate)p=p+tx(17,n+1,"MPR",.5,bold=TRUE)+tx(17,y,d$MPR,.5)
 for(i in seq_len(n))p=p+seg(x0+j*d$lo[i],y[i],x0+j*d$hi[i],y[i],cl[i],.48)+annotate("point",x=x0+j*d$rho[i],y=y[i],shape=21,fill=if(d$hi[i]>=0)"white" else cl[i],colour=cl[i],stroke=.31,size=2)
 ttl(p,lab,title)
}
a=rd("S2_Januszyk_subpop_composition")[arm=="detected"&level=="class"&variant=="primary"&label!="unassigned"]
a=a[match(c("mCAF","apCAF","ssCAF","iCAF"),label)]
a[,end:=cumsum(fraction)*100];a[,start:=shift(end,fill=0)]
pa=ggplot()+tbl+coord_cartesian(xlim=c(0,100),ylim=c(0,1),expand=FALSE)
for(i in 1:4){
 x=mean(c(a$start[i],a$end[i]));x2=c(26,61,80,94)[i];cl=c(navy,gold,green,lavender)[i]
 pa=pa+annotate('rect',xmin=a$start[i],xmax=a$end[i],ymin=.07,ymax=.45,fill=cl,colour='white',linewidth=.2)+seg(x,.45,x2,.69,cl,.25)+tx(x2,.84,sprintf("%s   %.1f%%",a$label[i],100*a$fraction[i]),.5,2.55,ink,TRUE)
}
pa=ttl(pa,"a","Proxy assignments among 4,241 ISG15-detected Myo cells")
pb=residualplot(H[xvar=='IFNi'],"b","IFN-like iCAF abundance","iCAF fraction rank residual",gray,"Figure4b")
pc=residualplot(H[xvar=='Myo_ISG'],"c","ISG15 expression within Myo","Myo ISG15 rank residual",red,"Figure4c")
t=t[match(c('Myo','no_iWinner','no_CXCL8_top20','no_CXCL9_11','no_i_top25','high3','disjoint3'),subset)]
pd=tabforest(t,"d","Inflammatory cell exclusions and alternative matrix definitions",c("Myo reference","Exclude iCAF calls","Trim CXCL8 panel","Exclude CXCL9–11","Trim both iCAF scores","Matrix trio","Nonoverlapping trio"))
a2=rd("S2_Januszyk_subpop_composition")[arm=="detected"&level=="class"&variant%in%c('primary','omit294')&label!="unassigned"]
a2[,lab:=factor(label,levels=c("mCAF","apCAF","ssCAF","iCAF"))]
pe=ttl(ggplot(a2,aes(lab,patient_median,group=variant,colour=variant,shape=variant))+geom_linerange(aes(ymin=q25,ymax=q75),position=position_dodge(.45),linewidth=.6)+geom_point(position=position_dodge(.45),size=2)+scale_colour_manual(values=c(omit294=gray,primary=navy),labels=c("Disjoint","Standard"))+scale_shape_manual(values=c(omit294=1,primary=16),labels=c("Disjoint","Standard"))+scale_y_continuous(labels=label_percent())+labs(x=NULL,y="Patient median and IQR",colour=NULL,shape=NULL),"e","Sensitivity to marker overlap")
tt=rd("S2_Januszyk_subpop_composition")[arm=="detected"&level=="positive"&label!="any4"]
pf=ttl(ggplot(tt,aes(reorder(label,patient_median),patient_median))+geom_linerange(aes(ymin=q25,ymax=q75),colour=navy,linewidth=.5)+geom_point(aes(shape="Median"),size=2,colour=navy)+geom_point(aes(y=fraction,shape="Pooled"),colour=sky,size=2.25)+scale_shape_manual(values=c(Median=16,Pooled=18))+scale_y_continuous(labels=label_percent())+labs(x=NULL,y="Marker detection",shape=NULL),"f","Detection of individual matrix markers")
page=figure_rows(list(list(pa),list(pb,pc),list(pd),list(pe,pf)),c(.45,1.13,1.25,1))
save_pdf(page,file.path(out,"Figures"),"Figure_4",211)
g=rd("S1_threshold_ladder_sensitivity")[minimum==5&model%in%c("Myo_adj","Myo_immune","All_IFN")]
g[,MPR:=sapply(strsplit(patients,"|",fixed=TRUE),function(x)sum(e[patient%in%x,MPR]))]
l=c("≥50","≥40","≥30","≥20","≥10","Any")
pp=lapply(1:3,function(i)tabforest(g[model==c("All_IFN","Myo_adj","Myo_immune")[i]],letters[i],c("All CAFs adjusted for IFN6","Myo adjusted for IFN6 and library depth","Myo additionally adjusted for shared immune IFN")[i],l,TRUE))
save_pdf(figure_rows(lapply(pp,list),c(1,1,1)),sd,"S8",184)
r=rd('S3_LOO_ranges')
loo_field=grep("^LOO_.+_effect$",names(r),value=TRUE)
stopifnot(length(loo_field)==1)
loo_label=sub("^LOO_(.+)_effect$","\\1",loo_field)
setnames(r,loo_field,"omitted_effect")
omit_key=paste("Omit",loo_label)
sens=function(meas,lev,labels,n,tag,title,x){
 v=r[measure==meas][match(lev,endpoint)]
 v[,item:=factor(labels,levels=rev(labels))];v[,col:=ifelse(seq_len(.N)>n,gray,ifelse(ALL_effect<0,green,navy))]
 p=ggplot(v,aes(y=item,colour=col))+geom_vline(xintercept=0,colour=gray,linetype=2,linewidth=.25)+
 geom_segment(aes(x=min_effect,xend=max_effect,yend=item),alpha=.29,linewidth=2.9)+
 geom_segment(aes(x=ALL_effect,xend=omitted_effect,yend=item),linewidth=.45)+
 geom_point(aes(x=ALL_effect,shape="All"),fill='white',size=2.25,stroke=.45)+
 geom_point(aes(x=omitted_effect,shape=omit_key),size=2)+
 geom_point(aes(x=CAP100_effect,shape="Cap 100"),size=1.5,position=position_nudge(y=-.25))+
 geom_point(aes(x=CAP200_effect,shape="Cap 200"),size=1.55,position=position_nudge(y=.24))+
 scale_shape_manual(values=setNames(c(21,18,17,15),c("All",omit_key,"Cap 100","Cap 200")))+scale_colour_identity()+labs(x=x,y=NULL,shape=NULL,subtitle=if(meas=="NES")"Shading spans all 21 patient omissions" else sprintf("Without %s, USP18 q = %.3f",loo_label,r[endpoint=="USP18" & measure=="median_diff",get(sub("_effect$","_q",loo_field))][1]))
 ttl(p,tag,title)
}
a=sens("NES",c("INTERFERON_ALPHA_RESPONSE","INTERFERON_GAMMA_RESPONSE","OXIDATIVE_PHOSPHORYLATION","EPITHELIAL_MESENCHYMAL_TRANSITION","GLYCOLYSIS","MYOGENESIS"),c("IFN-α","IFN-γ","OXPHOS","EMT","Glycolysis","Myogenesis"),4,"a","Matched Hallmark programs","Normalized enrichment score")
b=sens("median_diff",c("MHC_I6","UBE2L6","USP18","UBA7","HERC5"),c("MHC-I6","UBE2L6","USP18","UBA7","HERC5"),2,"b","Paired transcript differences","Median difference in log(1 + CP10k)")
cn=rd('S3_CNV')
cc=residualplot(cn[n==20&model=="CNV_adj"],"c","At least 20 epithelial cells","Myo ISG15 rank residual",gray,"FigureS9c")
dd=tabforest(cn,"d","Addition of the RNA-inferred CNV-high epithelial fraction",rep(c("IFN6 and depth","Plus CNV fraction"),3))
save_pdf(figure_rows(list(list(a,b),list(cc),list(dd)),c(1.3,1,1)),sd,"S9",207)

invisible(grDevices::dev.off())
unlink(metrics_device)
