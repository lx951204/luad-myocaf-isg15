invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
source('paper_common.R',encoding='UTF-8')
dest=file.path(out,'Supplementary_Figures')
source('evidence_panels.R',encoding='UTF-8')
z=readx("depth_same_patient_summary");z[,stage:=factor(stage,c("Before","After"))]
a=ttl(ggplot(z,aes(stage,UMI_mean,colour=group,group=interaction(group,patient)))+geom_line(linewidth=.22,alpha=.5)+geom_point(aes(shape=group),size=.9)+scale_shape_manual(values=c(16,17))+scale_colour_manual(values=c(red,green))+scale_y_log10(labels=label_comma())+labs(x=NULL,y="Mean UMIs per cell",shape=NULL,colour=NULL),"a","Library size within each patient")
b=ttl(depth_balance(),"b","Depth balance in 21 patients")
z=readp("4c")[grepl("INTERFERON|EPITHELIAL_MESENCHYMAL|MYC_TARGETS|ADIPOGENESIS|OXIDATIVE_PHOS",pathway)]
c=ttl(ggplot(z,aes(y=reorder(shortpath(pathway),NES_same21_after)))+geom_vline(xintercept=0,linetype=2,colour=gray,linewidth=.2)+geom_segment(aes(yend=reorder(shortpath(pathway),NES_same21_after),x=NES_same21_before,xend=NES_same21_after),colour=gray,linewidth=.5)+geom_point(aes(x=NES_same21_before,shape="Before"),colour=green,size=2)+geom_point(aes(x=NES_same21_after,shape="After"),colour=red,size=2)+scale_shape_manual(values=c(Before=16,After=18))+labs(x="Normalized enrichment score",y=NULL,shape=NULL),"c","Pathway enrichment in the same patients")
d=ttl(continuous_ifn(),"d","Continuous expression in 25 patients")
save_pdf(figure_rows(list(list(a,b),list(c),list(d)),c(1,.98,.68)),dest,"S1",170)
g=fread(file.path(out,'Source_Data/sensitivity/S2_head_to_head.csv'))[minimum==5&model=="mutual_adj"]
g[,term:=ifelse(xvar=="Myo_ISG","Myo ISG15","Inflammatory fraction")]
g[,arm:=factor(proxy,levels=c("double_pos","both_i","IFNi"),labels=c("IFN-like and ISG15 detected","Both iCAF panels","IFN-like iCAF"))]
g[,grp:=ifelse(gate==50,"25 patients","27 patients")]
a=ttl(ggplot(g,aes(y=arm,colour=term,shape=term,x=rho))+geom_vline(xintercept=0,colour=gray,linetype=2,linewidth=.2)+geom_linerange(aes(xmin=lo,xmax=hi),position=position_dodge(.45),linewidth=.55,orientation="y")+geom_point(position=position_dodge(.45),size=2)+facet_grid(.~grp)+scale_colour_manual(values=c(gray,navy))+scale_shape_manual(values=c(1,16))+labs(x="Mutually adjusted partial correlation",y=NULL,colour=NULL,shape=NULL),"a","Inflammatory proxy definitions")
v=fread(file.path(out,'Source_Data/sensitivity/S1_threshold_ladder_sensitivity.csv'))[minimum==5 & grepl("^MPR_",model)&gate>0]
v[,pop:=ifelse(grepl('Myo',model),'Myo','All CAFs')]
v[,grp:=ifelse(grepl("exact",model),"Exact regression","All MPR labels")]
v[,th:=factor(gate,levels=c(10,20,30,40,50))]
b=ttl(ggplot(v,aes(y=th,x=cliff_delta,shape=grp,colour=grp))+geom_vline(xintercept=0,linetype=2,colour=gray,linewidth=.25)+geom_linerange(aes(xmin=lo,xmax=hi),position=position_dodge(.48),linewidth=.45,orientation='y')+geom_point(position=position_dodge(.48),size=1.8)+facet_grid(.~pop)+scale_colour_manual(values=c(green,navy))+scale_shape_manual(values=c(17,16))+labs(x="Cliff’s delta for ISG15 in MPR versus non-MPR",y="Minimum CAF count",colour=NULL,shape=NULL),"b","Pathological response groups across inclusion criteria")
save_pdf(figure_rows(list(list(a),list(b)),c(.86,1)),dest,"S2",142)
z=readp("6a_numbers");z[,cohort:=factor(cohort,levels=unique(cohort))];z[,question:=factor(question,levels=rev(unique(question)))]
z[,fill:=ifelse(original_status=="Untested","#F4F6F8",ifelse(grepl('Supported|Positive|5 / 5',original_status),'#BAEEE5','#E0EAF2'))]
a=ttl(ggplot(z,aes(cohort,question))+geom_tile(aes(fill=fill),colour="white",linewidth=.7)+scale_fill_identity()+geom_text(aes(label=ifelse(is.na(label),"Not tested",label)),size=2.36,colour=ink,family="Arial")+labs(x=NULL,y=NULL)+theme(axis.line=element_blank(),axis.ticks=element_blank()),"a","Clinical, molecular and spatial evidence by resource")
save_pdf(a,dest,"S3",95)
