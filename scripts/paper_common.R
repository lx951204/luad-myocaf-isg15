invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork);library(grid)})
arg=grep("^--file=",commandArgs(FALSE),value=TRUE)[1]
out=normalizePath(file.path(if(is.na(arg)) getwd() else dirname(sub("^--file=","",arg)),".."),winslash="/")
readp=function(n) fread(file.path(out,"Source_Data","atlas",paste0(n,".csv")),encoding="UTF-8")
stopifnot(getRversion()=="4.5.1")
suppressPackageStartupMessages({library(ggrepel);library(scales);library(ragg)})
font="Arial"
set.seed(1250)
options(ggrepel.max.overlaps=Inf)

source(file.path(out,"scripts","figure_palette.R"),encoding="UTF-8")
readx=function(n) fread(file.path(out,"Source_Data","support",paste0(n,".csv")),encoding="UTF-8")
ink=P$ink; blue=P$blue; red=P$red; pale=P$pale; mid=P$neutral
family_cols=P$families
tcols=P$breast_states
lincols=P$paper_lineages
popnames=c(LUAD_all="Lung CAF",LUAD_Myo="Lung Myo",Rectal_all="Rectal CAF")
source(file.path(out,"scripts","theme_luad.R"),encoding="UTF-8")
base=theme_luad(font,ink)
theme_set(base)
axisless=theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text=element_blank(),axis.title.x=element_blank(),axis.title.y=element_blank())
ttl=function(p,k,t) p+labs(title=paste0(k,"   ",t))
pretty_family=function(x) ifelse(x=="Unknown","Unassigned",x)
spoints=function(...) geom_point(...)
shortpath=function(x){s=gsub("_"," ",sub("^HALLMARK_","",x));s=tools::toTitleCase(tolower(s));s=gsub("Epithelial Mesenchymal Transition","EMT",s,ignore.case=T);s=gsub("Interferon Alpha Response","IFN-α response",s,ignore.case=T);s=gsub("Interferon Gamma Response","IFN-γ response",s,ignore.case=T);s=gsub("Oxidative Phosphorylation","Oxidative phosphorylation",s,ignore.case=T);s=gsub("Myc Targets V1","MYC targets v1",s,ignore.case=T);s}
jittered=position_jitter(width=.12,height=0,seed=4)
source(file.path(out,"scripts","export.R"),encoding="UTF-8")
outlined=function(...,size=1.85,fill=P$single,shape=21) geom_point(...,size=size,shape=shape,fill=fill,colour="white",stroke=.12,alpha=.92)
mhc_component_tiles <- function(keys, text_size=2.8) {
  z <- readp("4g")[readout %in% keys]
  stops <- c(presentation3="Presentation", processing3="Processing")
  labels <- unname(ifelse(keys%in%names(stops),stops[keys],keys))
  stopifnot(nrow(z)==length(keys)*3L)
  z[,lab:=factor(readout,levels=keys,labels=labels)]
  z[,pop:=factor(population,levels=rev(names(popnames)),labels=rev(unname(popnames)))]
  ggplot(z,aes(lab,pop,fill=median_r))+
    geom_tile(colour="white",linewidth=.5)+geom_text(aes(label=sprintf("%.3f",median_r)),size=text_size,colour=ink)+
    scale_fill_gradient(low="#F8FBFE",high="#99DAEB",limits=c(0,.18),guide="none")+
    labs(x=NULL,y=NULL)+theme(axis.line=element_blank(),axis.ticks=element_blank())
}
to_grob <- function(g) {
  if(inherits(g,"patchwork")) return(patchwork::patchworkGrob(g))
  if(inherits(g,"ggplot")) return(ggplotGrob(g))
  g
}
figure_rows <- function(rows, weights, row_widths=NULL) {
  if(is.null(row_widths)) row_widths=lapply(rows,function(r) rep(1,length(r)))
  stopifnot(length(rows)==length(weights),length(rows)==length(row_widths))
  row_grobs <- Map(function(row,w) {
    gridExtra::arrangeGrob(grobs=lapply(row,to_grob),nrow=1,widths=w,clip="off")
  },rows,row_widths)
  gridExtra::arrangeGrob(grobs=row_grobs,ncol=1,heights=weights,clip="off")
}
text_header <- function(label,size=9) textGrob(label,x=unit(3,"mm"),just="left",gp=gpar(fontfamily="Arial",fontsize=size,col=ink,fontface="bold"))

# Rounded annotation nodes in plot coordinates. Arrows link measurement and summary only.
card_node=function(x, y, w, h, label, detail, accent=navy, pointer=FALSE){
  kids=gList(roundrectGrob(r=unit(2.3,"mm"),gp=gpar(col=P$card_edge,fill=P$card_fill,lwd=.68)),
    textGrob(label,y=.71,gp=gpar(fontfamily="Arial",fontface="bold",fontsize=8,col=accent)),
    textGrob(detail,y=.28,gp=gpar(fontfamily="Arial",fontsize=7.2,col=ink)))
  if(pointer)kids=gList(kids,segmentsGrob(.5,.565,.5,.445,arrow=arrow(length=unit(.82,"mm"),type="closed"),gp=gpar(col=accent,fill=accent,lwd=.8)))
  annotation_custom(gTree(children=kids),xmin=x-w/2,xmax=x+w/2,ymin=y-h/2,ymax=y+h/2)
}
