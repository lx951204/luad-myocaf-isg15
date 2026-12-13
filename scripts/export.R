polish=function(g){
 if(inherits(g,"text")){
  g$gp$fontfamily="Arial"
  if(!is.null(g$gp$fontsize)){
   g$gp$fontsize=pmin(8,pmax(6.2,g$gp$fontsize))
   if(any(grepl("^[a-z]  ",as.character(g$label))))g$gp$fontsize=8
  }
 }
 if(length(g$grobs))g$grobs=lapply(g$grobs,polish)
 if(length(g$children))for(i in seq_along(g$children))g$children[[i]]=polish(g$children[[i]])
 g
}
save_pdf=function(p,dir,name,h,w=183){
 h=min(h,219)
 stage=Sys.getenv("NPG_EXPORT","")
 if(nzchar(stage)) dir=file.path(stage,basename(dir))
 file=file.path(dir,name)
 for(ext in c('pdf','png')){
  if(ext=="pdf")cairo_pdf(paste0(file,'.pdf'),width=w/25.4,height=h/25.4,family="Arial",fallback_resolution=600) else ragg::agg_png(paste0(file,'.png'),width=w,height=h,units="mm",res=600,background="white")
  grid.newpage();grid.draw(polish(to_grob(p)));dev.off()
 }
 message(name)
}
