shared_forest <- function(path) {
  s <- utils::read.csv(path, fileEncoding="UTF-8-BOM", check.names=FALSE)
  stopifnot(all(s$ci_low<=s$estimate & s$estimate<=s$ci_high))
  labs <- c("All CAF  ·  Unadjusted","All CAF  ·  IFN6 (primary)","All CAF  ·  IFN6 + depth","All CAF  ·  + CNV-high fraction","Myo  ·  IFN6 + depth","Myo  ·  + CNV-high fraction","Myo  ·  + shared immune IFN")
  s$lab <- factor(labs,levels=rev(labs))
  s$primary <- factor(ifelse(s$key==2,"primary","other"),levels=c("primary","other"))
  out <- ggplot2::ggplot(s,ggplot2::aes(x=estimate,y=lab)) +
    ggplot2::geom_vline(xintercept=0,linewidth=.35,linetype=2,colour="grey50") +
    ggplot2::geom_segment(ggplot2::aes(x=ci_low,xend=ci_high,yend=lab),linewidth=.52,colour=P$muted) +
    ggplot2::geom_point(ggplot2::aes(shape=primary,fill=primary),colour=P$outline,size=2.15,stroke=.42) +
    ggplot2::scale_shape_manual(values=c(primary=22,other=21),guide="none") +
    ggplot2::scale_fill_manual(values=c(primary=P$five[5],other="white"),guide="none") +
    ggplot2::scale_x_continuous(limits=c(-1,1),breaks=c(-1,-.5,0,.5,1)) +
    ggplot2::labs(y=NULL,x="Correlation with regression (95% interval)") +
    ggplot2::theme_classic(base_size=8,base_family="Arial") +
    ggplot2::theme(axis.text=ggplot2::element_text(size=8,colour=P$outline),axis.title=ggplot2::element_text(size=8),axis.line.y=ggplot2::element_blank(),axis.ticks.y=ggplot2::element_blank())
  out
}
