# SPDX-License-Identifier: MIT
theme_luad <- function(font="Arial", ink="#263548") {
 element_text <- ggplot2::element_text
 element_line <- ggplot2::element_line
 element_rect <- ggplot2::element_rect
 unit <- grid::unit
 margin <- ggplot2::margin
 ggplot2::theme_classic(base_size=8,base_family=font) +
 ggplot2::theme(panel.spacing=grid::unit(8,"pt"),strip.text=element_text(face="bold")) +
 ggplot2::theme(text=element_text(colour=ink),
 axis.text=element_text(size=6.8,colour=ink),axis.title=element_text(size=8),axis.line=element_line(linewidth=.16,colour=ink),
 axis.ticks=element_line(linewidth=.16),axis.ticks.length=unit(1,"mm"),
 plot.title=element_text(size=8,face="bold",colour=ink),plot.title.position="plot",plot.subtitle=element_text(size=7.7,colour=ink),
 strip.background=element_rect(fill="white",colour=NA),strip.text=element_text(size=8),
 legend.position="bottom",legend.title=element_text(size=7.3),legend.text=element_text(size=7),
 legend.key.size=unit(3.2,"mm"),legend.margin=margin(0,0,0,0),plot.margin=margin(3,4,3,4))
}
