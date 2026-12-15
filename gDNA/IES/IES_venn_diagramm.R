library(gVenn)

sample_labels=c("A", "B", "C", "...")
IES_sign=read.table("~/XXXX/significantly_retained_IESs_all.csv",sep=";",h=T,stringsAsFactors = FALSE)
sub_IES_sign <- IES_sign[, sample_labels, drop=FALSE]
overlap_sub_IES_sign <- computeOverlaps(sub_IES_sign) 

plotVenn(overlap_sub_IES_sign,
         fills = "transparent",
         edges = list(col = c("#2B70AB", "#FFB027", "#3EA742","#FF6961"), lwd = 2),
         labels = list(col = "black", fontsize = 10, font = 2),
         quantities = list(type = "counts", col = "black", fontsize = 9),
         legend = list(side = "left"),
         main = "Title")
