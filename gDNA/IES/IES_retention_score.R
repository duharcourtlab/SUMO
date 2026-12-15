options(stringsAsFactors = FALSE)

# 1. Configuration
base_data_dir="~/XXXX/"
base_img_dir=paste0("~/XXXX/")
base_res_dir="~/XXXX/"
dir.create(base_img_dir,recursive=T,showWarnings=F)

# As written in the name of the file
sample_prefixes=c("A","B","C","...")
# As wanted written in the plot
sample_labels=c(c("A2","B2","C2","..."))


# 2. Load data & Generating plot
for(p in 1:length(sample_prefixes)) {
    prefix=sample_prefixes[p]
    base_parties_dir=paste0(base_res_dir,prefix)
    print(base_parties_dir)

    tab=read.table(paste0(base_parties_dir,"/XXXX/MIRET.tab"),sep="\t",h=T,stringsAsFactors = FALSE)
    tab$SIGNIFICANT = tab$SIGNIFICANT_LEFT | tab$SIGNIFICANT_RIGHT
    tab$RETENTION_SCORE = rowMeans(tab[,c("RETENTION_SCORE_LEFT","RETENTION_SCORE_RIGHT")])
    count_true <- sum(tab$SIGNIFICANT == TRUE)
    
    significant_tab <- tab[tab$SIGNIFICANT == TRUE, ]
    
    write.csv(significant_tab, file = paste0(base_data_dir, "/significant_", prefix, ".csv"), row.names = FALSE)

   # pdf(paste0(base_img_dir,"hist_IRS_",sub("/","_",sample_labels[p]),".pdf"))
   # hist(tab$RETENTION_SCORE,breaks=seq(0,1,0.01),main=sample_labels[p],ylab="Frequency",xlab="IRS")
   # hist(tab[tab$SIGNIFICANT,]$RETENTION_SCORE,breaks=seq(0,1,0.01),add=T,col="steelblue",xlab="",main="",ylab="")
   # legend("topright", legend=paste("Significantly retained IESs:", count_true), fill="steelblue", cex=0.8)
    #dev.off()
    
    pdf(paste0(base_img_dir,"hist_IRS_",sub("/","_",sample_labels[p]),".pdf"))
    hist(tab$RETENTION_SCORE,breaks=seq(0,1,0.01),main=sample_labels[p],ylab="Frequency",xlab="IRS",ylim=c(0,20000))
    hist(tab[tab$SIGNIFICANT,]$RETENTION_SCORE,breaks=seq(0,1,0.01),add=T,col="steelblue",xlab="",main="",ylab="")
    legend("topright", legend=paste("Significantly retained IESs:", count_true), fill="steelblue", cex=0.8)
    dev.off()
}



