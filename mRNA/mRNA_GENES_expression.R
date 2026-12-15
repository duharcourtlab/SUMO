#Thomas Balan, 2024, adapted from Olivier Arnaiz (Charmant et al. 2024)


options(stringsAsFactors = FALSE)
library(rtracklayer)
library(gridExtra)
library(ComplexHeatmap)
library(circlize)
library(FactoMineR)
library(RColorBrewer)
library(tidyverse)

is_plain_text_file <- function(file_path) {
  # read the first line of the file
  first_line <- readLines(file_path, n = 1)
  
  # check if the first line is a valid UTF-8 string
  is_valid_utf8 <- tryCatch({
    enc2utf8(first_line)
    TRUE
  }, error = function(e) {
    FALSE
  })
  
  return(is_valid_utf8)
}

base_data_dir="/XXXXX"
source(paste0(base_data_dir,"/headers.R")) #rna_prefixes <- c("A","B","...") , rna_labels <- c("A","B","...")

#mRNA_config[["PGM"]]=NULL

ref_pref="mac51"
base_genome="ptetraurelia_mac51"
base_img_dir=paste0(base_data_dir,"/images/")
#dir.create(base_img_dir)

mapping_base_dir=paste0(base_data_dir,"/filtered_bam/")

mapper="HISAT2"
nb_mapped_reads=c()

for(p in 1:length(rna_prefixes)) {
  prefix=rna_prefixes[p]
  
  # Print the prefix and mapping_base_dir to the console
  print(paste("Prefix:", prefix))
  print(paste("Mapping base dir:", mapping_base_dir))
  
  # Use list.files instead of find
  log_files <- list.files(path = mapping_base_dir, pattern = paste0(prefix, ".log"), full.names = TRUE)
  
  if (length(log_files) == 0) {
    print(paste("No log files found for prefix:", prefix))
    next
  }
  
  log_file <- log_files[1]
  
  # Read the entire file into a single string
  log_text <- readLines(log_file, n = -1)
  log_text <- paste(log_text, collapse = "\n")
  
  # Find the line that contains 'MAPPED_READS_UNIQUE_mac51'
  mapped_reads_line <- grep('MAPPED_READS_UNIQUE_mac51', log_text, value = TRUE)
  
  # Print the mapped_reads_line to the console
  print(paste("Line for mapped reads on mac51:", mapped_reads_line))
  
  # Extract the number after 'MAPPED_READS_RMDUP_UNIQUE=', ignoring anything that comes after the number
  nb_mapped_read <- as.numeric(gsub('.*MAPPED_READS_UNIQUE_mac51=([0-9]+).*', '\\1', mapped_reads_line))
  
  # Print the nb_mapped_read to the console
  print(paste("Number of mapped reads:", nb_mapped_read))
  
  # Append to nb_mapped_reads_rna
  nb_mapped_reads = c(nb_mapped_reads, nb_mapped_read)
  print(paste(prefix, log_file))
  print(paste("Mapped reads RNA:", nb_mapped_reads))
  
  # Reset nb_mapped_read
  nb_mapped_read = 0
}
names(nb_mapped_reads)=rna_labels

nb_mapped_reads


annotation_name="/ptetraurelia_mac_51_annotation_v2.0"
ref_pref="pt_51"
base_genome="ptetraurelia_mac_51"
genes<-as(import.gff(paste0(base_data_dir,annotation_name,".gff3")), "GRanges")

gene_length=read.table(paste0(base_data_dir,annotation_name,".transcript.fa.seqlength"),stringsAsFactors = FALSE)
colnames(gene_length) <- c("ID", "LENGTH")
gene_length$ID=sub("PTET.51.1.T","PTET.51.1.G",gene_length$ID)


gene_info=read.table(paste0(base_data_dir,"/data-parameciumdb-2023-05-11.tsv"),h=T,stringsAsFactors = FALSE,sep="\t")
gene_info["PTET.51.1.G0730119",]$Name="UBA2"
gene_info["PTET.51.1.G0740171",]$Name="UBC9a"
gene_info["PTET.51.1.G1360074",]$Name="UBC9b"
gene_info["PTET.51.1.G1580050",]$Name="E3SUMO1"
gene_info["PTET.51.1.G0700039",]$Name="ICL7a"
gene_info["PTET.51.1.G0780039",]$Name="ICL7b"

#Constant_Genes
#gene_info["PTET.51.1.G0130204",]$Name="ACTIN1"
#gene_info["PTET.51.1.G1020193",]$Name="EE PPase"
#gene_info["PTET.51.1.G1240023",]$Name="ST PPase"
#gene_info["PTET.51.1.G1270115",]$Name="ST Kinase"
#gene_info["PTET.51.1.G1070046",]$Name="Helicase"

res_dir=paste0(base_data_dir,"/bam/")

spaces=c(0.2)

data=data.frame()
for(p in 1:length(rna_prefixes)) {
  prefix=rna_prefixes[p]
  label=rna_labels[p]
  # construct the file path
  file_path <- paste0(res_dir, rna_prefixes[p], ".min36bp.HISAT2.mac51.unique.bam_GENES_MIN_QUAL_10.multicov.tab")
  
  # check that the file exists
  if (!file.exists(file_path)) {
    print(paste("File not found:", file_path))
    next
  }
  
  # check that the file is not empty
  if (file.size(file_path) == 0) {
    print(paste("File is empty:", file_path))
    next
  }
  
  # check that the file is a plain text file
  if (!is_plain_text_file(file_path)) {
    print(paste("File is not a plain text file:", file_path))
    next
  }
  
  # read the file into a data frame
  file=paste0(res_dir,prefix,".min36bp.HISAT2.mac51.unique.insert-feeding_filtered.bam_GENES_MIN_QUAL_10.multicov.tab")
  tab=read.table(file,h=F,stringsAsFactors = FALSE)
  tab <- tab %>%
    mutate(ID = str_extract(V9, "(?<=ID=)[^;]+"))
  rownames(tab)=tab$ID
  tab=tab[gene_length$ID,]
  tab=merge(tab,gene_length,by.x="ID",by.y="ID")
  tab$V10=as.numeric(tab$V10)
  tab$RPKM = tab$V10 / ( tab$LENGTH/1000 * nb_mapped_reads[rna_labels[p]]/ 1000000 )
  if(dim(data)[1]==0) {
    data= data.frame(ID=tab$ID,VALUE= tab$RPKM)
  } else {
    data=merge(data,data.frame(ID=tab$ID ,VALUE= tab$RPKM),by="ID")
  }
  colnames(data)[length(colnames(data))]=label
  
}

spaces=spaces[-length(spaces)]
rownames(data)=data$ID 
data=data[,-1]  


cnames=colnames(data)[grep("ICL7|UBA2|UBC9|E3SUMO1",colnames(data))]
rpkm_gene_counts=data[,cnames]

rpkm_gene_counts_annot <- merge(rpkm_gene_counts,gene_info,by="row.names")

write.table(rpkm_gene_counts_annot,paste0(base_img_dir,"2geneRPKMCountsTableAnnot.tsv"),sep="\t",quote=F,row.names=F)

pdf(paste0(base_img_dir,"2barplot_mRNA_level_",paste("UBA2","UBC9","E3SUMO1","ICL7a","ICL7b",sep="_"),".pdf"), width = 12,height=8)
par(mfrow=c(2,3),mar=c(8,4,3,1))
for(gene_name in c("UBA2","UBC9a","UBC9b","E3SUMO1","ICL7a","ICL7b"))  {
    print(paste(gene_name,rownames(gene_info[gene_info$Name==gene_name,])))
    barplot(as.matrix(rpkm_gene_counts[rownames(gene_info[gene_info$Name==gene_name,]),]),las=2, main=gene_name, ylab="mRNA level (RPKM)",col="black",space=c(rep(0.2,5),0.7,rep(0.2,4),0.7,rep(0.2,4), 0.7,rep(0.2,4)))
}
dev.off()

######EZL1 UP/DOWN + PKX
bazin_up_pkx_ids=read.delim(paste0(base_data_dir,"/Bazin_et_al_2023_Supp_Table_S6.txt"),sep="\t",h=T)$ID
frapporti_up_ids=read.delim(paste0(base_data_dir,"/Frapporti_et_al_SupData2_Up.tsv"),sep="\t",h=T)$ID
frapporti_down_ids=read.delim(paste0(base_data_dir,"/Frapporti_et_al_SupData2_Down.tsv"),sep="\t",h=T)$ID


diff_genes= list(Frapporti_UP=frapporti_up_ids,Frapporti_DOWN=frapporti_down_ids,PKX=bazin_up_pkx_ids)

hmlist=NULL
rna_lmax=14
for(lname in names(diff_genes)) {
    diffGeneNormCountsTable=data[diff_genes[[lname]],] 
    
    #rna_lmax=max(log2(diffGeneNormCountsTable+1))
    #print(max(log2(diffGeneNormCountsTable)+1))
    nb_colors=9
    rna_col_fun = colorRamp2(seq(0,rna_lmax,length.out=nb_colors), c(colorRampPalette(brewer.pal(9,"Greys"))(nb_colors)))
    
    hma=HeatmapAnnotation("Enrichment" = anno_boxplot(log2(diffGeneNormCountsTable+1), height = unit(1.5, "cm")
            ,gp = gpar(fill="white",col="black",cex=1.3)
            ,     box_width = 0.5, outline = FALSE),show_annotation_name=F)
    if(is.null(hmlist)) {
        hmlist=hma
    } else {
        hmlist=add_heatmap(hmlist, hma, direction = "vertical")
    }     
    
    hm<-Heatmap(log2(diffGeneNormCountsTable+1), show_column_dend = FALSE, show_row_dend = TRUE,border=FALSE,
                column_order = colnames(diffGeneNormCountsTable),
              
                name=lname,row_title =lname,na_col="black",
                show_row_names=F, row_names_side = "right", col =rna_col_fun,
                show_heatmap_legend =lname == names(diff_genes)[1],         
#~                 show_heatmap_legend =T,             
                heatmap_legend_param = list(at = seq(0,rna_lmax,1),labels = seq(0,rna_lmax,1))
                )     
    if(is.null(hmlist)) {
        hmlist=hm
    } else {
        hmlist=add_heatmap(hmlist, hm, direction = "vertical")
    }        

pdf(paste0(base_img_dir,"Heatmap_mRNA_RPKM_coverage_PKX_EZL1_greys.pdf"),width=5,height=10)
draw(hmlist)
dev.off()
    
}










