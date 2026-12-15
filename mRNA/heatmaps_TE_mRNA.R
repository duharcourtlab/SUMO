library(RColorBrewer)
library(ComplexHeatmap)
library(circlize)
library(rtracklayer)

options(stringsAsFactors = FALSE)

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


#dossier dans lequel on travaille (ou il y a le script, les headers, les data ...)
base_data_dir='/XXXXXXX'

#fichier seqlength des contigs du genome
seqlength=read.table(paste0(base_data_dir,"/ptetraurelia_51_EZL1_SmartDeNovo_v1.0.seqlength"),sep="\t")
colnames(seqlength)=c("SEQ_ID","SEQ_LENGTH")

#genome sur lequel on a mappé
ref_pref="ezl1Smartv1" #nom du genome dans le nom des data .log et .tab
#base_genome="ptetraurelia_ezl1Smartv1" 


##enlever les TEs qui ne sont pas dans le compartiment MIC
#charger compartiments
ref_pref="ptet_51_EZL1_ONT_SmartDeNovo_v1_0"
compartments<-import.gff(paste0(base_data_dir,"/MIC_genome_compartments_ptet_51_EZL1_ONT_SmartDeNovo_v1_0.gff3"))
compartments[is.na(compartments$sub_type),]$sub_type="unknown"
mic_regions=compartments[compartments$type=="micronuclear_sequence",]

#charger fichiers
all_te<-import.gff(paste0(base_data_dir, "/ptetraurelia_mic_51_TE_annotation_v1.1.ptet_51_EZL1_ONT_SmartDeNovo_v1_0.minLength200.no_ovlp_GENE_TandemRepeat_LowCplx.gff3"))
all_te=all_te[all_te$type=="match",]
te_mic=all_te[unique(queryHits(findOverlaps(all_te,mic_regions,ignore.strand=T,type="within"))),] # filtrer ceux qui sont unqiuement dans le compartiment MIC
te= as.data.frame(te_mic)
colnames(te)[colnames(te) == "seqnames"] <- "SEQ_ID"
te$copy_length <- as.numeric(te$copy_length)


#filtres sur les TEs

te[te$tpn_type=="Unknown",]$tpn_type="SOLO_ORF" #renommer les TEs annotés comme famille inconnue en SOLO_ORF
te=te[te$copy_length>500,] #filtre sur la longueur de l'élément
te=merge(te,seqlength,by="SEQ_ID",all.x=T) #ajouter une colonne indiquant la longueur du contig sur lequel se trouve le TE
te=te[te$SEQ_LENGTH>2000,] #filtre sur la taille du contig
rownames(te)=te$ID

tpn_types=c("LINE","TIR","SOLO_ORF","SINE")
te <- te[!is.na(te$tpn_type) & te$tpn_type %in% tpn_types, ]

base_img_dir=paste0(paste0(base_data_dir, "/images"))
#dir.create(base_img_dir,recursive=T,showWarnings=F)

mapping_base_dir=paste0(base_data_dir,"/TE_unique_mapper_multicov/")

rna_prefixes=c("A","B", "C", "...")
rna_labels=c("A","B", "C", "...")

##########################
# LOAD DATA
##########################


mapper="HISAT2"
nb_mapped_reads_rna=c()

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
  
  # Split log_text into a list of lines
  log_lines <- strsplit(log_text, "\n")[[1]]
  
  # Find the first line that contains 'MAPPED_READS='
  mapped_reads_line <- log_lines[grep('MAPPED_READS_UNIQUE_ezl1Smartv1=', log_lines)[1]]
  #Anciennement: MAPPED_READS_ezl1Smartv1 pour reads multi mapper
  #bis: MAPPED_READS_UNIQUE_ezl1Smartv1 pour unique mapper
  # Extract the number of mapped reads
  nb_mapped_read <- as.numeric(gsub('.*MAPPED_READS_UNIQUE_ezl1Smartv1=', '', mapped_reads_line))
  
  
  # Print the nb_mapped_read to the console
  print(paste("Number of mapped reads:", nb_mapped_read))
  
  nb_mapped_reads_rna=c(nb_mapped_reads_rna,nb_mapped_read)
  print(paste(prefix,log_file))
  print(paste("Mapped reads rna:", nb_mapped_reads_rna))
  nb_mapped_read=0
}




names(nb_mapped_reads_rna)=rna_labels
print(nb_mapped_reads_rna)

result_dir=paste0(base_data_dir, "/TE_unique_mapper_multicov")
data=data.frame()

for(p in 1:length(rna_prefixes)) {
  # construct the file path
  file_path <- paste0(result_dir, "/", rna_prefixes[p], ".min36bp.HISAT2.ezl1Smartv1.unique_TE_MIN_QUAL_10.multicov.reform.tab")
  #Anciennement: .min36bp.HISAT2.ezl1Smartv1.TE.multicov.reform.tab pour les reads multimapper
  #bis: .min36bp.HISAT2.ezl1Smartv1.unique_TE_MIN_QUAL_10.multicov.reform.tab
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
  tab <- read.table(file_path, sep = "\t", header = FALSE)
  
  #check that there is no element whose name is fused to "OtherTargets ..." and if so, remove it
  if (any(grepl("OtherTarget", tab$V1))) {
    print(paste("OtherTargets removed from name(s) of", tab[grepl("OtherTarget", tab$V1), ]))
  }
  tab$V1 <- gsub("OtherTargets.*", "", tab$V1)
  
  # set the row names
  rownames(tab) <- tab$V1
  
  # subset the data frame
  tab <- tab[te$ID, ]
  
  # merge the data frame with the TE annotation data
  tab <- merge(tab, te[, c("ID", "copy_length")], by.x = "V1", by.y = "ID")
  
  # calculate the RPKM values
  tab$RPKM <- tab$V2 / (tab$copy_length / 1000 * nb_mapped_reads_rna[rna_labels[p]] / 1e6)
  
  # merge the data frame with the previous data frames
  if (dim(data)[1] == 0) {
    data <- data.frame(ID = tab$V1, VALUE = tab$RPKM)
  } else {
    data <- merge(data, data.frame(ID = tab$V1, VALUE = tab$RPKM), by = "ID")
  }
  
  # set the column name for the current data frame
  colnames(data)[length(colnames(data))] <- rna_labels[p]
}


rownames(data)=data$ID 
data=data[,-1]  

rna_data = data
print(max(log2(rna_data+1)))
   
rna_lmax=12


nb_colors=7
rna_col_fun = colorRamp2(seq(0,rna_lmax,length.out=nb_colors), c(colorRampPalette(brewer.pal(9,"Greys"))(nb_colors)))



rna_config=list(
ALL=list(PREFIXES=rna_prefixes,LABELS=rna_labels)
)


# -END LOAD DATA
##########################


##########################
# GET NICE STATS
##########################


 for(te_type in tpn_types) {
   te_ids=te[te$tpn_type==te_type,]$ID
   print(paste(te_type," N=",length(te_ids)))
 }
 
 summary(rna_data)
 
 summary(rna_data[,colnames(rna_data)[grep(colnames(rna_data))]])
 
 stats=data.frame()
stats = rbind(stats,apply(rna_data[,colnames(rna_data)],2,function(x) { quantile(x)[4] } ))
 
 for(te_type in tpn_types) {
     te_ids=te[te$tpn_type==te_type,]$ID
 
     stats = rbind(stats,apply(rna_data[te_ids,colnames(rna_data)],2,function(x) { quantile(x)[4] } ))
 }
 colnames(stats)=colnames(rna_data)
 rownames(stats)=c("All",tpn_types)
 
 write.table(stats,"rpkm_for_25perc_of_TEcopies_grna.tsv",sep="\t",quote=F,row.names=T,col.names=T)
 
 
 #Donne le nombre de TE qui ont au moins 1 RPKM
 rpkm_cutoff=1
 stats=data.frame()
 stats = rbind(stats,apply(rna_data[,colnames(rna_data)],2,function(x) { round(sum(x>rpkm_cutoff)/length(x)*100,1) } ))
 
 for(te_type in tpn_types) {
     te_ids=te[te$tpn_type==te_type,]$ID
 
     stats = rbind(stats,apply(rna_data[te_ids,colnames(rna_data)],2,function(x) { round(sum(x>rpkm_cutoff)/length(x)*100,1) } ))
 }
 colnames(stats)=colnames(rna_data)
 rownames(stats)=c("All",tpn_types)
 
 write.table(stats,paste0("perc_of_TEcopies_sup_to_",rpkm_cutoff,"_RPKM_grna.tsv"),sep="\t",quote=F,row.names=T,col.names=T)
 
 
 write.table(rna_data,paste0("all_TE","_RPKM_grna_20261202_test.tsv"),sep="\t",quote=F,row.names=T,col.names=T)

##########################
# ORDERING RNAseq DATA
##########################


#

img_dir=paste0(base_img_dir,"/TEs-ordered_by_hclust/")
dir.create(img_dir,recursive=T,showWarnings=F)



for(cname in names(rna_config)){
    
    ordering=list()
    # rna
    prefixes=rna_config[[cname]][["PREFIXES"]]
    labels=rna_config[[cname]][["LABELS"]]
    
    hmlist=NULL
    hmlist=HeatmapAnnotation("Enrichment" = anno_boxplot(log2(rna_data[,labels]+1), height = unit(2, "cm")
                ,gp = gpar(fill="white",col="black",cex=0.5)
                ,     box_width = 0.5, outline = FALSE),show_annotation_name=F)
    
   for(te_type in tpn_types) {
      
     te_ids=te[te$tpn_type==te_type,]$ID
     #te_ids <- te_ids[te_ids %in% rownames(rna_data)]  
     
        rna_data_te=rna_data[te_ids,labels]
        #rna_data_te=rna_data_te[order(rna_data_te[,"PGM"],decreasing=T),]
        #rna_data_te[is.na(rna_data_te)] <- 0
        row_clustering <- hclust(dist(log2(rna_data_te + 1)))
        #col_clustering <- hclust(dist(t(log2(rna_data_te + 1))))
                
        hm<-Heatmap(log2(rna_data_te+1),  show_column_dend = FALSE, show_row_dend = TRUE, border=TRUE,
                    column_order = colnames(rna_data_te),row_order=rownames(rna_data_te),
                    row_title =paste0(te_type),
                    cluster_rows = row_clustering,
                    show_row_names=FALSE, row_names_side = "right",name=te_type, col =rna_col_fun,
                    show_heatmap_legend =te_type==tpn_types[1],                
                    heatmap_legend_param = list(at = seq(0,rna_lmax,1),labels = seq(0,rna_lmax,1))
        )
        draw(hm)       
        ordering[[te_type]]=te_ids[row_order(hm)] 
        if(is.null(hmlist)) {
            hmlist=hm
        } else {
            hmlist=add_heatmap(hmlist, hm, direction = "vertical")
        }
    }
    pdf(paste0(img_dir,"Heatmap_RNA.pdf"),width=6,height=8)
    draw(hmlist)
    dev.off()   
    
}


# -END ORDERING RNAseq DATA
##########################
#Compter le nombre de TE par tpn_type
library(dplyr)

te$tpn_type <- factor(te$tpn_type, levels = tpn_types)

te_count <- te %>%
  count(tpn_type)

te_count

