
generate_html_report <- function(base_dir){
  
  pdfs <- list.files(base_dir,
                     pattern="\\.pdf$",
                     recursive=TRUE,
                     full.names=TRUE)
  
  pdfs <- sort(pdfs)
  
  html <- c(
    '<!DOCTYPE html>',
    '<html>',
    '<head>',
    '<meta charset="UTF-8">',
    '<title>Small RNA analysis report</title>',
    '<style>',
    'body{font-family:Arial;margin:40px;background:#fafafa;}',
    'h1{border-bottom:3px solid #444;}',
    'h2{margin-top:50px;border-bottom:1px solid #ccc;}',
    '.figure{margin-bottom:50px;}',
    'embed{width:100%;height:700px;border:1px solid #ccc;}',
    'a{font-weight:bold;text-decoration:none;color:#004488;}',
    '</style>',
    '</head>',
    '<body>',
    '<h1>Small RNA analysis report</h1>',
    '<h3>Contents</h3>',
    '<ul>'
  )
  
  folders <- unique(dirname(gsub(base_dir,"",pdfs,fixed=TRUE)))
  
  for(folder in folders){
    html <- c(html,
              sprintf('<li><a href="#%s">%s</a></li>',
                      gsub("/","_",folder),
                      folder))
  }
  
  html <- c(html,"</ul>")
  
  for(folder in folders){
    
    html <- c(html,
              sprintf('<h2 id="%s">%s</h2>',
                      gsub("/","_",folder),
                      folder))
    
    files <- pdfs[dirname(gsub(base_dir,"",pdfs,fixed=TRUE))==folder]
    
    for(f in files){
      
      rel <- sub(paste0(base_dir,"/"),"",f)
      
      html <- c(html,
                '<div class="figure">',
                sprintf('<h3>%s</h3>',basename(f)),
                sprintf('<a href="%s" target="_blank">Open PDF</a><br><br>',rel),
                sprintf('<embed src="%s" type="application/pdf">',rel),
                '</div>'
      )
    }
  }
  
  html <- c(html,"</body></html>")
  
  writeLines(html,file.path(base_dir,"report.html"))
  
}

options(stringsAsFactors = FALSE)


library(RColorBrewer)
library(ComplexHeatmap)
library(circlize)

base_data_dir="/XXXXX"


source(paste0(base_data_dir,"/headers_sRNA.R"))

if(!exists("min_size")) { min_size=10 }
if(!exists("max_size")) { max_size=35 }

ref_mac_pref="pt51"
ref_mac_ies_pref="pt51_with_ies"
ref_mic_pref="mic2"


# normalization factor 
r_norm_factor=1e6
cplx_mic=98489268
cplx_mac=72102941
cplx_ies=3555120
cplx_pure_mic=cplx_mic-(cplx_mac+cplx_ies)

sizes=list(siRNA=c(23),scnRNA=c(25),iesRNA=c(26:29))
sizes_colors=brewer.pal(length(names(sizes)),"Set1")

colors=c("indianred","orange","darkgreen")


base_img_dir=paste0(base_data_dir,"/XXXXXX")
dir.create(base_img_dir,recursive = T,showWarnings = F)

#load data
################################################
result_dir=paste0(base_data_dir,"/XXXXX")
data=list()
for(exp in names(sRNA_config)) {
    prefixes=c(sRNA_config[[exp]][["prefixes"]])
    labels=c(sRNA_config[[exp]][["labels"]])

    for(p in 1:length(prefixes)) {
       prefix=prefixes[p]
       label = labels[p]
       file = paste(result_dir,"/",prefix,paste(ref_mac_pref,ref_mac_ies_pref,ref_mic_pref,sep="_"),".sRNA_genome_compartment_stats.tab",sep="")
       tab=read.table(file,h=T,sep="\t")
       tab=tab[tab$SIZE >= min_size & tab$SIZE<= max_size,]
       tab$UNMAPPED = tab$NB_READS - tab$MAPPED
       if(sum(tab$UNMAPPED<0) !=0) {
           print(paste("Warning unmapped ",file,paste0(tab$UNMAPPED[tab$UNMAPPED<0],collapse=" "),paste0(tab$SIZE[tab$UNMAPPED<0],collapse=" ")))
           tab$UNMAPPED[tab$UNMAPPED<0]=0
       }
       tab$NOT_UNIQUELY_MAPPED = tab$MAPPED - tab$UNIQUELY_MAPPED
       tab$NOT_TNG = tab$MAPPED - tab$TNG
       
       file = paste(result_dir,"/",prefix,ref_mac_pref,".sRNA_gene_annotation_stats.tab",sep="")
       tab=merge(tab,read.table(file,h=T,sep="\t")[,-2],by="SIZE",all.x=T)
       data[[prefix]]=tab
    }
}


# Raw counts
################################################

#raw counts for each sample 

for(exp in names(sRNA_config)) {
    

    img_dir=paste0(base_img_dir,"/raw_counts/")
    dir.create(img_dir,recursive = T,showWarnings = F)
    
        
    exp_img_dir=paste0(img_dir,"/",exp,"/")
    dir.create(exp_img_dir,recursive = T,showWarnings = F)

    prefixes=c(sRNA_config[[exp]][["prefixes"]])
    labels=c(sRNA_config[[exp]][["labels"]])
    nb_samples=length(prefixes)

    for(p in 1:length(prefixes)) {
        prefix=prefixes[p]
        label = labels[p]
        tab=data[[prefix]]        
        
        counts = data.frame(IES=(tab$IES), MIC= tab$MIC_limited, MAC=tab$MAC , UNMAPPED=tab$UNMAPPED)
        
        pdf(paste0(exp_img_dir,"raw_counts_",prefix,"pdf"))   
        barplot(t(counts), main=paste(label),xlab="small RNA length (nt)",ylab="raw counts", args.legend = list(x="topleft",bty="n"),
        legend=c("Mapped on IES","Mapped on OES","Mapped on MAC","Unmapped"), col=c("indianred","orange","darkgreen","grey"),names.arg=tab$SIZE,las=3,border="white")
        dev.off()    
    }
    
    

    # all the kinetics
    counts=data.frame() 
    for(sname in names(sizes)) {
        for(p in 1:length(prefixes)) {
            prefix=prefixes[p]
            label = labels[p]
            tab=data[[prefix]]
            
            tab=tab[which(is.element(tab$SIZE,sizes[[sname]])),]
            nb_mac=sum(tab$MAC+0)
            nb_ies=sum(tab$IES+0)
            nb_mic=sum(tab$MIC_limited+0)
            nb_unmapped=sum(tab$UNMAPPED+0)
           # nb_too_gc_rich=sum(c(tab$NB_READS-tab$NB_READs_GC)+0)
           # nb_mapped=nb_mac+nb_ies+nb_mic
            
            counts = rbind(counts, data.frame( MIC= nb_mic, IES=nb_ies , MAC=nb_mac, UNMAPPED= nb_unmapped))
            
        }
    }
    
    pdf(paste0(img_dir,"raw_counts_",exp,".pdf"),width=10)   
    par(mar=c(9.1, 4.1, 4.1, 4.1))
    bp<-barplot(t(counts[,c("IES","MIC","MAC","UNMAPPED")]), ylim=c(0,(round(max(apply(counts,1,sum))/100000,0)+1)*100000),main="",ylab="raw counts",args.legend = list(x="top",bty="n",ncol=2),
         legend=c("Mapped on IES","Mapped on OES","Mapped on MAC","Unmapped"),
         space=rep(c(0.9,0.1),c(1,length(prefixes)-1)),
         col=c("indianred","orange","darkgreen","grey"),names.arg=c(rep(labels,length(sizes))),las=3,border="white",cex.axis=1.0,cex.names=1.0,cex.lab=1.0,axes=F)
    axis(2,cex.axis=1.0,cex=1.0)
    axis(3,at=c(mean(bp[1:(1+nb_samples-1)]),mean(bp[(1+nb_samples):(1+nb_samples*2-1)]),mean(bp[(1+nb_samples*2):(1+nb_samples*3-1)])),labels=names(sizes),line=F,tick=F,cex.axis=1.0)
    dev.off()
    
    
    counts=data.frame() 
    for(p in 1:length(prefixes)) {
        prefix=prefixes[p]
        label = labels[p]
        tab=data[[prefix]]
        nbs=c()
        for(sname in names(sizes)) {
            tab_size=tab[which(is.element(tab$SIZE,sizes[[sname]])),]
            nbs=c(nbs,sum(tab_size$MAPPED))
        }
        counts = rbind(counts,nbs)
            
    }
    colnames(counts)=names(sizes)
    rownames(counts)=labels
    
    pdf(paste0(img_dir,"proportion_sRNA_",exp,".pdf"),width=10)   
    bp<-barplot(t(counts/rowSums(counts)),ylim=c(0,1.19),col=c("white","black","grey"),ylab="sRNA proportion",las=2)
    legend("top",legend=names(sizes),fill=c("white","black","grey"),horiz=T,bty="n")
    text(bp,1.02,paste0(round(rowSums(counts)/1e6,1),"M"))
    dev.off()
    
}


#counting raw counts of each sRNA categrory (siRNA, scnRNA, iesRNA) in each sample
counts=data.frame() 
spaces=c()
for(exp in names(sRNA_config)) {
    
    prefixes=c(sRNA_config[[exp]][["prefixes"]])
    labels=c(sRNA_config[[exp]][["labels"]])
    nb_samples=length(prefixes)
    spaces=c(spaces,rep(c(0.9,0.1),c(1,length(prefixes)-1)))
    
    for(p in 1:length(prefixes)) {
        prefix=prefixes[p]
        label = labels[p]
        tab=data[[prefix]]
        nbs=c()
        for(sname in names(sizes)) {
            tab_size=tab[which(is.element(tab$SIZE,sizes[[sname]])),]
            nbs=c(nbs,sum(tab_size$MAPPED))
        }
        counts = rbind(counts,nbs)
        rownames(counts)[nrow(counts)]=label   
    }
}
colnames(counts)=c("23nt","25nt","26-29nt")
    
    

img_dir=paste0(base_img_dir,"/raw_counts/")
dir.create(img_dir,recursive = T,showWarnings = F)
   

pdf(paste0(img_dir,"raw_counts.pdf"),width=15)   
par(mar=c(9.1, 4.1, 4.1, 1.1))
bp<-barplot(t(counts), ylim=c(0,(round(max(apply(counts,1,sum))/100000,0)+1)*100000),main="Raw counts",ylab="Raw counts",args.legend = list(x="top",bty="n",horiz=T),
         legend=colnames(counts),
         space=spaces,
         col=sizes_colors,names.arg=rownames(counts),las=3,border="white",cex.axis=1.0,cex.names=1.0,cex.lab=1.0)
dev.off()




# In proportions
################################################
for(exp in names(sRNA_config)) {

    img_dir=paste0(base_img_dir,"/proportion_mapped_reads/")
    dir.create(img_dir,recursive = T,showWarnings = F)
    
    exp_img_dir=paste0(img_dir,"/",exp,"/")
    dir.create(exp_img_dir,recursive = T,showWarnings = F)

    prefixes=c(sRNA_config[[exp]][["prefixes"]])
    labels=c(sRNA_config[[exp]][["labels"]])
    nb_samples=length(prefixes)

    for(p in 1:length(prefixes)) {
        prefix=prefixes[p]
        label = labels[p]
        tab=data[[prefix]]
        
        norm_factor = sum(tab$MAPPED)/r_norm_factor
        counts = data.frame(IES=(tab$IES)/norm_factor, MIC= tab$MIC_limited/norm_factor, MAC=tab$MAC/norm_factor )
        
        # In proportions
        proportions = data.frame(IES=cplx_ies/cplx_mic , MIC= cplx_pure_mic/cplx_mic, MAC=cplx_mac/cplx_mic )
        proportions = rbind(proportions,counts/rowSums(counts))

        pdf(paste0(exp_img_dir,"proportion_mapped_reads_",prefix,"pdf"))   
        barplot(t(proportions),ylim=c(0,1.19), main=paste(label),xlab="small RNA length (nt)", args.legend = list(x="topleft",bty="n",horiz=T,title="Mapped on :"),
        legend=c("IES","OES","MAC"), col=c("indianred","orange","darkgreen"),names.arg=c("G",tab$SIZE),las=3,border="white") 
        dev.off()
    }
    
    # all the kinetics
    counts=data.frame() 
    for(sname in names(sizes)) {
        for(p in 1:length(prefixes)) {
            prefix=prefixes[p]
            label = labels[p]
            tab=data[[prefix]]
            norm_factor = sum(tab$MAPPED)/r_norm_factor

            tab=tab[which(is.element(tab$SIZE,sizes[[sname]])),]
            nb_mac=sum(tab$MAC+0)
            nb_ies=sum(tab$IES+0)
            nb_mic=sum(tab$MIC_limited+0)
            nb_mapped=nb_mac+nb_ies+nb_mic
            counts = rbind(counts, data.frame( MIC= nb_mic/norm_factor, IES=nb_ies/norm_factor , MAC=nb_mac/norm_factor  ))
        }
    }    
    
    
    pdf(paste0(img_dir,"proportion_mapped_reads_",exp,".pdf"),width=10)   
    par(mar=c(9.1, 4.1, 4.1, 4.1))
    bp<-barplot(t(counts[,c("IES","MIC","MAC")]/rowSums(counts)), ylim=c(0,1.19),main="",ylab="Proportion",args.legend = list(x="top",bty="n",horiz=T),
         legend=c("Mapped on IES","Mapped on OES","Mapped on MAC"),
         space=rep(c(0.9,0.1),c(1,length(prefixes)-1)),
         col=c(colors),names.arg=c(rep(labels,length(sizes))),las=3,border="white",cex.axis=1.0,cex.names=1.0,cex.lab=1.0,axes=F)
    axis(2,cex.axis=1.0,cex=1.0)
    axis(3,at=c(mean(bp[1:(1+nb_samples-1)]),mean(bp[(1+nb_samples):(1+nb_samples*2-1)]),mean(bp[(1+nb_samples*2):(1+nb_samples*3-1)])),labels=names(sizes),line=F,tick=F,cex.axis=1.0)
    dev.off()

}

#
for(sname in names(sizes)) {
  img_dir=paste0(base_img_dir,"/proportion_mapped_reads/by_sizes/")
  dir.create(img_dir,recursive = T,showWarnings = F)
  
  counts = data.frame(IES=cplx_ies/cplx_mic , MIC= cplx_pure_mic/cplx_mic, MAC=cplx_mac/cplx_mic, row.names="G")
  spaces=c(0.9)
  for(exp in names(sRNA_config)) {
    
    prefixes=c(sRNA_config[[exp]][["prefixes"]])
    labels=c(sRNA_config[[exp]][["labels"]])
    nb_samples=length(prefixes)
    spaces=c(spaces,rep(c(0.9,0.1),c(1,length(prefixes)-1)))
    
    for(p in 1:length(prefixes)) {
      prefix=prefixes[p]
      label = labels[p]
      tab=data[[prefix]]
      norm_factor = sum(tab$MAPPED)/r_norm_factor

      tab=tab[which(is.element(tab$SIZE,sizes[[sname]])),]
      nb_mac=sum(tab$MAC+0)
      nb_ies=sum(tab$IES+0)
      nb_mic=sum(tab$MIC_limited+0)
      nb_mapped=nb_mac+nb_ies+nb_mic
      counts = rbind(counts, data.frame( MIC= nb_mic/norm_factor, IES=nb_ies/norm_factor , MAC=nb_mac/norm_factor  ))
      rownames(counts)[nrow(counts)]=label
    }
  }
  
  pdf(paste0(img_dir,"proportion_mapped_reads_",sname,".pdf"),width=15) 
  par(mar=c(9.1, 4.1, 4.1, 4.1))
  bp<-barplot(t(counts[,c("IES","MIC","MAC")]/rowSums(counts)), ylim=c(0,1.19),main=paste0(sname),ylab="Proportion",args.legend = list(x="top",bty="n",horiz=T),
              legend=c("Mapped on IES","Mapped on OES","Mapped on MAC"),
              space=spaces,
              col=c(colors),names.arg=rownames(counts),las=3,border="white",cex.axis=1.0,cex.names=1.0,cex.lab=1.0,axes=F)
  axis(2,cex.axis=1.0,cex=1.0)
  dev.off()
}
#

# Normalization by the number of sequenced reads
################################################

master_ymax=9e5



for(exp in names(sRNA_config)) {
    img_dir=paste0(base_img_dir,"/normalized_counts_using_sequenced_reads/")
    dir.create(img_dir,recursive = T,showWarnings = F)
    
    exp_img_dir=paste0(img_dir,"/",exp,"/")
    dir.create(exp_img_dir,recursive = T,showWarnings = F)

    prefixes=c(sRNA_config[[exp]][["prefixes"]])
    labels=c(sRNA_config[[exp]][["labels"]])
    nb_samples=length(prefixes)

    for(p in 1:length(prefixes)) {
        prefix=prefixes[p]
        label = labels[p]
        tab=data[[prefix]]        
        
        norm_factor = sum(tab$NB_READS)/r_norm_factor
        counts = data.frame(IES=(tab$IES)/norm_factor, MIC= tab$MIC_limited/norm_factor, MAC=tab$MAC/norm_factor , UNMAPPED=tab$UNMAPPED/norm_factor)
        ymax=ifelse(max(apply(counts,1,sum)) > 9e5,max(apply(counts,1,sum)),9e5)

        pdf(paste0(exp_img_dir,"normalized_counts_using_sequenced_reads_",prefix,"pdf"))   
        barplot(t(counts), main=paste(label),xlab="small RNA length (nt)",ylab="Normalized counts (by # sequenced reads)", args.legend = list(x="topleft",bty="n"),
        legend=c("Mapped on IES","Mapped on OES","Mapped on MAC","Unmapped"), col=c("indianred","orange","darkgreen","grey"),names.arg=tab$SIZE,las=3,border="white")
        dev.off()  
        
        if(max(apply(counts,1,sum)) > master_ymax) {
            print(paste("Max=",max(apply(counts,1,sum))))
        }
        
        pdf(paste0(exp_img_dir,"normalized_counts_using_sequenced_reads_",prefix,"_ymax_",master_ymax,".pdf"))   
        barplot(t(counts),ylim=c(0,master_ymax), main=paste(label),xlab="small RNA length (nt)",ylab="Normalized counts (by # sequenced reads)", args.legend = list(x="topleft",bty="n"),
        legend=c("Mapped on IES","Mapped on OES","Mapped on MAC","Unmapped"), col=c("indianred","orange","darkgreen","grey"),names.arg=tab$SIZE,las=3,border="white")
        dev.off()  
        
          
    }
    
    # all the kinetics


    counts=data.frame() 
    for(sname in names(sizes)) {
        for(p in 1:length(prefixes)) {
            prefix=prefixes[p]
            label = labels[p]
            tab=data[[prefix]]
            norm_factor = sum(tab$NB_READS)/r_norm_factor

            tab=tab[which(is.element(tab$SIZE,sizes[[sname]])),]
            nb_mac=sum(tab$MAC+0)
            nb_ies=sum(tab$IES+0)
            nb_mic=sum(tab$MIC_limited+0)
            nb_mapped=nb_mac+nb_ies+nb_mic
            unmapped=sum(tab$UNMAPPED+0)
            counts = rbind(counts, data.frame( MIC= nb_mic/norm_factor, IES=nb_ies/norm_factor , MAC=nb_mac/norm_factor ,UNMAPPED=unmapped/norm_factor ))
        }
    }
    
    pdf(paste0(img_dir,"normalized_counts_using_sequenced_reads_",exp,".pdf"),width=10)   
    par(mar=c(9.1, 4.1, 4.1, 4.1))
    bp<-barplot(t(counts[,c("IES","MIC","MAC","UNMAPPED")]), ylim=c(0,(round(max(apply(counts,1,sum))/100000,0)+1)*100000),main="",ylab="Normalized counts",args.legend = list(x="top",bty="n",horiz=T),
         legend=c("Mapped on IES","Mapped on OES","Mapped on MAC","Unmapped"),
         space=rep(c(0.9,0.1),c(1,length(prefixes)-1)),
         col=c(colors,"grey"),names.arg=c(rep(labels,length(sizes))),las=3,border="white",cex.axis=1.0,cex.names=1.0,cex.lab=1.0,axes=F)
    axis(2,cex.axis=1.0,cex=1.0)
    axis(3,at=c(mean(bp[1:(1+nb_samples-1)]),mean(bp[(1+nb_samples):(1+nb_samples*2-1)]),mean(bp[(1+nb_samples*2):(1+nb_samples*3-1)])),labels=names(sizes),line=F,tick=F,cex.axis=1.0)
    dev.off()
}



for(sname in names(sizes)) {
    img_dir=paste0(base_img_dir,"/normalized_counts_using_sequenced_reads/by_sizes/")
    dir.create(img_dir,recursive = T,showWarnings = F)
    
    counts=data.frame() 
    spaces=c()
    for(exp in names(sRNA_config)) {
    
    
        prefixes=c(sRNA_config[[exp]][["prefixes"]])
        labels=c(sRNA_config[[exp]][["labels"]])
        nb_samples=length(prefixes)
        spaces=c(spaces,rep(c(0.9,0.1),c(1,length(prefixes)-1)))
        for(p in 1:length(prefixes)) {
            prefix=prefixes[p]
            label = labels[p]
            tab=data[[prefix]]
            norm_factor = sum(tab$NB_READS)/r_norm_factor

            tab=tab[which(is.element(tab$SIZE,sizes[[sname]])),]
            nb_mac=sum(tab$MAC+0)
            nb_ies=sum(tab$IES+0)
            nb_mic=sum(tab$MIC_limited+0)
            nb_mapped=nb_mac+nb_ies+nb_mic
            unmapped=sum(tab$UNMAPPED+0)
            counts = rbind(counts, data.frame( MIC= nb_mic/norm_factor, IES=nb_ies/norm_factor , MAC=nb_mac/norm_factor ,UNMAPPED=unmapped/norm_factor ))
            rownames(counts)[nrow(counts)]=label
        }
    }
    
    pdf(paste0(img_dir,"normalized_counts_using_sequenced_reads_",sname,".pdf"),width=15)   
    par(mar=c(9.1, 4.1, 4.1, 4.1))
    bp<-barplot(t(counts[,c("IES","MIC","MAC","UNMAPPED")]), ylim=c(0,(round(max(apply(counts,1,sum))/100000,0)+1)*100000),main=paste0(sname),ylab="Normalized counts",args.legend = list(x="top",bty="n",horiz=T),
         legend=c("Mapped on IES","Mapped on OES","Mapped on MAC","Unmapped"),
         space=spaces,
         col=c(colors,"grey"),names.arg=rownames(counts),las=3,border="white",cex.axis=1.0,cex.names=1.0,cex.lab=1.0)
    dev.off()
}