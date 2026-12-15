library(ggplot2)
library(dplyr)

# 1. Configuration
base_res_dir="~/XXXX/"

# As written in the name of the file
sample_prefixes=c("A","B","C","...")
# As wanted written in the plot
sample_labels=c(c("A2","B2","C2","..."))

groups=read.table(paste0(base_res_dir,"IES_Groups.tsv"),sep="\t",h=T)
rownames(groups)=groups$ID
group_names=c("Very early","Early","Intermediate","Late"
              #,"None"
)
gcolors=c("#000000","#5E5E5E","#A9A9A9","#EBEBEB")


# 2. Setting the PGM sample of reference "All"
ies=read.table("~/XXXX/PGM/MIRET.tab",sep="\t",h=T,stringsAsFactors = FALSE)
rownames(ies)=ies$ID

ies=ies[which(is.element(ies$ID,groups[groups$GROUP_NAME!="None",]$ID)),]

tab=merge(ies, groups, by="ID")

tab$SIGNIFICANT = tab$SIGNIFICANT_LEFT | tab$SIGNIFICANT_RIGHT
tab$RETENTION_SCORE = rowMeans(tab[,c("RETENTION_SCORE_LEFT","RETENTION_SCORE_RIGHT")])
freq_all <- tab %>%
  group_by(`GROUP_NAME`) %>%
  summarise(Frequency = n()) %>%
  mutate(Type = "All")

freq_significant <- tab %>%
  filter(SIGNIFICANT == "TRUE") %>%
  group_by(`GROUP_NAME`) %>%
  summarise(Frequency = n()) %>%
  mutate(Type = "PGM")

desired_order <- c("Late", "Intermediate","Early","Very early")
freq_combined <- bind_rows(freq_all, freq_significant)

for(p in 1:length(sample_prefixes)) {
  prefix=sample_prefixes[p]
  base_parties_dir=paste0(base_res_dir,prefix)
  print(base_parties_dir)

ies=read.table(paste0(base_parties_dir,"/MIRET.tab"),sep="\t",h=T,stringsAsFactors = FALSE)
rownames(ies)=ies$ID
ies=ies[which(is.element(ies$ID,groups[groups$GROUP_NAME!="None",]$ID)),]
tab=merge(ies, groups, by="ID")
tab$SIGNIFICANT = tab$SIGNIFICANT_LEFT | tab$SIGNIFICANT_RIGHT
tab$RETENTION_SCORE = rowMeans(tab[,c("RETENTION_SCORE_LEFT","RETENTION_SCORE_RIGHT")])

#Frequency
freq_significant <- tab %>%
  filter(SIGNIFICANT == "TRUE") %>%
  group_by(`GROUP_NAME`) %>%
  summarise(Frequency = n()) %>%
  mutate(Type = prefix)

desired_order <- c("Late", "Intermediate","Early","Very early")
freq_combined <- bind_rows(freq_combined, freq_significant)
}

freq_combined$GROUP_NAME <- factor(freq_combined$GROUP_NAME, levels = desired_order)

# 3. Plot by frequency
ggplot(freq_combined, aes(x = Type, y = Frequency, fill = `GROUP_NAME`)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = gcolors) +
  labs(title = "Frequency of Group Names",
       x = "Type",
       y = "Frequency") +
  theme_minimal()


#Proportion

ies=read.table("~/XXXX/PGM/MIRET.tab",sep="\t",h=T,stringsAsFactors = FALSE)
rownames(ies)=ies$ID
ies=ies[which(is.element(ies$ID,groups[groups$GROUP_NAME!="None",]$ID)),]
tab=merge(ies, groups, by="ID")
tab$SIGNIFICANT = tab$SIGNIFICANT_LEFT | tab$SIGNIFICANT_RIGHT
tab$RETENTION_SCORE = rowMeans(tab[,c("RETENTION_SCORE_LEFT","RETENTION_SCORE_RIGHT")])

freq_all <- tab %>%
  group_by(GROUP_NAME) %>%
  summarise(Frequency = n()) %>%
  mutate(Type = "All")

total_all <- sum(freq_all$Frequency)

freq_all <- freq_all %>%
  mutate(Proportion = Frequency / total_all)

freq_significant <- tab %>%
  filter(SIGNIFICANT == "TRUE") %>%
  group_by(GROUP_NAME) %>%
  summarise(Frequency = n()) %>%
  mutate(Type = "PGM")

total_significant <- sum(freq_significant$Frequency)
freq_significant <- freq_significant %>%
  mutate(Proportion = Frequency / total_significant)
desired_order <- c("Late", "Intermediate","Early","Very early")
freq_combined <- bind_rows(freq_all, freq_significant)

for(p in 1:length(sample_prefixes)) {
  prefix=sample_prefixes[p]
  base_parties_dir=paste0(base_res_dir,prefix)
  print(base_parties_dir)
  
  ies=read.table(paste0(base_parties_dir,"/MIRET.tab"),sep="\t",h=T,stringsAsFactors = FALSE)
  rownames(ies)=ies$ID
  ies=ies[which(is.element(ies$ID,groups[groups$GROUP_NAME!="None",]$ID)),]
  tab=merge(ies, groups, by="ID")
  tab$SIGNIFICANT = tab$SIGNIFICANT_LEFT | tab$SIGNIFICANT_RIGHT
  tab$RETENTION_SCORE = rowMeans(tab[,c("RETENTION_SCORE_LEFT","RETENTION_SCORE_RIGHT")])
  
  freq_significant <- tab %>%
    filter(SIGNIFICANT == "TRUE") %>%
    group_by(GROUP_NAME) %>%
    summarise(Frequency = n()) %>%
    mutate(Type = prefix)
  
  total_significant <- sum(freq_significant$Frequency)
  freq_significant <- freq_significant %>%
    mutate(Proportion = Frequency / total_significant)
    desired_order <- c("Late", "Intermediate","Early","Very early")
    freq_combined <- bind_rows(freq_combined, freq_significant)
}

freq_combined$GROUP_NAME <- factor(freq_combined$GROUP_NAME, levels = desired_order)
type_order <- c("All", "A","B","C","...") 

freq_combined$Type <- factor(freq_combined$Type, levels = type_order)

# 4. Plot by proportions
pdf("~/XXXX.pdf",width=5,height=5)
ggplot(freq_combined, aes(x = Type, y = Proportion, fill = `GROUP_NAME`)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = gcolors) +
  labs(title = "Proportion of Group Names",
       x = "Type",
       y = "Proportion") +
  #scale_y_continuous(labels = scales::percent_format()) +
  theme_minimal()
dev.off()

