library(dada2)
library(ggplot2)
library(Biostrings)
library(ShortRead)
library(Rcpp)
library(dada2)
library(ggplot2)
library(ShortRead)
library(Biostrings)
library(vegan)
library(ape)
library(dplyr)
library(phyloseq)

fastqs <- list.files(pattern=".fastq.gz$")
fastqs <- sort(fastqs)

fnFs <- fastqs[grepl("_READ1_filt.fastq.gz", fastqs)]
fnRs <- fastqs[grepl("_READ2_filt.fastq.gz", fastqs)]

sample.names <- gsub("_READ1_filt.fastq.gz","",fnFs)

derepFs <- derepFastq(fnFs,n = 1e+06, verbose=T)
derepRs <- derepFastq(fnRs,n = 1e+06, verbose=T)

errF <- learnErrors(fnFs, multithread=TRUE,MAX_CONSIST = 25)
errR <- learnErrors(fnRs, multithread=TRUE,MAX_CONSIST = 25)

dada_err.F<-plotErrors(errF, nominalQ=TRUE)
dada_err.R<-plotErrors(errR, nominalQ=TRUE)

dadaFs <- dada(derepFs,err=errF,multithread = T,pool = "pseudo",verbose = TRUE,MAX_CONSIST = 25)
dadaRs <- dada(derepRs,err=errR,multithread = T,pool = "pseudo",verbose = TRUE,MAX_CONSIST = 25)

mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, verbose=TRUE, minOverlap = 10,maxMismatch=0,justConcatenate=F)

seqtab <- makeSequenceTable(mergers)

saveRDS(seqtab,    file="/storage/brno2/home/janetjezkova/seqtab.rds")
saveRDS(dada_err.F,file="/storage/brno2/home/janetjezkova/dada_err_F.rds")
saveRDS(dada_err.R,file="/storage/brno2/home/janetjezkova/dada_err_R.rds")

seqtab <- readRDS("D:/SEQ/ANorexie/SEQ ABA 2024_2025_both seq/seqtab.rds")
unname(seqtab[1:10,1:10])

##CHIMERAS AND TAXONOMY
setwd("D:/SEQ/Anorexie/SEQ ABA 2024_2025_both seq/")

library(ShortRead)
library(dada2)
library(Biostrings)
#extraxt ASVs fasta from abundance matrix
FASTA<-DNAStringSet(colnames(seqtab))
names(FASTA)<-colnames(seqtab)
writeFasta(FASTA,"haplo.fasta")

# remove chimeras
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
# Identified 80877 bimeras out of 98853 input sequences.
sum(seqtab.nochim)/sum(seqtab)
# 0.8633618

# Taxonomy
# database availibility here: https://benjjneb.github.io/dada2/training.html

taxa <- assignTaxonomy(seqtab.nochim,
                       refFasta="D:/SEQ/Anorexie/SEQ ABA 2024_2025_both seq/silva_nr99_v138.2_toSpecies_trainset.fa.gz",
                       multithread=TRUE,minBoot = 80)
head(unname(taxa))

#OTU TABLE
seqtab<-otu_table(seqtab.nochim,taxa_are_rows = F)

#HAPLO
HAPLO<-readDNAStringSet("haplo.fasta")

#TAXO
TAXO<-tax_table(taxa)

PHYLOSEQ<-merge_phyloseq(seqtab,TAXO,HAPLO)
# sample_names(PHYLOSEQ)
PHYLOSEQ_dupl<-PHYLOSEQ
save(PHYLOSEQ_dupl,file = "D:/SEQ/Anorexie/SEQ ABA 2024_2025_both seq/PHYLOSEQ_dupl.R")

PHYLOSEQ_dupl
sample_names(PHYLOSEQ_dupl)
sort(sample_sums(PHYLOSEQ_dupl))

load("D:/SEQ/Anorexie/SEQ ABA 2024_2025_both seq/PHYLOSEQ_dupl.R")
PHYLOSEQ_dupl
library(phyloseq)

# adding metadata
PHYLOSEQ_dupl
sample_data(PHYLOSEQ_dupl)
setwd("D:/SEQ/Anorexie/SEQ ABA 2024_2025_both seq/")
list.files()
META<-read.delim("metadata_merger.txt")
META$ID
META$Sample
sample_names(PHYLOSEQ_dupl)
# Remove "S" at the beginning
sample_names(PHYLOSEQ_dupl) <- sub("^S", "", sample_names(PHYLOSEQ_dupl))

# Remove the trailing part "_READ1_filt.fastq.gz"
sample_names(PHYLOSEQ_dupl) <- sub("_READ1_filt.fastq.gz$", "", sample_names(PHYLOSEQ_dupl))
# Remove all "-" but keep "_"
sample_names(PHYLOSEQ_dupl) <- gsub("-", "", sample_names(PHYLOSEQ_dupl))

sample_names(PHYLOSEQ_dupl)%in%META$Sample
sample_names(PHYLOSEQ_dupl)[!sample_names(PHYLOSEQ_dupl) %in% META$Sample]
NEW_NAME<-META$Sample
sample_names(PHYLOSEQ_dupl)%in%NEW_NAME
sample_names(PHYLOSEQ_dupl)[!sample_names(PHYLOSEQ_dupl)%in%NEW_NAME]

# spojováni metadat s PHYLOSEQ
META<-sample_data(META)
# View(META)
sample_data(META)
sample_names(META)<-NEW_NAME
View(META)
PHYLOSEQ_dupl_META<-merge_phyloseq(PHYLOSEQ_dupl,META)
# sample_data(PHYLOSEQ_dupl_META)
# View(sample_data(PHYLOSEQ_dupl_META))
PHYLOSEQ_dupl
PHYLOSEQ_dupl_META
# save(PHYLOSEQ_dupl_META,file = "D:/SEQ/Anorexie/SEQ ABA 2024_2025_both seq/PHYLOSEQ_dupl_META.R")

##DUPLICATES MERGER
#This script merge technical duplicates (specifired in "NAMES" argument)
merge.duplicates<-function(PHYLOSEQ,NAMES){
  CATS<-as.character(data.frame(sample_data(PHYLOSEQ))[,NAMES])
  sample_data(PHYLOSEQ)$duplic.id<-CATS
  SAMDAT<-sample_data(PHYLOSEQ)
  SAMDAT.sub<-subset(SAMDAT,duplicated(CATS)==F)
  FASTA<-refseq(PHYLOSEQ)
  rownames(SAMDAT.sub)<-SAMDAT.sub$duplic.id
  PHYLOSEQ.merge<-merge_samples(PHYLOSEQ,"duplic.id")
  sample_data(PHYLOSEQ.merge)<-SAMDAT.sub
  PHYLOSEQ.merge<-merge_phyloseq(PHYLOSEQ.merge,FASTA)
  PHYLOSEQ.merge
}

sort(sample_sums(PHYLOSEQ_dupl_META))
PHYLOSEQ_dupl<-PHYLOSEQ_dupl_META
sample_names(PHYLOSEQ_dupl)
EXCLUDE<-c("Acut2a1_F_trus2R","Acut2a1_F_trus1R", "Ctrl4c4_F_trus1R", "Ctrl4c4_F_trus2R",
           "Acut2e2_F_trus1R","Acut2e2_F_trus2R","Acut1b2_F_trus2R","Acut1b2_F_trus1R")
PHYLOSEQ_dupl.sub<-prune_samples(!sample_names(PHYLOSEQ_dupl)%in%EXCLUDE,
                                 PHYLOSEQ_dupl)
# Pro Trus1/2
DUPL1<-prune_samples(regexpr("F_trus1R",sample_names(PHYLOSEQ_dupl.sub))>0,
                     PHYLOSEQ_dupl.sub)
DUPL2<-prune_samples(regexpr("F_trus2R",sample_names(PHYLOSEQ_dupl.sub))>0,
                     PHYLOSEQ_dupl.sub)

RICH1 <- estimate_richness(DUPL1, measures = c("Observed", "Shannon", "Simpson"))
RICH2 <- estimate_richness(DUPL2, measures = c("Observed", "Shannon", "Simpson"))

data.frame(sample_names(DUPL1),sample_names(DUPL2))
cor.test(RICH1$Shannon, RICH2$Shannon)
plot(RICH1$Shannon, RICH2$Shannon, main = "Scatter Plot", xlab = "Shannon in RICH1", ylab = "Shannon in RICH2")
text(RICH1$Shannon, RICH2$Shannon, labels = rownames(RICH1), pos = 1, cex = 0.8)

# Prokurts analysis of duplicates
DUPL1.prop<-transform_sample_counts(DUPL1,function(x) x/sum(x))
DUPL2.prop<-transform_sample_counts(DUPL2,function(x) x/sum(x))

library(vegan)
BC1<-vegdist(otu_table(DUPL1.prop))
BC2<-vegdist(otu_table(DUPL2.prop))

BC1.pc<-pcoa(BC1)$vectors
BC2.pc<-pcoa(BC2)$vectors

PR<-protest(BC1.pc,BC2.pc)
PR
# cor = 0.967, p = 0.001
plot(PR)

distances <- sqrt(rowSums((PR$X - PR$Yrot)^2))
sort(distances)

# Pro Trus3/4
DUPL1<-prune_samples(regexpr("F_trus3R",sample_names(PHYLOSEQ_dupl.sub))>0,
                     PHYLOSEQ_dupl.sub)
DUPL2<-prune_samples(regexpr("F_trus4R",sample_names(PHYLOSEQ_dupl.sub))>0,
                     PHYLOSEQ_dupl.sub)

RICH1 <- estimate_richness(DUPL1, measures = c("Observed", "Shannon", "Simpson"))
RICH2 <- estimate_richness(DUPL2, measures = c("Observed", "Shannon", "Simpson"))

data.frame(sample_names(DUPL1),sample_names(DUPL2))
cor.test(RICH1$Shannon, RICH2$Shannon)
plot(RICH1$Shannon, RICH2$Shannon, main = "Scatter Plot", xlab = "Shannon in RICH1", ylab = "Shannon in RICH2")
text(RICH1$Shannon, RICH2$Shannon, labels = rownames(RICH1), pos = 1, cex = 0.8)

# Prokurts analysis of duplicates
DUPL1.prop<-transform_sample_counts(DUPL1,function(x) x/sum(x))
DUPL2.prop<-transform_sample_counts(DUPL2,function(x) x/sum(x))

library(vegan)
BC1<-vegdist(otu_table(DUPL1.prop))
BC2<-vegdist(otu_table(DUPL2.prop))

BC1.pc<-pcoa(BC1)$vectors
BC2.pc<-pcoa(BC2)$vectors

PR<-protest(BC1.pc,BC2.pc)
PR
# cor = 0.9871, p = 0.001
plot(PR)

distances <- sqrt(rowSums((PR$X - PR$Yrot)^2))
sort(distances)


# merging
MERGED<-merge.duplicates(PHYLOSEQ = PHYLOSEQ_dupl,NAMES="ID")
MERGED

sum(otu_table(PHYLOSEQ_dupl))
sum(otu_table(MERGED))

PHYLOSEQ_dupl
MERGED
MERGED<-merge.duplicates(PHYLOSEQ = PHYLOSEQ_dupl,NAMES="ID")
MERGED

sum(otu_table(PHYLOSEQ_dupl))
sum(otu_table(MERGED))

# average sequencing depth
PHYLOSEQ_final<-MERGED
otu_table <- otu_table(PHYLOSEQ_final)
sample_sums <- rowSums(otu_table(otu_table))
mean(sample_sums)


# save(PHYLOSEQ_final,file = "D:/SEQ/Anorexie/SEQ ABA 2024_2025_both seq/PHYLOSEQ_final_both.R")
# Extract the OTU table from the phyloseq object
otu_table <- as(otu_table(PHYLOSEQ_final), "matrix")

# Calculate rarefaction curves
rarefaction_list <- rarecurve(otu_table, step = 100, sample = min(rowSums(otu_table)), se = TRUE)

sort(sample_sums(PHYLOSEQ_final))
PHYLOSEQ_dupl.sub
PHYLOSEQ_final
sort(sample_sums(PHYLOSEQ.final))
sort(sample_names(PHYLOSEQ.final))

#########################################
#Creating OTU table######################
#########################################
meta <- sample_data(PHYLOSEQ.final)
taxa <- tax_table(PHYLOSEQ.final)
otu <- otu_table(PHYLOSEQ.final)

PHYLOSEQ.final
dim(otu_table(PHYLOSEQ.final))
DAT<-data.frame(t(otu_table(PHYLOSEQ.final)),tax_table(PHYLOSEQ.final))
DAT$SEQ<-rownames(DAT)
# write.table(DAT,file = "D:/SEQ/Anorexie/SEQ ABA 2024_2025_both seq/ASV_table.txt",row.names = F,quote = F,sep="\t")
View(DAT)

PHYLOSEQ_dupl
PHYLOSEQ.final

# Přidat nová metadata
setwd("D:/SEQ/Anorexie/SEQ ABA 2024_2025_both seq/")
list.files()
NEW<-read.delim("metadata_both_1.txt")
old_meta <- as.data.frame(sample_data(PHYLOSEQ_final))
anyDuplicated(NEW$ID) 

NEW <- as.data.frame(NEW, stringsAsFactors = FALSE)
NEW$ID <- as.character(NEW$ID)
rownames(NEW) <- NEW$ID
NEW$ID <- NULL
NEW <- NEW[intersect(rownames(NEW), sample_names(PHYLOSEQ_final)), , drop = FALSE]
sd_new <- phyloseq::sample_data(NEW)
PHYLOSEQ_final <- phyloseq::merge_phyloseq(PHYLOSEQ_final, sd_new)
View(sample_data(PHYLOSEQ_final))
# save(PHYLOSEQ_final,file = "D:/SEQ/Anorexie/SEQ ABA 2024_2025_both seq/PHYLOSEQ_final_new_meta.R")

# LIŠÍ SE PRVNÍ ODBĚR MEZI OPAKOVÁNÍM? - NE
PHYLOSEQ_mysi<-PHYLOSEQ_final
sample_data(PHYLOSEQ_mysi)
subset_balbc_acut <- subset_samples(
  PHYLOSEQ_mysi, 
  (EXP == "acut" & (sampling == 1)))
View(sample_data(subset_balbc_acut))

PHYLOSEQ.final.prop_balbc_acut<-transform_sample_counts(subset_balbc_acut,function(x) x/sum(x))
SD_balbc_acut<-data.frame(sample_data(PHYLOSEQ.final.prop_balbc_acut))
BC<-vegdist(otu_table(PHYLOSEQ.final.prop_balbc_acut))
adonis2(BC~ABA,data=SD_balbc_acut)
library(cluster)
library(pairwiseAdonis)

PAIRWISE.TAB<-function(x){
  LIST<-list()
  for(i in 2:length(x)){
    act<-x[[i]]
    LIST[[i-1]]<-act[1,]
  }
  DF<-do.call("rbind",LIST)
  DF<-data.frame(Contrast=names(x)[2:length(x)],
                 DF)
  DF
}


pp<-pairwise.adonis2(BC~ABA,data=SD_balbc_acut)
pp<-PAIRWISE.TAB(pp)
pp2<-pp[,c(1,5,6,4)]
names(pp2)<-c("Contrast","F","p","R2")  
pp2

sample_data(PHYLOSEQ.final.prop_balbc_acut)$ABA <- as.factor(sample_data(PHYLOSEQ.final.prop_balbc_acut)$ABA)
ord_BC <- ordinate(PHYLOSEQ.final.prop_balbc_acut, method = "PCoA", distance = "bray")
plot_BC<-plot_ordination(PHYLOSEQ.final.prop_balbc_acut,ord_BC,color="ABA") + geom_point(size = 4, shape = 16) +
  stat_ellipse(aes(group = ABA, fill = ABA), geom = "polygon", alpha = 0.2, linetype = 1, size = 1.1)
plot_BC <- plot_BC + ggtitle("Bray-Curtis") +  labs(color = "group", fill = "group")
plot_BC



# LIŠÍ SE PRVNÍ ODBĚR MEZI EXPERIMENTY? - ANO
PHYLOSEQ_mysi<-PHYLOSEQ_final
sample_data(PHYLOSEQ_mysi)
subset_balbc_acut_all <- subset_samples(
  PHYLOSEQ_mysi, 
  (sampling == 1))
View(sample_data(subset_balbc_acut_all))

PHYLOSEQ.final.prop_balbc<-transform_sample_counts(subset_balbc_acut_all,function(x) x/sum(x))
SD_balbc<-data.frame(sample_data(PHYLOSEQ.final.prop_balbc))
BC<-vegdist(otu_table(PHYLOSEQ.final.prop_balbc))
adonis2(BC~EXP,data=SD_balbc)
library(cluster)
library(pairwiseAdonis)

PAIRWISE.TAB<-function(x){
  LIST<-list()
  for(i in 2:length(x)){
    act<-x[[i]]
    LIST[[i-1]]<-act[1,]
  }
  DF<-do.call("rbind",LIST)
  DF<-data.frame(Contrast=names(x)[2:length(x)],
                 DF)
  DF
}


pp<-pairwise.adonis2(BC~EXP,data=SD_balbc)
pp<-PAIRWISE.TAB(pp)
pp2<-pp[,c(1,5,6,4)]
names(pp2)<-c("Contrast","F","p","R2")  
pp2

sample_data(PHYLOSEQ.final.prop_balbc)$EXP <- as.factor(sample_data(PHYLOSEQ.final.prop_balbc)$EXP)
ord_BC <- ordinate(PHYLOSEQ.final.prop_balbc, method = "PCoA", distance = "bray")
plot_BC<-plot_ordination(PHYLOSEQ.final.prop_balbc,ord_BC,color="EXP") + geom_point(size = 4, shape = 16) +
  stat_ellipse(aes(group = EXP, fill = EXP), geom = "polygon", alpha = 0.2, linetype = 1, size = 1.1)
plot_BC <- plot_BC + ggtitle("Bray-Curtis") +  labs(color = "group", fill = "group")
plot_BC