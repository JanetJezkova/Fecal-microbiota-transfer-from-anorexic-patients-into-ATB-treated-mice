library(phyloseq)
library(Rcpp)
library(dada2)
library(ggplot2)
library(ShortRead)
library(Biostrings)
library(vegan)
library(ape)
library(dplyr)
library(car)
library(multcomp)
library(gridExtra)

# Beta diversita
set.seed(1234)
load("D:/SEQ/Anorexie/SEQ ABA 2024_2025_both seq/PHYLOSEQ_final_new_meta.R")
View(sample_data(PHYLOSEQ_final))
PHYLOSEQ_final
sort(sample_sums(PHYLOSEQ_final))

# average sequencing depth
otu_table <- otu_table(PHYLOSEQ_final)
sample_sums <- rowSums(otu_table(otu_table))
mean(sample_sums)

# number of all reads
total_reads <- sum(sample_sums(PHYLOSEQ_final))
total_reads

table(sample_data(PHYLOSEQ_final)$EXP)
PHYLOSEQ_final.sub <- subset_samples(PHYLOSEQ_final, EXP != "konzervy")
table(sample_data(PHYLOSEQ_final.sub)$EXP)
# Convert to character
sample_data(PHYLOSEQ_final.sub)$EXP <- as.character(sample_data(PHYLOSEQ_final.sub)$EXP)

# Replace value
sample_data(PHYLOSEQ_final.sub)$EXP[sample_data(PHYLOSEQ_final.sub)$EXP == "acut"] <- "acuteAN"
sample_data(PHYLOSEQ_final.sub)$EXP [sample_data(PHYLOSEQ_final.sub)$EXP == "acut"] <- "acuteAN"
sample_data(PHYLOSEQ_final.sub)$EXP [sample_data(PHYLOSEQ_final.sub)$EXP == "chron"] <- "SEAN"
sample_data(PHYLOSEQ_final.sub)$EXP [sample_data(PHYLOSEQ_final.sub)$EXP == "ctrl"] <- "ctrl"
sample_data(PHYLOSEQ_final.sub)$EXP <- factor(sample_data(PHYLOSEQ_final.sub)$EXP)

######################################
############Alpha diversity###########
######################################
PHYLOSEQ.final.rare<-rarefy_even_depth(PHYLOSEQ_final.sub)
PHYLOSEQ.final.prop<-transform_sample_counts(PHYLOSEQ_final.sub,function(x) x/sum(x))
RICH<-estimate_richness(PHYLOSEQ.final.rare)
RICH<-data.frame(RICH,sample_data(PHYLOSEQ_final.sub))

RICH$sampling<-as.factor(RICH$sampling)
RICH$sampling
plot(RICH$sampling)

ggplot(RICH,aes(x=sampling,y=Shannon))+geom_boxplot(outlier.shape = NA)+geom_jitter()

ggplot(RICH,aes(x=sampling,y=Observed))+geom_boxplot(outlier.shape = NA)+geom_jitter()

#########################
#########Shannon#########
#########################
model<-lm(Shannon~sampling,data=RICH)
summary(model)
anova(model)
{qqnorm(resid(model))
  qqline(resid(model))}
hist(RICH$Shannon)

# MASS::boxcox(model)
# m0<-lm(Shannon~sampling,data=RICH)
# BC<-MASS::boxcox(m0,lambda = seq(-10, 10, 1/10))
# lamb<-BC$x[BC$y==max(BC$y)]
# if(lamb!=0){TEST.trans<-(RICH$Shannon^lamb-1)/lamb}
# if(lamb==0){TEST.trans<-log(RICH$Shannon)}
# hist(TEST.trans, main = "Shannon po normalizaci")

kruskal.test(Shannon~sampling,data=RICH)
pairwise.wilcox.test(RICH$Shannon, RICH$sampling, p.adjust.method = "BH")

######################
#######Observed#######
######################
kruskal.test(Observed~sampling,data=RICH)
pairwise.wilcox.test(RICH$Observed, RICH$sampling, p.adjust.method = "BH")

####################################
#######Graphs aplha diversity#######
####################################
setwd("D:/SEQ/Anorexie/SEQ ABA 2024_2025_both seq/")

table(RICH$EXP)
levels(RICH$sampling)[levels(RICH$sampling) == "1"] <- "sampling 1"
levels(RICH$sampling)[levels(RICH$sampling) == "2"] <- "sampling 2"
levels(RICH$sampling)[levels(RICH$sampling) == "3"] <- "sampling 3"
levels(RICH$sampling)[levels(RICH$sampling) == "4"] <- "sampling 4"

# Plot using ggplot
# Custom colors
custom_colors <- c(
  "acuteAN" = "#2171B5",
  "ctrl" = "#238B45",
  "SEAN" = "#E6550D"
)

plot1 <- ggplot(RICH, aes(x = sampling, y = Shannon)) +
  geom_boxplot(
    alpha = 0.3, outlier.shape = NA, size = 1.3) +
  geom_jitter(aes(color = EXP),
              width = 0.3, size = 2.7, shape = 16) +
  scale_color_manual(values = custom_colors) +
  theme(
    axis.title = element_text(size = 24, face = "bold"),
    axis.text = element_text(size = 16),
    legend.title = element_blank(),
    legend.text = element_text(size = 18),
    axis.text.x = element_text(size = 18, face = "bold", angle = 45, hjust = 1), # rotated
    legend.position = "right",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    axis.title.y = element_text(margin = margin(r = 20))
  ) +
  xlab(NULL)

plot1

# ggsave("Alpha diversity_sampling_color_by_EXP.png", plot = plot1, dpi = 300)

# Observed
plot2 <- ggplot(RICH, aes(x = sampling, y = Observed)) +
  geom_boxplot(
    alpha = 0.3, outlier.shape = NA, size = 1.3) +
  geom_jitter(aes(color = EXP),
              width = 0.3, size = 2.7, shape = 16) +
  scale_color_manual(values = custom_colors) +
  theme(
    axis.title = element_text(size = 24, face = "bold"),
    axis.text = element_text(size = 16),
    legend.title = element_blank(),
    legend.text = element_text(size = 18),
    axis.text.x = element_text(size = 18, face = "bold", angle = 45, hjust = 1), # rotated
    legend.position = "right",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    axis.title.y = element_text(margin = margin(r = 20))
  ) +
  xlab(NULL)

plot2

# ggsave("Alpha diversity_sampling_color_by_EXP_observed.png", plot = plot2, dpi = 300)

#############################
# RANDOM BARVY###############
#############################
plot3 <- ggplot(RICH, aes(x = sampling, y = Shannon)) +
  geom_boxplot(aes(fill = sampling),
               alpha = 0.3, outlier.shape = NA, size = 1.3) +
  geom_jitter(aes(color = sampling),
              width = 0.3, size = 2.7, shape = 16) +
  theme(
    axis.title.x = element_blank(),       # remove x-axis title
    axis.text.x = element_blank(),        # remove x-axis labels
    axis.ticks.x = element_blank(),       # remove x-axis ticks
    axis.title.y = element_text(size = 24, face = "bold", margin = margin(r = 20)),
    axis.text.y = element_text(size = 16),
    legend.title = element_blank(),
    legend.text = element_text(size = 18),
    legend.position = "right",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA)
  )

plot3

# ggsave("Alpha diversity_sampling_color_shannon.png", plot = plot3, dpi = 300, width = 18, height = 20, units = "cm")

# Observed
plot4 <- ggplot(RICH, aes(x = sampling, y = Observed)) +
  geom_boxplot(aes(fill = sampling),
               alpha = 0.3, outlier.shape = NA, size = 1.3) +
  geom_jitter(aes(color = sampling),
              width = 0.3, size = 2.7, shape = 16) +
  theme(
    axis.title.x = element_blank(),       # remove x-axis title
    axis.text.x = element_blank(),        # remove x-axis labels
    axis.ticks.x = element_blank(),       # remove x-axis ticks
    axis.title.y = element_text(size = 24, face = "bold", margin = margin(r = 20)),
    axis.text.y = element_text(size = 16),
    legend.title = element_blank(),
    legend.text = element_text(size = 18),
    legend.position = "right",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA)
  )

plot4
ggsave("Alpha diversity_sampling_color_observed.png", plot = plot4, dpi = 300, width = 18, height = 20, units = "cm")

#####################################
############Beta diversity###########
#####################################
BC<-vegdist(otu_table(PHYLOSEQ.final.prop))

ord_BC <- ordinate(PHYLOSEQ.final.prop, method = "PCoA", distance = BC)

# Use plot_ordination to get the ordination plot object with sample data
plot_data <- plot_ordination(PHYLOSEQ.final.prop, ord_BC, color = "sampling")

# Convert the plot_data to a data frame to extract coordinates and sample IDs
ordination_df <- plot_data$data

# Plot PCA with sample labels
plot_BC <- ggplot(ordination_df, aes(x = Axis.1, y = Axis.2, color = sampling)) +
  geom_point(size = 4, shape = 16) +
  stat_ellipse(aes(group = sampling, fill = sampling), geom = "polygon", alpha = 0.2, linetype = 1, size = 1.1) +
  ggtitle("Bray-Curtis") +
  theme_minimal()
plot_BC
ggsave("Beta_sampling_BC.png", plot = plot_BC, dpi = 300, width = 20, height = 20, units = "cm")

SD<-data.frame(sample_data(PHYLOSEQ.final.prop))
adonis2(BC~sampling,data=SD)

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

pp<-pairwise.adonis2(BC~sampling,data=SD)
pp<-PAIRWISE.TAB(pp)
pp2<-pp[,c(1,5,6,4)]
names(pp2)<-c("Contrast","F","p","R2")
pp2





######################################################################################################################################################
# SUBSET ON 3rsampling################################################################################################################################
######################################################################################################################################################
table(sample_data(PHYLOSEQ_final)$EXP)
PHYLOSEQ_final.sub <- subset_samples(PHYLOSEQ_final, EXP != "konzervy")
table(sample_data(PHYLOSEQ_final.sub)$EXP)
PHYLOSEQ_final.sub_3rd <- subset_samples(PHYLOSEQ_final.sub, sampling == "3")
table(sample_data(PHYLOSEQ_final.sub_3rd)$EXP)
View(sample_data(PHYLOSEQ_final.sub_3rd))

######################################
############Alpha diversity###########
######################################
PHYLOSEQ.final.rare<-rarefy_even_depth(PHYLOSEQ_final.sub_3rd)
PHYLOSEQ.final.prop<-transform_sample_counts(PHYLOSEQ_final.sub_3rd,function(x) x/sum(x))
RICH<-estimate_richness(PHYLOSEQ.final.rare)
RICH<-data.frame(RICH,sample_data(PHYLOSEQ_final.sub_3rd))

RICH$EXP<-as.factor(RICH$EXP)
RICH$EXP
plot(RICH$EXP)

RICH$EXP <- factor(RICH$EXP, levels = c("ctrl", "acuteAN", "SEAN"))

ggplot(RICH,aes(x=EXP,y=Shannon))+geom_boxplot(outlier.shape = NA)+geom_jitter()

ggplot(RICH,aes(x=EXP,y=Observed))+geom_boxplot(outlier.shape = NA)+geom_jitter()

#########################
#########Shannon#########
#########################
model<-lm(Shannon~EXP,data=RICH)
summary(model)
anova(model)
{qqnorm(resid(model))
  qqline(resid(model))}
hist(RICH$Shannon)

# MASS::boxcox(model)
# m0<-lm(Shannon~sampling,data=RICH)
# BC<-MASS::boxcox(m0,lambda = seq(-10, 10, 1/10))
# lamb<-BC$x[BC$y==max(BC$y)]
# if(lamb!=0){TEST.trans<-(RICH$Shannon^lamb-1)/lamb}
# if(lamb==0){TEST.trans<-log(RICH$Shannon)}
# hist(TEST.trans, main = "Shannon po normalizaci")

kruskal.test(Shannon~EXP,data=RICH)
pairwise.wilcox.test(RICH$Shannon, RICH$EXP, p.adjust.method = "BH")

######################
#######Observed#######
######################
kruskal.test(Observed~EXP,data=RICH)
pairwise.wilcox.test(RICH$Observed, RICH$EXP, p.adjust.method = "BH")

####################################
#######Graphs aplha diversity#######
####################################
setwd("D:/SEQ/Anorexie/SEQ ABA 2024_2025_both seq/")

# Plot using ggplot
# Custom colors
custom_colors <- c(
  "acuteAN" = "#2171B5",
  "ctrl" = "#238B45",
  "SEAN" = "#E6550D"
)

plot5 <- ggplot(RICH, aes(x = EXP, y = Shannon)) +
  geom_boxplot(aes(fill = EXP),
               alpha = 0.3, outlier.shape = NA, size = 1.3) +
  geom_jitter(aes(color = EXP),
              width = 0.3, size = 2.7, shape = 16) +
  scale_color_manual(values = custom_colors) +  # colors for points
  scale_fill_manual(values = custom_colors) +   # colors for boxplots
  theme(
    axis.title.x = element_blank(),       # remove x-axis title
    axis.text.x = element_blank(),        # remove x-axis labels
    axis.ticks.x = element_blank(),       # remove x-axis ticks
    axis.title.y = element_text(size = 24, face = "bold", margin = margin(r = 20)),
    axis.text.y = element_text(size = 16),
    legend.title = element_blank(),
    legend.text = element_text(size = 18),
    legend.position = "right",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA)
  )

plot5

# ggsave("Alpha diversity_3rdsampl_Shannon.png", plot = plot5, dpi = 300, width = 18, height = 20, units = "cm")

# Observed
plot6 <- ggplot(RICH, aes(x = EXP, y = Observed)) +
  geom_boxplot(aes(fill = EXP),
               alpha = 0.3, outlier.shape = NA, size = 1.3) +
  geom_jitter(aes(color = EXP),
              width = 0.3, size = 2.7, shape = 16) +
  scale_color_manual(values = custom_colors) +  # colors for points
  scale_fill_manual(values = custom_colors) +   # colors for boxplots
  theme(
    axis.title.x = element_blank(),       # remove x-axis title
    axis.text.x = element_blank(),        # remove x-axis labels
    axis.ticks.x = element_blank(),       # remove x-axis ticks
    axis.title.y = element_text(size = 24, face = "bold", margin = margin(r = 20)),
    axis.text.y = element_text(size = 16),
    legend.title = element_blank(),
    legend.text = element_text(size = 18),
    legend.position = "right",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA)
  )

plot6

# ggsave("Alpha diversity_3rdsampl_Observed.png", plot = plot6, dpi = 300, width = 18, height = 20, units = "cm")

#####################################
############Beta diversity###########
#####################################
BC<-vegdist(otu_table(PHYLOSEQ.final.prop))

ord_BC <- ordinate(PHYLOSEQ.final.prop, method = "PCoA", distance = BC)

# Use plot_ordination to get the ordination plot object with sample data
plot_data <- plot_ordination(PHYLOSEQ.final.prop, ord_BC, color = "EXP")

# Convert the plot_data to a data frame to extract coordinates and sample IDs
ordination_df <- plot_data$data


SD<-data.frame(sample_data(PHYLOSEQ.final.prop))
adonis2(BC~EXP,data=SD)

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

pp<-pairwise.adonis2(BC~EXP,data=SD)
pp<-PAIRWISE.TAB(pp)
pp2<-pp[,c(1,5,6,4)]
names(pp2)<-c("Contrast","F","p","R2")
pp2

ord_BC <- ordinate(PHYLOSEQ.final.prop, method = "PCoA", distance = "bray")
plot_BC <- plot_ordination(PHYLOSEQ.final.prop, ord_BC, color = "EXP") +
  geom_point(size = 4, shape = 16) +
  stat_ellipse(aes(group = EXP, fill = EXP), geom = "polygon", alpha = 0.3, linetype = 1, size = 1.8) +
  ggtitle("Bray-Curtis") +
  scale_color_manual(values = c("acuteAN" = "#2171B5", "SEAN" = "#E6550D", "ctrl" = "#238B45"), limits = c("ctrl", "acuteAN", "SEAN")) +
  scale_fill_manual(values = c("acuteAN" = "#2171B5", "SEAN" = "#E6550D", "ctrl" = "#238B45"), limits = c("ctrl", "acuteAN", "SEAN")) +
  labs(color = "group", fill = "group") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 14, face = "bold"),  # <- This line sets Axis1/Axis2 title size
    legend.title = element_blank(),
    legend.text = element_text(size = 14, face = "bold"),
    plot.title = element_blank()
  ) +
  theme(plot.title = element_blank())
plot_BC
# ggsave("Beta_3rdsampl_BC.png", plot = plot_BC, dpi = 300, width = 20, height = 20, units = "cm")
