library(phyloseq)
library(Rcpp)
library(dada2)
library(ggplot2)
library(ShortRead)
library(Biostrings)
library(vegan)
library(ape)
library(dplyr)
library(phyloseq)

# Beta diversita
set.seed(1234)
load("D:/SEQ/Anorexie/SEQ ABA 2024/Výsledky/PHYLOSEQ.final_new_meta.R")
PHYLOSEQ_mysi<-PHYLOSEQ.final_new_meta
load("D:/SEQ/Anorexie/SEQ AKUT_CHRON 2023/Výsledky AN FMT/final/novadada2/PHYLOSEQ.final.R")
PHYLOSEQ_FMT<-PHYLOSEQ.final
sample_names(PHYLOSEQ_FMT)

kontroly_FMT<-c("FMT_K5_DS89", "FMT_K11_LK96", "FMT_K12_KV97", "FMT_K13_JM90", "FMT_K19_LM95",
                "FMT_K1_RR79", "FMT_K10_MV95", "FMT_K21_AK94", "FMT_K25_VD91", "FMT_K30_KW96")

acute_FMT<-c("FMT_P45_AP02", "FMT_P49_TK02", "FMT_P51_AR03", "FMT_P54_AK02", "FMT_P61_VD98",
             "FMT_P8_AZ90", "FMT_P24_EN02", "FMT_P29_LB01", "FMT_P31_NM92", "FMT_P44_NM96")

chron_FMT<-c("FMT_P9_RS91", "FMT_P11_AH95", "FMT_P15_NM97", "FMT_P18_VS83", "FMT_P27_TS88",
             "FMT_P10_IL83", "FMT_P35_MM83", "FMT_P59_NCH92", "FMT_P60_IS88", "FMT_P63_LI83")


samples<-c("FMT_K5_DS89", "FMT_K11_LK96", "FMT_K12_KV97", "FMT_K13_JM90", "FMT_K19_LM95", 
           "FMT_P45_AP02", "FMT_P49_TK02", "FMT_P51_AR03", "FMT_P54_AK02", "FMT_P61_VD98",
           "FMT_P9_RS91", "FMT_P11_AH95", "FMT_P15_NM97", "FMT_P18_VS83", "FMT_P27_TS88",
           "FMT_K1_RR79", "FMT_K10_MV95", "FMT_K21_AK94", "FMT_K25_VD91", "FMT_K30_KW96",
           "FMT_P8_AZ90", "FMT_P24_EN02", "FMT_P29_LB01", "FMT_P31_NM92", "FMT_P44_NM96",
           "FMT_P10_IL83", "FMT_P35_MM83", "FMT_P59_NCH92", "FMT_P60_IS88", "FMT_P63_LI83")
PHYLOSEQ_FMT.sub<-prune_samples(sample_names(PHYLOSEQ_FMT)%in%samples,
                                PHYLOSEQ_FMT)
load("D:/SEQ/Anorexie/SEQ ABA 2024_2025_both seq/FMT/PHYLOSEQ_bothseq.R")
Beta_clanek
View(sample_data(Beta_clanek))
sample_data(Beta_clanek)$EXP

konzervy <- subset_samples(
  Beta_clanek, 
  (EXP == "konzervy"))

PHYLOSEQ_1<-merge_phyloseq(konzervy,PHYLOSEQ_FMT.sub)
View(sample_data(PHYLOSEQ_1))

# Create new column and select samples into groups
# CTRL
pattern_vector <- c("FMT_K5_DS89", "FMT_K11_LK96", "FMT_K12_KV97", "FMT_K13_JM90", "FMT_K19_LM95",
                    "FMT_K1_RR79", "FMT_K10_MV95", "FMT_K21_AK94", "FMT_K25_VD91", "FMT_K30_KW96")
sample_data(PHYLOSEQ_1)$EXP[sample_names(PHYLOSEQ_1) %in% pattern_vector] <- "CTRL_FMT"

# acut
pattern_vector <- c("FMT_P45_AP02", "FMT_P49_TK02", "FMT_P51_AR03", "FMT_P54_AK02", "FMT_P61_VD98",
                    "FMT_P8_AZ90", "FMT_P24_EN02", "FMT_P29_LB01", "FMT_P31_NM92", "FMT_P44_NM96")
sample_data(PHYLOSEQ_1)$EXP[sample_names(PHYLOSEQ_1) %in% pattern_vector] <- "ACUT_FMT"

# chron
pattern_vector <- c("FMT_P9_RS91", "FMT_P11_AH95", "FMT_P15_NM97", "FMT_P18_VS83", "FMT_P27_TS88",
                    "FMT_P10_IL83", "FMT_P35_MM83", "FMT_P59_NCH92", "FMT_P60_IS88", "FMT_P63_LI83")
sample_data(PHYLOSEQ_1)$EXP[sample_names(PHYLOSEQ_1) %in% pattern_vector] <- "CHRON_FMT"

# Change konzervy to konzervy by groups
sample_data(PHYLOSEQ_1)
sample_data(PHYLOSEQ_1)$EXP [sample_names(PHYLOSEQ_1) == "AcuteFMT"] <- "MIX_acuteAN"
sample_data(PHYLOSEQ_1)$EXP [sample_names(PHYLOSEQ_1) == "AcuteFMT1"] <- "MIX_acuteAN"
sample_data(PHYLOSEQ_1)$EXP [sample_names(PHYLOSEQ_1) == "CtrlFMT"] <- "MIX_ctrl"
sample_data(PHYLOSEQ_1)$EXP [sample_names(PHYLOSEQ_1) == "CtrlFMT1"] <- "MIX_ctrl"
sample_data(PHYLOSEQ_1)$EXP [sample_names(PHYLOSEQ_1) == "ChronFMT"] <- "MIX_SEAN"
sample_data(PHYLOSEQ_1)$EXP [sample_names(PHYLOSEQ_1) == "ChronFMT1"] <- "MIX_SEAN"


sample_data(PHYLOSEQ_1)$EXP [sample_data(PHYLOSEQ_1)$EXP == "ACUT_FMT"] <- "FMT_acuteAN"
sample_data(PHYLOSEQ_1)$EXP [sample_data(PHYLOSEQ_1)$EXP == "CHRON_FMT"] <- "FMT_SEAN"
sample_data(PHYLOSEQ_1)$EXP [sample_data(PHYLOSEQ_1)$EXP == "CTRL_FMT"] <- "FMT_ctrl"

# exlude konzervy glycerol
EXCLUDE<-c("kontrolaGly_F_trus3R")
PHYLOSEQ_dupl.sub<-prune_samples(!sample_names(PHYLOSEQ_1)%in%EXCLUDE,
                                 PHYLOSEQ_1)
PHYLOSEQ_1<-PHYLOSEQ_dupl.sub

# Betdiversity
PHYLOSEQ.final.prop<-transform_sample_counts(PHYLOSEQ_1,function(x) x/sum(x))

# BETA
BC<-vegdist(otu_table(PHYLOSEQ.final.prop))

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

library(ggpubr)
library(dplyr)

# Bray-curtis
ord_BC<-ordinate(PHYLOSEQ.final.prop,method = "PCoA", BC)
plot_BC<-plot_ordination(PHYLOSEQ.final.prop,ord_BC,color="EXP") + geom_point(size = 4, shape = 16) +
  stat_ellipse(aes(group = EXP, fill = EXP), geom = "polygon", alpha = 0.2, linetype = 1, size = 1.1)
plot_BC <- plot_BC + ggtitle("Bray-Curtis") +  labs(color = "group", fill = "group")
plot_BC

# # Show ID
# plot_BC <- plot_ordination(PHYLOSEQ.final.prop, ord_BC, color = "EXP") +
#   geom_point(size = 4, shape = 16) +
#   stat_ellipse(aes(group = EXP, fill = EXP),
#                geom = "polygon", alpha = 0.2, linetype = 1, size = 1.1) +
#   geom_text(aes(label = sample_names(PHYLOSEQ.final.prop)),
#             size = 3, vjust = -1, check_overlap = TRUE) +  # <- sample ID labels
#   ggtitle("Bray-Curtis") +
#   labs(color = "group", fill = "group")
# 
# plot_BC
# ggsave("Beta diverzita_Bray_curtis.png", plot = plot_BC, dpi = 300, width = 8, height = 8)
# Create a data frame with coordinates + sample metadata
ord_df <- data.frame(ord_BC$vectors[, 1:2])               # Axis.1, Axis.2 from ordination
ord_df$SampleID <- rownames(ord_df)
ord_df <- cbind(ord_df, sample_data(PHYLOSEQ.final.prop)[ord_df$SampleID, ])

# # Desired order for EXP groups
# exp_order <- c("FMT_ctrl", "MIX_ctrl", "FMT_acuteAN", "MIX_acuteAN", "FMT_SEAN", "MIX_SEAN")
# 
# # Shape group
# ord_df$ShapeGroup <- ifelse(ord_df$EXP %in% c("MIX_acuteAN", "MIX_ctrl", "MIX_SEAN"), "FMT_mix", "FMT")
# 
# # Define shape order
# shape_order <- c("FMT", "FMT_mix")
# 
# # Subset for ellipses (non-konzervy)
# ellipse_df <- ord_df[!ord_df$EXP %in% c("MIX_acuteAN", "MIX_ctrl", "MIX_SEAN"), ]
# 
# # Plot
# plot_BC <- ggplot(ord_df, aes(Axis.1, Axis.2)) +
#   stat_ellipse(data = ellipse_df, aes(group = EXP, fill = EXP, color = EXP),
#                geom = "polygon", alpha = 0.25, linetype = 1, size = 1.5) +
#   geom_point(aes(color = EXP, shape = ShapeGroup), size = 5) +
#   scale_color_manual(values = custom_colors, breaks = exp_order) +
#   scale_fill_manual(values = custom_colors, breaks = exp_order) +
#   scale_shape_manual(values = c("FMT" = 16, "FMT_mix" = 17), breaks = shape_order) +
#   guides(
#     fill = "none",  # remove fill legend
#     color = guide_legend(override.aes = list(shape = 16, size = 4)),  # unify point legend
#     shape = guide_legend(override.aes = list(size = 4))
#   ) +
#   labs(
#     color = "Group",
#     shape = "Sample Type"
#   ) +
#   ggtitle("Bray-Curtis") +
#   theme_minimal()
# 
# # Show the plot
# plot_BC <- plot_BC + theme(panel.grid.major = element_blank(),  # Remove major grid lines
#                            panel.grid.minor = element_blank(),
#                            panel.background = element_rect(fill = "white", colour = NA),
#                            plot.background = element_rect(fill = "white", colour = NA)) +
#   theme(axis.title.y = element_text(margin = margin(r = 20))) +
#   theme(axis.title = element_text(size = 14, face = "bold"), axis.text = element_text(size = 14),
#         axis.text.x = element_text (size = 14, face = "bold")) +
#   theme(legend.title = element_text (size = 12, face = "bold"), legend.text = element_text(size = 12)) +
#   theme(plot.title = element_text (size = 16, face = "bold"))
# plot_BC
# 
# 

# Define order of EXP groups
exp_order <- c("FMT_ctrl", "MIX_ctrl", "FMT_acuteAN", "MIX_acuteAN", "FMT_SEAN", "MIX_SEAN")
ord_df$EXP <- factor(ord_df$EXP, levels = exp_order)

# Assign shapes: MIX_* = triangle (17), FMT_* = circle (16)
custom_shapes <- ifelse(grepl("^MIX_", exp_order), 17, 16)
names(custom_shapes) <- exp_order

# Custom colors
custom_colors <- c(
  "FMT_ctrl" = "#74C476",
  "MIX_ctrl" = "#238B45",#FF7F00
  "FMT_acuteAN" = "#6BAED6",
  "MIX_acuteAN" = "#2171B5",
  "FMT_SEAN" = "#FF7F00",
  "MIX_SEAN" = "#E6550D"
)

# Subset for ellipses (exclude MIX_ groups)
ellipse_df <- ord_df[!grepl("^MIX_", ord_df$EXP), ]

# Plot
plot_BC <- ggplot(ord_df, aes(Axis.1, Axis.2)) +
  # Ellipses for FMT_* only
  stat_ellipse(
    data = ellipse_df,
    aes(group = EXP, fill = EXP, color = EXP),
    geom = "polygon", alpha = 0.3, linetype = 1, size = 1.2
  ) +
  geom_point(aes(color = EXP, shape = EXP), size = 5) +
  scale_color_manual(values = custom_colors, breaks = exp_order) +
  scale_fill_manual(values = custom_colors, breaks = exp_order) +
  scale_shape_manual(values = custom_shapes, breaks = exp_order) +
  guides(
    fill = "none",  # hide fill legend
    color = guide_legend(
      override.aes = list(shape = custom_shapes, size = 5)
    ),
    shape = "none"  # hide separate shape legend
  ) +
  labs(color = "Group") +  # unified legend title
  ggtitle("Bray-Curtis - FMT vs. FMT_mix") +
  theme_minimal() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    axis.title.y = element_text(margin = margin(r = 20)),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 14),
    axis.text.x = element_text(size = 14, face = "bold"),
    legend.title = element_blank(),
    legend.text = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 16, face = "bold")
  )

# Show plot
plot_BC

ggsave(plot_BC, file = "D:/SEQ/Anorexie/SEQ ABA 2024_2025_both seq/FMT/Clanek_beta_FMT_MIX_2.png", dpi = 300, height = 20, width = 20, units = "cm")


