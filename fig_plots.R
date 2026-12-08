library(reshape2)
library(dplyr)
library(ggplot2)
library(ggpubr)


###FIGURE 2B###
sig_file = "/lustre/scratch125/cellgen/behjati/to3/sig_gene_hotspot/COSMIC_v3.4_SBS_GRCh38.txt"
cosmic_sbs_sigs = read.table(sig_file, header = T, sep = "\t", stringsAsFactors = F)

cosmic_sbs_sigs.m = reshape2::melt(cosmic_sbs_sigs, id.vars = "Type")
cosmic_sbs_sigs.m$sub = substr(cosmic_sbs_sigs.m$Type, 3, 5)
cosmic_sbs_sigs.m$sub = factor(cosmic_sbs_sigs.m$sub, levels = unique(cosmic_sbs_sigs.m$sub))
cosmic_sbs_sigs.m$Type = factor(cosmic_sbs_sigs.m$Type, levels = cosmic_sbs_sigs$Type)

pdf('/lustre/scratch125/cellgen/behjati/to3/dicer1_case_report/cosmic_plots/sbs31_plot_20251218.pdf', height = 2.5,  width = 7.5, useDingbats = F)
ggplot(cosmic_sbs_sigs.m[cosmic_sbs_sigs.m$variable == "SBS31",]) + 
  geom_bar(mapping = aes(x = Type, y = value, fill = sub), position="dodge", stat = 'identity', col = NA, size = 0.3) + 
  facet_grid(. ~ sub, scales = 'free_x') +
  scale_fill_manual(values = c("dodgerblue","black","red","grey70","olivedrab3","plum2")) +
  ylab("Proportion of single base substitutions") + 
  xlab("Trinucleotide context") +
  guides(fill = FALSE) + 
  theme_pubr() +
  theme(strip.background = element_blank(), strip.text = element_text(face = 'bold'), axis.text.x = element_text(size = 5, angle = 90, vjust = 0.5), panel.spacing = unit(1, 'mm'), panel.border = element_rect(size = 0.3, fill = NA), legend.position = 'right') +
  coord_cartesian(ylim = c(0, 0.2), expand = F)
dev.off()

pdf('/lustre/scratch125/cellgen/behjati/to3/dicer1_case_report/cosmic_plots/sbs35_plot_20251218.pdf', height = 2.5,  width = 7.5, useDingbats = F)
ggplot(cosmic_sbs_sigs.m[cosmic_sbs_sigs.m$variable == "SBS35",]) + 
  geom_bar(mapping = aes(x = Type, y = value, fill = sub), position="dodge", stat = 'identity', col = NA, size = 0.3) + 
  facet_grid(. ~ sub, scales = 'free_x') +
  scale_fill_manual(values = c("dodgerblue","black","red","grey70","olivedrab3","plum2")) +
  ylab("Proportion of single base substitutions") + 
  xlab("Trinucleotide context") +
  guides(fill = FALSE) + 
  theme_pubr() +
  theme(strip.background = element_blank(), strip.text = element_text(face = 'bold'), axis.text.x = element_text(size = 5, angle = 90, vjust = 0.5), panel.spacing = unit(1, 'mm'), panel.border = element_rect(size = 0.3, fill = NA), legend.position = 'right') +
  coord_cartesian(ylim = c(0, 0.1), expand = F)
dev.off()


###FIGURE 3A###
data = read.table("/lustre/scratch125/cellgen/behjati/to3/dicer1_case_report/subclonal_decomposition/subs_clonality_20260812.txt", header = T, sep = "\t", stringsAsFactors = F)

sample = "CUH_S_0031_P2"
mtn = data[data$sample_id == sample,]

mtn[mtn$chr == "chr14" & mtn$to == 95091305,]$CCF #1.143204
mtn[mtn$chr == "chr17" & mtn$to == 7675237,]$CCF #0.3348074

pdf(paste0("/lustre/scratch125/cellgen/behjati/to3/dicer1_case_report/subclonal_decomposition/", sample, "_pyclone_clonality_ccf_plot_20260901.pdf"), width = 6, height = 4)
ggplot(mtn, mapping = aes(x = CCF, fill = clonality)) +
  geom_histogram(bins = 100) +
  scale_fill_manual(values = c("#E30613", "#BFBEBF")) +
  theme_pubr() +
  geom_vline(xintercept = c(mtn[mtn$chr == "chr17" & mtn$to == 7675237,]$CCF, mtn[mtn$chr == "chr14" & mtn$to == 95091305,]$CCF))
dev.off()


###FIGURE 3B###
samples_counts = read.table("/lustre/scratch125/cellgen/behjati/to3/dicer1_case_report/sigprofiler_clones_20260812/output/SBS96/Samples.txt", sep = "\t", stringsAsFactors = F, header = T)

samples_counts$MutationType == cosmic_sbs_sigs$Type #match

samples_counts.m = reshape2::melt(samples_counts, id.vars = "MutationType")
samples_counts.m$sub = substr(samples_counts.m$MutationType, 3, 5)
samples_counts.m$sub = factor(samples_counts.m$sub, levels = unique(samples_counts.m$sub))
samples_counts.m$MutationType = factor(samples_counts.m$MutationType, levels = samples_counts$MutationType)
samples_counts.m$variable = factor(samples_counts.m$variable, levels = c("CUH_S_0031_clonal", "CUH_S_0031_subclonal", "CUH_S_0031_P2_clonal", "CUH_S_0031_P2_subclonal"))

pdf('/lustre/scratch125/cellgen/behjati/to3/dicer1_case_report/cosmic_plots/sample_mutational_spectra_20260812.pdf', height = 10,  width = 7.5, useDingbats = F)
ggplot(samples_counts.m) + 
  geom_bar(mapping = aes(x = MutationType, y = value, fill = sub), position="dodge", stat = 'identity', col = NA, size = 0.3) + 
  facet_grid(variable ~ sub, scales = 'free_x') +
  scale_fill_manual(values = c("dodgerblue","black","red","grey70","olivedrab3","plum2")) +
  ylab("Number of substitutions") + 
  xlab("Trinucleotide context") +
  guides(fill = FALSE) + 
  theme_pubr() +
  theme(strip.background = element_blank(), strip.text = element_text(face = 'bold'), axis.text.x = element_text(size = 5, angle = 90, vjust = 0.5), panel.spacing = unit(1, 'mm'), panel.border = element_rect(size = 0.3, fill = NA), legend.position = 'right') +
  coord_cartesian(ylim = c(0, 175), expand = F)
dev.off()


###FIGURE 3C###
setwd("/lustre/scratch125/cellgen/behjati/to3/dicer1_case_report/sigprofiler_clones_20260812/output/SBS96/Suggested_Solution/COSMIC_SBS96_Decomposed_Solution/Activities")

activities = read.table("COSMIC_SBS96_Activities.txt", header = T, sep = "\t", stringsAsFactors = F)
activities[activities$Samples == "CUH_S_0031_clonal",]$Samples = "MPNST_clonal"
activities[activities$Samples == "CUH_S_0031_subclonal",]$Samples = "MPNST_subclonal"
activities[activities$Samples == "CUH_S_0031_P2_clonal",]$Samples = "Malignant_teratoid_clonal"
activities[activities$Samples == "CUH_S_0031_P2_subclonal",]$Samples = "Malignant_teratoid_subclonal"

rowSums(activities[,c(2:7)])

#activities.m = reshape2::melt(activities, id.vars = "Samples")
#activities.m$Samples = factor(activities.m$Samples, levels = c("MPNST_clonal", "MPNST_subclonal", "Malignant_teratoid_clonal", "Malignant_teratoid_subclonal"))

activities2 = cbind(activities$Samples,activities[,2:7]/rowSums(activities[,2:7]))
colnames(activities2)[1] = "Samples"

activities2.m = reshape2::melt(activities2, id.vars = "Samples")
activities2.m$Samples = factor(activities2.m$Samples, levels = c("MPNST_clonal", "MPNST_subclonal", "Malignant_teratoid_clonal", "Malignant_teratoid_subclonal"))

pdf('/lustre/scratch125/cellgen/behjati/to3/dicer1_case_report/cosmic_plots/sbs_activities_clonality_prop_plot_20260812.pdf', height = 5,  width = 5, useDingbats = F)
ggplot(activities2.m) + 
  geom_bar(mapping = aes(x = Samples, y = value, fill = variable), colour = "black", stat = "identity") + 
  theme_pubr() + 
  labs(y = "Proportion of substitutions") +
  #scale_fill_manual(values = c("dodgerblue","black","red","grey70","olivedrab3","plum2")) +
  scale_fill_manual(values = c("black","grey75","white","red","#B4041E","grey25"))
dev.off()