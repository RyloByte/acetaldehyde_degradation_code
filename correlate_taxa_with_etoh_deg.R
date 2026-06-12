library(ggplot2)
library(reshape2)
library(ape)
library(phyloseq)
library(dplyr)
library(RColorBrewer)
library(tidyr)
library(indicspecies)

setwd("/home/ryan/Projects/Koonkie/Clark/R-code/results/")

load("../phyloseq.RData")

set.seed(555)
ps_rarefied = rarefy_even_depth(client_ps, sample.size = min(sample_sums(client_ps)),rngseed = FALSE, replace = TRUE, trimOTUs = TRUE, verbose = TRUE)

ps_rarefied = filter_taxa(ps_rarefied, function(x) mean(x) > 2, TRUE)
ps.indic.subset = transform_sample_counts(ps_rarefied, function(x) x / sum(x) )

taxa_names(ps.indic.subset) <- paste(tax_table(ps.indic.subset)[,2], "_", tax_table(ps.indic.subset)[,5],"__", rownames(tax_table(ps.indic.subset)), sep="")

comm = as.data.frame(t(as(object = phyloseq::otu_table(ps.indic.subset), Class = "matrix")))
comm_melt = melt(as.matrix(comm))
colnames(comm_melt) = c("sample.names","taxa","relabund")
rate_meta = read.table("../rate_metadata.tsv", header = T, sep = "\t", quote = "", stringsAsFactors = F)
meta = as.data.frame(as.matrix(sample_data(ps_rarefied)))
meta$sample.names = rownames(meta)
meta[is.na(meta)] <- "NM"
meta$Tide_Flow = gsub(" ","",meta$Tide_Flow)
meta$Tide_Flow = gsub("fllo5d","flood",meta$Tide_Flow)
meta$Season = ifelse(grepl("-12-|-01-|-02-",meta$Date),"Winter","NA")
meta$Season = ifelse(grepl("-03-|-04-|-05-",meta$Date),"Spring",as.character(meta$Season))
meta$Season = ifelse(grepl("-06-|-07-|-08-",meta$Date),"Summer",as.character(meta$Season))
meta$Season = ifelse(grepl("-09-|-10-|-11-",meta$Date),"Fall",as.character(meta$Season))
meta$Sample_Num = gsub("x","", meta$Sample_Num)
meta$Sample_Num = as.integer(meta$Sample_Num)

meta_extended = merge(meta, rate_meta, by = "Sample_Num")

# Calculate correlation between ASVs and metadata
meta_extended = meta_extended[!is.na(meta_extended$EtOH_Deg),]
meta_extended = meta_extended[!grepl("t",meta_extended$Site),]
OTU.abund = comm[rownames(comm) %in% meta_extended$SampleID,]
sample_order = rownames(OTU.abund)
meta_extended = meta_extended[match(sample_order, meta_extended$SampleID),]
cor.kendall = cor(OTU.abund, meta_extended$EtOH_Deg, method = "kendall")

# Run Kendall correlation + p-value for each OTU
results_list <- lapply(1:ncol(OTU.abund), function(i) {
  otu_name <- colnames(OTU.abund)[i]
  test <- cor.test(OTU.abund[, i], meta_extended$EtOH_Deg, method = "kendall")
  data.frame(
    OTU = otu_name,
    Kendall_tau = unname(test$estimate),
    p_value = test$p.value
  )
})

# Combine into one data frame
results_df <- do.call(rbind, results_list)

# Write to TSV
write.table(results_df, "EtOH_kendall_results_with_p.tsv", sep = "\t", row.names = FALSE, quote = FALSE)



plot_data = OTU.abund
plot_data$SampleID = rownames(plot_data)
plot_data = merge(plot_data, meta_extended, by = "SampleID")

corr_plot_1_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$EtOH_Deg,plot_data$`Proteobacteria_Rhodobacteraceae__sq61;size=24273;`)) %>%
  `colnames<-`(c("Date", "Site","EtOH_Deg", "RelAbund")) %>%
  pivot_longer(cols = c("EtOH_Deg","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_1 = ggplot(corr_plot_1_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*1, name="EtOH degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Roseobacter denitrificans") +
  ylab("Relative Abundance")

pdf("Roseobacter_denitrificans_EtOHDeg.pdf", width = 6, height = 4)
corr_plot_1
dev.off()

corr_plot_2_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$EtOH_Deg,plot_data$`Proteobacteria_Halieaceae__sq68;size=22230;`)) %>%
  `colnames<-`(c("Date", "Site","EtOH_Deg", "RelAbund")) %>%
  pivot_longer(cols = c("EtOH_Deg","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_2= ggplot(corr_plot_2_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*1, name="EtOH degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Luminiphilus syltensis") + 
  ylab("Relative Abundance")

pdf("Luminiphilus_syltensis_EtOHDeg.pdf", width = 6, height = 4)
corr_plot_2
dev.off()


corr_plot_3_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$EtOH_Deg,plot_data$`Actinobacteriota_Microbacteriaceae__sq155;size=8150;`)) %>%
  `colnames<-`(c("Date", "Site","EtOH_Deg", "RelAbund")) %>%
  pivot_longer(cols = c("EtOH_Deg","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_3 = ggplot(corr_plot_3_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*1, name="EtOH degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Rhodoluna limnophila") +
  ylab("Relative Abundance")

pdf("Rhodoluna_limnophila_EtOHDeg.pdf", width = 6, height = 4)
corr_plot_3
dev.off()


corr_plot_4_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$EtOH_Deg,plot_data$`Bacteroidota_Flavobacteriaceae__sq156;size=8119;`)) %>%
  `colnames<-`(c("Date", "Site","EtOH_Deg", "RelAbund")) %>%
  pivot_longer(cols = c("EtOH_Deg","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_4 = ggplot(corr_plot_4_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*1, name="EtOH degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Robiginitalea sediminis") +
  ylab("Relative Abundance")

pdf("Robiginitalea_sediminis_EtOHDeg.pdf", width = 6, height = 4)
corr_plot_4
dev.off()



corr_plot_5_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$EtOH_Deg,plot_data$`Actinobacteriota_NA__sq11;size=130438;`)) %>%
  `colnames<-`(c("Date", "Site","EtOH_Deg", "RelAbund")) %>%
  pivot_longer(cols = c("EtOH_Deg","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_5 = ggplot(corr_plot_5_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*1, name="EtOH degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Acidothermus cellulolyticus (PeM15)") +
  ylab("Relative Abundance")

pdf("Acidothermus_cellulolyticus_EtOHDeg.pdf", width = 6, height = 4)
corr_plot_5
dev.off()

corr_plot_6_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$EtOH_Deg,plot_data$`Proteobacteria_Rhodobacteraceae__sq13;size=117723;`)) %>%
  `colnames<-`(c("Date", "Site","EtOH_Deg", "RelAbund")) %>%
  pivot_longer(cols = c("EtOH_Deg","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_6 = ggplot(corr_plot_6_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*1, name="EtOH degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Roseovarius/Rhodococcus sp.") +
  ylab("Relative Abundance")

pdf("Roseovarius_EtOHDeg.pdf", width = 6, height = 4)
corr_plot_6
dev.off()


