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

ps <- client_ps
# OTU table → TSV (taxa as rows)
otu <- as(otu_table(ps), "matrix")
if (!taxa_are_rows(ps)) otu <- t(otu)
otu_df <- data.frame(OTU = rownames(otu), otu, check.names = FALSE)
write.table(otu_df, "otu_table.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# sample_data → TSV
sd <- as(sample_data(ps), "data.frame")
sd_df <- data.frame(SampleID = rownames(sd), sd, check.names = FALSE)
write.table(sd_df, "sample_data.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# tax_table → TSV
tx <- as(tax_table(ps), "matrix")
tx_df <- data.frame(OTU = rownames(tx), tx, check.names = FALSE)
write.table(tx_df, "tax_table.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# refseq (DNAStringSet) → TSV
rs <- refseq(ps)
if (!is.null(rs)) {
  ref_df <- data.frame(
    OTU = names(rs),
    sequence = as.character(rs),   # <-- fix here
    check.names = FALSE
  )
  write.table(ref_df, "refseq.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
}

set.seed(555)
ps_rarefied = rarefy_even_depth(client_ps, sample.size = min(sample_sums(client_ps)),
                                 rngseed = FALSE, replace = TRUE, trimOTUs = TRUE, verbose = TRUE)

# First convert to relative abundance for filtering
ps_rel = transform_sample_counts(ps_rarefied, function(x) x / sum(x))

# Filter based on your criteria:
# 1) > 0.05% (0.0005) in at least 3 samples OR
# 2) >= 0.5% (0.005) in at least 1 sample
ps_filtered = filter_taxa(ps_rel, function(x) {
  sum(x > 0.0005) >= 3 | max(x) >= 0.005
}, TRUE)

# Now use the filtered version
ps.indic.subset = ps_filtered

taxa_names(ps.indic.subset) <- paste(tax_table(ps.indic.subset)[,2], "_", 
                                      tax_table(ps.indic.subset)[,5],"__", 
                                      rownames(tax_table(ps.indic.subset)), sep="")

# ========== ADD THIS CODE HERE ==========
# Export final subset tables
ps_final <- ps.indic.subset

# OTU table → TSV (taxa as rows)
otu_final <- as(otu_table(ps_final), "matrix")
if (!taxa_are_rows(ps_final)) otu_final <- t(otu_final)
otu_final_df <- data.frame(OTU = rownames(otu_final), otu_final, check.names = FALSE)
write.table(otu_final_df, "otu_table_final.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# sample_data → TSV
sd_final <- as(sample_data(ps_final), "data.frame")
sd_final_df <- data.frame(SampleID = rownames(sd_final), sd_final, check.names = FALSE)
write.table(sd_final_df, "sample_data_final.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# tax_table → TSV
tx_final <- as(tax_table(ps_final), "matrix")
tx_final_df <- data.frame(OTU = rownames(tx_final), tx_final, check.names = FALSE)
write.table(tx_final_df, "tax_table_final.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# refseq → TSV
rs_final <- refseq(ps_final)
if (!is.null(rs_final)) {
  ref_final_df <- data.frame(
    OTU = names(rs_final),
    sequence = as.character(rs_final),
    check.names = FALSE
  )
  write.table(ref_final_df, "refseq_final.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
}
# ========== END OF ADDED CODE ==========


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
meta_extended = meta_extended[!is.na(meta_extended$Acet_Deg),]
meta_extended = meta_extended[!grepl("t",meta_extended$Site),]
OTU.abund = comm[rownames(comm) %in% meta_extended$SampleID,]
sample_order = rownames(OTU.abund)
meta_extended = meta_extended[match(sample_order, meta_extended$SampleID),]
cor.kendall = cor(OTU.abund, meta_extended$Acet_Deg, method = "kendall")

# Run Kendall correlation + p-value for each OTU
results_list <- lapply(1:ncol(OTU.abund), function(i) {
  otu_name <- colnames(OTU.abund)[i]
  test <- cor.test(OTU.abund[, i], meta_extended$Acet_Deg, method = "kendall")
  data.frame(
    OTU = otu_name,
    Kendall_tau = unname(test$estimate),
    p_value = test$p.value
  )
})

# Combine into one data frame
results_df <- do.call(rbind, results_list)

# Write to TSV
write.table(results_df, "Acet_kendall_results_with_p.tsv", sep = "\t", row.names = FALSE, quote = FALSE)



plot_data = OTU.abund
plot_data$SampleID = rownames(plot_data)
plot_data = merge(plot_data, meta_extended, by = "SampleID")





corr_plot_1_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$Acet_Deg,plot_data$`Planctomycetota_Pirellulaceae__sq213;size=5418;`)) %>%
  `colnames<-`(c("Date", "Site","Acet_Deg", "RelAbund")) %>%
  pivot_longer(cols = c("Acet_Deg","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_1 = ggplot(corr_plot_1_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*1, name="Acet. degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Pirellulaceae sp.") +
  ylab("Relative Abundance")

pdf("Pirellulaceae_AcetDeg.pdf", width = 6, height = 4)
corr_plot_1
dev.off()

corr_plot_2_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$Acet_Deg,plot_data$`Proteobacteria_Rhodobacteraceae__sq61;size=24273;`)) %>%
  `colnames<-`(c("Date", "Site","Acet_Deg", "RelAbund")) %>%
  pivot_longer(cols = c("Acet_Deg","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_2= ggplot(corr_plot_2_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*1, name="Acet. degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Roseobacter denitrificans") + 
  ylab("Relative Abundance")

pdf("Roseobacter_denitrificans_AcetDeg.pdf", width = 6, height = 4)
corr_plot_2
dev.off()

corr_plot_3_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$Acet_Deg,plot_data$`Bacteroidota_Flavobacteriaceae__sq269;size=3786;`)) %>%
  `colnames<-`(c("Date", "Site","Acet_Deg", "RelAbund")) %>%
  pivot_longer(cols = c("Acet_Deg","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_3 = ggplot(corr_plot_3_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*1, name="Acet. degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Muricauda koreensis") +
  ylab("Relative Abundance")

pdf("Muricauda_koreensis_AcetDeg.pdf", width = 6, height = 4)
corr_plot_3
dev.off()

corr_plot_4_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$Acet_Deg,plot_data$`Bacteroidota_Flavobacteriaceae__sq70;size=21569;`)) %>%
  `colnames<-`(c("Date", "Site","Acet_Deg", "RelAbund")) %>%
  pivot_longer(cols = c("Acet_Deg","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_4 = ggplot(corr_plot_4_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*1, name="Acet. degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Winogradskyella flava") +
  ylab("Relative Abundance")

pdf("Winogradskyella_flava_AcetDeg.pdf", width = 6, height = 4)
corr_plot_4
dev.off()

corr_plot_5_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$Acet_Deg,plot_data$`Proteobacteria_Sphingomonadaceae__sq97;size=14766;`)) %>%
  `colnames<-`(c("Date", "Site","Acet_Deg", "RelAbund")) %>%
  pivot_longer(cols = c("Acet_Deg","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_5 = ggplot(corr_plot_5_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*1, name="Acet. degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Altererythrobacter rubellus") +
  ylab("Relative Abundance")

pdf("Altererythrobacter_rubellus_AcetDeg.pdf", width = 6, height = 4)
corr_plot_5
dev.off()

corr_plot_6_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$Acet_Deg*4,plot_data$`Actinobacteriota_NA__sq11;size=130438;`)) %>%
  `colnames<-`(c("Date", "Site","Acet_Deg", "RelAbund")) %>%
  pivot_longer(cols = c("Acet_Deg","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_6 = ggplot(corr_plot_6_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*4, name="Acet. degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Acidothermus cellulolyticus (PeM15)") +
  ylab("Relative Abundance")

pdf("Acidothermus_cellulolyticus_AcetDeg.pdf", width = 6, height = 4)
corr_plot_6
dev.off()




corr_plot_1_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$Acet_Prod_Meas,plot_data$`Planctomycetota_Pirellulaceae__sq213;size=5418;`)) %>%
  `colnames<-`(c("Date", "Site","Acet_Prod_Meas", "RelAbund")) %>%
  pivot_longer(cols = c("Acet_Prod_Meas","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_1 = ggplot(corr_plot_1_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*1, name="Acet. degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Pirellulaceae sp.") +
  ylab("Relative Abundance")

pdf("Pirellulaceae_Acet_Prod_Meas.pdf", width = 6, height = 4)
corr_plot_1
dev.off()

corr_plot_2_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$Acet_Prod_Meas,plot_data$`Proteobacteria_Rhodobacteraceae__sq61;size=24273;`)) %>%
  `colnames<-`(c("Date", "Site","Acet_Prod_Meas", "RelAbund")) %>%
  pivot_longer(cols = c("Acet_Prod_Meas","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_2= ggplot(corr_plot_2_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*1, name="Acet. degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Roseobacter denitrificans") + 
  ylab("Relative Abundance")

pdf("Roseobacter_denitrificans_Acet_Prod_Meas.pdf", width = 6, height = 4)
corr_plot_2
dev.off()

corr_plot_3_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$Acet_Prod_Meas,plot_data$`Bacteroidota_Flavobacteriaceae__sq269;size=3786;`)) %>%
  `colnames<-`(c("Date", "Site","Acet_Prod_Meas", "RelAbund")) %>%
  pivot_longer(cols = c("Acet_Prod_Meas","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_3 = ggplot(corr_plot_3_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*1, name="Acet. degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Muricauda koreensis") +
  ylab("Relative Abundance")

pdf("Muricauda_koreensis_Acet_Prod_Meas.pdf", width = 6, height = 4)
corr_plot_3
dev.off()

corr_plot_4_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$Acet_Prod_Meas,plot_data$`Bacteroidota_Flavobacteriaceae__sq70;size=21569;`)) %>%
  `colnames<-`(c("Date", "Site","Acet_Prod_Meas", "RelAbund")) %>%
  pivot_longer(cols = c("Acet_Prod_Meas","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_4 = ggplot(corr_plot_4_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*1, name="Acet. degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Winogradskyella flava") +
  ylab("Relative Abundance")

pdf("Winogradskyella_flava_Acet_Prod_Meas.pdf", width = 6, height = 4)
corr_plot_4
dev.off()

corr_plot_5_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$Acet_Prod_Meas,plot_data$`Proteobacteria_Sphingomonadaceae__sq97;size=14766;`)) %>%
  `colnames<-`(c("Date", "Site","Acet_Prod_Meas", "RelAbund")) %>%
  pivot_longer(cols = c("Acet_Prod_Meas","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_5 = ggplot(corr_plot_5_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*1, name="Acet. degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Altererythrobacter rubellus") +
  ylab("Relative Abundance")

pdf("Altererythrobacter_rubellus_Acet_Prod_Meas.pdf", width = 6, height = 4)
corr_plot_5
dev.off()

corr_plot_6_data = as.data.frame(cbind(plot_data$Date,plot_data$Site,plot_data$Acet_Prod_Meas*4,plot_data$`Actinobacteriota_NA__sq11;size=130438;`)) %>%
  `colnames<-`(c("Date", "Site","Acet_Prod_Meas", "RelAbund")) %>%
  pivot_longer(cols = c("Acet_Prod_Meas","RelAbund"), names_to = c("Measure")) %>%
  mutate(value = as.numeric(value)) %>%
  mutate(Group = paste(Site, Measure))
corr_plot_6 = ggplot(corr_plot_6_data, aes(x = as.Date(Date, format = c("%Y-%m-%d")), group = Group, color = Measure, fill = Measure, shape = Site)) +
  geom_point(aes(y = value), size = 2) +
  geom_line(aes(y = value)) + 
  scale_shape_manual(values = c(21,22,23)) +
  scale_color_manual(values = c("brown","darkblue")) +
  scale_fill_manual(values = c("brown","darkblue")) +
  guides(shape = guide_legend(override.aes = list(color = "black", fill = "black"))) +
  scale_y_continuous(name = "Relative Abundace",sec.axis = sec_axis(~.*4, name="Acet. degradation rate")) + 
  #scale_color_manual(values = brewer.pal(3, "Dark2")) +
  theme_minimal() +
  xlab("") +
  ggtitle("Acidothermus cellulolyticus (PeM15)") +
  ylab("Relative Abundance")

pdf("Acidothermus_cellulolyticus_Acet_Prod_Meas.pdf", width = 6, height = 4)
corr_plot_6
dev.off()


