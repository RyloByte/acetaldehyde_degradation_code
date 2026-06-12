library(ggplot2)
library(reshape2)
library(vegan)
library(phyloseq)
library(dplyr)
library(RColorBrewer)
library(tidyr)
library(tibble)
library(ggdendro)
#detach("package:plyr", unload=TRUE)  ## Use this if you get an error later where the df becomes a single row

setwd("~/Koonkie/Clark/results/merged_2022-09-14/")

load("phyloseq.RData")

set.seed(555)
client_ps = subset_taxa(client_ps, phylum != "Firmicutes")
ps_rarefied = rarefy_even_depth(client_ps, sample.size = min(sample_sums(client_ps)),rngseed = FALSE, replace = TRUE, trimOTUs = TRUE, verbose = TRUE)
#rarecurve(otu_table(ps_rarefied), step=50, cex=0.5)

ps_rarefied_filtered = filter_taxa(ps_rarefied, function(x) mean(x) > 0, TRUE)

comm = as.data.frame(t(as(object = phyloseq::otu_table(ps_rarefied_filtered), Class = "matrix")))
comm$sample.names = rownames(comm)
comm = comm[!(comm$sample.names %in% c("WA5937", "WA5939", "WA5944", "WA5911")),]
metadata = as.data.frame(as.matrix(sample_data(ps_rarefied_filtered)))
metadata$sample.names = rownames(metadata)
metadata[is.na(metadata)] <- "NM"
metadata$Tide_Flow = gsub(" ","",metadata$Tide_Flow)
metadata$Tide_Flow = gsub("fllod","flood",metadata$Tide_Flow)
metadata$Tide_Flow = ifelse(metadata$Tide_Flow == "low", "ebb", metadata$Tide_Flow)
metadata$Tide_Flow = ifelse(metadata$Tide_Flow == "high", "flood", metadata$Tide_Flow)
metadata$Season = ifelse(grepl("-12-|-01-|-02-",metadata$Date),"Winter","NA")
metadata$Season = ifelse(grepl("-03-|-04-|-05-",metadata$Date),"Spring",as.character(metadata$Season))
metadata$Season = ifelse(grepl("-06-|-07-|-08-",metadata$Date),"Summer",as.character(metadata$Season))
metadata$Season = ifelse(grepl("-09-|-10-|-11-",metadata$Date),"Fall",as.character(metadata$Season))

combined_data = merge(metadata, comm, by = "sample.names")
rownames(combined_data) = combined_data$sample.names
data_df = combined_data[,9:ncol(combined_data)]
meta_df = combined_data[,1:8]
meta_df$Site = gsub("t","",meta_df$Site)

BC_dist = vegdist(data_df, method = "bray", na.rm = T)

comm_dgram = as.dendrogram(hclust(as.dist(BC_dist), method = "average"))
comm_dgram_data <- dendro_data(comm_dgram, type = "rectangle")

colnames(comm_dgram_data$labels)[3] = "SampleID"
comm_dgram_data$labels = merge(comm_dgram_data$labels, meta_df, by = "SampleID")
comm_dgram_data$labels$SampleID = paste(comm_dgram_data$labels$SampleID, " (", comm_dgram_data$labels$Sample_Num, ")", sep = "")

p <- ggplot(comm_dgram_data$segments) + 
  geom_segment(aes(x = x, y = y, xend = xend, yend = yend))+
  geom_text(data = comm_dgram_data$labels, aes(x, y, label = SampleID), hjust = 1.5, angle = 90, size = 3) +
  geom_point(data = comm_dgram_data$labels, size = 5, aes(x, y, shape = Tide_Flow,fill = Season)) +
  scale_shape_manual(values = c(21,22,23)) +
  scale_fill_manual(values = brewer.pal(4, "Dark2")) +
  geom_text(data = comm_dgram_data$labels, aes(x, y, label = Site), size = 2.5, fontface = "bold") +
  #scale_color_manual(values = c("white","gray","black")) +
  guides(fill = guide_legend(override.aes = list(color = "black", shape = 21))) +
  theme_minimal() +
  xlab("") + ylab("") +
  scale_y_continuous(expand = c(0.6,0)) +
  theme(axis.text.x =  element_blank())
p
