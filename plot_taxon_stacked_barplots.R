library(ggplot2)
library(reshape2)
library(ape)
library(phyloseq)
library(dplyr)
library(RColorBrewer)
library(tidyr)
#detach("package:plyr", unload=TRUE)  ## Use this if you get an error later where the df becomes a single row

setwd("~/Koonkie/Clark/results/merged_2022-09-14/")

load("phyloseq.RData")

set.seed(555)
client_ps = subset_taxa(client_ps, phylum != "Firmicutes")
ps_rarefied = rarefy_even_depth(client_ps, sample.size = min(sample_sums(client_ps)),rngseed = FALSE, replace = TRUE, trimOTUs = TRUE, verbose = TRUE)
#rarecurve(otu_table(ps_rarefied), step=50, cex=0.5)

ps_rarefied = filter_taxa(ps_rarefied, function(x) mean(x) > 0, TRUE)

# Subset ASV table and aggregate by taxa
ps.barplot = tax_glom(ps_rarefied, taxrank="family", NArm=FALSE)
taxa_names(ps.barplot) <- paste(tax_table(ps.barplot)[,5],"__(",rownames(tax_table(ps.barplot)), ")", sep="")

# Melt to add zero values to all phyla
ps.barplot_melt = melt(otu_table(ps.barplot))
colnames(ps.barplot_melt) = c("tax","sample.names","relabund")
ps.barplot_melt_sep = separate(ps.barplot_melt, "tax", c("taxon","otu"), "__")
ps.barplot_melt_sep_agg = aggregate(relabund ~ taxon + sample.names, ps.barplot_melt_sep, FUN=sum)
metadata = as.data.frame(as.matrix(sample_data(ps.barplot)))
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

ps.barplot_melt_sep_agg_meta = merge(ps.barplot_melt_sep_agg, metadata, by="sample.names")
#ps.barplot_melt_sep_agg_meta$Original.Well = gsub("_","",ps.barplot_melt_sep_agg_meta$Original.Well)

# Top taxa
top_taxa = aggregate(relabund ~ taxon, ps.barplot_melt_sep_agg_meta, FUN=sum)
top_taxa = top_taxa[order(-top_taxa$relabund),]
top_taxa = as.character(top_taxa$taxon[1:10])

ps.barplot_melt_subset = ps.barplot_melt_sep_agg_meta
ps.barplot_melt_subset$taxon = ifelse(ps.barplot_melt_subset$taxon %in% top_taxa, as.character(ps.barplot_melt_subset$taxon), "Other")
ps.barplot_melt_subset$taxon = ifelse(ps.barplot_melt_subset$taxon == "NA", "Other", as.character(ps.barplot_melt_subset$taxon))

ps.barplot_melt_subset = aggregate(relabund ~ sample.names + taxon + Site + Tide_Flow + Season, ps.barplot_melt_subset, FUN=sum)

plot_data = ps.barplot_melt_subset
plot_data = plot_data[!(plot_data$sample.names %in% c("WA5937", "WA5939", "WA5944", "WA5911")),]

plot_data = plot_data[order(-plot_data$relabund),]

plot_data = plot_data[order(plot_data$sample.names),]
plot_data$taxon = factor(plot_data$taxon, levels = c(top_taxa, "Other"))

bars_rel = ggplot(plot_data, aes(x=sample.names, y = relabund, fill = taxon)) +
  facet_grid(~ Site + Tide_Flow + Season, scales="free_x", space = "free") +
  #geom_point() +
  #geom_boxplot(aes(group = group), width = 0.6) +
  #stat_smooth(level = 0.8, method = "loess", formula = y ~ x, span = 2, aes(group = type)) +
  geom_bar(color = "black", stat = "identity", position="fill") +
  #geom_errorbar(aes(ymin=(avg*100)-(se*100), ymax=(avg*100)+(se*100)),width=0.2,position=position_dodge(.9)) +
  #geom_tile(color = "black") +
  #scale_fill_gradient(low = "white", high = "black", na.value="gray", name="% Abund.") +
  scale_fill_manual(values = c(brewer.pal(7, "Dark2"),"black","gray40","gray70","gray90")) +
  #scale_fill_manual(values = c(brewer.pal(8, "Dark2"))) +
  #scale_fill_manual(values = c("gray10","gray50","gray80")) +
  xlab("") +
  ylab("Relative abundance (%)") +
  theme_minimal() +
  #scale_y_discrete(limits=rev) +
  theme(axis.text.x = element_text(color="black", size = 8, angle = 90, hjust = 1, vjust = 0.5),
        axis.text.y = element_text(size=10,color="black"),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        strip.text.x = element_text(angle = 90))

bars_rel

# autosave
# pdf("./figures/stacked_bars_rel_subset.pdf", width = 10, height = 7)
# bars_rel
# dev.off() 


bars_abs = ggplot(plot_data, aes(x=sample.names, y = relabund, fill = taxon)) +
  facet_grid(~ Tide_Flow, scales="free_x", space = "free") +
  #geom_point() +
  #geom_boxplot(aes(group = group), width = 0.6) +
  #stat_smooth(level = 0.8, method = "loess", formula = y ~ x, span = 2, aes(group = type)) +
  geom_bar(color = "black", stat = "identity", position="stack") +
  #geom_errorbar(aes(ymin=(avg*100)-(se*100), ymax=(avg*100)+(se*100)),width=0.2,position=position_dodge(.9)) +
  #geom_tile(color = "black") +
  #scale_fill_gradient(low = "white", high = "black", na.value="gray", name="% Abund.") +
  scale_fill_manual(values = c(brewer.pal(7, "Dark2"),"black","gray40","gray70","gray90")) +
  #scale_fill_manual(values = c(brewer.pal(8, "Dark2"))) +
  #scale_fill_manual(values = c("gray10","gray50","gray80")) +
  xlab("") +
  ylab("Read counts") +
  theme_minimal() +
  #scale_y_discrete(limits=rev) +
  theme(axis.text.x = element_text(color="black", size = 10, angle = 90, hjust = 1, vjust = 0.5),
        axis.text.y = element_text(size=10,color="black"),
        panel.grid.minor = element_blank(),
        panel.background = element_blank())

bars_abs

# autosave
# pdf("./figures/stacked_bars_abs_subset.pdf", width = 10, height = 7)
# bars_abs
# dev.off() 