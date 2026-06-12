library(ggplot2)
library(reshape2)
library(ape)
library(phyloseq)
library(dplyr)
library(RColorBrewer)
library(tidyr)

setwd("./results/")

# Load the final filtered tables
otu_final <- read.table("otu_table_final.tsv", header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
sample_final <- read.table("sample_data_final.tsv", header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
tax_final <- read.table("tax_table_final.tsv", header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)

# Check and fix column names for tax_table
colnames(tax_final) <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")

# Reconstruct phyloseq object from final tables
OTU_final <- otu_table(as.matrix(otu_final), taxa_are_rows = TRUE)
TAX_final <- tax_table(as.matrix(tax_final))
SAMPLE_final <- sample_data(sample_final)

ps_final <- phyloseq(OTU_final, TAX_final, SAMPLE_final)

# Aggregate by family
ps_heatmap = tax_glom(ps_final, taxrank="Family", NArm=FALSE)

# Get the taxa names which are already in "Phylum_Family__ASV" format
# But tax_glom resets them, so we need to rename again
taxa_names(ps_heatmap) <- paste(tax_table(ps_heatmap)[,2], "_", 
                                 tax_table(ps_heatmap)[,5], "__",
                                 rownames(tax_table(ps_heatmap)), sep="")

# Melt to add zero values to all taxa
ps_heatmap_melt = melt(otu_table(ps_heatmap))
colnames(ps_heatmap_melt) = c("tax","sample.names","relabund")

# Parse taxa names (format: "Phylum_Family__ASV")
ps_heatmap_melt_sep = separate(ps_heatmap_melt, "tax", c("taxon","otu"), "__")
ps_heatmap_melt_sep_agg = aggregate(relabund ~ taxon + sample.names, ps_heatmap_melt_sep, FUN=sum)

# Get metadata
metadata = as.data.frame(as.matrix(sample_data(ps_final)))
metadata$sample.names = rownames(metadata)
metadata[is.na(metadata)] <- "NM"
metadata$Tide_Flow = gsub(" ","",metadata$Tide_Flow)
metadata$Tide_Flow = gsub("fllod","flood",metadata$Tide_Flow)

ps_heatmap_melt_sep_agg_meta = merge(ps_heatmap_melt_sep_agg, metadata, by="sample.names")

# Top taxa
top_taxa = aggregate(relabund ~ taxon, ps_heatmap_melt_sep_agg_meta, FUN=sum)
top_taxa = top_taxa[order(-top_taxa$relabund),]
top_taxa = as.character(top_taxa$taxon[1:40])

ps_heatmap_melt_subset = ps_heatmap_melt_sep_agg_meta
ps_heatmap_melt_subset$taxon = ifelse(ps_heatmap_melt_subset$taxon %in% top_taxa, as.character(ps_heatmap_melt_subset$taxon), "Other")
ps_heatmap_melt_subset$taxon = ifelse(ps_heatmap_melt_subset$taxon == "NA_NA", "Other", as.character(ps_heatmap_melt_subset$taxon))
ps_heatmap_melt_subset$sample.names = paste(ps_heatmap_melt_subset$sample.names, " (",ps_heatmap_melt_subset$Sample_Num,")",sep="")
ps_heatmap_melt_subset = ps_heatmap_melt_subset[!is.na(ps_heatmap_melt_subset$Date),]

# Add season
ps_heatmap_melt_subset$Season = ifelse(grepl("-12-|-01-|-02-",ps_heatmap_melt_subset$Date),"Winter","NA")
ps_heatmap_melt_subset$Season = ifelse(grepl("-03-|-04-|-05-",ps_heatmap_melt_subset$Date),"Spring",as.character(ps_heatmap_melt_subset$Season))
ps_heatmap_melt_subset$Season = ifelse(grepl("-06-|-07-|-08-",ps_heatmap_melt_subset$Date),"Summer",as.character(ps_heatmap_melt_subset$Season))
ps_heatmap_melt_subset$Season = ifelse(grepl("-09-|-10-|-11-",ps_heatmap_melt_subset$Date),"Fall",as.character(ps_heatmap_melt_subset$Season))

ps_heatmap_melt_subset_agg = aggregate(relabund ~ sample.names + taxon + Site + Date + Tide_Height + Tide_Flow + Season, ps_heatmap_melt_subset, FUN=sum)

plot_data = ps_heatmap_melt_subset_agg

# Calculate frequencies
plot_data_bubble = plot_data %>% 
  group_by(Site, Tide_Flow, Season ) %>% 
  mutate(freq = relabund / sum(relabund))

# Parse taxonomy (format is "Phylum_Family")
plot_data_bubble = separate(plot_data_bubble, "taxon", c("Tax1","Tax2"), "_", extra = "merge")
plot_data_bubble$taxon = paste(plot_data_bubble$Tax1, plot_data_bubble$Tax2, sep = "; ")
plot_data_bubble$taxon = ifelse(grepl("Other; |; Other",plot_data_bubble$taxon),"Other",as.character(plot_data_bubble$taxon))
plot_data_bubble$taxon = factor(plot_data_bubble$taxon, levels = c(top_taxa, "Other"))

# Filter out specific samples if needed
plot_data_bubble = plot_data_bubble[!(plot_data_bubble$sample.names %in% c("WA5937 (43)", "WA5939 (45)", "WA5944 (50)", "WA5911 (17)")),]

# Factor ordering
plot_data_bubble$Site = factor(plot_data_bubble$Site, levels = c("1","2","3"))
plot_data_bubble$Date = as.Date(plot_data_bubble$Date , format = "%Y-%m-%d")
plot_data_bubble$Tide_Flow = factor(plot_data_bubble$Tide_Flow, levels = c("flood","high","ebb","low","NM"))
plot_data_bubble$Season = factor(plot_data_bubble$Season, levels = c("Spring","Summer","Fall","Winter"))

# Bubble plot
bubble_plot <- ggplot(plot_data_bubble, aes(x= sample.names, y = taxon)) +
  facet_grid(Tax1 ~ Site + Season, scales="free", space = "free") +
  geom_point(aes(size=log10(freq*100+1), fill = Tide_Flow),shape=21,color="black") +
  theme(panel.grid.major=element_line(linetype=1,color="gray"),
        axis.text.x=element_text(size = 7, angle = 60, hjust = 1, vjust = 1),
        panel.background = element_blank(),
        strip.text.y = element_text(angle = 0, hjust = 0),
        strip.background = element_blank()) +
  ylab("") +
  xlab("") +
  scale_fill_manual(values= c("gray70",brewer.pal(8, "Dark2")), name="Tidal Flow") +
  scale_size(range = c(0.1,5), name = "Relative\nabundance")

bubble_plot

# Save
pdf("./figures/bubble_plot_final.pdf", width = 14, height = 10)
bubble_plot
dev.off() 

# Heatmap
heatmap = ggplot(plot_data_bubble, aes(x=sample.names, y=taxon, fill = sqrt(freq*100))) +
  facet_grid( ~ Site + Tide_Flow, scales="free_x", space = "free") +
  geom_tile(color = "gray", size = 0.25) +
  scale_fill_gradient(low = "white", high = "black", na.value="gray", name="Sqrt. % Abund.") +
  xlab("") +
  ylab("") +
  theme_minimal() +
  scale_y_discrete(limits=rev) +
  theme(axis.text.x = element_text(color="black", size = 10, angle = 60, hjust = 1, vjust = 1),
        axis.text.y = element_text(size=10,color="black"),
        panel.grid = element_blank(),
        panel.background = element_blank())

# Save
pdf("./figures/heatmap_rel_final.pdf", width = 40, height = 10)
heatmap
dev.off()