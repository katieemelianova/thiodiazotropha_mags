library(ape)
library(ggtree)
library(dplyr)
library(readr)
library(stringr)
library(tidytree)
library(tidyr)
library(ggplot2)
library(magrittr)
library(ComplexHeatmap)
library(stringr)

#################################
#       read in metadata        #
#################################

anvio_metadata <- read_tsv("anvio_metadata.txt") 

#################################################
#     read in tree and get smaller subtree      #
#################################################

gtdb_tree<-ape::read.tree("core-sequences.aln.fasta.treefile")
gtdb_tree <- drop.tip(gtdb_tree, "GCA_050119385_1_ASM5011938v1_genomic")
#gtdb_tree<-ape::read.tree("gtdbtk.bac120.user_msa.fasta.treefile")

#################################################
#         annotate taxonomy for tree            #
#################################################

# label genomes by which dataset and host they came from

gtdb_tree$tip.label <- gtdb_tree$tip.label %>% str_replace_all("\\.", "_") %>% str_replace_all("__", "_")

gtdb_tree$host <- left_join(data.frame(genome=gtdb_tree$tip.label), anvio_metadata) %>% pull(host)
gtdb_tree$host_species <- left_join(data.frame(genome=gtdb_tree$tip.label), anvio_metadata) %>% pull(host_species)
gtdb_tree$genome_name <- left_join(data.frame(genome=gtdb_tree$tip.label), anvio_metadata) %>% pull(genome_name) 
gtdb_tree$tip.label.view <- ifelse(startsWith(gtdb_tree$tip.label, "GCA"), paste0("GCA_", str_split_i(gtdb_tree$tip.label, "_", 2)), gtdb_tree$tip.label)


####################################################
#       root tree by most basal sedimenticola      #
####################################################

gtdb_tree <- root(gtdb_tree, "GCA_027068675_1_ASM2706867v1_genomic")


##########################
#       build tree       #
##########################
dd <- data.frame(taxa=gtdb_tree$tip.label,
                 host_species=gtdb_tree$host_species,
                 host=gtdb_tree$host ) %>%
  mutate(host=ifelse(gtdb_tree$tip.label == "GCA_027068675_1_ASM2706867v1_genomic", "Outgroup", host))

data.frame(tip=gtdb_tree$tip.label, hs=gtdb_tree$host_species)

p<-ggtree(gtdb_tree, size=2, colour="gray4", branch.length = "none")



p2 <- p %<+% dd + 
  geom_tippoint(aes(color=host_species), size=10, stroke=2) + 
  #geom_tiplab(size=5, offset = 0.003) +
  theme(legend.text = element_text(size=10),
        legend.title = element_blank(),
        plot.margin = margin(1,5,1,5, "cm")) +
  scale_colour_manual(values=c("#0A6CFF", "grey80", "#00D1B2", "chartreuse1", "purple", "slateblue4", "grey80", "pink",  "chartreuse1", "darkgreen", "olivedrab3")) + 
  guides(size = guide_legend(override.aes = list(size = 7))) #+ 
  #xlim(NA, 0.17)



gpa <- read_tsv("gene_clusters_long.txt")
result_annotated <- read_tsv("result_annotated.tsv")
interest <- result_annotated %>% filter(`fq*ep` < 0.01 & sensitivity > 75 & specificity > 75) %>% pull(Gene)


gpa_interest <- gpa %>% filter(Gene %in% interest) %>% tibble::column_to_rownames("Gene")




gene_df <- gpa_interest %>% t() %>% data.frame()
gene_df <- gene_df[colSums(gene_df) > 4]
gene_df %<>%  mutate_all(as.character)


# instead og gene cluster IDs have gene annotations
colnames(gene_df) <- data.frame(Gene=colnames(gene_df)) %>% left_join(result_annotated, by="Gene") %>% pull(COG24_FUNCTION)
gene_df <- gene_df[, !is.na(colnames(gene_df)), drop = FALSE]

# hierarchically cluster the matrix columsn so it plots more similar clusters together
colnames(gene_df) <- make.unique(colnames(gene_df), sep = "_")
col_dist <- dist(t(gene_df), method = "binary")
col_hc <- hclust(col_dist, method = "average")   # or "ward.D2", "complete"
gene_df <- gene_df[, col_hc$order, drop = FALSE]


colnames(gene_df) %<>% str_split_i("\\s*\\((PDB|PUBMED):", 1) %>% make.unique()

colnames(gene_df)[colnames(gene_df) == "ABC-type transport system involved in cytochrome bd biosynthesis, ATPase and permease components (CydD)"] <- "ABC-type transport system involved in cytochrome bd biosynthesis (CydD)"
colnames(gene_df)[colnames(gene_df) == "ABC-type transport system involved in cytochrome bd biosynthesis, fused ATPase and permease components (CydC)" ] <- "ABC-type transport system involved in cytochrome bd biosynthesis (CydC)" 
colnames(gene_df)[colnames(gene_df) == "DNA-binding transcriptional response regulator, NtrC family, contains REC, AAA-type ATPase, and a Fis-type DNA-binding domains (AtoC)"] <- "DNA-binding transcriptional response regulator, NtrC family (AtoC)"
colnames(gene_df)[colnames(gene_df) == "2-succinyl-6-hydroxy-2,4-cyclohexadiene-1-carboxylate synthase MenH/undecaprenyl monophosphate-sugar esterase UshA/YqjL (MenH)" ] <- "2-succinyl-6-hydroxy-2,4-cyclohexadiene-1-carboxylate synthase (MenH)" 
colnames(gene_df)[colnames(gene_df) == "Sigma54-dependent transcription regulator containing an AAA-type ATPase domain and a DNA-binding domain (RtcR)"] <- "Sigma54-dependent transcription regulator (RtcR)"  


colnames(gene_df)[colnames(gene_df) == "ABC-type transport system involved in multi-copper enzyme maturation, permease component (NosY)"] <- "ABC-type transport system involved in multi-copper enzyme maturation (NosY)" 
colnames(gene_df)[colnames(gene_df) == "Uncharacterized membrane protein YeaQ/YmgE, transglycosylase-associated protein family (YeaQ)"] <- "Transglycosylase-associated protein family (YeaQ)"
colnames(gene_df)[colnames(gene_df) == "Type IVB secretion/DNA transfer system protein DotG/IcmE, contains pentapeptide repeats (DotG)" ] <- "Type IVB secretion/DNA transfer system protein DotG/IcmE (DotG)" 






png("tree_and_heatmap_anvio.png", width=3700, height=2000)
testing <- gheatmap(p2, gene_df,
         offset = 0.5,         # distance from the tips; must be beyond the tip labels
         width = 3.5, # width of the heatmap relative to the tree
         colnames = TRUE,
         #colnames_angle = 0,
         colnames_position = "top",
         colnames_offset_y = 0.5,
         hjust = 0,
         font.size = 18) +
  scale_fill_manual(values = c("#FBEFB8", "#A63D2F"),
                    labels = c("Absent", "Present")) +
  #scale_x_continuous(expand = expansion(add = c(0, 5))) +  # extra room above the heatmap
  coord_cartesian(clip = "off") +                           # don't clip labels at the panel edge
  scale_y_continuous(expand = expansion(add = c(0, 57))) +   # more room at the top
  theme(plot.margin = margin(t = 2, r = 2, b = 1, l = 1, unit = "cm"),
        legend.text = element_text(size=70),
        legend.position = c(0.6, 0.88))

testing +
  coord_flip() +
  scale_x_reverse()

dev.off()








