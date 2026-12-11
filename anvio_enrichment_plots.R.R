

library(tidyverse)
library(ComplexHeatmap)
library(patchwork)


metadata <- read_delim("anvio_metadata.txt")
outgroup_genome <- metadata %>% filter(host == "Outgroup") %>% pull(genome)



metadata <- rbind(metadata, data.frame(genome=c("GCA_000168735_1_ASM16873v1_genomic", "GCA_003349915_1_ASM334991v1_genomic", "GCA_003660235_1_ASM366023v1_genomic", 
                                                "GCA_016756835_1_ASM1675683v1_genomic", "GCA_016756855_1_ASM1675685v1_genomic", "GCA_019623805_1_ASM1962380v1_genomic"),
                                       host = "Tubeworm",
                                       host_species = "Tubeworm",
                                       genome_name= "Tubeworm")) %>%
  filter(!(genome == "GCA_050119385_1_ASM5011938v1_genomic"))

mods <- read_tsv("all_with_tubeworm_modules.txt", col_names = TRUE) %>% 
  rename("genome"="genome_name") %>% 
  dplyr::select(c(module, genome, module_name, pathwise_module_completeness)) %>%
  filter(!(genome == "GCA_050119385_1_ASM5011938v1_genomic"))

mods %>% 
  filter(module %in% c("M00122")) %>% pull(module_name)

boxplot_cobalamin <- mods %>% 
  filter(module %in% c("M00122")) %>% 
  left_join(metadata, by="genome") %>%
  filter(!(genome == outgroup_genome)) %>%
  ggplot(aes(x = module_name, y = pathwise_module_completeness, fill = host)) +
  geom_violin(, alpha = 0.7) +
  theme(axis.text=element_text(size=20),
        axis.title = element_text(size=20),
        axis.text.x = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size=20)) +
  ylab("Module Completeness") +
  xlab("Cobyrinate a,c-diamide => cobalamin") +
  scale_fill_manual(values = c("#0A6CFF", "chartreuse1", "orange"))




dotplot_enerichemnr <- read_tsv("metabolic_enrichment.txt", col_names = TRUE) %>%
  filter(adjusted_q_value < 0.01) %>%
  rename("Clam" = "p_Clam", "Plant" = "p_Plant") %>%
  pivot_longer(cols=c(Clam, Plant)) %>%
  mutate(is_enriched = case_when(associated_groups == "Clam" & name == "Clam" ~ "yes",
                                 associated_groups == "Clam" & name == "Plant" ~ "no",
                                 associated_groups == "Plant" & name == "Clam" ~ "no",
                                 associated_groups == "Plant" & name == "Plant" ~ "yes")) %>%
  mutate(fillcol = ifelse(is_enriched == "yes", adjusted_q_value, NA)) %>%
  mutate(MODULE=str_split_i(MODULE, ",", 1)) %>%
  rename("Complete in Proportion\n of Genomes" = "value", "Adjusted Q Value" = "fillcol") %>%
  ggplot(aes(x=name, y = MODULE, color = `Adjusted Q Value`, size = `Complete in Proportion\n of Genomes`)) + 
  geom_point() +
  scale_size(range = c(5, 20)) +
  theme(panel.background = element_blank(),
        axis.text=element_text(size=20),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        legend.title=element_text(size=15, hjust = 0.5),
        legend.text=element_text(size=15)) +
  scale_color_gradient(
    low = "red", 
    high = "blue", 
    na.value = "grey77" # Colors NAs orange
  )





png("anvio_results.png", width=1200, height=450)
(dotplot_enerichemnr | plot_spacer() | boxplot_cobalamin) + plot_layout(widths = c(1.8, 0.4, 2.4)) + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(size = 25, face = "bold"))
dev.off()


