BASE_DIR <- "/path/to/your/snMultiome"

library(data.table)
library(Seurat)
library(ggplot2)
library(dplyr)
library(RColorBrewer)

# ---- 1. Load objects ----
seurat.rna_filtered <- readRDS(
  file = file.path(BASE_DIR, "SeuratObj/RNA_integrated_sarcoma.rds"))

# ---- 2. Cell type proportion pie chart ----
meta <- seurat.rna_filtered@meta.data

data <- data.frame(
  cell_type = names(prop.table(table(meta$Ctype.1))),
  Proportion = as.numeric(unname(prop.table(table(meta$Ctype.1)))) * 100
)

data <- data %>%
  arrange(desc(cell_type)) %>%
  mutate(ypos = cumsum(Proportion) - 0.5 * Proportion)

color3 <- c('#e41a1c', '#377eb8', '#4daf4a', '#984ea3', '#ff7f00',
            '#ffff33', '#a65628', '#f781bf', '#999999')

pp1 <- ggplot(data, aes(x = "", y = Proportion, fill = cell_type)) +
  geom_bar(stat = "identity", width = 1, color = "BLACK") +
  coord_polar("y", start = 0) +
  theme_void() +
  theme(legend.position = "none") +
  geom_text(aes(y = ypos, label = cell_type), color = "BLACK", size = 4) +
  geom_text(aes(y = ypos, label = paste0(round(Proportion, 2), '%'))) +
  scale_fill_manual(values = color3)

ggsave(pp1, filename = file.path(BASE_DIR, "../RNA_CellType_proportion.pdf"),
       width = 9, height = 9, device = "pdf")

# ---- Cell type proportions by sarcoma subtype (stacked barplot) ----
meta <- seurat.rna_filtered@meta.data

sampleName_list <- c("ARMS", "ERMS", "Ewing", "OS", 'SS')
label <- unique(meta$Ctype.1)

nCount_batch <- prop.table(table(meta$Ctype.1[meta$subtype == sampleName_list[1]]))
for (celltype in label) {
  if (!celltype %in% names(nCount_batch)) {
    nCount_batch[[celltype]] <- 0
  }
}

specie <- rep(sampleName_list[1], length(nCount_batch))
Cell_type <- rep(label, length(sampleName_list))
order <- label
value <- unname(nCount_batch[order])

for (sampleName in sampleName_list[-1]) {
  nCount_batch <- prop.table(table(meta$Ctype.1[meta$subtype == sampleName]))
  for (celltype in label) {
    if (!celltype %in% names(nCount_batch)) {
      nCount_batch[[celltype]] <- 0
    }
  }
  specie <- c(specie, rep(sampleName, length(nCount_batch)))
  value <- c(value, unname(nCount_batch[order]))
}

data <- data.frame(specie, Cell_type, value)

pp2 <- ggplot(data, aes(fill = Cell_type, y = value, x = specie)) +
  geom_bar(position = "fill", stat = "identity") +
  xlab("Sarcoma subtypes") + ylab("Proportion of Cell Type") +
  theme_bw() +
  theme(panel.border = element_blank(), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        axis.text = element_text(size = 12),
        axis.title = element_text(size = 14, face = "bold"))

ggsave(pp2,
       filename = file.path(BASE_DIR, "../CellType_proportion_bySubtype.pdf"),
       device = 'pdf', width = 9, height = 7)

