# Wheat Whole-Genome Dotplot from PAF Alignment

This repository contains scripts used for visualization of whole-genome alignments in wheat using PAF output from minimap2.

## Description
This script generates a genome-wide dotplot showing alignment relationships between query and reference genomes.

It was used as part of the structural variation analysis in:
**Mijan et al. (2026) – Chromosome-Scale Assembly of Wheat Cultivar Sumai 3, a Major Germplasm Source for Fusarium Head Blight Resistance**

## Requirements
- R (≥ 4.0)
- ggplot2

## Input
- PAF file generated from minimap2 alignment

## Usage
```r
Rscript dotplot_paf_alignment.R

# Whole-genome dotplot from PAF alignment
# Description: Generates a genome-wide dotplot from minimap2 PAF output
# Input: PAF file
# Output: PNG dotplot

library(ggplot2)

# ----------------------------
# INPUT
# ----------------------------
paf_file <- "frj_wheat_chr_1-7_modified.paf"

# ----------------------------
# LOAD DATA
# ----------------------------
align <- read.table(paf_file, header = FALSE, fill = TRUE)

colnames(align)[c(1,3,4,6,8:12)] <- c(
  "Ta_chr","Ta_start","Ta_stop",
  "Ref_chr","Ref_start","Ref_stop",
  "resMatch","length","qual"
)

# ----------------------------
# PROCESSING
# ----------------------------
align$Ta_pos  <- (align$Ta_start + (align$Ta_stop  - align$Ta_start )/2) / 1e6
align$Ref_pos <- (align$Ref_start + (align$Ref_stop - align$Ref_start)/2) / 1e6
align$perID   <- align$resMatch / align$length

# Chromosome order (first 21 wheat chromosomes)
Ta_chrs <- unique(align$Ta_chr)[1:21]
align$Ref_chr <- factor(align$Ref_chr, levels = Ta_chrs)

# Filtering
align_use <- subset(
  align,
  Ta_chr %in% Ta_chrs &
  !is.na(Ref_chr) &
  length > 10000 &
  qual >= 60
)

# ----------------------------
# CUMULATIVE POSITIONS
# ----------------------------
Ta_chrs_max <- setNames(
  aggregate(align_use$Ta_pos, list(align_use$Ta_chr), max),
  c("chr","max")
)
Ta_chrs_max$cum <- cumsum(Ta_chrs_max$max)

align_use$Ta_CumPos <- align_use$Ta_pos +
  (Ta_chrs_max$cum[match(align_use$Ta_chr, Ta_chrs_max$chr)] -
   Ta_chrs_max$max[match(align_use$Ta_chr, Ta_chrs_max$chr)])

ref_chrs_max <- setNames(
  aggregate(align_use$Ref_pos, list(align_use$Ref_chr), max),
  c("chr","max")
)
ref_chrs_max$cum <- cumsum(ref_chrs_max$max)

align_use$Ref_CumPos <- align_use$Ref_pos +
  (ref_chrs_max$cum[match(align_use$Ref_chr, ref_chrs_max$chr)] -
   ref_chrs_max$max[match(align_use$Ref_chr, ref_chrs_max$chr)])

# ----------------------------
# PLOT
# ----------------------------
p <- ggplot(align_use, aes(x = Ta_CumPos, y = Ref_CumPos)) +
  geom_point(size = 0.15, aes(color = perID, alpha = length)) +
  scale_colour_gradient(high = "#005660", low = "white") +
  labs(
    title = "Whole-genome alignment dotplot",
    x = "Query genome (Mb)",
    y = "Reference genome (Mb)"
  ) +
  theme_minimal()

ggsave(
  filename = "wheat_whole_genome_dotplot.png",
  plot = p,
  width = 10,
  height = 5,
  dpi = 600
)
```
