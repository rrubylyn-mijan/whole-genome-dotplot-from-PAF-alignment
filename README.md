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

