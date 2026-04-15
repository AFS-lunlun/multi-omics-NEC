#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
  library(tibble)
  library(optparse)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

opt_list <- list(
  make_option(c("--bulk_outdir"), type = "character", default = "bulk_out2",
              help = "Bulk output directory under 02_bulk [default %default]"),
  make_option(c("--bulk_dataset"), type = "character", default = "GSE297483",
              help = "Bulk dataset to use [default %default]"),
  make_option(c("--bulk_contrast"), type = "character", default = "main",
              help = "Contrast: main (lesion vs control) or paired (lesion vs margin) [default %default]"),
  make_option(c("--bulk_fdr"), type = "double", default = 0.05,
              help = "FDR threshold for calling enriched sets [default %default]"),
  make_option(c("--modules_tsv"), type = "character",
              default = "../01_16S/figures/out5/SupplementaryTable_16S_KO_MetaCyc_modules.tsv",
              help = "16S module mapping TSV (relative to 02_bulk) [default %default]"),
  make_option(c("--out_tsv"), type = "character", default = "bulk_out2/bulk_vs_16S_modules.tsv",
              help = "Output TSV (relative to 02_bulk) [default %default]")
)
opt <- parse_args(OptionParser(option_list = opt_list))

root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
bulk_dir <- file.path(root, opt$bulk_outdir, opt$bulk_dataset)
modules_path <- normalizePath(file.path(root, opt$modules_tsv), winslash = "/", mustWork = TRUE)
out_path <- file.path(root, opt$out_tsv)
dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)

pick_file <- function(contrast, kind) {
  # kind: "hallmark", "gobp_up", "gobp_down"
  if (kind == "hallmark") {
    if (contrast == "paired") return(file.path(bulk_dir, "enrich_GSEA_paired.Hallmark.fgsea.tsv"))
    return(file.path(bulk_dir, "enrich_GSEA.Hallmark.fgsea.tsv"))
  }
  if (kind == "gobp_up") {
    if (contrast == "paired") return(file.path(bulk_dir, "enrich_ORA_paired_up.GO_BP.tsv"))
    return(file.path(bulk_dir, "enrich_ORA_up.GO_BP.tsv"))
  }
  if (kind == "gobp_down") {
    if (contrast == "paired") return(file.path(bulk_dir, "enrich_ORA_paired_down.GO_BP.tsv"))
    return(file.path(bulk_dir, "enrich_ORA_down.GO_BP.tsv"))
  }
  stop("Unknown kind")
}

hallmark_path <- pick_file(opt$bulk_contrast, "hallmark")
gobp_up_path <- pick_file(opt$bulk_contrast, "gobp_up")
gobp_down_path <- pick_file(opt$bulk_contrast, "gobp_down")

if (!file.exists(hallmark_path)) stop("Missing hallmark fgsea file: ", hallmark_path)

modules <- fread(modules_path, sep = "\t", data.table = FALSE) %>%
  mutate(module = as.character(module),
         direction_16s = as.character(direction)) %>%
  distinct(module, direction_16s, interpretation)

hall <- fread(hallmark_path, sep = "\t", data.table = FALSE) %>%
  transmute(
    pathway = pathway,
    padj = padj,
    NES = NES
  ) %>%
  mutate(
    direction_bulk = case_when(
      is.na(NES) ~ NA_character_,
      NES > 0 ~ "NEC_up",
      NES < 0 ~ "Control_up",
      TRUE ~ NA_character_
    ),
    sig = !is.na(padj) & padj < opt$bulk_fdr
  )

read_gobp <- function(path) {
  if (!file.exists(path)) {
    return(tibble(pathway = character(0), padj = numeric(0), sig = logical(0)))
  }
  fread(path, sep = "\t", data.table = FALSE) %>%
    transmute(
      pathway = Description,
      padj = p.adjust,
      sig = !is.na(p.adjust) & p.adjust < opt$bulk_fdr
    )
}
gobp_up <- read_gobp(gobp_up_path)
gobp_down <- read_gobp(gobp_down_path)

keyword_list_for_module <- function(module_name) {
  m <- tolower(module_name)
  # very lightweight keyword mapping (can be refined later)
  kw <- character(0)
  if (str_detect(m, "oxidative|respir")) kw <- c(kw, "OXIDATIVE", "RESPIR", "HYPOXIA", "MITOCHON")
  if (str_detect(m, "hypoxia|nitrogen|nitrate|no")) kw <- c(kw, "HYPOXIA", "NITR", "NITRIC", "REACTIVE_OXYGEN")
  if (str_detect(m, "metal")) kw <- c(kw, "IRON", "METAL", "ZINC", "COPPER", "MANGANESE")
  if (str_detect(m, "bacterial interaction|colonization|secretion|pili")) kw <- c(kw, "INFLAM", "INTERFERON", "TNFA", "IL", "TOLL", "NFKB")
  if (str_detect(m, "cell wall|antibiotic|peptidoglycan")) kw <- c(kw, "INNATE", "TOLL", "DEFENSE", "ANTIMICRO")
  if (str_detect(m, "lipid|phosphol")) kw <- c(kw, "FATTY", "LIPID", "BILE", "PEROXISOME")
  if (str_detect(m, "aromatic|catechol|salicyl")) kw <- c(kw, "XENOBIOTIC", "DRUG", "OXIDATION")
  if (str_detect(m, "vitamin|cofactor|cobal|flavin|pantoth")) kw <- c(kw, "VITAMIN", "COFACTOR", "METABOL")

  if (length(kw) == 0) kw <- str_split(module_name, "\\s+")[[1]]
  kw <- kw[kw != ""]
  unique(kw)
}

match_any_kw <- function(pathways, kw) {
  if (length(kw) == 0) return(rep(FALSE, length(pathways)))
  Reduce(`|`, lapply(kw, function(k) str_detect(toupper(pathways), k)))
}

find_hits <- function(module_name, direction_16s) {
  kw <- keyword_list_for_module(module_name)

  hall_hits <- hall %>%
    filter(sig) %>%
    filter(match_any_kw(pathway, kw))

  hall_same <- hall_hits %>%
    filter(
      (direction_16s == "NEC" & NES > 0) |
        (direction_16s == "Control" & NES < 0)
    )

  go_tbl <- if (direction_16s == "NEC") gobp_up else gobp_down
  go_hits <- go_tbl %>% filter(sig) %>% filter(match_any_kw(pathway, kw))

  list(
    hallmark_top_same_dir = paste(head(hall_same$pathway, 5), collapse = "; "),
    hallmark_same_dir_n = nrow(hall_same),
    hallmark_top_any_dir = paste(head(hall_hits$pathway, 5), collapse = "; "),
    hallmark_any_dir_n = nrow(hall_hits),
    go_top_same_dir = paste(head(go_hits$pathway, 5), collapse = "; "),
    go_same_dir_n = nrow(go_hits)
  )
}

res <- modules %>%
  rowwise() %>%
  mutate(tmp = list(find_hits(module, direction_16s))) %>%
  mutate(
    bulk_dataset = opt$bulk_dataset,
    bulk_contrast = opt$bulk_contrast,
    bulk_hallmark_hits_same_dir = tmp$hallmark_top_same_dir,
    bulk_hallmark_same_dir_n = tmp$hallmark_same_dir_n,
    bulk_hallmark_hits_any_dir = tmp$hallmark_top_any_dir,
    bulk_hallmark_any_dir_n = tmp$hallmark_any_dir_n,
    bulk_gobp_hits_same_dir = tmp$go_top_same_dir,
    bulk_gobp_same_dir_n = tmp$go_same_dir_n
  ) %>%
  ungroup() %>%
  select(-tmp) %>%
  mutate(
    bulk_support = case_when(
      (bulk_hallmark_same_dir_n + bulk_gobp_same_dir_n) >= 3 ~ "strong",
      (bulk_hallmark_same_dir_n + bulk_gobp_same_dir_n) >= 1 ~ "weak",
      TRUE ~ "none"
    )
  ) %>%
  arrange(desc(bulk_support), desc(bulk_hallmark_same_dir_n + bulk_gobp_same_dir_n))

fwrite(res, out_path, sep = "\t")
message("Wrote: ", out_path)

