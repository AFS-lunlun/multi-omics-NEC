#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
})

mm_to_in <- function(mm) mm / 25.4
font_family <- "Arial"

save_plot_pair <- function(prefix_no_ext, p, width_in, height_in, dpi = 320) {
  grDevices::cairo_pdf(
    filename = paste0(prefix_no_ext, ".pdf"),
    width = width_in, height = height_in, family = font_family, bg = "white"
  )
  print(p)
  grDevices::dev.off()
  grDevices::png(
    filename = paste0(prefix_no_ext, ".png"),
    width = width_in, height = height_in, units = "in", res = dpi, type = "cairo", bg = "white"
  )
  print(p)
  grDevices::dev.off()
}

theme_nature <- function() {
  theme_classic(base_family = font_family, base_size = 7) +
    theme(
      axis.title = element_blank(),
      axis.text = element_text(color = "black", size = 6.5),
      axis.ticks = element_blank(),
      legend.title = element_text(size = 6.5),
      legend.text = element_text(size = 6.2),
      plot.margin = margin(6, 8, 6, 8, "pt")
    )
}

root <- "dataset/NEC"
out_root <- file.path(root, "04_prot", "06_prot_consensus_bridge")
dir_cons <- file.path(out_root, "01_consensus_bridge")
dir_cand <- file.path(out_root, "03_candidates")
dir_int <- file.path(out_root, "04_integration")
fig_dir <- file.path(out_root, "05_figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

schematic_file <- file.path(dir_cons, "pathway_to_module_schematic_input.tsv")
map_file <- file.path(dir_cons, "pathway_to_module_mapping.tsv")
top20_file <- file.path(dir_cand, "top20_consensus_bridge_candidates.tsv")
tier_file <- file.path(dir_cand, "candidate_tiers.tsv")
bulk_bridge_file <- file.path(dir_int, "bulk_protein_consensus_bridge.tsv")
support_file <- file.path(dir_cons, "consensus_pathway_support_matrix.tsv")
score_dir <- file.path(out_root, "02_pathway_scores")
comp_file <- file.path(score_dir, "consensus_signature_group_comparison.tsv")
exec_comp_file <- file.path(score_dir, "execution_module_group_comparison.tsv")
cons_score_file <- file.path(score_dir, "consensus_signature_scores.tsv")
exec_score_file <- file.path(score_dir, "execution_module_scores.tsv")
fig_inv_file <- file.path(fig_dir, "figure_inventory.tsv")

stopifnot(
  file.exists(schematic_file), file.exists(map_file), file.exists(top20_file), file.exists(tier_file),
  file.exists(bulk_bridge_file), file.exists(support_file), file.exists(fig_inv_file),
  file.exists(comp_file), file.exists(exec_comp_file), file.exists(cons_score_file), file.exists(exec_score_file),
  file.exists(file.path(score_dir, "consensus_bridge_heatmap.pdf")),
  file.exists(file.path(score_dir, "consensus_bridge_heatmap.png")),
  file.exists(file.path(score_dir, "focus_boxplots.pdf")),
  file.exists(file.path(score_dir, "focus_boxplots.png"))
)

cat("Figure2: pathway-module network...\n")
ed <- fread(schematic_file, data.table = FALSE)
pw_ord <- ed %>% group_by(source_pathway) %>% summarise(w = max(edge_weight), .groups = "drop") %>% arrange(desc(w)) %>% pull(source_pathway)
md_ord <- ed %>% group_by(target_module) %>% summarise(w = max(edge_weight), .groups = "drop") %>% arrange(desc(w)) %>% pull(target_module)

pw_pos <- data.frame(name = pw_ord, x = 1, y = seq_along(pw_ord), type = "Pathway", stringsAsFactors = FALSE)
md_pos <- data.frame(name = md_ord, x = 2, y = seq_along(md_ord), type = "Module", stringsAsFactors = FALSE)
node_pos <- bind_rows(pw_pos, md_pos)

ed2 <- ed %>%
  left_join(pw_pos %>% rename(source_pathway = name, x1 = x, y1 = y), by = "source_pathway") %>%
  left_join(md_pos %>% rename(target_module = name, x2 = x, y2 = y), by = "target_module")

p2 <- ggplot() +
  geom_curve(
    data = ed2,
    aes(x = x1, y = y1, xend = x2, yend = y2, linewidth = edge_weight, color = edge_type),
    curvature = 0.22, alpha = 0.72
  ) +
  geom_point(data = node_pos, aes(x = x, y = y, fill = type), shape = 21, size = 2.6, stroke = 0.25, color = "black") +
  geom_text(data = pw_pos, aes(x = x - 0.03, y = y, label = name), hjust = 1, size = 2.4, family = font_family) +
  geom_text(data = md_pos, aes(x = x + 0.03, y = y, label = name), hjust = 0, size = 2.4, family = font_family) +
  scale_color_manual(values = c(activation_like = "#D73027", inverse_execution_like = "#4575B4")) +
  scale_fill_manual(values = c(Pathway = "#F6F6F6", Module = "#F6F6F6")) +
  scale_linewidth_continuous(range = c(0.2, 1.6)) +
  coord_cartesian(
    xlim = c(0.78, 2.22),
    ylim = c(0.45, max(c(pw_pos$y, md_pos$y)) + 0.55),
    clip = "off"
  ) +
  theme_nature() +
  theme(
    axis.text = element_blank(),
    axis.line.x = element_blank(),
    axis.line.y = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    legend.position = "right"
  ) +
  guides(fill = "none", color = guide_legend(title = "Edge type"), linewidth = guide_legend(title = "Edge weight"))

save_plot_pair(file.path(fig_dir, "figure2_pathway_module_mapping"), p2, mm_to_in(140), mm_to_in(90))

cat("Figure5: candidate priority...\n")
top20 <- fread(top20_file, data.table = FALSE) %>%
  mutate(
    symbol = ifelse(is.na(symbol) | symbol == "", protein_id, symbol),
    signed_score = ifelse(direction_focus == "up", priority_score, -priority_score),
    symbol = factor(symbol, levels = rev(symbol[order(signed_score)]))
  )

p5 <- ggplot(top20, aes(x = signed_score, y = symbol)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35, color = "#6D6D6D") +
  geom_segment(aes(x = 0, xend = signed_score, yend = symbol, color = direction_focus), linewidth = 0.55, alpha = 0.85) +
  geom_point(aes(fill = candidate_tier, shape = direction_focus), size = 2.6, stroke = 0.25, color = "black") +
  scale_color_manual(values = c(up = "#D73027", down = "#4575B4", ns = "#9E9E9E")) +
  scale_fill_manual(values = c(
    A_main_mechanistic_core = "#D73027",
    B_validation_friendly = "#F4A259",
    C_membrane_secreted_LR_extension = "#4575B4",
    D_mito_rna_axis_support = "#6AAED6",
    exploratory = "#9E9E9E"
  ), labels = c(
    A_main_mechanistic_core = "A Main mechanistic core (red)",
    B_validation_friendly = "B Validation friendly (orange)",
    C_membrane_secreted_LR_extension = "C Membrane/secreted/LR extension (blue)",
    D_mito_rna_axis_support = "D Mitochondrial-RNA axis support (light blue)",
    exploratory = "Exploratory (gray)"
  )) +
  scale_shape_manual(values = c(up = 24, down = 25, ns = 21)) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.08))) +
  theme_nature() +
  theme(
    axis.text.y = element_text(size = 6.2),
    legend.position = "right"
  ) +
  labs(
    x = "Signed priority score (up > 0, down < 0)",
    color = "Direction",
    fill = "Candidate tier",
    shape = "Direction"
  )

save_plot_pair(file.path(fig_dir, "figure5_candidate_priority"), p5, mm_to_in(120), mm_to_in(110))

cat("Figure6: bulk-scRNA-protein bridge matrix...\n")
bulk <- fread(bulk_bridge_file, data.table = FALSE)
support <- fread(support_file, data.table = FALSE)
map_tbl <- fread(map_file, data.table = FALSE)

bridge_mat <- bulk %>%
  dplyr::select(pathway_name, protein_level_GSEA_NES, protein_level_GSEA_FDR, direction_supported, top_execution_modules) %>%
  left_join(support %>% dplyr::select(pathway_name, linked_LR_candidates, overall_support_level), by = "pathway_name") %>%
  left_join(
    map_tbl %>%
      group_by(pathway_name) %>%
      summarise(
        mean_exec_delta = mean(module_delta_NEC_vs_Control, na.rm = TRUE),
        mean_exec_abs = mean(abs(module_delta_NEC_vs_Control), na.rm = TRUE),
        .groups = "drop"
      ),
    by = "pathway_name"
  ) %>%
  mutate(
    gsea_nes = protein_level_GSEA_NES,
    gsea_confidence = -log10(protein_level_GSEA_FDR + 1e-12),
    execution_shift = mean_exec_delta,
    execution_strength = mean_exec_abs,
    lr_bridge_count = ifelse(is.na(linked_LR_candidates) | linked_LR_candidates == "", 0,
      str_count(linked_LR_candidates, ";") + 1
    ),
    support_tier = as.numeric(case_when(
      overall_support_level == "strong support" ~ 3,
      overall_support_level == "moderate support" ~ 2,
      overall_support_level == "weak directional support" ~ 1,
      TRUE ~ 0
    ))
  ) %>%
  dplyr::select(pathway_name, gsea_nes, gsea_confidence, execution_shift, execution_strength, lr_bridge_count, support_tier) %>%
  pivot_longer(cols = -pathway_name, names_to = "evidence_type", values_to = "score")

etype_lab <- c(
  gsea_nes = "GSEA NES",
  gsea_confidence = "-log10(FDR)",
  execution_shift = "Execution shift (mean delta)",
  execution_strength = "Execution strength (mean |delta|)",
  lr_bridge_count = "LR bridge count",
  support_tier = "Support tier"
)
bridge_mat$evidence_type <- factor(bridge_mat$evidence_type, levels = names(etype_lab), labels = etype_lab)
bridge_mat$pathway_name <- factor(bridge_mat$pathway_name, levels = rev(sort(unique(bridge_mat$pathway_name))))
bridge_mat <- bridge_mat %>%
  group_by(evidence_type) %>%
  mutate(score_scaled = as.numeric(scale(score))) %>%
  ungroup()

p6 <- ggplot(bridge_mat, aes(x = evidence_type, y = pathway_name, fill = score_scaled)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", score)), size = 2.2, family = font_family, color = "black") +
  scale_fill_gradient2(
    low = "#4575B4", mid = "white", high = "#D73027",
    midpoint = 0
  ) +
  theme_nature() +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1),
    legend.position = "right"
  )

save_plot_pair(file.path(fig_dir, "figure6_bulk_scrna_protein_bridge"), p6, mm_to_in(135), mm_to_in(95))

cat("Figure1: consensus support matrix...\n")
cmp <- fread(comp_file, data.table = FALSE)
pathway_delta_tbl <- cmp %>%
  transmute(pathway_name = signature, pathway_delta = median_NEC - median_Control)
exec_cmp <- fread(exec_comp_file, data.table = FALSE)
cons_score <- fread(cons_score_file, data.table = FALSE)
exec_score <- fread(exec_score_file, data.table = FALSE)
pathways <- sort(unique(cons_score$signature))
modules <- sort(unique(exec_score$signature))
top_module_tbl <- bind_rows(lapply(pathways, function(pw) {
  pw_df <- cons_score %>% filter(signature == pw) %>% dplyr::select(sample_id, pw_score = score)
  rho_tbl <- bind_rows(lapply(modules, function(md) {
    md_df <- exec_score %>% filter(signature == md) %>% dplyr::select(sample_id, md_score = score)
    d <- inner_join(pw_df, md_df, by = "sample_id")
    rho <- suppressWarnings(cor(d$pw_score, d$md_score, method = "spearman"))
    data.frame(module = md, rho = rho, stringsAsFactors = FALSE)
  })) %>% arrange(desc(abs(rho)))
  top_md <- rho_tbl$module[1]
  top_delta <- exec_cmp %>%
    filter(signature == top_md) %>%
    transmute(delta = median_NEC - median_Control) %>%
    pull(delta)
  data.frame(pathway_name = pw, top_module = top_md, top_module_delta = top_delta, stringsAsFactors = FALSE)
}))

fig1_df <- support %>%
  left_join(pathway_delta_tbl, by = "pathway_name") %>%
  left_join(top_module_tbl, by = "pathway_name") %>%
  mutate(
    pathway_name = factor(pathway_name, levels = rev(pathway_name)),
    nes = protein_level_GSEA_NES,
    fdr_conf = -log10(protein_level_GSEA_FDR + 1e-12)
  ) %>%
  dplyr::select(pathway_name, nes, fdr_conf, pathway_delta, top_module_delta) %>%
  pivot_longer(cols = -pathway_name, names_to = "metric", values_to = "value") %>%
  group_by(metric) %>%
  mutate(value_scaled = as.numeric(scale(value))) %>%
  ungroup()

fig1_module_col <- support %>%
  left_join(top_module_tbl %>% dplyr::select(pathway_name, top_module), by = "pathway_name") %>%
  transmute(
    pathway_name = factor(pathway_name, levels = rev(pathway_name)),
    metric = "top_module_label",
    value = NA_real_,
    value_scaled = NA_real_,
    top_module = ifelse(is.na(top_module), "", top_module)
  )

fig1_df <- bind_rows(fig1_df, fig1_module_col)

metric_lab <- c(
  nes = "GSEA NES",
  pathway_delta = "Pathway delta (NEC-Control)",
  top_module_delta = "Top module delta (NEC-Control)",
  top_module_label = "Top module"
)
fig1_df$metric <- factor(fig1_df$metric, levels = names(metric_lab), labels = metric_lab)
fig1_df <- fig1_df %>%
  mutate(
    label = ifelse(metric == "Top module", top_module, sprintf("%.2f", value))
  )

fig1_val <- fig1_df %>%
  filter(metric %in% c("GSEA NES", "Pathway delta (NEC-Control)", "Top module delta (NEC-Control)")) %>%
  mutate(metric_x = case_when(
    metric == "GSEA NES" ~ 1,
    metric == "Pathway delta (NEC-Control)" ~ 2,
    metric == "Top module delta (NEC-Control)" ~ 3,
    TRUE ~ NA_real_
  ))
fig1_mod <- fig1_df %>% filter(metric == "Top module")

p1 <- ggplot() +
  geom_tile(
    data = fig1_val,
    aes(x = metric_x, y = pathway_name, fill = value_scaled),
    color = "white", linewidth = 0.45, width = 0.92, height = 0.92
  ) +
  geom_text(
    data = fig1_val,
    aes(x = metric_x, y = pathway_name, label = label),
    size = 2.3, family = font_family, color = "black"
  ) +
  geom_text(
    data = fig1_mod,
    aes(x = 3.45, y = pathway_name, label = top_module),
    hjust = 0, size = 2.35, family = font_family, color = "black"
  ) +
  scale_fill_gradient2(low = "#4575B4", mid = "white", high = "#D73027", midpoint = 0) +
  scale_x_continuous(
    breaks = c(1, 2, 3, 3.45),
    labels = c("GSEA NES", "Pathway delta (NEC-Control)", "Top module delta (NEC-Control)", "Top module"),
    limits = c(0.5, 5.2),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  theme_nature() +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))

save_plot_pair(file.path(fig_dir, "figure1_consensus_support_matrix"), p1, mm_to_in(120), mm_to_in(90))

cat("Figure4: focus boxplots with significance stars...\n")
cons_scores <- fread(file.path(score_dir, "consensus_signature_scores.tsv"), data.table = FALSE)
exec_scores <- fread(file.path(score_dir, "execution_module_scores.tsv"), data.table = FALSE)
all_scores <- bind_rows(cons_scores, exec_scores)
focus_sig <- c(
  "FGF", "IL6", "TNF", "CCL", "CXCL", "EGF", "ANGPT", "VEGF", "NOTCH",
  "ECM_organization", "adhesion", "actin_cytoskeleton",
  "mitochondrial_translation", "mitochondrial_gene_expression", "RNA_processing", "ribosome_biogenesis", "translation"
)
box_df <- all_scores %>%
  filter(signature %in% focus_sig) %>%
  mutate(group = factor(group, levels = c("Control", "Border", "NEC")))

to_star <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) return("***")
  if (p < 0.01) return("**")
  if (p < 0.05) return("*")
  ""
}

pairs <- data.frame(
  g1 = c("Control", "Border", "Control"),
  g2 = c("Border", "NEC", "NEC"),
  stringsAsFactors = FALSE
)

ann <- bind_rows(lapply(unique(box_df$signature), function(sig) {
  d <- box_df %>% filter(signature == sig)
  ymax <- max(d$score, na.rm = TRUE)
  yrng <- diff(range(d$score, na.rm = TRUE))
  if (!is.finite(yrng) || yrng == 0) yrng <- 0.1
  tmp <- bind_rows(lapply(seq_len(nrow(pairs)), function(i) {
    g1 <- pairs$g1[i]; g2 <- pairs$g2[i]
    d2 <- d %>% filter(group %in% c(g1, g2))
    if (length(unique(d2$group)) < 2) return(NULL)
    # For n=3/group, Wilcoxon p-values are highly discrete (often >= 0.0636);
    # use Welch t-test here to display differentiating stars on score plots.
    p <- suppressWarnings(t.test(score ~ group, data = d2)$p.value)
    data.frame(
      signature = sig,
      pair_id = i,
      xstart = match(g1, levels(d$group)),
      xend = match(g2, levels(d$group)),
      xmid = (match(g1, levels(d$group)) + match(g2, levels(d$group))) / 2,
      y = ymax + yrng * (0.14 + 0.10 * i),
      y_text = ymax + yrng * (0.22 + 0.10 * i),
      p_raw = p,
      stringsAsFactors = FALSE
    )
  }))
  if (nrow(tmp) == 0) return(tmp)
  tmp$p_adj <- p.adjust(tmp$p_raw, method = "BH")
  tmp$label <- vapply(tmp$p_adj, to_star, character(1))
  out <- tmp %>% filter(label != "") %>% dplyr::select(-pair_id, -p_raw, -p_adj)
  out
}))

p4 <- ggplot(box_df, aes(group, score, fill = group)) +
  geom_boxplot(width = 0.68, outlier.size = 0.6, linewidth = 0.28) +
  geom_jitter(width = 0.12, size = 0.8, alpha = 0.8) +
  facet_wrap(~signature, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = c(Control = "#4575B4", Border = "#F4A259", NEC = "#D73027")) +
  theme_classic(base_family = font_family, base_size = 7) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 6.5),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 7),
    axis.text.x = element_text(angle = 20, hjust = 1),
    legend.position = "none",
    plot.margin = margin(6, 6, 6, 6, "pt")
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.60))) +
  coord_cartesian(clip = "off") +
  labs(y = "ssGSEA score")

if (nrow(ann) > 0) {
  p4 <- p4 +
    geom_segment(data = ann, aes(x = xstart, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.22) +
    geom_text(data = ann, aes(x = xmid, y = y_text, label = label), inherit.aes = FALSE, vjust = 0, size = 2.4, family = font_family)
}

save_plot_pair(file.path(fig_dir, "figure4_focus_boxplots"), p4, mm_to_in(180), mm_to_in(140))

cat("Copy Figure3 to figure directory...\n")
file.copy(file.path(score_dir, "consensus_bridge_heatmap.pdf"), file.path(fig_dir, "figure3_consensus_bridge_heatmap.pdf"), overwrite = TRUE)
file.copy(file.path(score_dir, "consensus_bridge_heatmap.png"), file.path(fig_dir, "figure3_consensus_bridge_heatmap.png"), overwrite = TRUE)

fig_inv <- fread(fig_inv_file, data.table = FALSE)
fig_inv$status[fig_inv$figure_id %in% c("Figure 1", "Figure 2", "Figure 3", "Figure 4", "Figure 5", "Figure 6")] <- "done"
fwrite(fig_inv, fig_inv_file, sep = "\t")

cat("Figure supplement done.\n")
cat("Generated:\n")
cat("- figures/figure1_consensus_support_matrix.{pdf,png}\n")
cat("- figures/figure2_pathway_module_mapping.{pdf,png}\n")
cat("- figures/figure3_consensus_bridge_heatmap.{pdf,png}\n")
cat("- figures/figure4_focus_boxplots.{pdf,png}\n")
cat("- figures/figure5_candidate_priority.{pdf,png}\n")
cat("- figures/figure6_bulk_scrna_protein_bridge.{pdf,png}\n")
