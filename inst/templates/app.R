# Load libraries ----
library(shiny)
library(bslib)
library(tidyr)
library(dplyr)
library(stringr)
library(ggplot2)
library(ggrepel)
library(ggtext)
library(data.table)
library(DT)
library(gsptools)
library(patchwork)
library(plotly)

# Configuration ----
# NOTE: these two lines are rewritten per job by generateShinyAppScript.R -
# do not remove or reformat them, they are matched by a regex on "^jobname <-",
# "^species <-" and "^saintq_mode <-".
jobname <- "PROT-1293_test"
species <- "Hs"
saintq_mode <- FALSE

# Load data ----
# generateShinyAppScript.R stages these under <finalPath>/data.
stats <- fread(paste0("data/", jobname, "_BasicStats.csv"))
norm <- fread(paste0("data/", jobname, "_NormalizedAbundances.csv"))
df <- fread(paste0("data/", jobname, "_DEA_long.csv"))
uniqueProt <- fread(paste0("data/", jobname, "_UniqueProteins.csv"))

# SAINTq table only exists for AP-MS jobs
saint <- if (saintq_mode) fread(paste0("data/", jobname, "_SAINT_long.csv")) else NULL

# Reproducibility info written by the pipeline (absent for older jobs)
run_info_file <- paste0("data/", jobname, "_run_info.json")
run_info <- if (file.exists(run_info_file)) {
  jsonlite::read_json(run_info_file, simplifyVector = TRUE)
} else NULL

# Ribosome ratio settings ----
# Sample name -> group, stripping the trailing replicate number with or without
# an underscore ("KO_1" -> "KO", "C2" -> "C"). Defined early because the
# ribosome tables below use it.
sampleGroup <- function(x) stringr::str_remove(x, "_?[0-9]+$")

# Reference group for the ratios: "control" if present, otherwise the first
# group alphabetically (so jobs without a "control" group don't crash the app)
all_groups    <- unique(sampleGroup(setdiff(names(norm), c("protein_id", "protein_name"))))
control_group <- if ("control" %in% all_groups) "control" else sort(all_groups)[1]

group_cols    <- c("#BBBBBB", "#AA4499", "#44AA99", "#117733")  # colors in group order (control first)
subunit_cols  <- c("40S" = "#AA4499", "60S" = "#44AA99")

# Ribosomal protein IDs for the selected species
ribo_ids <- if (species == "Dr") {
  ribosomeProteinsZf$protein_id
  } else {
  ribosomeProteinsHs$protein_id
  }

# Long table of ribosomal protein abundances (computed once, data is static)
ribo_long <- norm %>%
  dplyr::filter(protein_id %in% ribo_ids) %>%
  pivot_longer(-c(protein_id, protein_name), names_to = "sample", values_to = "value") %>%
  mutate(
    # Group = sample name without replicate suffix (same logic as pcaPlot)
    group = sampleGroup(sample),
    group = factor(group, levels = c(control_group, setdiff(unique(group), control_group))),
    # Subunit from protein name (case-insensitive so it works for Hs and Dr)
    subunit = case_when(
      str_detect(protein_name, regex("^RPL", ignore_case = TRUE)) ~ "60S",
      str_detect(protein_name, regex("^RPS", ignore_case = TRUE)) ~ "40S"
    )
  ) %>%
  dplyr::filter(!is.na(subunit))   # drop non-RPL/RPS entries (e.g. FAU, UBA52)

# Fail early if the control group doesn't match any sample group
if (!control_group %in% ribo_long$group) {
  stop("control_group '", control_group, "' not found. Available groups: ",
       paste(unique(ribo_long$group), collapse = ", "))
}

# Get unique contrasts
contrast_list <- unique(df$contrast)

# Detect chromatogram PNGs per group, sorted numerically by page number
# within each group (so page10 doesn't sort before page2). Filenames follow
# the postprocessing script's <jobname>_chromatograms_<group>_page<N>.png
# convention, where group is QC (hela) / Blank / Samples - varies by dataset
# (number of raw/mzML fractions per group), so this must not be hardcoded.
chromatogram_groups <- c("QC", "Blank", "Samples")

chromatogram_files_by_group <- lapply(chromatogram_groups, function(grp) {
  files <- list.files("www", pattern = paste0("^", jobname, "_chromatograms_", grp, "_page[0-9]+\\.png$"))
  files[order(as.integer(str_extract(files, "(?<=page)[0-9]+(?=\\.png$)")))]
})
names(chromatogram_files_by_group) <- chromatogram_groups

# List of protein ----

# Define your gene groups
if(species == "Dr"){
gene_groups <- list(
  group1 = unique(tolower(ribosomeProteinsZf$protein_name)),
  group2 = unique(tolower(biogenesisProteinOrder$Dr_protein_name)),
  group3 = unique(tolower(filter(translationProteinsZf, !str_detect(protein_name, "^mrp|^rpl|^rps"), !protein_name == "")$protein_name)),
  group4 = unique(tolower(E3LigaseKK$protein_name))
)
} else {
  gene_groups <- list(
    group1 = unique(tolower(ribosomeProteinsHs$protein_name)),
    group2 = unique(tolower(biogenesisProteinOrder$protein_name)),
    group3 = unique(tolower(filter(translationProteinsHs, !str_detect(protein_name, "^MRP|^RPL|^RPS"), !protein_name == "")$protein_name)),
    group4 = unique(tolower(E3LigaseKK$protein_name))
  )
}

# Helper functions ----

# Named list -> two-column table for display (NULL/NA shown as "NA")
infoTable <- function(x) {
  data.frame(
    Parameter = names(x),
    Value = vapply(x, function(v) {
      if (is.null(v) || all(is.na(v))) "NA" else paste(format(v), collapse = ", ")
    }, character(1)),
    row.names = NULL
  )
}

# Normalized-abundance table -> numeric matrix (rows = protein_id, cols = samples)
abundanceMatrix <- function(df) {
  df %>%
    as.data.frame() %>%
    tibble::column_to_rownames("protein_id") %>%
    select(-protein_name) %>%
    as.matrix()
}

# Named list -> two-column table for display (NULL/NA shown as "NA")
infoTable <- function(x) {
  data.frame(
    Parameter = names(x),
    Value = vapply(x, function(v) {
      if (is.null(v) || all(is.na(v))) "NA" else paste(format(v), collapse = ", ")
    }, character(1)),
    row.names = NULL
  )
}

basicStats <- function(df){

  # Define theme to use in boxplots
  theming <- list(
    theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            plot.title = element_text(hjust=0.5))
  )


  p1 <- df %>%
    ggplot(aes(x = spectrum_file, y = psms)) +
    geom_bar(stat = "identity", fill = "black") +
    xlab("") +
    ylab("PSMs") +
    ggtitle(paste0(jobname, " PSMs per fraction")) +
    theming

  p2 <- df %>%
    ggplot(aes(x = spectrum_file, y = protein_groups)) +
    geom_bar(stat = "identity", fill = "black") +
    xlab("") +
    ylab("Protein Groups") +
    ggtitle(paste0(jobname, " Protein Groups per fraction")) +
    theming

  p <- cowplot::plot_grid(plotlist = list(p1, p2), rows = 1, cols = 2)

  return(p)

}

boxplotNormalization <- function(df){

  # Define theme to use in boxplots
  norm_boxplot <- list(
    theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  )

  p1 <- df %>%
    reshape2::melt() %>%
    ggplot(aes(x=variable, y=value)) +
    geom_boxplot() +
    ylab("Log2(Abundance)") +
    xlab("") +
    ggtitle("After Normalization") +
    norm_boxplot

  return(p1)
}

correlationPlot <- function(df){

  input_omit <- df %>%
    tibble::column_to_rownames("protein_id") %>%
    select(-protein_name) %>%
    na.omit()

  correlation <- cor(input_omit, use = "complete.obs")

  p1 <- ComplexHeatmap::Heatmap(correlation,
                                name = "Correlation",
                                column_title = "Correlation",
                                col = circlize::colorRamp2(c(min(correlation), 1), c("white", "#882255")),
                                show_row_names = TRUE,
                                show_column_names = TRUE,
                                border = TRUE)

  return(p1)
}

pcaPlot <- function(df){

  input_omit <- df %>%
    tibble::column_to_rownames("protein_id") %>%
    select(-protein_name) %>%
    na.omit()

  #compute the principal components
  data_filtered_pca <- FactoMineR::PCA(t(input_omit), graph = FALSE)
  p1 <- factoextra::fviz_eig(data_filtered_pca, addlabels=TRUE)

  #extract the PCA scores for dim 1 and dim 2 so we can make our own plots.
  scores <- as.data.frame(data_filtered_pca$ind$coord) |>
    tibble::rownames_to_column(var = "Replicates") %>%
    mutate(Group = stringr::str_remove(Replicates, "_[^_]*$"))
  dim1_score <- round(p1$data$eig[1], digits = 1)
  dim2_score <- round(p1$data$eig[2], digits = 1)

  #plots for PCA
  p2 <- ggplot(scores, aes(x=Dim.1, y = Dim.2, color=Group, label = Replicates)) +
    geom_point(size = 4) +
    ggrepel::geom_text_repel(show.legend = F) +
    scale_color_manual(values = ColorPalette$Hex) +
    ylab(paste0("PCA Dim.2 (", dim2_score, "%)")) +
    xlab(paste0("PCA Dim.1 (", dim1_score, "%)")) +
    theme_classic() +
    theme(legend.position = "bottom") +
    ggtitle("PCA")

  return(p2)
}

# CV (%) per protein within each group, computed on the LINEAR scale
# (abundances are log2, so back-transform first - SD/mean of log values is not a CV).
# Proteins need >= min_n quantified replicates in the group.
cvPlot <- function(df, min_n = 2) {
  m      <- abundanceMatrix(df)
  groups <- sampleGroup(colnames(m))

  cv <- bind_rows(lapply(unique(groups), function(g) {
    x <- 2^m[, groups == g, drop = FALSE]
    n <- rowSums(!is.na(x))
    data.frame(Group = g,
               CV = ifelse(n >= min_n,
                           100 * apply(x, 1, sd, na.rm = TRUE) / rowMeans(x, na.rm = TRUE),
                           NA_real_))
  })) %>%
    filter(!is.na(CV)) %>%
    mutate(Group = factor(Group, levels = sort(unique(Group))))

  med <- cv %>% group_by(Group) %>% summarise(med = median(CV), .groups = "drop")

  ggplot(cv, aes(x = Group, y = CV, fill = Group)) +
    geom_violin(alpha = 0.6, colour = NA) +
    geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
    geom_hline(yintercept = 20, linetype = "dashed", colour = "grey50") +  # visual guide only
    geom_text(data = med,
              aes(x = Group, y = med, label = paste0(round(med, 1), "%")),
              nudge_x = 0.28, size = 3.5, inherit.aes = FALSE) +
    scale_fill_manual(values = ColorPalette$Hex) +
    coord_cartesian(ylim = c(0, quantile(cv$CV, 0.99))) +   # trim extreme tail for readability
    labs(x = NULL, y = "CV (%)", caption = "Dashed line = 20% CV") +
    theme_classic() +
    theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))
}


# Boxplot of normalized abundance for one or more proteins, faceted by
# protein, colored/grouped by sample group (derived from column names, same
# convention as pcaPlot()'s Group derivation).
proteinBoxplot <- function(df, genes, ncol = 3) {

  # Keep only the selected proteins (case-insensitive match)
  plot_data <- df %>%
    filter(tolower(protein_name) %in% tolower(genes))

  if (nrow(plot_data) == 0) return(NULL)

  # Reshape wide (one column per sample) -> long (one row per sample/protein)
  plot_data <- plot_data %>%
    select(-protein_id) %>%
    pivot_longer(cols = -protein_name, names_to = "sample", values_to = "abundance") %>%
    # Derive group by stripping the trailing replicate number, with or
    # without an underscore before it - e.g. "C1"/"C2" -> "C", and
    # "KO_1"/"KO_2" -> "KO". (pcaPlot()'s "_[^_]*$" regex only strips an
    # underscore-delimited suffix, so it leaves "C1"/"C2" as two separate
    # groups instead of pooling them - this version handles both schemes.)
    mutate(Group = stringr::str_remove(sample, "_?[0-9]+$"))

  # Force alphabetical ordering of groups on the x-axis (by sample name,
  # not by first-appearance order in the data) - ggplot's default factor
  # conversion for a character x is already alphabetical, but this makes
  # it explicit and immune to any future upstream reordering of `df`.
  plot_data <- plot_data %>%
    mutate(Group = factor(Group, levels = sort(unique(Group))))

  p <- ggplot(plot_data, aes(x = Group, y = abundance, color = Group)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.5) +
    geom_jitter(width = 0.15, size = 1.5, alpha = 0.8) +
    scale_color_manual(values = ColorPalette$Hex) +
    facet_wrap(~ protein_name, ncol = ncol, scales = "free_y") +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "none",
      strip.text = element_text(face = "bold")
    ) +
    ylab("Log2(Normalized Abundance)") +
    xlab("")

  return(p)
}

volcanoPlot <- function(df, genes_to_highlight, genes_to_label, contrast_name, n_top = 10) {

  # Only plot msqrob DEA + MSDAP's differential_detection results - other
  # dea_algorithm rows (e.g. deqms, msempire) present in the long table are
  # excluded here regardless of what else is in the data.
  plot_data <- df %>%
    filter(contrast == contrast_name,
           dea_algorithm %in% c("msqrob", "differential_detection"),
           !is.na(logFC),
           !is.na(adj.P.Val))

  # ALWAYS calculate top proteins
  top_down <- plot_data %>%
    filter(logFC < 0) %>%
    arrange(adj.P.Val) %>%
    slice_min(logFC, n = n_top) %>%
    pull(protein_name)

  top_up <- plot_data %>%
    filter(logFC > 0) %>%
    arrange(adj.P.Val) %>%
    slice_max(logFC, n = n_top) %>%
    pull(protein_name)

  # Color ALL genes from the list (even non-significant)
  if(length(genes_to_highlight) == 0) {
    plot_data <- plot_data %>%
      mutate(
        highlight = case_when(
          protein_name %in% top_down ~ "Top",
          protein_name %in% top_up ~ "Top",
          TRUE ~ "Other"
        )
      )
  } else {
    # User has selected proteins - color all of them
    # Case-insensitive match (see validated_genes() for why: gene_groups
    # entries are lowercase, protein_name keeps its original case).
    plot_data <- plot_data %>%
      mutate(
        highlight = case_when(
          tolower(protein_name) %in% tolower(genes_to_highlight) ~ "User Selected",
          TRUE ~ "Other"
        )
      )
  }

  # Separate data by category
  other_data <- plot_data %>% filter(highlight == "Other")
  top_data <- plot_data %>% filter(highlight == "Top")
  user_data <- plot_data %>% filter(highlight == "User Selected")

  # Base plot with grey points first
  p <- ggplot(plot_data, aes(x = logFC, y = -log10(adj.P.Val))) +
    geom_point(data = other_data, color = "#BBBBBB", alpha = 0.6, size = 1.5) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
    theme_classic() +
    theme(legend.position = "right",
          plot.title = element_text(size = 14, hjust = 0.5),
          axis.text = element_text(size = 12, hjust = 0.5)) +
    ggtitle(contrast_name) +
    ylab("-Log10(Adj.P.Val)") +
    xlab("Log2(FC)")

  # Add top proteins if present
  if(nrow(top_data) > 0) {
    p <- p + geom_point(data = top_data, color = "#117733", alpha = 0.8, size = 2.5)
  }

  # Add user-selected proteins if present (on top!) - ALL of them colored
  if(nrow(user_data) > 0) {
    p <- p + geom_point(data = user_data, color = "#AA4499", alpha = 0.9, size = 3)
  }

  # ONLY LABEL the significant ones from genes_to_label
  labeled_data <- plot_data %>%
    filter(protein_name %in% genes_to_label | highlight == "Top")

  if(nrow(labeled_data) > 0) {

    if(species == "Dr"){
    p <- p +
      geom_label_repel(
        data = labeled_data,
        aes(label = tools::toTitleCase(protein_name)),
        color = ifelse(labeled_data$highlight == "Top", "#117733", "#AA4499"),
        min.segment.length = 0,
        max.overlaps = 20,
        size = 3,
        show.legend = FALSE
      )
    } else {
      p <- p +
        geom_label_repel(
          data = labeled_data,
          aes(label = protein_name),
          color = ifelse(labeled_data$highlight == "Top", "#117733", "#AA4499"),
          min.segment.length = 0,
          max.overlaps = 20,
          size = 3,
          show.legend = FALSE
        )
    }
  }

  return(p)
}

# Interactive counterpart to volcanoPlot() - no top-N labeling logic here,
# since this version is only driven by the gene-group radio buttons (no text
# box, no top-N slider). Hover tooltip shows protein name, logFC, adj.P.Val.
volcanoPlotly <- function(df, genes_to_highlight, contrast_name) {

  plot_data <- df %>%
    filter(contrast == contrast_name,
           dea_algorithm %in% c("msqrob", "differential_detection"),
           !is.na(logFC),
           !is.na(adj.P.Val)) %>%
    mutate(
      highlight = if (length(genes_to_highlight) == 0) {
        "Other"
      } else {
        case_when(
          tolower(protein_name) %in% tolower(genes_to_highlight) ~ "Selected",
          TRUE ~ "Other"
        )
      },
      tooltip_text = paste0(
        "Protein: ", protein_name,
        "<br>Log2FC: ", round(logFC, 3),
        "<br>Adj. P-Val: ", formatC(adj.P.Val, format = "e", digits = 2)
      )
    )

  color_map <- c("Other" = "#BBBBBB", "Selected" = "#AA4499")

  plotly::plot_ly(
    data = plot_data,
    x = ~logFC,
    y = ~-log10(adj.P.Val),
    text = ~tooltip_text,
    hoverinfo = "text",
    type = "scatter",
    mode = "markers",
    color = ~highlight,
    colors = color_map,
    marker = list(size = 8, opacity = 0.7)
  ) %>%
    plotly::layout(
      title = list(text = contrast_name, x = 0.5),
      xaxis = list(title = "Log2(FC)", zeroline = FALSE),
      yaxis = list(title = "-Log10(Adj.P.Val)", zeroline = FALSE),
      showlegend = FALSE,
      shapes = list(
        list(type = "line", x0 = -1, x1 = -1, y0 = 0, y1 = 1, yref = "paper",
             line = list(dash = "dash", color = "grey")),
        list(type = "line", x0 = 1, x1 = 1, y0 = 0, y1 = 1, yref = "paper",
             line = list(dash = "dash", color = "grey")),
        list(type = "line", x0 = 0, x1 = 1, xref = "paper",
             y0 = -log10(0.05), y1 = -log10(0.05),
             line = list(dash = "dash", color = "grey"))
      )
    )
}

# Saintq dot plot
dotPlot <- function(df, ribo = FALSE) {

  if (ribo) df <- df %>% filter(Prey %in% ribosomeProteinsHs$protein_name)

  # test if we have too many proteins considered enriched
  rows <- df %>%
    filter(BFDR <= 0.01 & log2FC >= 1) %>%
    nrow()

  if (rows > 150) {
    df <- df %>%
      filter(BFDR <= 0.01 & log2FC >= 1) %>%
      dplyr::slice_max(log2FC, n = 150)
  } else {
    df <- df %>%
      filter(BFDR <= 0.01 & log2FC >= 1)
  }

  p <- df %>%
    ggplot(aes(x = Bait, y = Prey)) +
    geom_point(
      aes(
        size = log2_abund, # log2 abundance
        fill = rel_abund), # %
      shape = 21,
      stroke = 0.5) +
    scale_fill_viridis_c(option = "mako", direction = -1,
                         name = "Relative\nAbundance (%)") +
    scale_size_continuous(range = c(0.5, 5),
                          name = "Log2 mean\nabundance") +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          axis.title = element_blank(),
          panel.grid.major = element_line(colour = "grey92"),
          plot.title = element_text(hjust = 0.5)) +
    ggtitle("SAINTq Interactors (BFDR <= 0.01 & log2FC >= 1)")

  return(p)
}

interactor_tabs <- if (saintq_mode) list(
  nav_panel(
    title = "SAINTq Enrichment",
    navset_pill(
      nav_panel(title = "Dot plot all",
                p(),
                p("SAINTq enrichment is calculated based on individual baits to the negative control background.\n
                  It does not account for differential enrichment between samples, but rather per individual sample."),
                p(),
                plotOutput("saintq", height = "11in", width = "8in"),
                div(
                  style = "text-align: left; margin-top: 15px;",
                  downloadButton("saintq_png", "PNG"),
                  downloadButton("saintq_pdf", "PDF")
                )
      ),
      nav_panel(title = "Dot plot ribosomal proteins",
                p(),
                p("SAINTq enrichment is calculated based on individual baits to the negative control background.\n
                  It does not account for differential enrichment between samples, but rather per individual sample."),
                p(),
                plotOutput("saintq_ribo", height = "6in", width = "4in"),
                div(
                  style = "text-align: left; margin-top: 15px;",
                  downloadButton("saintq_ribo_png", "PNG"),
                  downloadButton("saintq_ribo_pdf", "PDF")
                )
      )
    )
  )
) else list()

# Per-protein mean abundance by subunit and group (box + jittered points)
riboAbundancePlotly <- function(ribo_long) {

  # Mean per protein within each group, labeled by subunit_group
  plot_data <- ribo_long %>%
    group_by(group, subunit, protein_id, protein_name) %>%
    summarize(mean = mean(value, na.rm = TRUE), .groups = "drop") %>%
    mutate(type = paste0(subunit, "_", group),
           tooltip_text = paste0("Protein: ", protein_name,
                                 "<br>Mean log2(abundance): ", round(mean, 3)))

  plotly::plot_ly(
    data = plot_data,
    x = ~type,
    y = ~mean,
    color = ~subunit,
    colors = subunit_cols,
    type = "box",
    boxpoints = "all", jitter = 0.5, pointpos = 0,   # show every protein as a jittered point
    text = ~tooltip_text,
    hoverinfo = "text",
    line = list(color = "black", width = 1),
    marker = list(size = 7, opacity = 0.8, line = list(color = "black", width = 0.5))
  ) %>%
    plotly::layout(
      title = list(text = "Abundance differences per ribosomal protein", x = 0.5),
      xaxis = list(title = ""),
      yaxis = list(title = "Mean log2(abundance)", zeroline = FALSE),
      showlegend = FALSE
    ) %>%
    plotly::config(toImageButtonOptions = list(format = "png", scale = 3,
                                               filename = paste0(jobname, "_ribo_abundance")))
}

# 40S/60S ratio per sample, normalized to the mean of the control group
riboRatioData <- function(ribo_long) {

  ratio <- ribo_long %>%
    group_by(sample, group, subunit) %>%
    summarize(mean = mean(value, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = subunit, values_from = mean) %>%
    mutate(log2_ratio = `40S` - `60S`)   # log2 space: difference = ratio

  ctrl_mean <- mean(ratio$log2_ratio[ratio$group == control_group])

  ratio %>% mutate(delta_ratio = 2^(log2_ratio - ctrl_mean))
}

# Bar plot (mean ± SEM) with individual samples overlaid
riboRatioPlotly <- function(ribo_long) {

  ratio <- riboRatioData(ribo_long)
  lvls  <- levels(ratio$group)
  cols  <- setNames(group_cols[seq_along(lvls)], lvls)

  # Mean and SEM per group; x is numeric (0-based) so points can be offset from the bars
  bar <- ratio %>%
    group_by(group) %>%
    summarize(mean_ratio = mean(delta_ratio),
              sem = sd(delta_ratio) / sqrt(n()),
              .groups = "drop") %>%
    mutate(x = as.integer(group) - 1,
           tooltip_text = paste0(group, "<br>Mean: ", round(mean_ratio, 3),
                                 "<br>SEM: ", round(sem, 3)))

  # Deterministic jitter: spread replicates evenly around the bar center
  points <- ratio %>%
    group_by(group) %>%
    mutate(x = as.integer(group) - 1 + (row_number() - (n() + 1) / 2) * 0.1) %>%
    ungroup() %>%
    mutate(tooltip_text = paste0("Sample: ", sample,
                                 "<br>Ratio: ", round(delta_ratio, 3)))

  plotly::plot_ly() %>%
    # Bars with SEM error bars
    plotly::add_bars(
      data = bar, x = ~x, y = ~mean_ratio,
      marker = list(color = unname(cols[as.character(bar$group)])),
      error_y = list(type = "data", array = bar$sem, color = "black", thickness = 1.2, width = 6),
      text = ~tooltip_text, hoverinfo = "text"
    ) %>%
    # Individual samples
    plotly::add_markers(
      data = points, x = ~x, y = ~delta_ratio,
      marker = list(size = 10, color = unname(cols[as.character(points$group)]),
                    line = list(color = "black", width = 0.8)),
      text = ~tooltip_text, hoverinfo = "text"
    ) %>%
    plotly::layout(
      title = list(text = "40S/60S subunit ratios", x = 0.5),
      xaxis = list(title = "", tickvals = bar$x, ticktext = as.character(bar$group), zeroline = FALSE),
      yaxis = list(title = "40S/60S ratio", zeroline = FALSE),
      showlegend = FALSE,
      shapes = list(   # dashed line at ratio = 1
        list(type = "line", x0 = 0, x1 = 1, xref = "paper", y0 = 1, y1 = 1,
             line = list(dash = "dash", color = "black"))
      )
    ) %>%
    plotly::config(toImageButtonOptions = list(format = "png", scale = 3,
                                               filename = paste0(jobname, "_ribo_ratio")))
}

# UI ----
ui <- page_navbar(
  title = jobname,
  bg = "#44AA99",
  inverse = TRUE,

  # Add custom CSS
  tags$style(HTML("
    .nav-pills .nav-link {
      background-color: white;
      color: #333333;
      margin-right: 5px;
    }
    .nav-pills .nav-link.active {
      background-color: #44AA99;
      color: white;
    }
    .nav-pills .nav-link:hover {
      background-color: #66CCBB;
      color: white;
    }
  ")),

  ##########################
  # First page with QC plots
  ##########################
  nav_panel(
    title = "QC",
    navset_pill(
        nav_panel(title = "Basic MS Stats",
                  p(),
                  p("For TMT experiments we expect between 8k-12k PSMs and between 1.5k-2.5k protein groups per fraction."),
                  p(),
                  plotOutput("basic_stats", height = "600px", width = "1200px"),
                  div(
                    style = "text-align: left; margin-top: 15px;",
                    downloadButton("stats_png", "PNG"),
                    downloadButton("stats_pdf", "PDF")
                  )
                ),
        nav_panel(title = "Chromatograms",
                  navset_pill(
                    !!!lapply(chromatogram_groups, function(grp) {
                      files <- chromatogram_files_by_group[[grp]]

                      # Fallback message instead of a blank page if a group
                      # has no chromatograms (e.g. a run with no blanks).
                      content <- if (length(files) == 0) {
                        list(p(paste0("No chromatograms found for ", grp, ".")))
                      } else {
                        lapply(files, function(f) img(src = f, width = "50%"))
                      }

                      nav_panel(title = grp, !!!content)
                    })
                  )
                ),
        nav_panel(title = "Normalized Abundance",
                  p(),
                  p("Ideally, all boxplots have a similar distribution between replicates after normalization."),
                  p(),
                  plotOutput("norm_boxplot", height = "600px", width = "600px"),
                  div(
                    style = "text-align: left; margin-top: 15px;",
                    downloadButton("normalization_png", "PNG"),
                    downloadButton("normalization_pdf", "PDF")
                    )
                  ),
        nav_panel(title = "Correlation Plot",
                  p(),
                  p("Ideally, all replicates from the same group should cluster together and have > 0.9 correlation coefficient. For proteomics data it is not unusual to consider > 0.8 or even > 0.7 as good correlation between replicates."),
                  p(),
                  plotOutput("cor_plot", height = "600px", width = "600px"),
                  div(
                    style = "text-align: left; margin-top: 15px;",
                    downloadButton("correlation_png", "PNG"),
                    downloadButton("correlation_pdf", "PDF")
                    )
                  ),
        nav_panel(title = "PCA",
                  p(),
                  p("Ideally, groups should cluster together. If there is technical variance you might see replicates clustering together instead, which represents a problem for downstream analyses.
                    If that’s the case, one might decide to get rid of a weird replicate. Alternatively, one might want to correct the bacth effect by applying something like proBatch."),
                  p(),
                  plotOutput("pca_plot", height = "600px", width = "600px"),
                  div(
                    style = "text-align: left; margin-top: 15px;",
                    downloadButton("PCA_png", "PNG"),
                    downloadButton("PCA_pdf", "PDF")
                    )
                  )
    ),
  ),

  ##########################
  # Second page with Visualization plots
  ##########################
  nav_panel(
    title = "Volcano Plots",

    # Sidebar settings
    layout_sidebar(
      sidebar = sidebar(
        width = 350,

        # Text box to highlight speific proteins
        textAreaInput(
          "protein",
          value = "",
          label = "Enter proteins (one per line)",
          placeholder = "RPS19\nRPS9\nRPL10",
          rows = 10
        ),

        # Radio buttons for predefined gene groups
        radioButtons(
          "gene_group",
          "Highlight gene group:",
          choices = c(
            "None" = "none",
            "Ribosomal Proteins" = "group1",
            "Biogenesis Factors" = "group2",
            "Translation Factors" = "group3",
            "E3 Ligases" = "group4"
          ),
          selected = "none"
        ),

        # Slider to select how many Top proteins to show in volcano plot
        sliderInput(
          "n_proteins",
          "Top proteins to show:",
          min = 5,
          max = 50,
          value = 10,
          step = 5
        ),

        uiOutput("warning_message")

      ),

      # Main part of page settings
      navset_pill(

        # Recursively checks all contrast names and creates a separate panel for each
        !!!lapply(contrast_list, function(contrast_name) {
          safe_name <- gsub("[^[:alnum:]]", "_", contrast_name)
          nav_panel(
            title = contrast_name,
            # Volcano plots
            plotOutput(paste0("volcano_", safe_name), height = "600px", width = "600px"),
            # Plot download buttons
            div(
              style = "text-align: left; margin-top: 15px;",
              downloadButton(paste0("download_png_", safe_name), "PNG"),
              downloadButton(paste0("download_pdf_", safe_name), "PDF")
            ),

            p("This table updates based on the highlighted proteins."),
            p("To download the full table with all data points go to the 'Download results' tab above."),

            # Table of Top proteins
            h4("Highlighted Proteins", style = "margin-top: 10px;"),
            div(
              style = "margin-bottom: 3px;",
              selectInput(paste0("table_format_", safe_name),
                          "Format:",
                          choices = c("Excel" = "xlsx", "CSV" = "csv"),
                          width = "100px"),
              downloadButton(paste0("download_table_", safe_name), "Download Table")
            ),
            # Table
            tableOutput(paste0("table_", safe_name))
          )
        })
      )
      )
    ),

  ##########################
  # Interactive volcano plot page
  # Same gene-group lists as the Visualization tab, but no text box and no
  # top-N slider - only the radio buttons drive highlighting here.
  ##########################
  nav_panel(
    title = "Interactive Volcano",

    layout_sidebar(
      sidebar = sidebar(
        width = 350,

        # Radio buttons for predefined gene groups (same groups/order as
        # the Visualization tab, but with an "_ly" suffixed input ID so it
        # doesn't share state with input$gene_group)
        radioButtons(
          "gene_group_ly",
          "Highlight gene group:",
          choices = c(
            "None" = "none",
            "Ribosomal Proteins" = "group1",
            "Biogenesis Factors" = "group2",
            "Translation Factors" = "group3",
            "E3 Ligases" = "group4"
          ),
          selected = "none"
        ),

        uiOutput("warning_message_ly")
      ),

      navset_pill(
        !!!lapply(contrast_list, function(contrast_name) {
          safe_name <- gsub("[^[:alnum:]]", "_", contrast_name)
          nav_panel(
            title = contrast_name,
            plotly::plotlyOutput(paste0("volcano_ly_", safe_name), height = "600px", width = "600px")
          )
        })
      )
    )
  ),

  ##########################
  # saintq enrichment (optional)
  ##########################
  !!!interactor_tabs,

  ##########################
  # Ribosome ratio plots
  ##########################
  nav_panel(
    title = "Ribosome Ratios",
    navset_pill(
      nav_panel(title = "Abundance per protein",
                p(),
                p("Mean log2 abundance of each ribosomal protein, split by subunit and group. Hover over a point to see the protein."),
                plotlyOutput("ribo_abundance", height = "600px", width = "800px"),
                div(style = "text-align: left; margin-top: 15px;",
                    downloadButton("ribo_abundance_html", "Interactive HTML"))
      ),
      nav_panel(title = "40S/60S ratio",
                p(),
                p(paste0("40S/60S ratio per sample, normalized to the mean of the '", control_group, "' group (dashed line = 1). Bars show mean ± SEM.")),
                plotlyOutput("ribo_ratio", height = "600px", width = "600px"),
                div(style = "text-align: left; margin-top: 15px;",
                    downloadButton("ribo_ratio_html", "Interactive HTML"))
      )
    )
  ),

  ##########################
  # Protein Boxplots page
  # Same gene-group/manual-list priority pattern as the Visualization tab
  # (group beats manual text list), but plotted against normalized
  # abundance per sample/replicate rather than DEA fold-change stats.
  ##########################
  nav_panel(
    title = "Protein Boxplots",

    layout_sidebar(
      sidebar = sidebar(
        width = 350,

        # Manual protein list (used only when no gene group is selected)
        textAreaInput(
          "protein_box",
          value = "",
          label = "Enter proteins (one per line)",
          placeholder = "RPS19\nRPS9\nRPL10",
          rows = 10
        ),

        # Pre-defined gene group selector (reuses the same gene_groups list
        # already built at app startup for the Visualization tab)
        radioButtons(
          "gene_group_box",
          "Or select a gene group:",
          choices = c(
            "None (use text list)" = "none",
            "Ribosomal Proteins"   = "group1",
            "Biogenesis Factors"   = "group2",
            "Translation Factors"  = "group3",
            "E3 Ligases"           = "group4"
          ),
          selected = "none"
        ),

        # Layout control for the facet grid
        sliderInput(
          "ncol_box",
          "Plots per row:",
          min = 1, max = 6, value = 3, step = 1
        ),

        uiOutput("warning_message_box")
      ),

      plotOutput("protein_boxplot", height = "700px", width = "900px"),
      div(
        style = "text-align: left; margin-top: 15px;",
        downloadButton("boxplot_png", "PNG"),
        downloadButton("boxplot_pdf", "PDF")
      )
    )
  ),

  ##########################
  # Third page with unique proteins
  ##########################

  nav_panel(
    title = "Unique Proteins",
    p("All comparative plots exclude unique modified sites/proteins since they cannot perform statistics on things that are present in one sample but not in another. These are still interesting candidates and are summarized in the list below."),
    p("Be mindful that the pipeline defines sites/proteins that are not found in at least 2 replicates as not expressed in the samples. Therefore, unique sites/proteins might come from things that were present in just one replicate rather than completely not present in a certain sample."),
    div(
      style = "text-align: left; margin-top: 15px;",
      downloadButton("unique_table", "Download Table")
      ),
    DT::dataTableOutput("unique_prot")
  ),

  ##########################
  # Fourth page with full results download
  ##########################

  nav_panel(
    title = "Download results",
    p(paste0("This ShinyApp uses as a base the ", jobname, "_results.xlsx file, where all data is compiled after analysis and can be downloaded below.")),
    p("Descriptions of each sheet included in the document can be found in the first page “Description” of the excel file."),
    div(
      style = "text-align: left; margin-top: 15px;",
      downloadButton("download_zip", "Download all results")
      )
  ),

  ##########################
  # Run info page (reproducibility)
  ##########################
  nav_panel(
    title = "Run Info",
    p("Software versions and settings recorded by the pipeline when this analysis was run."),
    layout_columns(
      card(card_header("FragPipe software versions"), tableOutput("ri_upstream")),
      card(card_header("MSDAP"), tableOutput("ri_summary")),
      card(card_header("MSDAP analysis settings"), tableOutput("ri_params"))
    ),
    card(
      card_header("FragPipe workflow settings"),
      DT::dataTableOutput("ri_workflow")
    ),
    div(style = "text-align: left; margin-top: 15px;",
        downloadButton("ri_json", "Download run_info.json"))
  ),

  nav_spacer()
)

# Server ----
server <- function(input, output, session) {

  ##########################
  # Reactives for QC plots
  ##########################

  # Render normalization boxplot
  output[["basic_stats"]] <- renderPlot({
    basicStats(stats)
  })

  # Download handler for PNG
  output[["stats_png"]] <- downloadHandler(
    filename = function() {
      paste0(jobname, "_stats_", Sys.Date(), ".png")
    },
    content = function(file) {
      p <- basicStats(stats)
      ggsave(file, plot = p, width = 6, height = 4, dpi = 300)
    }
  )

  # Download handler for PDF
  output[["stats_pdf"]] <- downloadHandler(
    filename = function() {
      paste0(jobname, "_stats_", Sys.Date(), ".pdf")
    },
    content = function(file) {
      p <- basicStats(stats)
      ggsave(file, plot = p, width = 6, height = 4, dpi = 300)
    }
  )

  # Render normalization boxplot
  output[["norm_boxplot"]] <- renderPlot({
    boxplotNormalization(norm)
  })

  # Download handler for PNG
  output[["normalization_png"]] <- downloadHandler(
    filename = function() {
      paste0(jobname, "_normalized_", Sys.Date(), ".png")
    },
    content = function(file) {
      p <- boxplotNormalization(norm)
      ggsave(file, plot = p, width = 6, height = 4, dpi = 300)
    }
  )

  # Download handler for PDF
  output[["normalization_pdf"]] <- downloadHandler(
    filename = function() {
      paste0(jobname, "_normalized_", Sys.Date(), ".pdf")
    },
    content = function(file) {
      p <- boxplotNormalization(norm)
      ggsave(file, plot = p, width = 6, height = 4, dpi = 300)
    }
  )

  # Render correlation plot
  output[["cor_plot"]] <- renderPlot({
    correlationPlot(norm)
  })

  # Download handler for PNG
  output[["correlation_png"]] <- downloadHandler(
    filename = function() {
      paste0(jobname, "_correlation_", Sys.Date(), ".png")
    },
    content = function(file) {
      png(filename = file, width = 6, height = 4, units = "in", res=300)
      print(correlationPlot(norm))
      dev.off()
    },
    contentType = "image/png"
  )

  # Download handler for PDF
  output[["correlation_pdf"]] <- downloadHandler(
    filename = function() {
      paste0(jobname, "_correlation_", Sys.Date(), ".pdf")
    },
    content = function(file) {
      pdf(file = file, width = 6, height = 4)
      print(correlationPlot(norm))  # Add print() in case it's a ggplot
      dev.off()
    },
    contentType = "application/pdf"  # Explicitly set content type
  )

  # Render PCA plot
  output[["pca_plot"]] <- renderPlot({
    pcaPlot(norm)
  })

  # Download handler for PNG
  output[["PCA_png"]] <- downloadHandler(
    filename = function() {
      paste0(jobname, "_PCA_", Sys.Date(), ".png")
    },
    content = function(file) {
      p <- pcaPlot(norm)
      ggsave(file, plot = p, width = 6, height = 4, dpi = 300)
    }
  )

  # Download handler for PDF
  output[["PCA_pdf"]] <- downloadHandler(
    filename = function() {
      paste0(jobname, "_PCA_", Sys.Date(), ".pdf")
    },
    content = function(file) {
      p <- pcaPlot(norm)
      ggsave(file, plot = p, width = 6, height = 4, dpi = 300)
    }
  )

  ##########################
  # Reactives for volcano plots and tables
  ##########################

  # Create selected_genes reactive
  selected_genes <- reactive({
    # Priority 1: Check if a gene group is selected
    if (input$gene_group != "none") {
      return(gene_groups[[input$gene_group]])
    }

    # Priority 2: Check manual text input
    if (!is.null(input$protein) && input$protein != "") {
      gene_list <- trimws(unlist(strsplit(input$protein, "\n")))
      gene_list <- gene_list[gene_list != ""]
      return(gene_list)
    }

    # Priority 3: Return empty if using top N
    return(character(0))
  })

  # Validate against available proteins
  validated_genes <- reactive({
    genes <- selected_genes()

    if(length(genes) == 0) {
      return(character(0))
    }

    available_genes <- unique(df$protein_name)
    # Case-insensitive match: gene_groups are stored lowercase, but
    # df$protein_name keeps its original case - a plain %in% here would
    # silently fail every gene-group lookup (they'd never validate, and
    # volcanoPlot() would fall back to its "no selection" top-N branch).
    valid <- genes[tolower(genes) %in% tolower(available_genes)]
    invalid <- genes[!tolower(genes) %in% tolower(available_genes)]

    # Create reactive warning message
    output$warning_message <- renderUI({
      # Your code that generates 'invalid' vector

      if(length(invalid) > 0) {
        div(
          style = "color: black; font-weight: regular; margin-top: 10px; font-size: 10px",
          paste("⚠ Proteins not found:", paste(invalid, collapse = ", "))
        )
      } else {
        NULL  # Show nothing if no invalid proteins
      }
    })

    return(valid)
  })

  # Generate individual contrast plots
  lapply(contrast_list, function(contrast_name) {
    safe_name <- gsub("[^[:alnum:]]", "_", contrast_name)

    # Render plot with n_top parameter
    output[[paste0("volcano_", safe_name)]] <- renderPlot({
      genes_to_color <- validated_genes()  # ALL genes from list (colored)
      genes_to_label <- highlighted_proteins() %>%  # Only significant (labeled)
        filter(Regulation != "Non-significant") %>%
        pull(protein_name)

      n <- input$n_proteins
      volcanoPlot(df, genes_to_color, genes_to_label, contrast_name, n_top = n)
    })

    # Download handler for PNG
    output[[paste0("download_png_", safe_name)]] <- downloadHandler(
      filename = function() {
        paste0(jobname, "_", contrast_name, "_", Sys.Date(), ".png")
      },
      content = function(file) {
        genes_to_color <- validated_genes()
        genes_to_label <- highlighted_proteins() %>%
          filter(Regulation != "Non-significant") %>%
          pull(protein_name)
        n <- input$n_proteins
        p <- volcanoPlot(df, genes_to_color, genes_to_label, contrast_name, n_top = n)
        ggsave(file, plot = p, width = 10, height = 8, dpi = 300)
      }
    )

    # Download handler for PDF
    output[[paste0("download_pdf_", safe_name)]] <- downloadHandler(
      filename = function() {
        paste0(jobname, "_", contrast_name, "_", Sys.Date(), ".pdf")
      },
      content = function(file) {
        genes_to_color <- validated_genes()
        genes_to_label <- highlighted_proteins() %>%
          filter(Regulation != "Non-significant") %>%
          pull(protein_name)
        n <- input$n_proteins
        p <- volcanoPlot(df, genes_to_color, genes_to_label, contrast_name, n_top = n)
        ggsave(file, plot = p, width = 10, height = 8)
      }
    )

    # Modified reactive expression
    highlighted_proteins <- reactive({
      # Same restriction as volcanoPlot(): keep only msqrob + differential_detection
      contrast_data <- df %>%
        filter(contrast == contrast_name,
               dea_algorithm %in% c("msqrob", "differential_detection")) %>%
        arrange(adj.P.Val)

      # Priority 1: Check if a gene group is selected
      if (input$gene_group != "none") {
        gene_list <- gene_groups[[input$gene_group]]

        contrast_data %>%
          filter(tolower(protein_name) %in% tolower(gene_list)) %>%
          select(protein_name, logFC, adj.P.Val) %>%
          mutate(Regulation = case_when(
            abs(logFC) >= 1 & adj.P.Val <= 0.05 & logFC > 0 ~ "Up",
            abs(logFC) >= 1 & adj.P.Val <= 0.05 & logFC < 0 ~ "Down",
            TRUE ~ "Non-significant"
          ))

        # Priority 2: Check manual text input
      } else if (!is.null(input$protein) && input$protein != "") {
        gene_list <- trimws(unlist(strsplit(input$protein, "\n")))
        gene_list <- gene_list[gene_list != ""]

        contrast_data %>%
          filter(tolower(protein_name) %in% tolower(gene_list)) %>%
          select(protein_name, logFC, adj.P.Val) %>%
          mutate(Regulation = ifelse(logFC > 0, "Up", "Down"))

        # Priority 3: Default to top N from slider
      } else {
        n <- input$n_proteins

        top_down <- contrast_data %>%
          filter(logFC < 0,
                 abs(logFC) >= 1,
                 adj.P.Val <= 0.05) %>%
          slice_min(logFC, n = n) %>%
          select(protein_name, logFC, adj.P.Val) %>%
          mutate(Regulation = "Down")

        top_up <- contrast_data %>%
          filter(logFC > 0,
                 abs(logFC) >= 1,
                 adj.P.Val <= 0.05) %>%
          slice_max(logFC, n = n) %>%
          select(protein_name, logFC, adj.P.Val) %>%
          mutate(Regulation = "Up")

        bind_rows(top_down, top_up)
      }
    })

    # Rendering Table
    output[[paste0("table_", safe_name)]] <- renderTable({
      highlighted_proteins() %>%
        arrange(desc(Regulation), desc(abs(logFC))) %>%
        mutate(
          logFC = round(logFC, 3),
          adj.P.Val = formatC(adj.P.Val, format = "e", digits = 2)
        ) %>%
        rename(
          `Protein` = protein_name,
          `Log2 FC` = logFC,
          `Adj. P-Value` = adj.P.Val
        )
    }, striped = TRUE, hover = TRUE)

    # Download handler for table
    output[[paste0("download_table_", safe_name)]] <- downloadHandler(
      filename = function() {
        paste0(jobname, "_", contrast_name, "_highlighted_proteins_", Sys.Date(), ".csv")
      },
      content = function(file) {
        table_data <- highlighted_proteins() %>%
          arrange(desc(Regulation), desc(abs(logFC))) %>%
          mutate(
            logFC = round(logFC, 3),
            adj.P.Val = formatC(adj.P.Val, format = "e", digits = 2)
          ) %>%
          rename(
            `Protein` = protein_name,
            `Log2 FC` = logFC,
            `Adj. P-Value` = adj.P.Val
          )

        write.csv(table_data, file, row.names = FALSE)
      }
    )

  })

  ##########################
  # Reactives for interactive volcano plots
  ##########################

  # Validate the selected gene group against available proteins, same
  # case-insensitive logic as validated_genes() above. Only one input to
  # check here (input$gene_group_ly) - no manual text priority chain needed.
  validated_genes_ly <- reactive({
    if (input$gene_group_ly == "none") {
      return(character(0))
    }

    genes <- gene_groups[[input$gene_group_ly]]
    available_genes <- unique(df$protein_name)
    valid <- genes[tolower(genes) %in% tolower(available_genes)]
    invalid <- genes[!tolower(genes) %in% tolower(available_genes)]

    output$warning_message_ly <- renderUI({
      if (length(invalid) > 0) {
        div(
          style = "color: black; font-weight: regular; margin-top: 10px; font-size: 10px",
          paste("⚠ Proteins not found:", paste(invalid, collapse = ", "))
        )
      } else {
        NULL
      }
    })

    return(valid)
  })

  # Generate one interactive volcano plot per contrast
  lapply(contrast_list, function(contrast_name) {
    safe_name <- gsub("[^[:alnum:]]", "_", contrast_name)

    output[[paste0("volcano_ly_", safe_name)]] <- plotly::renderPlotly({
      volcanoPlotly(df, validated_genes_ly(), contrast_name)
    })
  })

  ##########################
  # Reactives for SAINTq plots
  ##########################

  # Render saintq dotplot
  output[["saintq"]] <- renderPlot({
    dotPlot(saint, ribo = FALSE)
  })

  # Download handler for PNG
  output[["saintq_png"]] <- downloadHandler(
    filename = function() {
      paste0(jobname, "_saintq_", Sys.Date(), ".png")
    },
    content = function(file) {
      p <- dotPlot(saint, ribo = FALSE)
      ggsave(file, plot = p, width = 8, height = 11, dpi = 300)
    }
  )

  # Download handler for PDF
  output[["saintq_pdf"]] <- downloadHandler(
    filename = function() {
      paste0(jobname, "_saintq_", Sys.Date(), ".pdf")
    },
    content = function(file) {
      p <- dotPlot(saint, ribo = FALSE)
      ggsave(file, plot = p, width = 8, height = 11, dpi = 300)
    }
  )

  # Render saintq dotplot for ribosomes
  output[["saintq_ribo"]] <- renderPlot({
    dotPlot(saint, ribo = TRUE)
  })

  # Download handler for PNG
  output[["saintq_ribo_png"]] <- downloadHandler(
    filename = function() {
      paste0(jobname, "_saintq_ribo_", Sys.Date(), ".png")
    },
    content = function(file) {
      p <- dotPlot(saint, ribo = TRUE)
      ggsave(file, plot = p, width = 4, height = 6, dpi = 300)
    }
  )

  # Download handler for PDF
  output[["saintq_ribo_pdf"]] <- downloadHandler(
    filename = function() {
      paste0(jobname, "_saintq_ribo_", Sys.Date(), ".pdf")
    },
    content = function(file) {
      p <- dotPlot(saint, ribo = TRUE)
      ggsave(file, plot = p, width = 4, height = 6, dpi = 300)
    }
  )

  ##########################
  # Reactives for ribosome ratio plots
  ##########################

  # Plot function for each output id
  ribo_plots <- list(
    ribo_abundance = riboAbundancePlotly,
    ribo_ratio     = riboRatioPlotly
  )

  # Create interactive output + standalone HTML download for each plot
  lapply(names(ribo_plots), function(id) {
    plot_fun <- ribo_plots[[id]]

    output[[id]] <- renderPlotly({
      plot_fun(ribo_long)
    })

    output[[paste0(id, "_html")]] <- downloadHandler(
      filename = function() paste0(jobname, "_", id, "_", Sys.Date(), ".html"),
      content  = function(file) {
        htmlwidgets::saveWidget(plot_fun(ribo_long), file, selfcontained = TRUE)
      }
    )
  })

  ##########################
  # Reactives for protein boxplots
  ##########################

  # Priority 1: gene group selection, Priority 2: manual text list
  selected_genes_box <- reactive({
    if (input$gene_group_box != "none") {
      return(gene_groups[[input$gene_group_box]])
    }
    if (!is.null(input$protein_box) && input$protein_box != "") {
      gene_list <- trimws(unlist(strsplit(input$protein_box, "\n")))
      return(gene_list[gene_list != ""])
    }
    return(character(0))
  })

  # Validate typed/selected genes against what's actually in the normalized
  # abundance table, and surface any typos/unmatched names as a warning
  validated_genes_box <- reactive({
    genes <- selected_genes_box()
    if (length(genes) == 0) return(character(0))

    available_genes <- unique(norm$protein_name)
    valid   <- genes[tolower(genes) %in% tolower(available_genes)]
    invalid <- genes[!tolower(genes) %in% tolower(available_genes)]

    output$warning_message_box <- renderUI({
      if (length(invalid) > 0) {
        div(
          style = "color: black; font-weight: regular; margin-top: 10px; font-size: 10px",
          paste("⚠ Proteins not found:", paste(invalid, collapse = ", "))
        )
      } else {
        NULL
      }
    })

    return(valid)
  })

  # Render the boxplot(s)
  output$protein_boxplot <- renderPlot({
    genes <- validated_genes_box()
    req(length(genes) > 0)  # avoid rendering an empty/invalid plot
    proteinBoxplot(norm, genes, ncol = input$ncol_box)
  })

  # Download handler for PNG
  output$boxplot_png <- downloadHandler(
    filename = function() paste0(jobname, "_protein_boxplots_", Sys.Date(), ".png"),
    content = function(file) {
      p <- proteinBoxplot(norm, validated_genes_box(), ncol = input$ncol_box)
      ggsave(file, plot = p, width = 10, height = 8, dpi = 300)
    }
  )

  # Download handler for PDF
  output$boxplot_pdf <- downloadHandler(
    filename = function() paste0(jobname, "_protein_boxplots_", Sys.Date(), ".pdf"),
    content = function(file) {
      p <- proteinBoxplot(norm, validated_genes_box(), ncol = input$ncol_box)
      ggsave(file, plot = p, width = 10, height = 8)
    }
  )

  ##########################
  # Reactives for unique proteins
  ##########################

  # Unique protein table
  output$unique_prot <- DT::renderDataTable({
    # Your reactive data here
    uniqueProt
  })

  output$unique_table <- downloadHandler(
    filename = paste0(jobname, "_unique_proteins.csv"),
    content = function(file) {
      file.copy(paste0("data/", jobname, "_UniqueProteins.csv"), file)
    },
    contentType = "text/csv"
  )

  ##########################
  # Reactives for downloading full results
  ##########################

  output$download_zip <- downloadHandler(
    filename = paste0(jobname, "_results.zip"),
    content = function(file) {
      file.copy(paste0("data/", jobname, "_results.zip"), file)
    },
    contentType = "application/zip"
  )

  ##########################
  # Reactives for run info
  ##########################

  # Friendly message instead of an error for jobs without a run_info.json
  need_info <- function() {
    validate(need(!is.null(run_info),
                  "No run info found for this job (it was processed before this tab existed)."))
  }

  # MSDAP: version, R version and run date
  fmt_val <- function(x) {
    if (is.null(x) || length(x) == 0) return("NULL")
    x <- paste(x, collapse = ", ")
    if (x == "") "(none)" else x
  }

  output$ri_summary <- renderTable({
    need_info()

    infoTable(c(
      list(
        "MSDAP version" = run_info$msdap$msdap_version,
        "R version"     = run_info$msdap$r_version,
        "Run date"      = run_info$msdap$run_date
      )
    ))
  }, striped = TRUE)

  output$ri_params <- renderTable({
    need_info()
    qs <- run_info$msdap$analysis_quickstart
    qs$output_dir <- NULL   # long absolute path, optional
    infoTable(lapply(qs, fmt_val))
  }, striped = TRUE)

  # FragPipe tool versions (from the "Version info:" block of the FragPipe log)
  output$ri_upstream <- renderTable({
    need_info()
    v <- run_info$upstream$fragpipe_versions
    validate(need(length(v) > 0, "No FragPipe log was found when this job was processed."))
    infoTable(v) %>% rename(Tool = Parameter, Version = Value)
  }, striped = TRUE)

  # FragPipe workflow settings (searchable table)
  output$ri_workflow <- DT::renderDataTable({
    need_info()
    w <- run_info$upstream$fragpipe_workflow
    validate(need(length(w) > 0, "No fragpipe.workflow found when this job was processed."))
    DT::datatable(data.frame(Setting = names(w), Value = unlist(w), row.names = NULL),
                  filter = "top", options = list(pageLength = 15))
  })

  output$ri_json <- downloadHandler(
    filename = paste0(jobname, "_run_info.json"),
    content  = function(file) file.copy(run_info_file, file),
    contentType = "application/json"
  )

# ending bracket
}

# Run app ----
shinyApp(ui = ui, server = server)
