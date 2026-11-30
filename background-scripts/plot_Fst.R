library(ggplot2)
library(dplyr)
library(tidyr)
library(data.table)

# ============================================================
# FST scan: LW genome
# ============================================================

setwd("~/Documents/phd-pogonus/popgen-nov-2026")

# ------------------------------------------------------------
# 1. Read chromosome lengths
# ------------------------------------------------------------

chrom_data <- read.table(
  "scaflengthsLW.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

required_length_columns <- c("chrom", "length")

if (!all(required_length_columns %in% names(chrom_data))) {
  stop(
    "scaflengthsLW.txt must contain columns named: ",
    paste(required_length_columns, collapse = ", ")
  )
}

# Retain only the 11 main chromosomes

chrom_data_chr <- chrom_data %>%
  filter(grepl("^CHR([1-9]|10|11)$", chrom)) %>%
  mutate(
    chromosome = as.integer(sub("^CHR", "", chrom))
  ) %>%
  arrange(chromosome)

if (nrow(chrom_data_chr) != 11) {
  stop(
    "Expected 11 main chromosomes, but found ",
    nrow(chrom_data_chr)
  )
}

# ------------------------------------------------------------
# 2. Calculate cumulative chromosome coordinates
# ------------------------------------------------------------

gap <- 9000000

chrom_coords <- chrom_data_chr %>%
  mutate(
    chromLengths = length,
    chromStarts = lag(
      cumsum(chromLengths + gap),
      default = 0
    ) + 1,
    chromEnds = chromStarts + chromLengths - 1,
    chromMid = (chromStarts + chromEnds) / 2
  ) %>%
  select(
    chromosome,
    chrom,
    chromLengths,
    chromStarts,
    chromEnds,
    chromMid
  )

print(chrom_coords)

# ------------------------------------------------------------
# 3. Settings
# ------------------------------------------------------------

folders <- c(
  "snp_only",
  "allsites_noimpute",
  "allsites_imputed"
)

metrics <- c("Fst", "FstWC")

comparison_labels <- c(
  "Belgium SW/LW",
  "France SW/LW",
  "Portugal SW/LW",
  "Spain Huelva SW/LW",
  "Spain Barbate SW/LW"
)

names(comparison_labels) <- paste0("pop", 0:4)

min_sites <- 400
fst_max <- 1

# Plot colours

fst_palette <- colorRampPalette(
  c("black", "red")
)(100)

# Genome-wide x limits in Mb

begin <- min(chrom_coords$chromStarts) / 1e6
end <- max(chrom_coords$chromEnds) / 1e6

# Output directory

output_dir <- "FST_plots"

dir.create(
  output_dir,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 4. Helper function: identify columns
# ------------------------------------------------------------

find_column <- function(column_names,
                        exact_candidates,
                        regex,
                        description) {
  
  exact_match <- exact_candidates[
    exact_candidates %in% column_names
  ]
  
  if (length(exact_match) > 0) {
    return(exact_match[1])
  }
  
  regex_match <- grep(
    regex,
    column_names,
    value = TRUE,
    ignore.case = TRUE
  )
  
  if (length(regex_match) == 0) {
    stop(
      "Could not identify ", description,
      ". Available columns: ",
      paste(column_names, collapse = ", ")
    )
  }
  
  return(regex_match[1])
}

# ============================================================
# 5. Import FST statistics
# ============================================================

read_fst_folder <- function(folder) {
  
  cat("\n====================================\n")
  cat("Reading:", folder, "\n")
  cat("====================================\n")
  
  files <- list.files(
    path = folder,
    pattern = "^Pchal_Bar_LW\\.chr_([1-9]|10|11)\\.pop[0-4]\\.stats$",
    full.names = TRUE
  )
  
  if (length(files) != 55) {
    stop(
      folder,
      ": expected 55 files, found ",
      length(files)
    )
  }
  
  # Extract chromosome and population from filenames
  
  file_info <- data.frame(
    file = files,
    chromosome = as.integer(
      sub(
        ".*\\.chr_([0-9]+)\\.pop[0-4]\\.stats$",
        "\\1",
        files
      )
    ),
    population = sub(
      ".*\\.pop([0-4])\\.stats$",
      "pop\\1",
      files
    )
  ) %>%
    arrange(population, chromosome)
  
  # Validate chromosome/population combinations
  
  expected <- expand.grid(
    chromosome = 1:11,
    population = paste0("pop", 0:4)
  )
  
  actual_key <- paste(
    file_info$chromosome,
    file_info$population
  )
  
  expected_key <- paste(
    expected$chromosome,
    expected$population
  )
  
  if (anyDuplicated(actual_key) ||
      !setequal(actual_key, expected_key)) {
    stop(
      "Missing or duplicated files in ",
      folder
    )
  }
  
  # ----------------------------------------------------------
  # Read and standardize each individual file
  # ----------------------------------------------------------
  
  stats_list <- lapply(
    seq_len(nrow(file_info)),
    function(i) {
      
      dat <- fread(
        file_info$file[i],
        na.strings = c(
          "NA", "NaN", "nan", "-nan",
          "-NaN", "NAN", ""
        )
      )
      
      # Identify the two FST estimators
      
      fst_col <- grep(
        "^Fst_",
        names(dat),
        value = TRUE,
        ignore.case = TRUE
      )
      
      fstwc_col <- grep(
        "^FstWC_",
        names(dat),
        value = TRUE,
        ignore.case = TRUE
      )
      
      if (length(fst_col) != 1 ||
          length(fstwc_col) != 1) {
        
        stop(
          "Could not uniquely identify both FST estimators in ",
          file_info$file[i],
          "\nFst: ",
          paste(fst_col, collapse = ", "),
          "\nFstWC: ",
          paste(fstwc_col, collapse = ", ")
        )
      }
      
      # Identify site-count column
      
      sites_col <- find_column(
        names(dat),
        c(
          "sites",
          "sitesUsed",
          "nSites",
          "numSites",
          "sitesCalled"
        ),
        "sites|nSites|numSites",
        "site-count column"
      )
      
      # Identify midpoint column
      
      mid_col <- find_column(
        names(dat),
        c(
          "mid",
          "midpoint",
          "window_mid",
          "window_midpoint"
        ),
        "mid|midpoint",
        "window midpoint column"
      )
      
      # Report selected columns for each population
      
      if (file_info$chromosome[i] == 1) {
        
        cat(
          "\n", file_info$population[i],
          "\n  Fst:   ", fst_col,
          "\n  FstWC: ", fstwc_col,
          "\n"
        )
      }
      
      # Standardize columns BEFORE combining files
      
      data.frame(
        chromosome = rep(
          file_info$chromosome[i],
          nrow(dat)
        ),
        population = rep(
          file_info$population[i],
          nrow(dat)
        ),
        mid = as.numeric(
          as.character(dat[[mid_col]])
        ),
        sites = as.numeric(
          as.character(dat[[sites_col]])
        ),
        Fst = as.numeric(
          as.character(dat[[fst_col]])
        ),
        FstWC = as.numeric(
          as.character(dat[[fstwc_col]])
        )
      )
    }
  )
  
  # Combine all chromosomes and populations
  
  stats <- as.data.frame(
    rbindlist(
      stats_list,
      use.names = TRUE
    )
  )
  
  # ----------------------------------------------------------
  # Merge chromosome coordinates
  # ----------------------------------------------------------
  
  stats <- stats %>%
    left_join(
      chrom_coords %>%
        select(
          chromosome,
          chromStarts,
          chromEnds
        ),
      by = "chromosome"
    ) %>%
    mutate(
      chromPos = mid + chromStarts - 1
    )
  
  # ----------------------------------------------------------
  # Diagnostic summary before filtering
  # ----------------------------------------------------------
  
  diagnostic <- stats %>%
    group_by(population) %>%
    summarise(
      total_windows = n(),
      valid_Fst = sum(is.finite(Fst)),
      valid_FstWC = sum(is.finite(FstWC)),
      valid_both = sum(
        is.finite(Fst) &
          is.finite(FstWC)
      ),
      below_min_sites = sum(
        sites < min_sites,
        na.rm = TRUE
      ),
      missing_sites = sum(
        !is.finite(sites)
      ),
      .groups = "drop"
    )
  
  cat("\nBefore filtering:\n")
  print(diagnostic, width = Inf)
  
  fwrite(
    diagnostic,
    file.path(
      output_dir,
      paste0(
        "FST_import_diagnostics_",
        folder,
        ".tsv"
      )
    ),
    sep = "\t"
  )
  
  # ----------------------------------------------------------
  # Filter by coordinates and site count
  # ----------------------------------------------------------
  
  stats <- stats %>%
    filter(
      !is.na(chromStarts),
      is.finite(mid),
      is.finite(sites),
      sites >= min_sites,
      mid >= 1,
      chromPos <= chromEnds
    )
  
  # ----------------------------------------------------------
  # Convert to long format
  # ----------------------------------------------------------
  
  stats <- stats %>%
    pivot_longer(
      cols = c(Fst, FstWC),
      names_to = "metric",
      values_to = "fst_raw"
    ) %>%
    filter(
      is.finite(fst_raw)
    ) %>%
    mutate(
      fst = pmax(fst_raw, 0),
      dataset = folder
    )
  
  # fst_raw = original FST estimate
  # fst = negative estimates set to zero for plotting
  
  # ----------------------------------------------------------
  # Summary after filtering
  # ----------------------------------------------------------
  
  summary_table <- stats %>%
    group_by(population, metric) %>%
    summarise(
      windows = n(),
      mean_fst = mean(fst_raw),
      median_fst = median(fst_raw),
      min_fst = min(fst_raw),
      max_fst = max(fst_raw),
      .groups = "drop"
    )
  
  cat("\nAfter filtering:\n")
  print(summary_table, width = Inf)
  
  # Check for missing population/metric combinations
  
  expected_groups <- expand.grid(
    population = paste0("pop", 0:4),
    metric = c("Fst", "FstWC")
  )
  
  missing_groups <- anti_join(
    expected_groups,
    summary_table,
    by = c("population", "metric")
  )
  
  if (nrow(missing_groups) > 0) {
    
    warning(
      folder,
      ": some population/metric combinations are empty"
    )
    
    print(missing_groups)
  }
  
  return(stats)
}

# ============================================================
# 6. Function to plot genome-wide FST
# ============================================================

plot_fst <- function(stats, dataset_name) {
  
  output_file <- file.path(
    output_dir,
    paste0(
      "FST_genomewide_",
      dataset_name,
      ".pdf"
    )
  )
  
  pdf(
    output_file,
    width = 14,
    height = 10
  )
  
  # Ensure PDF closes even if plotting fails
  
  on.exit(dev.off(), add = TRUE)
  
  layout(
    matrix(
      1:5,
      nrow = 5,
      byrow = TRUE
    ),
    heights = rep(1, 5)
  )
  
  par(
    mai = c(0.08, 0.6, 0.08, 1.4),
    oma = c(2, 0, 2, 0)
  )
  
  for (i in 0:4) {
    
    pop_id <- paste0("pop", i)
    
    comb <- stats %>%
      filter(population == pop_id)
    
    # Colour points by FST
    
    colour_fst <- pmin(
      pmax(comb$fst, 0),
      0.8
    )
    
    colour_index <- floor(
      colour_fst / 0.8 * 99
    ) + 1
    
    point_colours <- adjustcolor(
      fst_palette[colour_index],
      alpha.f = 0.2
    )
    
    # Empty panel
    
    plot(
      NA,
      xlim = c(begin, end),
      ylim = c(0, fst_max),
      xlab = "",
      ylab = "",
      xaxt = "n",
      yaxt = "n",
      bty = "n",
      axes = FALSE
    )
    
    # Alternating chromosome backgrounds
    
    rect(
      xleft = chrom_coords$chromStarts / 1e6,
      ybottom = 0,
      xright = chrom_coords$chromEnds / 1e6,
      ytop = fst_max,
      col = rep(
        c("gray95", "gray90"),
        length.out = nrow(chrom_coords)
      ),
      border = NA
    )
    
    # FST points
    
    if (nrow(comb) > 0) {
      
      points(
        x = comb$chromPos / 1e6,
        y = comb$fst,
        pch = 19,
        cex = 0.2,
        col = point_colours
      )
      
    } else {
      
      text(
        x = mean(c(begin, end)),
        y = fst_max / 2,
        labels = "No valid windows",
        col = "gray50"
      )
    }
    
    # Y axis
    
    axis(
      side = 2,
      at = seq(0, 1, 0.2),
      las = 1,
      cex.axis = 0.75
    )
    
    mtext(
      side = 2,
      text = expression(F[ST]),
      cex = 0.75,
      line = 2.5
    )
    
    # Population label
    
    mtext(
      side = 4,
      text = comparison_labels[pop_id],
      cex = 0.8,
      line = 0.5
    )
    
    # Chromosome labels on last panel
    
    if (i == 4) {
      
      axis(
        side = 1,
        at = chrom_coords$chromMid / 1e6,
        labels = chrom_coords$chromosome,
        tick = FALSE,
        cex.axis = 0.8
      )
      
      mtext(
        side = 1,
        text = "Chromosome",
        outer = TRUE,
        line = 0.7
      )
    }
  }
  
  # Figure title
  
  mtext(
    side = 3,
    text = paste0(
      "Genome-wide FST - ",
      dataset_name
    ),
    outer = TRUE,
    cex = 1.1,
    font = 2,
    line = 0.5
  )
  
  cat("Saved:", output_file, "\n")
}

# ============================================================
# 7. Import all three datasets
# ============================================================

all_fst <- list()

for (folder in folders) {
  
  all_fst[[folder]] <- read_fst_folder(folder)
}

# IMPORTANT:
# Combine all three datasets into one dataframe

fst_all <- bind_rows(all_fst)

cat("\n====================================\n")
cat("All datasets imported\n")
cat("====================================\n")

print(
  fst_all %>%
    count(dataset, population, metric),
  n = Inf
)

# Verify all 30 combinations exist

expected_combinations <- expand.grid(
  dataset = folders,
  population = paste0("pop", 0:4),
  metric = metrics
)

observed_combinations <- fst_all %>%
  distinct(dataset, population, metric)

missing_combinations <- anti_join(
  expected_combinations,
  observed_combinations,
  by = c("dataset", "population", "metric")
)

if (nrow(missing_combinations) > 0) {
  
  warning("Some expected combinations are missing")
  
  print(missing_combinations)
  
} else {
  
  cat(
    "\nAll 30 dataset/population/metric",
    "combinations are present.\n"
  )
}

# ============================================================
# 8. Generate six separate genome-wide FST plots
# ============================================================

for (folder in folders) {
  
  for (metric_name in metrics) {
    
    # Select ONLY one dataset and one estimator
    
    plot_data <- fst_all %>%
      filter(
        dataset == folder,
        metric == metric_name
      )
    
    cat(
      "\nPlotting:", folder,
      "| Metric:", metric_name,
      "| Windows:", nrow(plot_data),
      "\n"
    )
    
    plot_fst(
      stats = plot_data,
      dataset_name = paste0(
        folder,
        "_",
        metric_name
      )
    )
  }
}

# ============================================================
# 9. Summary statistics
# ============================================================

fst_summary <- fst_all %>%
  group_by(dataset, population, metric) %>%
  summarise(
    windows = n(),
    mean_fst = mean(fst_raw),
    median_fst = median(fst_raw),
    sd_fst = sd(fst_raw),
    min_fst = min(fst_raw),
    max_fst = max(fst_raw),
    mean_fst_clipped = mean(fst),
    negative_windows = sum(fst_raw < 0),
    negative_pct = 100 * mean(fst_raw < 0),
    .groups = "drop"
  ) %>%
  mutate(
    comparison = comparison_labels[population]
  ) %>%
  select(
    dataset,
    population,
    comparison,
    metric,
    everything()
  )

print(
  fst_summary,
  n = Inf,
  width = Inf
)

fwrite(
  fst_summary,
  file.path(
    output_dir,
    "FST_comparison_summary.tsv"
  ),
  sep = "\t"
)

# ============================================================
# 10. Diagnose extreme negative FST values
# ============================================================

fst_negative_summary <- fst_all %>%
  group_by(dataset, population, metric) %>%
  summarise(
    windows = n(),
    negative = sum(fst_raw < 0),
    below_minus1 = sum(fst_raw < -1),
    below_minus5 = sum(fst_raw < -5),
    below_minus10 = sum(fst_raw < -10),
    pct_negative = 100 * mean(fst_raw < 0),
    pct_below_minus1 = 100 * mean(fst_raw < -1),
    min_fst = min(fst_raw),
    .groups = "drop"
  ) %>%
  mutate(
    comparison = comparison_labels[population]
  )

print(
  fst_negative_summary,
  n = Inf,
  width = Inf
)

fwrite(
  fst_negative_summary,
  file.path(
    output_dir,
    "FST_negative_values_summary.tsv"
  ),
  sep = "\t"
)

# Export individual windows with extreme negative values

fst_extreme_negative <- fst_all %>%
  filter(fst_raw < -1) %>%
  arrange(fst_raw)

fwrite(
  fst_extreme_negative,
  file.path(
    output_dir,
    "FST_extreme_negative_windows.tsv"
  ),
  sep = "\t"
)

# ============================================================
# 11. Pair Fst and FstWC for identical genomic windows
# ============================================================

fst_for_pairing <- fst_all %>%
  select(
    dataset,
    population,
    chromosome,
    mid,
    metric,
    fst_raw
  )

# Check that each window/metric combination is unique

duplicate_windows <- fst_for_pairing %>%
  count(
    dataset,
    population,
    chromosome,
    mid,
    metric
  ) %>%
  filter(n > 1)

if (nrow(duplicate_windows) > 0) {
  
  print(duplicate_windows)
  
  stop(
    "Duplicated window/metric combinations detected. ",
    "Check window coordinates before pairing estimators."
  )
}

# Convert to wide format

fst_paired <- fst_for_pairing %>%
  pivot_wider(
    names_from = metric,
    values_from = fst_raw
  ) %>%
  filter(
    is.finite(Fst),
    is.finite(FstWC)
  ) %>%
  mutate(
    comparison = factor(
      comparison_labels[population],
      levels = unname(comparison_labels)
    ),
    dataset = factor(
      dataset,
      levels = folders
    ),
    difference = FstWC - Fst
  )

cat("\nPaired windows:\n")

print(
  fst_paired %>%
    count(dataset, comparison),
  n = Inf
)

# ============================================================
# 12. Correlation and agreement between estimators
# ============================================================

# Safe correlation function

safe_cor <- function(x, y, method) {
  
  if (length(x) < 2 ||
      sd(x) == 0 ||
      sd(y) == 0) {
    return(NA_real_)
  }
  
  cor(
    x,
    y,
    method = method
  )
}

fst_correlation <- fst_paired %>%
  group_by(dataset, comparison) %>%
  summarise(
    paired_windows = n(),
    
    pearson_r = safe_cor(
      Fst,
      FstWC,
      method = "pearson"
    ),
    
    spearman_r = safe_cor(
      Fst,
      FstWC,
      method = "spearman"
    ),
    
    mean_difference = mean(difference),
    
    median_difference = median(difference),
    
    mean_absolute_difference = mean(
      abs(difference)
    ),
    
    RMSE = sqrt(
      mean(difference^2)
    ),
    
    .groups = "drop"
  )

print(
  fst_correlation,
  n = Inf,
  width = Inf
)

fwrite(
  fst_correlation,
  file.path(
    output_dir,
    "FST_estimator_correlation.tsv"
  ),
  sep = "\t"
)

# ============================================================
# 13. Scatterplots comparing Fst and FstWC
# ============================================================

# Use original, unmodified FST estimates

p_comparison <- ggplot(
  fst_paired,
  aes(
    x = Fst,
    y = FstWC
  )
) +
  geom_point(
    size = 0.15,
    alpha = 0.1,
    colour = "black"
  ) +
  geom_abline(
    intercept = 0,
    slope = 1,
    colour = "red",
    linetype = "dashed",
    linewidth = 0.4
  ) +
  facet_grid(
    comparison ~ dataset
  ) +
  coord_equal(
    xlim = c(0, 1),
    ylim = c(0, 1)
  ) +
  labs(
    x = "Fst",
    y = "FstWC",
    title = "Comparison of FST estimators",
    subtitle = "Zoomed to the 0-1 range"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    strip.background = element_rect(
      fill = "gray95"
    )
  )

print(p_comparison)

ggsave(
  file.path(
    output_dir,
    "FST_vs_FstWC_scatterplots.pdf"
  ),
  plot = p_comparison,
  width = 10,
  height = 15
)

# Additional scatterplot showing the complete range,
# including extreme negative FST values

p_comparison_raw <- p_comparison +
  coord_equal() +
  labs(
    subtitle = "Complete range of original FST estimates"
  )

ggsave(
  file.path(
    output_dir,
    "FST_vs_FstWC_scatterplots_raw.pdf"
  ),
  plot = p_comparison_raw,
  width = 10,
  height = 15
)

# ============================================================
# 14. Genome-wide differences between FST estimators
# ============================================================

fst_difference <- fst_paired %>%
  left_join(
    chrom_coords %>%
      select(
        chromosome,
        chromStarts
      ),
    by = "chromosome"
  ) %>%
  mutate(
    chromPos = (mid + chromStarts - 1) / 1e6
  )

p_difference <- ggplot(
  fst_difference,
  aes(
    x = chromPos,
    y = difference
  )
) +
  geom_rect(
    data = chrom_coords,
    aes(
      xmin = chromStarts / 1e6,
      xmax = chromEnds / 1e6,
      ymin = -Inf,
      ymax = Inf,
      fill = factor(chromosome %% 2)
    ),
    inherit.aes = FALSE,
    colour = NA
  ) +
  scale_fill_manual(
    values = c("gray90", "gray95"),
    guide = "none"
  ) +
  geom_hline(
    yintercept = 0,
    colour = "red",
    linetype = "dashed",
    linewidth = 0.3
  ) +
  geom_point(
    size = 0.2,
    alpha = 0.3
  ) +
  facet_grid(
    comparison ~ dataset
  ) +
  scale_x_continuous(
    breaks = chrom_coords$chromMid / 1e6,
    labels = chrom_coords$chromosome,
    expand = c(0, 0)
  ) +
  coord_cartesian(
    ylim = c(-1, 1)
  ) +
  labs(
    x = "Chromosome",
    y = "FstWC - Fst",
    title = "Genome-wide differences between FST estimators",
    subtitle = "Zoomed to differences between -1 and 1"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 6),
    strip.background = element_rect(
      fill = "gray95"
    )
  )

print(p_difference)

ggsave(
  file.path(
    output_dir,
    "FST_estimator_genomewide_difference.pdf"
  ),
  plot = p_difference,
  width = 18,
  height = 10
)

# Complete range of differences

p_difference_raw <- p_difference +
  coord_cartesian() +
  labs(
    subtitle = "Complete range of estimator differences"
  )

ggsave(
  file.path(
    output_dir,
    "FST_estimator_genomewide_difference_raw.pdf"
  ),
  plot = p_difference_raw,
  width = 18,
  height = 10
)

# ============================================================
# 15. Direct genome-wide comparison of both estimators
# ============================================================

# One figure per dataset:
# Rows = populations
# Columns = FST estimators

for (folder in folders) {
  
  comparison_data <- fst_all %>%
    filter(dataset == folder) %>%
    mutate(
      comparison = factor(
        comparison_labels[population],
        levels = unname(comparison_labels)
      ),
      metric = factor(
        metric,
        levels = metrics
      ),
      chromPosMb = chromPos / 1e6
    )
  
  p_genome_comparison <- ggplot(
    comparison_data,
    aes(
      x = chromPosMb,
      y = fst
    )
  ) +
    geom_rect(
      data = chrom_coords,
      aes(
        xmin = chromStarts / 1e6,
        xmax = chromEnds / 1e6,
        ymin = 0,
        ymax = 1,
        fill = factor(chromosome %% 2)
      ),
      inherit.aes = FALSE,
      colour = NA
    ) +
    scale_fill_manual(
      values = c("gray90", "gray95"),
      guide = "none"
    ) +
    geom_point(
      aes(colour = fst),
      size = 0.15,
      alpha = 0.2
    ) +
    scale_colour_gradient(
      low = "black",
      high = "red",
      limits = c(0, 0.8),
      oob = scales::squish,
      guide = "none"
    ) +
    facet_grid(
      comparison ~ metric
    ) +
    scale_x_continuous(
      breaks = chrom_coords$chromMid / 1e6,
      labels = chrom_coords$chromosome,
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      breaks = seq(0, 1, 0.2)
    ) +
    coord_cartesian(
      ylim = c(0, 1)
    ) +
    labs(
      x = "Chromosome",
      y = expression(F[ST]),
      title = paste(
        "Genome-wide comparison:",
        folder
      )
    ) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(size = 7),
      strip.background = element_rect(
        fill = "gray95"
      )
    )
  
  print(p_genome_comparison)
  
  ggsave(
    file.path(
      output_dir,
      paste0(
        "FST_genomewide_comparison_",
        folder,
        ".pdf"
      )
    ),
    plot = p_genome_comparison,
    width = 18,
    height = 10
  )
}

# ============================================================
# 16. Final checks
# ============================================================

cat("\n====================================\n")
cat("Analysis complete\n")
cat("====================================\n")

cat(
  "\nTotal retained observations:",
  nrow(fst_all),
  "\n"
)

cat(
  "Total paired windows:",
  nrow(fst_paired),
  "\n"
)

cat(
  "Summary combinations:",
  nrow(fst_summary),
  "(expected 30)\n"
)

cat("\nWindows per dataset/population/metric:\n")

print(
  with(
    fst_all,
    table(dataset, population, metric)
  )
)

cat("\nOutput files:\n")

print(
  list.files(
    output_dir,
    full.names = TRUE
  )
)

cat(
  "\nResults saved in:",
  normalizePath(output_dir),
  "\n"
)
