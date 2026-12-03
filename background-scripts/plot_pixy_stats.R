# ============================================================
# PIXY 2.2.6 - POPULATION GENOMICS
# Pogonus chalceus - LW reference genome
#
# All sites imputed vs non-imputed
# Belgium, France and Spain Barbate
#
# T = Tidal    = SW = Blue
# S = Seasonal = LW = Red
# ============================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(data.table)

# ============================================================
# 1. Settings
# ============================================================

setwd("~/Documents/phd-pogonus/popgen-nov-2026/pixy")

folders <- c(
  "allsites_imputed",
  "allsites_noimpute"
)

dataset_labels <- c(
  allsites_imputed = "Imputed",
  allsites_noimpute = "Non-imputed"
)

pop_labels <- c(
  pop0 = "Belgium",
  pop1 = "France",
  pop4 = "Spain Barbate"
)

population_info <- data.frame(
  population = c("pop0", "pop1", "pop4"),
  SW = c("B_NIE_T", "F_GUE_T", "S_BAR_T"),
  LW = c("B_DUD_S", "F_GUE_S", "S_CET_S")
)

population_colours <- c(
  LW = "#D73027",
  SW = "#2166AC"
)

dataset_colours <- c(
  Imputed = "#E69F00",
  "Non-imputed" = "#009E73"
)

statistics <- c(
  "pi",
  "dxy",
  "fst",
  "tajima_d",
  "watterson_theta"
)

# Plot settings

gap <- 9000000
smooth_windows <- 51
point_size <- 0.25
point_alpha <- 0.05
line_width <- 0.65

# Minimum number of sites
# Applied to pi, Dxy, Tajima's D and Watterson's theta

min_sites <- 400

# FST uses polymorphic sites, not all sites.
# Therefore, use a separate threshold.

min_fst_snps <- 1

# Manual y-axis limits
# NULL = automatic shared limits

y_limits <- list(
  pi = NULL,
  dxy = c(0, 0.15),
  fst = c(0, 1),
  tajima_d = NULL,
  watterson_theta = NULL
)

output_dir <- "Pixy_plots"

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

for (folder in folders) {
  
  dir.create(
    file.path(output_dir, folder),
    showWarnings = FALSE
  )
}

dir.create(
  file.path(output_dir, "comparison"),
  showWarnings = FALSE
)

# ============================================================
# 2. Read chromosome lengths
# ============================================================

# Use the same chromosome length file as previous analyses.

chrom_file <- "../comparison_v2_missing50/scaflengthsLW.txt"

if (!file.exists(chrom_file)) {
  stop("Chromosome length file not found: ", chrom_file)
}

chrom_coords <- fread(chrom_file) %>%
  
  filter(
    grepl("^CHR([1-9]|10|11)$", chrom)
  ) %>%
  
  mutate(
    chromosome = as.integer(sub("^CHR", "", chrom)),
    chromLengths = as.numeric(length)
  ) %>%
  
  arrange(chromosome) %>%
  
  mutate(
    chromStarts = lag(
      cumsum(chromLengths + gap),
      default = 0
    ) + 1,
    
    chromEnds = chromStarts + chromLengths - 1,
    
    chromMid = (chromStarts + chromEnds) / 2
  )

stopifnot(
  nrow(chrom_coords) == 11,
  identical(chrom_coords$chromosome, 1:11),
  all(is.finite(chrom_coords$chromLengths)),
  all(chrom_coords$chromLengths > 0)
)

print(chrom_coords)

genome_begin <- min(chrom_coords$chromStarts) / 1e6
genome_end <- max(chrom_coords$chromEnds) / 1e6

# ============================================================
# 3. Pixy column names
# ============================================================

stat_columns <- list(
  pi = "avg_pi",
  dxy = "avg_dxy",
  fst = c("avg_wc_fst", "avg_hudson_fst"),
  tajima_d = "tajima_d",
  watterson_theta = "avg_watterson_theta"
)

stat_titles <- c(
  pi = "Nucleotide diversity",
  dxy = "Absolute divergence",
  fst = "Genetic differentiation",
  tajima_d = "Tajima's D",
  watterson_theta = "Watterson's theta"
)

stat_labels <- list(
  pi = expression(pi),
  dxy = expression(D[xy]),
  fst = expression(F[ST]),
  tajima_d = "Tajima's D",
  watterson_theta = expression(theta[W])
)

within_pop_stats <- c(
  "pi",
  "tajima_d",
  "watterson_theta"
)

pairwise_stats <- c(
  "dxy",
  "fst"
)

# ============================================================
# 4. Import Pixy output
# ============================================================

read_pixy <- function(folder, statistic) {
  
  pattern <- paste0(
    "^Pchal_Bar_LW\\.chr_",
    "([1-9]|10|11)",
    "\\.pop[014]_",
    statistic,
    "\\.txt$"
  )
  
  files <- list.files(
    folder,
    pattern = pattern,
    full.names = TRUE
  )
  
  cat(
    "\nReading:",
    folder,
    "|",
    statistic,
    "|",
    length(files),
    "files\n"
  )
  
  # 11 chromosomes x 3 population comparisons
  
  if (length(files) != 33) {
    
    stop(
      "Expected 33 files for ",
      folder,
      " / ",
      statistic,
      ". Found ",
      length(files)
    )
  }
  
  result <- lapply(files, function(f) {
    
    dat <- fread(
      f,
      na.strings = c(
        "NA", "NaN", "nan", "-nan",
        "None", "none", ""
      )
    )
    
    # Identify chromosome and population comparison
    
    chr <- as.integer(
      sub(
        ".*\\.chr_([0-9]+)\\.pop.*",
        "\\1",
        basename(f)
      )
    )
    
    pop_id <- sub(
      ".*\\.(pop[014])_.*",
      "\\1",
      basename(f)
    )
    
    pop_info <- population_info %>%
      filter(population == pop_id)
    
    # Identify statistic column
    
    value_col <- intersect(
      stat_columns[[statistic]],
      names(dat)
    )
    
    if (length(value_col) != 1) {
      
      stop(
        "Cannot identify statistic column in ",
        f,
        "\nAvailable columns: ",
        paste(names(dat), collapse = ", ")
      )
    }
    
    # Validate coordinate columns
    
    required <- c(
      "chromosome",
      "window_pos_1",
      "window_pos_2"
    )
    
    if (!all(required %in% names(dat))) {
      stop("Missing coordinate columns in ", f)
    }
    
    # Check chromosome identity
    
    if (any(
      as.character(dat$chromosome) != paste0("CHR", chr)
    )) {
      
      stop("Chromosome mismatch in ", f)
    }
    
    # Identify population and ecotype
    
    if (statistic %in% within_pop_stats) {
      
      stopifnot("pop" %in% names(dat))
      
      pop_name <- as.character(dat$pop)
      
      ecotype <- case_when(
        pop_name == pop_info$LW ~ "LW",
        pop_name == pop_info$SW ~ "SW",
        TRUE ~ NA_character_
      )
      
      if (anyNA(ecotype)) {
        stop("Unrecognized population in ", f)
      }
      
    } else {
      
      stopifnot(
        all(c("pop1", "pop2") %in% names(dat))
      )
      
      valid_pair <- (
        dat$pop1 == pop_info$LW &
          dat$pop2 == pop_info$SW
      ) | (
        dat$pop1 == pop_info$SW &
          dat$pop2 == pop_info$LW
      )
      
      if (anyNA(valid_pair) || !all(valid_pair)) {
        stop("Unexpected population pair in ", f)
      }
      
      pop_name <- paste(
        dat$pop1,
        dat$pop2,
        sep = "_"
      )
      
      ecotype <- rep(
        "Pairwise",
        nrow(dat)
      )
    }
    
    # Number of sites used
    
    site_col <- if (statistic == "fst") {
      "no_snps"
    } else {
      "no_sites"
    }
    
    if (!site_col %in% names(dat)) {
      stop("Missing ", site_col, " in ", f)
    }
    
    # Standardized output
    
    result <- data.frame(
      
      dataset = folder,
      
      population = pop_id,
      
      chromosome = chr,
      
      statistic = statistic,
      
      estimator = value_col,
      
      pop_name = pop_name,
      
      ecotype = ecotype,
      
      start = as.numeric(dat$window_pos_1),
      
      end = as.numeric(dat$window_pos_2),
      
      sites = as.numeric(dat[[site_col]]),
      
      value = suppressWarnings(
        as.numeric(dat[[value_col]])
      )
    )
    
    # Retain raw components for diagnostics
    
    optional_columns <- c(
      "count_diffs",
      "count_comparisons",
      "count_missing",
      "weighted_no_sites",
      "no_var_sites"
    )
    
    for (col in optional_columns) {
      
      result[[col]] <- if (col %in% names(dat)) {
        
        suppressWarnings(
          as.numeric(dat[[col]])
        )
        
      } else {
        
        NA_real_
      }
    }
    
    return(result)
  })
  
  bind_rows(result)
}

# ============================================================
# 5. Read all datasets and statistics
# ============================================================

pixy_list <- list()

for (folder in folders) {
  
  for (statistic in statistics) {
    
    key <- paste(
      folder,
      statistic,
      sep = "_"
    )
    
    pixy_list[[key]] <- read_pixy(
      folder,
      statistic
    )
  }
}

pixy_all <- bind_rows(pixy_list) %>%
  as_tibble()

cat("\nTotal imported rows:", nrow(pixy_all), "\n")

# Check FST estimator consistency

fst_estimators <- pixy_all %>%
  filter(statistic == "fst") %>%
  distinct(estimator) %>%
  pull(estimator)

if (length(fst_estimators) != 1) {
  stop("Different FST estimators detected across files.")
}

cat("\nFST estimator:", fst_estimators, "\n")

# ============================================================
# 6. Genome-wide coordinates
# ============================================================

pixy_all <- pixy_all %>%
  
  left_join(
    
    chrom_coords %>%
      select(
        chromosome,
        chromLengths,
        chromStarts,
        chromEnds
      ),
    
    by = "chromosome"
  ) %>%
  
  mutate(
    
    mid = (start + end) / 2,
    
    chromPosMb = (
      mid + chromStarts - 1
    ) / 1e6,
    
    comparison = factor(
      pop_labels[population],
      levels = unname(pop_labels)
    ),
    
    dataset_label = factor(
      dataset_labels[dataset],
      levels = unname(dataset_labels)
    ),
    
    ecotype = factor(
      ecotype,
      levels = c("LW", "SW", "Pairwise")
    ),
    
    value = if_else(
      is.finite(value),
      value,
      NA_real_
    )
  )

# Check duplicated windows

duplicates <- pixy_all %>%
  
  count(
    dataset,
    statistic,
    population,
    chromosome,
    ecotype,
    start,
    end
  ) %>%
  
  filter(n > 1)

if (nrow(duplicates) > 0) {
  stop("Duplicated genomic windows detected.")
}

# ============================================================
# 7. Import diagnostics
# ============================================================

import_summary <- pixy_all %>%
  
  group_by(
    dataset_label,
    comparison,
    statistic,
    ecotype
  ) %>%
  
  summarise(
    
    total_windows = n(),
    
    valid_windows = sum(
      is.finite(value)
    ),
    
    missing_pct = 100 * mean(
      !is.finite(value)
    ),
    
    median_sites = median(
      sites,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

print(import_summary, n = Inf)

fwrite(
  import_summary,
  file.path(output_dir, "Pixy_import_summary.tsv"),
  sep = "\t"
)

# ============================================================
# 8. Filter windows
# ============================================================

pixy_filtered <- pixy_all %>%
  
  filter(
    
    is.finite(sites),
    
    is.finite(start),
    
    is.finite(end),
    
    start >= 1,
    
    end >= start,
    
    end <= chromLengths,
    
    if_else(
      statistic == "fst",
      sites >= min_fst_snps,
      sites >= min_sites
    )
  ) %>%
  
  mutate(
    
    # Keep raw FST values unchanged.
    # Clip negative FST only for visualization.
    
    plot_value = if_else(
      statistic == "fst",
      pmax(value, 0),
      value
    )
  )

cat("\nRetained windows:\n")

print(
  
  pixy_filtered %>%
    
    group_by(
      dataset_label,
      comparison,
      statistic
    ) %>%
    
    summarise(
      retained_rows = n(),
      valid_rows = sum(is.finite(value)),
      .groups = "drop"
    ),
  
  n = Inf
)

# ============================================================
# 9. Rolling median smoothing
# ============================================================

# Base R implementation.
# Does not require frollmedian or additional packages.

rolling_median <- function(x, k = smooth_windows) {
  
  stopifnot(k >= 1, k %% 2 == 1)
  
  n <- length(x)
  
  if (n == 0) {
    return(numeric(0))
  }
  
  half <- floor(k / 2)
  
  result <- vapply(
    
    seq_len(n),
    
    function(i) {
      
      local <- x[
        max(1, i - half):
          min(n, i + half)
      ]
      
      valid <- is.finite(local)
      
      if (sum(valid) < ceiling(length(local) / 2)) {
        return(NA_real_)
      }
      
      median(local[valid])
    },
    
    numeric(1)
  )
  
  result[!is.finite(x)] <- NA_real_
  
  return(result)
}

# Identify gaps to avoid connecting unrelated windows

line_segments <- function(position, value) {
  
  distances <- diff(position)
  
  positive_distances <- distances[
    is.finite(distances) &
      distances > 0
  ]
  
  typical_step <- if (length(positive_distances) > 0) {
    
    median(positive_distances)
    
  } else {
    
    Inf
  }
  
  large_gap <- c(
    FALSE,
    distances > 3 * typical_step
  )
  
  missing_value <- !is.finite(value)
  
  previous_missing <- c(
    FALSE,
    head(missing_value, -1)
  )
  
  cumsum(
    large_gap |
      missing_value |
      previous_missing
  )
}

pixy_plot <- pixy_filtered %>%
  
  group_by(
    dataset,
    comparison,
    chromosome,
    statistic,
    ecotype
  ) %>%
  
  arrange(mid, .by_group = TRUE) %>%
  
  mutate(
    segment = line_segments(mid, plot_value)
  ) %>%
  
  group_by(
    dataset,
    comparison,
    chromosome,
    statistic,
    ecotype,
    segment
  ) %>%
  
  mutate(
    smooth = rolling_median(plot_value)
  ) %>%
  
  ungroup()

# ============================================================
# 10. Common plotting style
# ============================================================

chrom_background <- geom_rect(
  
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
)

chrom_fill <- scale_fill_manual(
  
  values = c(
    "0" = "gray90",
    "1" = "gray96"
  ),
  
  guide = "none"
)

chrom_axis <- scale_x_continuous(
  
  breaks = chrom_coords$chromMid / 1e6,
  
  labels = chrom_coords$chromosome,
  
  limits = c(genome_begin, genome_end),
  
  expand = c(0, 0)
)

ecotype_scale <- scale_colour_manual(
  
  values = population_colours,
  
  breaks = c("LW", "SW"),
  
  drop = FALSE
)

plot_theme <- theme_bw(base_size = 12) +
  
  theme(
    
    panel.grid = element_blank(),
    
    panel.border = element_rect(
      colour = "gray40",
      linewidth = 0.4
    ),
    
    strip.background = element_rect(
      fill = "gray95",
      colour = "gray40"
    ),
    
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    
    legend.position = "top",
    
    legend.title = element_blank(),
    
    panel.spacing = grid::unit(
      0.4,
      "lines"
    ),
    
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    
    plot.subtitle = element_text(
      size = 10,
      colour = "gray40"
    )
  )

# ============================================================
# 11. Shared y-axis limits
# ============================================================

get_ylim <- function(stat_name) {
  
  manual <- y_limits[[stat_name]]
  
  if (!is.null(manual)) {
    return(manual)
  }
  
  values <- pixy_plot %>%
    
    filter(statistic == stat_name) %>%
    
    pull(plot_value)
  
  values <- values[is.finite(values)]
  
  if (stat_name == "tajima_d") {
    
    max_abs <- max(c(0, abs(values)))
    
    if (max_abs == 0) {
      max_abs <- 1
    }
    
    return(c(-max_abs, max_abs))
  }
  
  limits <- range(c(0, values))
  
  if (diff(limits) == 0) {
    limits <- c(0, 0.01)
  }
  
  return(limits)
}

# ============================================================
# 12. General genome-wide plotting function
# ============================================================

plot_pixy <- function(
    plot_data,
    stat_name,
    compare_datasets = FALSE
) {
  
  within_pop <- stat_name %in% within_pop_stats
  
  p <- ggplot(
    plot_data,
    aes(x = chromPosMb)
  ) +
    
    chrom_background +
    chrom_fill
  
  # Tajima's D zero reference line
  
  if (stat_name == "tajima_d") {
    
    p <- p +
      
      geom_hline(
        yintercept = 0,
        colour = "gray35",
        linetype = "dashed",
        linewidth = 0.4
      )
  }
  
  # Within-population statistics
  # LW = red, SW = blue
  
  if (within_pop) {
    
    p <- p +
      
      geom_point(
        
        aes(
          y = plot_value,
          colour = ecotype
        ),
        
        size = point_size,
        
        alpha = point_alpha,
        
        show.legend = FALSE,
        
        na.rm = TRUE
      ) +
      
      geom_line(
        
        aes(
          y = smooth,
          colour = ecotype,
          group = interaction(
            chromosome,
            ecotype,
            segment
          )
        ),
        
        linewidth = line_width,
        
        na.rm = TRUE
      ) +
      
      ecotype_scale
    
  } else {
    
    # Pairwise statistics: black
    
    p <- p +
      
      geom_point(
        
        aes(y = plot_value),
        
        colour = "black",
        
        size = point_size,
        
        alpha = point_alpha,
        
        na.rm = TRUE
      ) +
      
      geom_line(
        
        aes(
          y = smooth,
          group = interaction(
            chromosome,
            segment
          )
        ),
        
        colour = "black",
        
        linewidth = line_width,
        
        na.rm = TRUE
      )
  }
  
  # Individual or side-by-side plots
  
  if (compare_datasets) {
    
    p <- p +
      
      facet_grid(
        comparison ~ dataset_label,
        drop = FALSE
      )
    
    subtitle_text <- "Imputed vs non-imputed"
    
  } else {
    
    p <- p +
      
      facet_grid(
        comparison ~ .,
        drop = FALSE
      )
    
    subtitle_text <- paste(
      unique(as.character(plot_data$dataset_label)),
      collapse = ", "
    )
  }
  
  if (stat_name == "fst") {
    
    subtitle_text <- paste(
      subtitle_text,
      "|",
      fst_estimators
    )
  }
  
  p <- p +
    
    chrom_axis +
    
    coord_cartesian(
      ylim = get_ylim(stat_name)
    ) +
    
    labs(
      
      x = "Chromosome",
      
      y = stat_labels[[stat_name]],
      
      title = paste(
        "Pixy -",
        stat_titles[[stat_name]]
      ),
      
      subtitle = paste0(
        subtitle_text,
        " | All sites | ",
        smooth_windows,
        "-window rolling median"
      )
    ) +
    
    plot_theme
  
  return(p)
}

# ============================================================
# 13. Individual plots for each dataset
# ============================================================

for (folder in folders) {
  
  for (stat_name in statistics) {
    
    plot_data <- pixy_plot %>%
      
      filter(
        dataset == folder,
        statistic == stat_name
      )
    
    p <- plot_pixy(
      plot_data,
      stat_name,
      compare_datasets = FALSE
    )
    
    print(p)
    
    ggsave(
      
      file.path(
        output_dir,
        folder,
        paste0(
          "Pixy_",
          stat_name,
          "_genomewide.pdf"
        )
      ),
      
      plot = p,
      
      width = 15,
      
      height = 7
    )
  }
}

# ============================================================
# 14. Side-by-side imputed vs non-imputed plots
# ============================================================

for (stat_name in statistics) {
  
  plot_data <- pixy_plot %>%
    
    filter(
      statistic == stat_name
    )
  
  p <- plot_pixy(
    plot_data,
    stat_name,
    compare_datasets = TRUE
  )
  
  print(p)
  
  ggsave(
    
    file.path(
      output_dir,
      "comparison",
      paste0(
        "Pixy_",
        stat_name,
        "_comparison.pdf"
      )
    ),
    
    plot = p,
    
    width = 20,
    
    height = 8
  )
}

# ============================================================
# 15. Match imputed and non-imputed windows
# ============================================================

pixy_paired <- pixy_filtered %>%
  
  select(
    comparison,
    chromosome,
    statistic,
    ecotype,
    start,
    end,
    mid,
    chromPosMb,
    dataset,
    value
  ) %>%
  
  pivot_wider(
    names_from = dataset,
    values_from = value
  ) %>%
  
  filter(
    is.finite(allsites_imputed),
    is.finite(allsites_noimpute)
  ) %>%
  
  mutate(
    
    difference =
      allsites_imputed -
      allsites_noimpute
  )

# ============================================================
# 16. Dxy and FST overlay comparisons
# ============================================================

# Red = imputed
# Blue = non-imputed
#
# These are pairwise statistics, so colours here
# represent datasets rather than ecotypes.

for (stat_name in pairwise_stats) {
  
  overlay_data <- pixy_paired %>%
    
    filter(
      statistic == stat_name
    ) %>%
    
    pivot_longer(
      
      cols = c(
        allsites_imputed,
        allsites_noimpute
      ),
      
      names_to = "dataset",
      
      values_to = "value"
    ) %>%
    
    mutate(
      
      dataset_label = factor(
        dataset_labels[dataset],
        levels = unname(dataset_labels)
      ),
      
      plot_value = if_else(
        statistic == "fst",
        pmax(value, 0),
        value
      )
    ) %>%
    
    group_by(
      comparison,
      chromosome,
      dataset
    ) %>%
    
    arrange(mid, .by_group = TRUE) %>%
    
    mutate(
      segment = line_segments(mid, plot_value)
    ) %>%
    
    group_by(
      comparison,
      chromosome,
      dataset,
      segment
    ) %>%
    
    mutate(
      smooth = rolling_median(plot_value)
    ) %>%
    
    ungroup()
  
  p <- ggplot(
    
    overlay_data,
    
    aes(
      x = chromPosMb,
      colour = dataset_label
    )
    
  ) +
    
    chrom_background +
    chrom_fill +
    
    geom_point(
      
      aes(y = plot_value),
      
      size = point_size,
      
      alpha = point_alpha,
      
      show.legend = FALSE
    ) +
    
    geom_line(
      
      aes(
        y = smooth,
        group = interaction(
          chromosome,
          dataset,
          segment
        )
      ),
      
      linewidth = line_width,
      
      na.rm = TRUE
    ) +
    
    scale_colour_manual(
      values = dataset_colours
    ) +
    
    facet_grid(
      comparison ~ .,
      drop = FALSE
    ) +
    
    chrom_axis +
    
    coord_cartesian(
      ylim = get_ylim(stat_name)
    ) +
    
    labs(
      
      x = "Chromosome",
      
      y = stat_labels[[stat_name]],
      
      title = paste(
        "Pixy -",
        stat_titles[[stat_name]]
      ),
      
      subtitle = "Imputed vs non-imputed | Matched windows"
    ) +
    
    plot_theme
  
  print(p)
  
  ggsave(
    
    file.path(
      output_dir,
      "comparison",
      paste0(
        "Pixy_",
        stat_name,
        "_overlay.pdf"
      )
    ),
    
    plot = p,
    
    width = 15,
    
    height = 7
  )
}

# ============================================================
# 17. Genome-wide imputation differences
# ============================================================

# Positive values = higher after imputation
# Negative values = lower after imputation

difference_data <- pixy_paired %>%
  
  group_by(
    comparison,
    chromosome,
    statistic,
    ecotype
  ) %>%
  
  arrange(mid, .by_group = TRUE) %>%
  
  mutate(
    segment = line_segments(mid, difference)
  ) %>%
  
  group_by(
    comparison,
    chromosome,
    statistic,
    ecotype,
    segment
  ) %>%
  
  mutate(
    smooth = rolling_median(difference)
  ) %>%
  
  ungroup()

for (stat_name in statistics) {
  
  plot_data <- difference_data %>%
    
    filter(statistic == stat_name)
  
  p <- ggplot(
    
    plot_data,
    
    aes(x = chromPosMb)
    
  ) +
    
    chrom_background +
    chrom_fill +
    
    geom_hline(
      
      yintercept = 0,
      
      colour = "gray40",
      
      linetype = "dashed"
    )
  
  if (stat_name %in% within_pop_stats) {
    
    p <- p +
      
      geom_point(
        
        aes(
          y = difference,
          colour = ecotype
        ),
        
        size = point_size,
        
        alpha = point_alpha,
        
        show.legend = FALSE
      ) +
      
      geom_line(
        
        aes(
          y = smooth,
          colour = ecotype,
          group = interaction(
            chromosome,
            ecotype,
            segment
          )
        ),
        
        linewidth = line_width
      ) +
      
      ecotype_scale
    
  } else {
    
    p <- p +
      
      geom_point(
        
        aes(y = difference),
        
        size = point_size,
        
        alpha = point_alpha,
        
        colour = "black"
      ) +
      
      geom_line(
        
        aes(
          y = smooth,
          group = interaction(
            chromosome,
            segment
          )
        ),
        
        colour = "black",
        
        linewidth = line_width
      )
  }
  
  p <- p +
    
    facet_grid(
      comparison ~ .,
      drop = FALSE
    ) +
    
    chrom_axis +
    
    labs(
      
      x = "Chromosome",
      
      y = "Imputed - Non-imputed",
      
      title = paste(
        "Effect of imputation:",
        stat_titles[[stat_name]]
      ),
      
      subtitle = "Matched genomic windows"
    ) +
    
    plot_theme
  
  print(p)
  
  ggsave(
    
    file.path(
      output_dir,
      "comparison",
      paste0(
        "Pixy_",
        stat_name,
        "_difference.pdf"
      )
    ),
    
    plot = p,
    
    width = 15,
    
    height = 7
  )
}

# ============================================================
# 18. Dxy scatterplot
# ============================================================

p_dxy_scatter <- pixy_paired %>%
  
  filter(statistic == "dxy") %>%
  
  ggplot(
    
    aes(
      x = allsites_noimpute,
      y = allsites_imputed
    )
    
  ) +
  
  geom_point(
    
    size = 0.3,
    
    alpha = 0.08
  ) +
  
  geom_abline(
    
    intercept = 0,
    
    slope = 1,
    
    colour = "red",
    
    linetype = "dashed"
  ) +
  
  facet_wrap(
    ~ comparison,
    nrow = 1
  ) +
  
  coord_equal() +
  
  labs(
    
    x = "Non-imputed Dxy",
    
    y = "Imputed Dxy",
    
    title = "Pixy - Dxy imputation comparison"
  ) +
  
  plot_theme

print(p_dxy_scatter)

ggsave(
  
  file.path(
    output_dir,
    "comparison",
    "Pixy_dxy_scatterplot.pdf"
  ),
  
  plot = p_dxy_scatter,
  
  width = 12,
  
  height = 5
)

# ============================================================
# 19. Missing pairwise comparisons
# ============================================================

# Particularly relevant for pi and Dxy.

missing_data <- pixy_filtered %>%
  
  filter(
    statistic %in% c("pi", "dxy")
  ) %>%
  
  mutate(
    
    missing_pct = 100 * count_missing /
      (count_comparisons + count_missing)
  ) %>%
  
  filter(is.finite(missing_pct))

for (stat_name in c("pi", "dxy")) {
  
  plot_data <- missing_data %>%
    
    filter(statistic == stat_name)
  
  if (nrow(plot_data) == 0) {
    next
  }
  
  p <- ggplot(
    
    plot_data,
    
    aes(
      x = chromPosMb,
      y = missing_pct
    )
    
  ) +
    
    chrom_background +
    chrom_fill
  
  if (stat_name == "pi") {
    
    p <- p +
      
      geom_point(
        
        aes(colour = ecotype),
        
        size = 0.3,
        
        alpha = 0.15
      ) +
      
      ecotype_scale
    
  } else {
    
    p <- p +
      
      geom_point(
        
        colour = "black",
        
        size = 0.3,
        
        alpha = 0.15
      )
  }
  
  p <- p +
    
    facet_grid(
      comparison ~ dataset_label
    ) +
    
    chrom_axis +
    
    coord_cartesian(
      ylim = c(0, 100)
    ) +
    
    labs(
      
      x = "Chromosome",
      
      y = "Missing pairwise comparisons (%)",
      
      title = paste(
        "Pixy missing data -",
        stat_name
      )
    ) +
    
    plot_theme
  
  print(p)
  
  ggsave(
    
    file.path(
      output_dir,
      "comparison",
      paste0(
        "Pixy_",
        stat_name,
        "_missing_comparisons.pdf"
      )
    ),
    
    plot = p,
    
    width = 20,
    
    height = 8
  )
}

# ============================================================
# 20. Descriptive window statistics
# ============================================================

pixy_summary <- pixy_filtered %>%
  
  filter(is.finite(value)) %>%
  
  group_by(
    dataset_label,
    comparison,
    statistic,
    ecotype
  ) %>%
  
  summarise(
    
    valid_windows = n(),
    
    mean_window_value = mean(value),
    
    median_window_value = median(value),
    
    sd = sd(value),
    
    q05 = quantile(value, 0.05),
    
    q95 = quantile(value, 0.95),
    
    median_sites = median(sites),
    
    .groups = "drop"
  )

print(pixy_summary, n = Inf)

fwrite(
  
  pixy_summary,
  
  file.path(
    output_dir,
    "Pixy_window_summary.tsv"
  ),
  
  sep = "\t"
)

# ============================================================
# 21. Imputation comparison summary
# ============================================================

safe_cor <- function(x, y, method = "pearson") {
  
  valid <- is.finite(x) & is.finite(y)
  
  x <- x[valid]
  y <- y[valid]
  
  if (
    length(x) < 2 ||
    sd(x) == 0 ||
    sd(y) == 0
  ) {
    return(NA_real_)
  }
  
  cor(x, y, method = method)
}

comparison_summary <- pixy_paired %>%
  
  group_by(
    comparison,
    statistic,
    ecotype
  ) %>%
  
  summarise(
    
    paired_windows = n(),
    
    mean_imputed = mean(
      allsites_imputed
    ),
    
    mean_nonimputed = mean(
      allsites_noimpute
    ),
    
    mean_difference = mean(
      difference
    ),
    
    median_difference = median(
      difference
    ),
    
    mean_absolute_difference = mean(
      abs(difference)
    ),
    
    pearson_r = safe_cor(
      allsites_imputed,
      allsites_noimpute
    ),
    
    spearman_r = safe_cor(
      allsites_imputed,
      allsites_noimpute,
      method = "spearman"
    ),
    
    .groups = "drop"
  )

print(
  comparison_summary,
  n = Inf,
  width = Inf
)

fwrite(
  
  comparison_summary,
  
  file.path(
    output_dir,
    "Pixy_imputation_summary.tsv"
  ),
  
  sep = "\t"
)

# Print Dxy results separately

cat("\nDxy imputation comparison:\n")

print(
  
  comparison_summary %>%
    
    filter(statistic == "dxy"),
  
  n = Inf,
  
  width = Inf
)

# ============================================================
# 22. Save processed data
# ============================================================

fwrite(
  
  pixy_filtered,
  
  file.path(
    output_dir,
    "Pixy_all_windows.tsv.gz"
  ),
  
  sep = "\t"
)

saveRDS(
  
  list(
    
    chrom_coords = chrom_coords,
    
    pixy_all = pixy_all,
    
    pixy_filtered = pixy_filtered,
    
    pixy_plot = pixy_plot,
    
    pixy_paired = pixy_paired,
    
    difference_data = difference_data,
    
    population_info = population_info,
    
    population_colours = population_colours,
    
    comparison_summary = comparison_summary,
    
    y_limits = y_limits
  ),
  
  file.path(
    output_dir,
    "Pixy_processed.rds"
  )
)

# ============================================================
# 23. Final checks
# ============================================================

cat("\n====================================\n")
cat("Pixy plotting complete\n")
cat("====================================\n")

cat("\nImported rows:", nrow(pixy_all), "\n")

cat("Filtered rows:", nrow(pixy_filtered), "\n")

cat("Paired rows:", nrow(pixy_paired), "\n")

cat("\nOutput files:\n")

print(
  
  list.files(
    output_dir,
    recursive = TRUE
  )
)

cat(
  "\nResults saved in:",
  normalizePath(output_dir),
  "\n"
)
