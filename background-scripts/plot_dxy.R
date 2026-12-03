# ============================================================
# DXY COMPARISON - SIMON MARTIN vs EGGLIB vs PIXY
# All sites, non-imputed
# Belgium, France and Spain Barbate
# ============================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(data.table)

# ============================================================
# 1. Settings
# ============================================================

setwd("~/Documents/phd-pogonus/popgen-nov-2026")

original_dir <- "comparison_v2_missing50/allsites_noimpute"
pixy_dir <- "pixy/allsites_noimpute"

output_dir <- "Dxy_estimator_comparison"
dir.create(output_dir, showWarnings = FALSE)

pop_labels <- c(
  pop0 = "Belgium",
  pop1 = "France",
  pop4 = "Spain Barbate"
)

estimator_colours <- c(
  "Simon Martin" = "#000000",
  "EggLib" = "#984EA3",
  "Pixy" = "#238B45"
)

gap <- 9000000
min_sites <- 400
smooth_windows <- 51

point_size <- 0.25
point_alpha <- 0.04
line_width <- 0.65

dxy_ylim <- c(0, 0.05)

# ============================================================
# 2. Chromosome coordinates
# ============================================================

chrom_coords <- fread(
  "comparison_v2_missing50/scaflengthsLW.txt"
) %>%
  filter(grepl("^CHR([1-9]|10|11)$", chrom)) %>%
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
  identical(chrom_coords$chromosome, 1:11)
)

# ============================================================
# 3. Read Simon Martin and EggLib Dxy
# ============================================================

original_files <- list.files(
  original_dir,
  pattern = "^Pchal_Bar_LW\\.chr_([1-9]|10|11)\\.pop[014]\\.stats$",
  full.names = TRUE
)

stopifnot(length(original_files) == 33)

original_data <- bind_rows(lapply(original_files, function(f) {
  
  dat <- fread(
    f,
    na.strings = c("NA", "NaN", "nan", "-nan", "None", "")
  )
  
  chr <- as.integer(
    sub(".*\\.chr_([0-9]+)\\.pop.*", "\\1", basename(f))
  )
  
  pop <- sub(
    ".*\\.(pop[014])\\.stats$",
    "\\1",
    basename(f)
  )
  
  simon_col <- grep(
    "^dxy_",
    names(dat),
    value = TRUE
  )
  
  egglib_col <- grep(
    "^Dxy_.*_egg$",
    names(dat),
    value = TRUE
  )
  
  stopifnot(
    length(simon_col) == 1,
    length(egglib_col) == 1
  )
  
  data.frame(
    chromosome = chr,
    population = pop,
    start = as.numeric(dat$start),
    end = as.numeric(dat$end),
    original_sites = as.numeric(dat$sites),
    
    Simon_Martin = suppressWarnings(
      as.numeric(dat[[simon_col]])
    ),
    
    EggLib = suppressWarnings(
      as.numeric(dat[[egglib_col]])
    )
  )
}))

# ============================================================
# 4. Read Pixy Dxy
# ============================================================

pixy_files <- list.files(
  pixy_dir,
  pattern = "^Pchal_Bar_LW\\.chr_([1-9]|10|11)\\.pop[014]_dxy\\.txt$",
  full.names = TRUE
)

stopifnot(length(pixy_files) == 33)

pixy_data <- bind_rows(lapply(pixy_files, function(f) {
  
  dat <- fread(
    f,
    na.strings = c("NA", "NaN", "nan", "-nan", "None", "")
  )
  
  chr <- as.integer(
    sub(".*\\.chr_([0-9]+)\\.pop.*", "\\1", basename(f))
  )
  
  pop <- sub(
    ".*\\.(pop[014])_dxy\\.txt$",
    "\\1",
    basename(f)
  )
  
  stopifnot(
    all(c(
      "window_pos_1",
      "window_pos_2",
      "no_sites",
      "avg_dxy"
    ) %in% names(dat))
  )
  
  data.frame(
    chromosome = chr,
    population = pop,
    start = as.numeric(dat$window_pos_1),
    end = as.numeric(dat$window_pos_2),
    pixy_sites = as.numeric(dat$no_sites),
    
    Pixy = suppressWarnings(
      as.numeric(dat$avg_dxy)
    )
  )
}))

# ============================================================
# 5. Match identical genomic windows
# ============================================================

join_keys <- c(
  "chromosome",
  "population",
  "start",
  "end"
)

# Check for duplicated windows

stopifnot(
  !anyDuplicated(original_data[join_keys]),
  !anyDuplicated(pixy_data[join_keys])
)

dxy_matched <- inner_join(
  original_data,
  pixy_data,
  by = join_keys
) %>%
  as_tibble()

cat("\nOriginal windows:", nrow(original_data), "\n")
cat("Pixy windows:", nrow(pixy_data), "\n")
cat("Matched windows:", nrow(dxy_matched), "\n")

if (nrow(dxy_matched) == 0) {
  stop(
    "No matching windows. Check coordinate conventions ",
    "and window boundaries between Pixy and the original files."
  )
}

# ============================================================
# 6. Filter and calculate genome-wide coordinates
# ============================================================

dxy_matched <- dxy_matched %>%
  filter(
    original_sites >= min_sites,
    pixy_sites >= min_sites,
    is.finite(Simon_Martin),
    is.finite(EggLib),
    is.finite(Pixy)
  ) %>%
  left_join(
    chrom_coords %>%
      select(chromosome, chromStarts, chromLengths),
    by = "chromosome"
  ) %>%
  filter(
    start >= 1,
    end >= start,
    end <= chromLengths
  ) %>%
  mutate(
    mid = (start + end) / 2,
    
    chromPosMb = (mid + chromStarts - 1) / 1e6,
    
    comparison = factor(
      pop_labels[population],
      levels = unname(pop_labels)
    )
  )

stopifnot(nrow(dxy_matched) > 0)

cat("\nRetained matched windows:\n")

print(
  dxy_matched %>% count(comparison),
  n = Inf
)

# ============================================================
# 7. Convert to long format
# ============================================================

dxy_long <- dxy_matched %>%
  pivot_longer(
    cols = c(Simon_Martin, EggLib, Pixy),
    names_to = "estimator",
    values_to = "Dxy"
  ) %>%
  mutate(
    estimator = factor(
      estimator,
      levels = c("Simon_Martin", "EggLib", "Pixy"),
      labels = c("Simon Martin", "EggLib", "Pixy")
    )
  )

# ============================================================
# 8. Rolling median smoothing
# ============================================================

rolling_median <- function(x, k = smooth_windows) {
  
  half <- floor(k / 2)
  
  vapply(
    seq_along(x),
    function(i) {
      
      median(
        x[
          max(1, i - half):
            min(length(x), i + half)
        ],
        na.rm = TRUE
      )
    },
    numeric(1)
  )
}

# Avoid connecting lines across large genomic gaps

line_segments <- function(position) {
  
  distances <- diff(position)
  
  positive <- distances[
    is.finite(distances) & distances > 0
  ]
  
  typical_step <- if (length(positive) > 0) {
    median(positive)
  } else {
    Inf
  }
  
  cumsum(c(FALSE, distances > 3 * typical_step))
}

dxy_plot <- dxy_long %>%
  group_by(
    comparison,
    chromosome,
    estimator
  ) %>%
  arrange(mid, .by_group = TRUE) %>%
  mutate(
    segment = line_segments(mid)
  ) %>%
  group_by(
    comparison,
    chromosome,
    estimator,
    segment
  ) %>%
  mutate(
    smooth = rolling_median(Dxy)
  ) %>%
  ungroup()

# ============================================================
# 9. Genome-wide Dxy comparison
# ============================================================

p_dxy <- ggplot(
  dxy_plot,
  aes(
    x = chromPosMb,
    colour = estimator
  )
) +
  
  # Alternating chromosome backgrounds
  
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
    values = c(
      "0" = "gray90",
      "1" = "gray96"
    ),
    guide = "none"
  ) +
  
  # Transparent raw estimates
  
  geom_point(
    aes(y = Dxy),
    size = point_size,
    alpha = point_alpha,
    show.legend = FALSE
  ) +
  
  # Smoothed estimator lines
  
  geom_line(
    aes(
      y = smooth,
      group = interaction(
        chromosome,
        estimator,
        segment
      )
    ),
    linewidth = line_width
  ) +
  
  scale_colour_manual(
    values = estimator_colours
  ) +
  
  facet_grid(
    comparison ~ .,
    drop = FALSE
  ) +
  
  scale_x_continuous(
    breaks = chrom_coords$chromMid / 1e6,
    labels = chrom_coords$chromosome,
    limits = c(
      min(chrom_coords$chromStarts) / 1e6,
      max(chrom_coords$chromEnds) / 1e6
    ),
    expand = c(0, 0)
  ) +
  
  coord_cartesian(
    ylim = dxy_ylim
  ) +
  
  labs(
    x = "Chromosome",
    y = expression(D[xy]),
    colour = NULL,
    title = "Genome-wide comparison of Dxy estimators",
    subtitle = paste0(
      "All sites, non-imputed | Matched windows | ",
      smooth_windows,
      "-window rolling median"
    )
  ) +
  
  theme_bw(base_size = 12) +
  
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
    panel.spacing = grid::unit(0.4, "lines"),
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(
      size = 10,
      colour = "gray40"
    )
  )

print(p_dxy)

ggsave(
  file.path(
    output_dir,
    "Dxy_Simon_EggLib_Pixy_genomewide.pdf"
  ),
  plot = p_dxy,
  width = 15,
  height = 7
)

# ============================================================
# 10. Simple summary statistics
# ============================================================

dxy_summary <- dxy_matched %>%
  group_by(comparison) %>%
  summarise(
    matched_windows = n(),
    
    mean_Simon_Martin = mean(Simon_Martin),
    mean_EggLib = mean(EggLib),
    mean_Pixy = mean(Pixy),
    
    cor_Simon_EggLib = cor(Simon_Martin, EggLib),
    cor_Simon_Pixy = cor(Simon_Martin, Pixy),
    cor_EggLib_Pixy = cor(EggLib, Pixy),
    
    mean_diff_Pixy_Simon = mean(Pixy - Simon_Martin),
    mean_diff_Pixy_EggLib = mean(Pixy - EggLib),
    
    .groups = "drop"
  )

print(dxy_summary, n = Inf, width = Inf)

fwrite(
  dxy_summary,
  file.path(output_dir, "Dxy_estimator_summary.tsv"),
  sep = "\t"
)
