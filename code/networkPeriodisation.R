######################## Network Periodisation Approach ########################
#------------------------------------------------------------------------------#

# --- Last edited: 2026-11-30 -------------------------------------------------#

#------------------------------------------------------------------------------#
## Required packages ----------------------------------------------------------#
#------------------------------------------------------------------------------#

library(tidyverse)
library(igraph)
library(patchwork)

#------------------------------------------------------------------------------#
## Parameters -----------------------------------------------------------------#
#------------------------------------------------------------------------------#

# Working directory = repository root 
repo_root <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1) return(dirname(dirname(normalizePath(f))))
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
    return(dirname(dirname(rstudioapi::getActiveDocumentContext()$path)))
  getwd()
}
setwd(repo_root())

args <- commandArgs(TRUE)
lang <- if (length(args) >= 1) args[1] else "GER"

k           <- 3
lambda      <- 0.01
bandwidths  <- c(10, 20, 30)  # kernel sigma in years
smooth_fac  <- 0.37           # smoothing sigma = 0.37 * bw (= old ksmooth)
min_gap     <- 25             # years between minima within one scale
min_prom_sd <- 0.5            # minimum depth of a dip, in SDs of the series
tolerance   <- 10             # max distance for two scales to agree
cluster_gap <- 30             # boundaries closer than this are merged
min_edges   <- 20             # mask years with fewer (weighted) edges
n_perm      <- 500
main_bw     <- 20             # bandwidth reported in the main text
cr_ylim     <- c(0.92, 1.06)
lambdas     <- c(0, 0.005, 0.01, 0.02)   # decay rates for robustness checks
n_perm_lambda <- 200          # permutations per decay rate (null models across lambda)
n_leiden    <- 100            # Leiden runs (seeds 1..n_leiden)
seed        <- 1              # every random block below is seeded with this

metadata_dir <- "data/metadata/"
derived_dir  <- paste0("data/derived/", lang, "/")
results_dir  <- paste0("results/", lang, "/")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

cache_dir <- paste0(results_dir, "cache/")
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

# Check cache
cached <- function(name, expr) {
  tf <- tempfile()
  writeLines(c(deparse(list(k, lambda, bandwidths, smooth_fac, min_gap,
                            min_prom_sd, tolerance, cluster_gap, min_edges,
                            n_perm, lambdas, n_perm_lambda, seed)),
               unname(tools::md5sum(c(sim_file, corpus_file)))), tf)
  key <- substr(unname(tools::md5sum(tf)), 1, 10)
  f <- paste0(cache_dir, name, "_", lang, "_", key, ".rds")
  if (file.exists(f)) return(readRDS(f))
  x <- expr
  saveRDS(x, f)
  x
}

#------------------------------------------------------------------------------#
## Visual language ------------------------------------------------------------#
#------------------------------------------------------------------------------#

dsh_teal   <- "#2E9183"
slate_blue <- "#4A6473"
dark_grey  <- "#2B2B2B"
light_grey <- "#D9D9D9"

theme_dsh <- function() {
  theme_minimal(base_size = 8) +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = light_grey, linewidth = 0.3),
      
      axis.title = element_text(colour = dark_grey),
      axis.text  = element_text(colour = dark_grey),
      
      strip.background = element_blank(),
      strip.text = element_text(
        face = "bold",
        size = 10
      ),
      
      plot.margin = unit(c(1, 5, 7.5, 1), "pt")
    )
}

# Corpus figures (Figs. 1-4): see code/figuresPubYears_CoveredYears.R

#------------------------------------------------------------------------------#
#------------------------------------------------------------------------------#
# ANALYSIS --------------------------------------------------------------------#
#------------------------------------------------------------------------------#
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
## Data import ----------------------------------------------------------------#
#------------------------------------------------------------------------------#

corpus_file <- paste0(metadata_dir, lang, "_corpus.csv")
sim_file    <- paste0(derived_dir, "doc2vec_adjacency_", lang, ".csv")

corpus <- read.csv(corpus_file, sep = ";",
                   encoding = "UTF-8") %>%
  mutate(composite_key = paste0(wikiname, "_", wikiID))

year_lookup <- setNames(corpus$pub_year, corpus$composite_key)

edges <- read.csv(paste0(derived_dir, "nearest_neighbours_", k, "_decay=", lambda, "_df_",
                         lang, ".csv"), encoding = "UTF-8") %>%
  mutate(
    source_year = year_lookup[Text],
    target_year = year_lookup[NearestNeighbour]
  ) %>%
  filter(!is.na(source_year) & !is.na(target_year))

edges <- edges %>%
  mutate(dt    = source_year - target_year,
         score = SimilarityScore / exp(-lambda * dt))

sim <- as.matrix(read.csv(sim_file,
                          row.names = 1, check.names = FALSE,
                          encoding = "UTF-8"))

message(sum(!rownames(sim) %in% names(year_lookup)),
        " matrix texts not found in corpus.")
sim <- sim[rownames(sim) %in% names(year_lookup),
           colnames(sim) %in% names(year_lookup)]
sim_years <- unname(year_lookup[rownames(sim)])

#------------------------------------------------------------------------------#
## Functions ------------------------------------------------------------------#
#------------------------------------------------------------------------------#

build_network <- function(sim, years, k, lambda) {
  rows <- list()
  for (i in seq_len(nrow(sim))) {
    earlier <- which(years < years[i])
    if (length(earlier) == 0) next
    dt  <- years[i] - years[earlier]
    top <- order(sim[i, earlier] * exp(-lambda * dt),
                 decreasing = TRUE)[1:min(k, length(earlier))]
    rows[[i]] <- tibble(Text             = rownames(sim)[i],
                        NearestNeighbour = rownames(sim)[earlier[top]],
                        source_year = years[i],
                        target_year = years[earlier[top]],
                        score       = sim[i, earlier[top]])
  }
  bind_rows(rows)
}

# Coherence ratio at all scales + minima + consensus boundaries.
# Local = source and target near t; baseline = source near t, target far from t
run_cr <- function(edges, min_prom_sd = 0.5) {
  agg <- edges %>%
    group_by(source_year, target_year) %>%
    summarise(n = n(), s_sum = sum(score), .groups = "drop")
  years_seq <- seq(min(agg$target_year), max(agg$source_year), by = 2)
  
  ratios <- map_dfr(bandwidths, function(bw) {
    ws <- exp(-outer(years_seq, agg$source_year, "-")^2 / (2 * bw^2))
    wt <- exp(-outer(years_seq, agg$target_year, "-")^2 / (2 * bw^2))
    w_in  <- ws * wt
    w_out <- ws * (1 - wt)
    w_out[w_out <= 0.01] <- 0
    
    n_in  <- drop(w_in  %*% agg$n)
    n_out <- drop(w_out %*% agg$n)
    ratio <- (drop(w_in %*% agg$s_sum) / n_in) /
      (drop(w_out %*% agg$s_sum) / n_out)
    ratio[n_in < min_edges | n_out < min_edges] <- NA   # thin years
    
    # Gaussian smoothing with explicit sigma; masked years stay NA
    ok <- !is.na(ratio)
    w  <- exp(-outer(years_seq, years_seq[ok], "-")^2 /
                (2 * (smooth_fac * bw)^2))
    smooth <- drop(w %*% ratio[ok]) / rowSums(w)
    smooth[!ok] <- NA
    
    tibble(year = years_seq, bw = bw, ratio = ratio, ratio_smooth = smooth,
           n_in = n_in, n_out = n_out)
  })
  
  # Minima: local dips with prominence >= min_prom_sd SDs; within min_gap,
  # the deepest dip wins
  find_extrema <- function(sgn) map_dfr(bandwidths, function(b) {
    r <- filter(ratios, bw == b)
    y <- sgn * r$ratio_smooth
    cand <- which(y < lag(y) & y < lead(y))
    prom <- suppressWarnings(map_dbl(cand, function(i) {
      left  <- y[r$year >= r$year[i] - min_gap & r$year < r$year[i]]
      right <- y[r$year >  r$year[i] & r$year <= r$year[i] + min_gap]
      min(max(left, na.rm = TRUE), max(right, na.rm = TRUE)) - y[i]
    }))
    m <- tibble(year = r$year[cand], prominence = prom) %>%
      filter(is.finite(prominence),
             prominence >= min_prom_sd * sd(y, na.rm = TRUE)) %>%
      arrange(desc(prominence))
    keep <- c()
    for (j in seq_len(nrow(m))) {
      if (all(abs(m$year[j] - keep) >= min_gap)) keep <- c(keep, m$year[j])
    }
    filter(m, year %in% keep) %>% mutate(bw = b)
  })
  minima <- find_extrema(1)
  maxima <- find_extrema(-1)
  
  # Consensus: pairs of scales within tolerance; 3/3 recorded separately
  pairs <- minima %>%
    cross_join(minima, suffix = c("1", "2")) %>%
    filter(bw1 < bw2, abs(year1 - year2) <= tolerance) %>%
    mutate(centre = (year1 + year2) / 2,
           scale_spread = abs(year1 - year2))
  pairs$full_consensus <- map_lgl(seq_len(nrow(pairs)), function(i) {
    third <- filter(minima, !bw %in% c(pairs$bw1[i], pairs$bw2[i]))
    any(abs(third$year - pairs$centre[i]) <= tolerance)
  })
  
  if (nrow(pairs) == 0) {   # no agreement between any two scales
    return(list(ratios = ratios, minima = minima, maxima = maxima,
                boundaries = tibble(centre = numeric(),
                                    full_consensus = logical())))
  }
  
  boundaries <- pairs %>%
    arrange(centre) %>%
    mutate(cluster = cumsum(diff(c(-Inf, centre)) > cluster_gap)) %>%
    group_by(cluster) %>%
    summarise(
      centre         = round(mean(centre)),
      zone_start     = min(pmin(year1, year2)),
      zone_end       = max(pmax(year1, year2)),
      scale_spread   = min(scale_spread),
      full_consensus = any(full_consensus),
      .groups = "drop"
    )
  
  list(ratios = ratios, minima = minima, maxima = maxima, boundaries = boundaries)
}

#------------------------------------------------------------------------------#
## Main analysis --------------------------------------------------------------#
#------------------------------------------------------------------------------#

# Check: does rebuilding from the matrix reproduce the edge file?
rebuilt <- build_network(sim, sim_years, k, lambda)

mismatch <- edges %>%
  anti_join(rebuilt, by = c("Text", "NearestNeighbour")) %>%
  mutate(
    in_matrix   = Text %in% rownames(sim) & NearestNeighbour %in% rownames(sim),
    # does the matrix hold the same cosine the notebook used for this edge?
    same_cosine = in_matrix &
      abs(sim[cbind(match(Text, rownames(sim)),
                    match(NearestNeighbour, rownames(sim)))] - score) < 1e-6
  )
message("Rebuilt network reproduces ",
        round(100 * (1 - nrow(mismatch) / nrow(edges)), 1), "% of edges.")
print(count(mismatch, in_matrix, same_cosine))
write_csv(mismatch, paste0(results_dir, "edge_mismatch_", lang, ".csv"))

main <- run_cr(rebuilt)
print(main$boundaries)

write_csv(main$ratios,     paste0(results_dir, "ratios_", lang, ".csv"))
write_csv(main$minima,     paste0(results_dir, "minima_", lang, ".csv"))
write_csv(main$maxima,     paste0(results_dir, "maxima_", lang, ".csv"))
write_csv(main$boundaries, paste0(results_dir, "boundaries_", lang, ".csv"))

#------------------------------------------------------------------------------#
## Plotting -------------------------------------------------------------------#
#------------------------------------------------------------------------------#

ratios <- main$ratios %>% mutate(bw = factor(paste("bw =", bw)))

p <- ggplot(ratios, aes(x = year, y = ratio_smooth, colour = bw)) +
  geom_hline(yintercept = 1, linetype = "dotted", colour = "grey40") +
  geom_rect(
    data = main$boundaries,
    aes(xmin = pmin(zone_start, centre - 1), xmax = pmax(zone_end, centre + 1),
        ymin = -Inf, ymax = Inf, alpha = full_consensus),
    fill = "darkgrey", inherit.aes = FALSE
  ) +
  scale_alpha_manual(values = c(`FALSE` = 0.12, `TRUE` = 0.3),
                     labels = c(`FALSE` = "2 of 3 scales",
                                `TRUE`  = "3 of 3 scales"),
                     name = NULL) +
  geom_line(linewidth = 1.1, na.rm = TRUE) +
  scale_colour_manual(values = c(dsh_teal, slate_blue, dark_grey)) +
  labs(y = "Coherence Ratio", x = "Publication Year", colour = NULL) +
  theme_dsh()

print(p)

ggsave(paste0(results_dir, "networkPeriodisation_", lang, ".png"),
       plot = p, dpi = 360, width = 20, height = 6, units = "cm")

#------------------------------------------------------------------------------#
## Tolerance check ------------------------------------------------------------#
#------------------------------------------------------------------------------#

# Same analysis with a 30-year instead of a 10-year agreement tolerance
tolerance_main <- tolerance
tolerance      <- 30
main_tol30     <- run_cr(rebuilt)
tolerance      <- tolerance_main

print(main_tol30$boundaries)
write_csv(main_tol30$boundaries,
          paste0(results_dir, "boundaries_tolerance30_", lang, ".csv"))

#------------------------------------------------------------------------------#
## Baseline: no network constraints -------------------------------------------#
#------------------------------------------------------------------------------#

# All pairs, no direction, no decay, no top-k
idx <- which(row(sim) != col(sim), arr.ind = TRUE)
all_pairs <- tibble(source_year = sim_years[idx[, 1]],
                    target_year = sim_years[idx[, 2]],
                    score       = sim[idx])

base_undirected <- run_cr(all_pairs)
base_directed   <- run_cr(filter(all_pairs, target_year < source_year))

baseline_comparison <- bind_rows(
  main$boundaries            %>% mutate(model = "time-sensitive network"),
  base_directed$boundaries   %>% mutate(model = "all pairs, directed"),
  base_undirected$boundaries %>% mutate(model = "all pairs, undirected")
)
print(baseline_comparison)
write_csv(baseline_comparison,
          paste0(results_dir, "baseline_comparison_", lang, ".csv"))

#------------------------------------------------------------------------------#
## Sensitivity grid -----------------------------------------------------------#
#------------------------------------------------------------------------------#

grid <- expand_grid(k = c(3, 5, 10), lambda = lambdas)

grid_results <- cached("grid_results", pmap_dfr(grid, function(k, lambda) {
  run_cr(build_network(sim, sim_years, k, lambda))$boundaries %>%
    mutate(k = k, lambda = lambda)
}))
write_csv(grid_results,
          paste0(results_dir, "sensitivity_boundaries_", lang, ".csv"))

# Share of the 12 settings in which each main boundary reappears
robustness <- main$boundaries %>%
  mutate(
    share_2of3 = map_dbl(centre, function(c)
      nrow(distinct(filter(grid_results, abs(centre - c) <= tolerance),
                    k, lambda)) / nrow(grid)),
    share_3of3 = map_dbl(centre, function(c)
      nrow(distinct(filter(grid_results, full_consensus,
                           abs(centre - c) <= tolerance),
                    k, lambda)) / nrow(grid))
  )
print(robustness)
write_csv(robustness, paste0(results_dir, "sensitivity_robustness_", lang,
                             ".csv"))

#------------------------------------------------------------------------------#
## Null models ----------------------------------------------------------------#
#------------------------------------------------------------------------------#

# Two statistics per scale:
# - max_prom:  the deepest dip anywhere in the series (test of single boundaries)
# - amplitude: SD of the smoothed curve (test of the curve as a whole)
# p-value = share of permutations with a value at least as large as observed.

null_stats <- function(res) {
  amp <- res$ratios %>%
    group_by(bw) %>%
    summarise(amplitude = sd(ratio_smooth, na.rm = TRUE), .groups = "drop")
  prom <- res$minima %>%
    group_by(bw) %>%
    summarise(max_prom = max(prominence), .groups = "drop")
  peak <- res$maxima %>%
    group_by(bw) %>%
    summarise(max_peak = max(prominence), .groups = "drop")
  left_join(amp, prom, by = "bw") %>%
    left_join(peak, by = "bw") %>%
    mutate(max_prom = replace_na(max_prom, 0),
           max_peak = replace_na(max_peak, 0))
}

# (1) Shuffle scores across edges, keep network and dates
null_score <- cached("null_score", {
  set.seed(seed)
  map_dfr(1:n_perm, function(i) {
    null_stats(run_cr(mutate(rebuilt, score = sample(score)), min_prom_sd = 0))
  })
})

# (2) Shuffle publication dates across texts and rebuild the network
null_date_runs <- cached("null_date_runs", {
  set.seed(seed)
  map(1:n_perm, function(i) {
    run_cr(build_network(sim, sample(sim_years), k, lambda), min_prom_sd = 0)
  })
})
null_date <- map_dfr(null_date_runs, null_stats)

null_envelope <- map_dfr(null_date_runs, "ratios") %>%
  group_by(bw, year) %>%
  summarise(lo = quantile(ratio_smooth, 0.025, na.rm = TRUE),
            hi = quantile(ratio_smooth, 0.975, na.rm = TRUE),
            .groups = "drop")
write_csv(null_envelope, paste0(results_dir, "null_envelope_", lang, ".csv"))

p_values <- main$minima %>%
  mutate(
    p_score = map2_dbl(bw, prominence, ~(1 + sum(null_score$max_prom[null_score$bw == .x] >= .y)) / (1 + n_perm)),
    p_date  = map2_dbl(bw, prominence, ~(1 + sum(null_date$max_prom[null_date$bw == .x] >= .y)) / (1 + n_perm))
  )
print(p_values)
write_csv(p_values, paste0(results_dir, "null_pvalues_", lang, ".csv"))

p_values_peaks <- main$maxima %>%
  mutate(
    p_score = map2_dbl(bw, prominence, ~(1 + sum(null_score$max_peak[null_score$bw == .x] >= .y)) / (1 + n_perm)),
    p_date  = map2_dbl(bw, prominence, ~(1 + sum(null_date$max_peak[null_date$bw == .x] >= .y)) / (1 + n_perm))
  )
print(p_values_peaks)
write_csv(p_values_peaks, paste0(results_dir, "null_pvalues_peaks_", lang, ".csv"))

# Whole-curve test: is the observed curve more structured than chance?
whole_curve <- null_stats(main) %>%
  select(bw, amplitude) %>%
  mutate(
    p_score = map2_dbl(bw, amplitude, ~(1 + sum(null_score$amplitude[null_score$bw == .x] >= .y)) / (1 + n_perm)),
    p_date  = map2_dbl(bw, amplitude, ~(1 + sum(null_date$amplitude[null_date$bw == .x] >= .y)) / (1 + n_perm))
  )
print(whole_curve)
write_csv(whole_curve, paste0(results_dir, "null_wholecurve_", lang, ".csv"))

#------------------------------------------------------------------------------#
## Null models across decay rates ---------------------------------------------#
#------------------------------------------------------------------------------#

# Date-shuffle test repeated for every decay rate: are the dips significant
# regardless of lambda? (lambda = 0.01 is the main analysis above.)
null_by_lambda <- cached("null_by_lambda", map_dfr(lambdas, function(l) {
  obs <- run_cr(build_network(sim, sim_years, k, l))
  if (l == lambda) {
    null <- null_date            
    np   <- n_perm
  } else {
    set.seed(seed)
    null <- map_dfr(1:n_perm_lambda, function(i) {
      null_stats(run_cr(build_network(sim, sample(sim_years), k, l),
                        min_prom_sd = 0))
    })
    np <- n_perm_lambda
  }
  minima <- obs$minima %>%
    mutate(p_date = map2_dbl(bw, prominence,
                             ~(1 + sum(null$max_prom[null$bw == .x] >= .y)) / (1 + np)),
           test = "dip")
  curve <- null_stats(obs) %>%
    transmute(bw, year = NA_real_, prominence = amplitude,
              p_date = map2_dbl(bw, amplitude,
                                ~(1 + sum(null$amplitude[null$bw == .x] >= .y)) / (1 + np)),
              test = "whole curve (amplitude)")
  bind_rows(minima, curve) %>%
    rename(value = prominence) %>%    # dip depth, or curve amplitude
    mutate(lambda = l, n_perm = np)
}))
print(null_by_lambda, n = Inf)
write_csv(null_by_lambda, paste0(results_dir, "null_by_lambda_", lang, ".csv"))

#------------------------------------------------------------------------------#
## Decay and indegree bias ----------------------------------------------------#
#------------------------------------------------------------------------------#

# Does the decay stop early texts from collecting more incoming edges?
# Compare indegree by publication year across decay rates (lambda = 0: no decay).
decay_bias <- map_dfr(lambdas, function(l) {
  net   <- build_network(sim, sim_years, k, l)
  indeg <- table(factor(net$NearestNeighbour, levels = rownames(sim)))
  tibble(key = rownames(sim), year = sim_years,
         indegree = as.integer(indeg), lambda = l)
})

decay_bias_summary <- decay_bias %>%
  group_by(lambda) %>%
  summarise(
    spearman_year_indegree = cor(year, indegree, method = "spearman"),
    share_edges_to_first_quarter = sum(indegree[year <= quantile(year, 0.25)]) /
      sum(indegree),
    max_indegree = max(indegree),
    .groups = "drop"
  )
print(decay_bias_summary)
write_csv(decay_bias_summary, paste0(results_dir, "decay_bias_", lang, ".csv"))

p_bias <- decay_bias %>%
  mutate(period = floor(year / 25) * 25,
         lambda = factor(paste("lambda =", lambda),
                         levels = paste("lambda =", lambdas))) %>%
  group_by(lambda, period) %>%
  summarise(mean_indegree = mean(indegree), .groups = "drop") %>%
  ggplot(aes(period, mean_indegree, colour = lambda)) +
  geom_line(linewidth = 1.1) +
  scale_colour_manual(values = c(dark_grey, slate_blue, dsh_teal, light_grey)) +
  labs(x = "Publication Year (25-year bins)", y = "Mean Indegree", colour = NULL) +
  theme_dsh()

ggsave(paste0(results_dir, "decay_bias_", lang, ".png"),
       plot = p_bias, dpi = 360, width = 14, height = 6, units = "cm")

#------------------------------------------------------------------------------#
## Network metrics and communities --------------------------------------------#
#------------------------------------------------------------------------------#

# Leiden is randomised and its result also depends on the igraph version.
# It is therefore run with n_leiden seeds: the partition with the highest
# modularity is used for the tables and the figure, and the spread across
# seeds is reported.
to_undirected <- if (exists("as_undirected")) as_undirected else as.undirected

leiden_runs <- function(gu) map(seq_len(n_leiden), function(s) {
  set.seed(s)
  cluster_leiden(gu, objective_function = "modularity",
                 weights = E(gu)$weight, n_iterations = -1)
})
leiden_summary <- function(gu, runs) {
  mods <- map_dbl(runs, ~modularity(gu, membership(.x), weights = E(gu)$weight))
  ncom <- map_dbl(runs, ~max(membership(.x)))
  list(best = runs[[which.max(mods)]], mods = mods, ncom = ncom)
}

g <- graph_from_data_frame(
  rebuilt %>% select(Text, NearestNeighbour, weight = score),
  directed = TRUE, vertices = rownames(sim))
g_u  <- to_undirected(g, mode = "collapse", edge.attr.comb = list(weight = "mean"))
runs <- leiden_runs(g_u)
lsum <- leiden_summary(g_u, runs)
comm <- lsum$best
indeg_all <- degree(g, mode = "in")

metrics <- tibble(
  nodes           = vcount(g),
  edges           = ecount(g),
  density         = edge_density(g),
  mean_indegree   = mean(indeg_all),
  median_indegree = median(indeg_all),
  max_indegree    = max(indeg_all),
  n_communities   = max(membership(comm)),           # best partition
  modularity      = max(lsum$mods),
  n_communities_min = min(lsum$ncom), n_communities_max = max(lsum$ncom),
  modularity_min    = min(lsum$mods), modularity_max    = max(lsum$mods),
  n_leiden          = n_leiden
)
print(metrics)
write_csv(metrics, paste0(results_dir, "network_metrics_", lang, ".csv"))

# Time span of each community, to compare with the CR boundaries
community_spans <- function(membership_vec) {
  tibble(key = names(membership_vec), community = as.integer(membership_vec)) %>%
    mutate(year = year_lookup[key]) %>%
    group_by(community) %>%
    summarise(n = n(), start = quantile(year, 0.1), median = median(year),
              end = quantile(year, 0.9), .groups = "drop") %>%
    arrange(median)
}
memb <- setNames(membership(comm), V(g_u)$name)
communities <- community_spans(memb)
print(communities)
write_csv(communities, paste0(results_dir, "communities_", lang, ".csv"))

# How often (share of Leiden seeds) does a community break coincide with each
# CR boundary? A break: one community whose median lies before the boundary
# ends (90th percentile) within 5 years of it, and another whose median lies
# after it starts (10th percentile) within 5 years of it.
community_support <- main$boundaries %>%
  select(centre) %>%
  mutate(share_seeds_with_community_break = map_dbl(centre, function(c) {
    mean(map_lgl(runs, function(r) {
      sp <- community_spans(setNames(membership(r), V(g_u)$name))
      any(sp$median < c & abs(sp$end - c) <= 5) && any(sp$median > c & abs(sp$start - c) <= 5)
    }))
  }))
print(community_support)
write_csv(community_support, paste0(results_dir, "communities_boundary_support_", lang, ".csv"))

# Members of each community, to interpret them (incl. parallel communities
# whose time spans overlap)
community_members <- tibble(key = names(memb), community = as.integer(memb)) %>%
  mutate(year = year_lookup[key],
         indegree = indeg_all[key]) %>%
  left_join(select(corpus, composite_key, author, author_firstname, genre),
            by = c("key" = "composite_key")) %>%
  left_join(select(communities, community, median), by = "community") %>%
  arrange(median, community, year) %>%
  select(-median)
write_csv(community_members,
          paste0(results_dir, "communities_members_", lang, ".csv"))

# Pairs of communities with overlapping time spans (10th-90th percentile)
parallel_communities <- communities %>%
  cross_join(communities, suffix = c("_a", "_b")) %>%
  filter(community_a < community_b,
         start_a < end_b, start_b < end_a) %>%
  mutate(overlap_years = pmin(end_a, end_b) - pmax(start_a, start_b))
print(parallel_communities)
write_csv(parallel_communities,
          paste0(results_dir, "communities_parallel_", lang, ".csv"))

#------------------------------------------------------------------------------#
## Indegree and publication volume per year -----------------------------------#
#------------------------------------------------------------------------------#

indegree_by_year <- tibble(key = names(indeg_all), indegree = indeg_all) %>%
  mutate(year = year_lookup[key]) %>%
  group_by(year) %>%
  summarise(n_texts = n(), total_indegree = sum(indegree),
            mean_indegree = mean(indegree), .groups = "drop")
indegree_year_cor <- tibble(
  r_total_indegree_vs_n_texts = cor(indegree_by_year$total_indegree, indegree_by_year$n_texts),
  r_mean_indegree_vs_n_texts  = cor(indegree_by_year$mean_indegree,  indegree_by_year$n_texts)
)
print(indegree_year_cor)
write_csv(indegree_by_year,  paste0(results_dir, "indegree_by_year_", lang, ".csv"))
write_csv(indegree_year_cor, paste0(results_dir, "indegree_by_year_cor_", lang, ".csv"))

#------------------------------------------------------------------------------#
## Network export (for the network figures) -----------------------------------#
#------------------------------------------------------------------------------#

V(g)$year      <- unname(year_lookup[V(g)$name])
V(g)$indegree  <- unname(indeg_all[V(g)$name])
V(g)$community <- unname(memb[V(g)$name])
V(g)$author    <- corpus$author[match(V(g)$name, corpus$composite_key)]
write_graph(g, paste0(results_dir, "network_", lang, ".graphml"), format = "graphml")
write_csv(igraph::as_data_frame(g, what = "vertices"), paste0(results_dir, "network_nodes_", lang, ".csv"))
write_csv(igraph::as_data_frame(g, what = "edges"),    paste0(results_dir, "network_edges_", lang, ".csv"))

#------------------------------------------------------------------------------#
## Network metrics across k ---------------------------------------------------#
#------------------------------------------------------------------------------#

# Only metrics that are not fixed by construction: concentration of
# indegree and modularity (Leiden: best of n_leiden seeds, plus range)
metrics_by_k <- map_dfr(c(3, 5, 10), function(kk) {
  net <- build_network(sim, sim_years, kk, lambda)
  gk  <- graph_from_data_frame(select(net, Text, NearestNeighbour, weight = score),
                               directed = TRUE, vertices = rownames(sim))
  indeg <- sort(degree(gk, mode = "in"))
  n     <- length(indeg)
  gku   <- to_undirected(gk, mode = "collapse", edge.attr.comb = list(weight = "mean"))
  lk    <- leiden_summary(gku, leiden_runs(gku))
  tibble(
    k               = kk,
    max_indegree    = max(indeg),
    median_indegree = median(indeg),
    gini_indegree   = sum((2 * seq_len(n) - n - 1) * indeg) / (n * sum(indeg)),
    share_top1pct   = sum(tail(indeg, ceiling(n / 100))) / sum(indeg),
    share_zero      = mean(indeg == 0),
    n_communities   = max(membership(lk$best)),
    modularity      = max(lk$mods),
    n_communities_min = min(lk$ncom), n_communities_max = max(lk$ncom),
    modularity_min    = min(lk$mods)
  )
})
print(metrics_by_k)
write_csv(metrics_by_k, paste0(results_dir, "network_metrics_by_k_", lang, ".csv"))

#------------------------------------------------------------------------------#
## Main-text figure -----------------------------------------------------------#
#------------------------------------------------------------------------------#

periods <- list(
  GER = tribble(
    ~label,                 ~start, ~end, ~lane,
    "Enlightenment",         1720,  1785,  1,
    "Sturm und Drang",       1767,  1785,  2,
    "Classicism",            1786,  1805,  1,
    "Romanticism",           1795,  1835,  2,
    "Biedermeier/Vormärz",   1815,  1848,  1,
    "Realism",               1848,  1890,  2,
    "Naturalism",            1880,  1900,  1,
    "Modernism",             1890,  1920,  2),
  ENG = tribble(
    ~label,                 ~start, ~end, ~lane,
    "Augustan",              1700,  1745,  1,
    "Sensibility",           1740,  1785,  2,
    "Romantic",              1785,  1832,  1,
    "Victorian",             1832,  1901,  2,
    "Edwardian",             1901,  1914,  1,
    "Modernist",             1910,  1920,  2)
)[[lang]]

cr   <- filter(main$ratios, bw == main_bw)
xr   <- range(cr$year[!is.na(cr$ratio_smooth)])
env  <- filter(null_envelope, bw == main_bw, year >= xr[1], year <= xr[2])
extrema_levels <- c("Dip, p < .05", "Dip, n.s.", "Peak, p < .05", "Peak, n.s.")
extrema <- bind_rows(mutate(p_values, type = "Dip"),
                     mutate(p_values_peaks, type = "Peak")) %>%
  filter(bw == main_bw) %>%
  left_join(select(cr, year, ratio_smooth), by = "year") %>%
  mutate(sig   = p_date < 0.05 & p_score < 0.05,
         key   = factor(paste0(type, ifelse(sig, ", p < .05", ", n.s.")),
                        levels = extrema_levels),
         vjust = ifelse(type == "Dip", 1.9, -0.9))

x_common  <- list(scale_x_continuous(expand = c(0, 0)),
                  coord_cartesian(xlim = xr))
bnd_lines <- geom_vline(xintercept = main$boundaries$centre,
                        linetype = "dashed", colour = "grey60", linewidth = 0.3)
no_x      <- theme(axis.text.x = element_blank(), axis.title.x = element_blank())

p_periods <- periods %>%
  mutate(start = pmax(start, xr[1]), end = pmin(end, xr[2])) %>%
  filter(end > start) %>%
  mutate(label = ifelse(end - start < 10, "", label)) %>%
  ggplot() +
  geom_rect(aes(xmin = start, xmax = end, ymin = lane - 0.45, ymax = lane + 0.45),
            fill = light_grey, colour = "white") +
  geom_text(aes(x = (start + end) / 2, y = lane, label = label),
            size = 2, colour = dark_grey) +
  bnd_lines +
  scale_y_reverse() +
  labs(y = "Periods") +
  x_common + theme_dsh() + no_x +
  theme(axis.text.y = element_blank(), panel.grid = element_blank(),
        axis.title.y = element_text(angle = 0, vjust = 0.5))

p_cr <- ggplot(cr, aes(x = year)) +
  geom_rect(data = main$boundaries,
            aes(xmin = zone_start - 1, xmax = zone_end + 1,
                ymin = -Inf, ymax = Inf, alpha = full_consensus),
            fill = slate_blue, inherit.aes = FALSE) +
  scale_alpha_manual(values = c(`FALSE` = 0.08, `TRUE` = 0.2),
                     labels = c(`FALSE` = "Boundary, 2 of 3 scales",
                                `TRUE`  = "Boundary, 3 of 3 scales"),
                     name = NULL) +
  geom_ribbon(data = env, aes(x = year, ymin = lo, ymax = hi),
              fill = light_grey, alpha = 0.8, inherit.aes = FALSE, na.rm = TRUE) +
  geom_hline(yintercept = 1, linetype = "dotted", colour = "grey40") +
  geom_point(aes(y = ratio), size = 0.4, colour = "grey65", na.rm = TRUE) +
  geom_line(aes(y = ratio_smooth), linewidth = 0.9, colour = dsh_teal, na.rm = TRUE) +
  geom_point(data = extrema, aes(x = year, y = ratio_smooth, shape = key),
             size = 1.8, colour = dark_grey, fill = dark_grey,
             inherit.aes = FALSE) +
  geom_text(data = extrema, aes(x = year, y = ratio_smooth, label = year,
                                vjust = vjust),
            size = 2.2, colour = dark_grey, inherit.aes = FALSE) +
  scale_shape_manual(values = c(`Dip, p < .05` = 25, `Dip, n.s.` = 6,
                                `Peak, p < .05` = 24, `Peak, n.s.` = 2),
                     name = NULL, drop = TRUE) +
  labs(y = paste0("Coherence ratio (bw = ", main_bw, ")")) +
  scale_x_continuous(expand = c(0, 0)) +
  coord_cartesian(xlim = xr, ylim = cr_ylim) +
  theme_dsh() + no_x

p_comm <- communities %>%
  filter(n >= 10) %>%
  mutate(community = fct_reorder(factor(community), median, .desc = TRUE)) %>%
  ggplot(aes(y = community)) +
  bnd_lines +
  geom_segment(aes(x = start, xend = end, yend = community, linewidth = n),
               colour = slate_blue, lineend = "round") +
  geom_point(aes(x = median), colour = "white", size = 0.6) +
  scale_linewidth(range = c(0.5, 3), name = "Texts per community") +
  labs(y = "Communities") +
  x_common + theme_dsh() + no_x +
  theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank())

p_n <- ggplot(tibble(year = sim_years), aes(x = year)) +
  geom_histogram(binwidth = 5, boundary = 0, fill = light_grey) +
  bnd_lines +
  labs(y = "Texts", x = "Publication year") +
  x_common + theme_dsh()

fig_main <- p_periods / p_cr / p_comm / p_n +
  plot_layout(heights = c(0.5, 3, 1.5, 0.7), guides = "collect") &
  theme(legend.position   = "bottom",
        legend.box        = "horizontal",
        legend.text       = element_text(size = 6),
        legend.title      = element_text(size = 6),
        legend.key.size   = unit(8, "pt"),
        legend.key.width  = unit(10, "pt"),
        legend.spacing.x  = unit(2, "pt"),
        legend.margin     = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(4, "pt"))

ggsave(paste0(results_dir, "networkPeriodisation_bw", main_bw, "_", lang, ".png"),
       plot = fig_main, dpi = 360, width = 17, height = 14, units = "cm")

#------------------------------------------------------------------------------#
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
## Session info (package versions) -------------------------------------------#
#------------------------------------------------------------------------------#

writeLines(capture.output(sessionInfo()), paste0(results_dir, "sessionInfo_", lang, ".txt"))
