########################## Network figures (Figs. 7-8) ##########################
#------------------------------------------------------------------------------#

# --- Last edited: 2026-11-30 -------------------------------------------------#

#------------------------------------------------------------------------------#
## Required packages ----------------------------------------------------------#
#------------------------------------------------------------------------------#

library(tidyverse)
library(igraph)
library(ggrepel)

#------------------------------------------------------------------------------#
## Set-up ---------------------------------------------------------------------#
#------------------------------------------------------------------------------#

to_undirected <- if (exists("as_undirected")) as_undirected else as.undirected

repo_root <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1) return(dirname(dirname(normalizePath(f))))
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
    return(dirname(dirname(rstudioapi::getActiveDocumentContext()$path)))
  getwd()
}
setwd(repo_root())
dir.create("Fig", showWarnings = FALSE)

dsh_teal   <- "#2E9183"
slate_blue <- "#4A6473"
dark_grey  <- "#2B2B2B"
light_grey <- "#D9D9D9"

#------------------------------------------------------------------------------#
## Networks -------------------------------------------------------------------#
#------------------------------------------------------------------------------#

# Texts named in the article: key in the corpus -> label
labels <- list(
  ENG = c(
    "OROONOKO_Q2453934"                  = "Behn, Oroonoko and The Fair Jilt (1688)",
    "THE_HISTORY_OF_THE_NUN_Q7739821"    = "Behn, The History of the Nun (1689)",
    "PAMELA_OR_VIRTUE_REWARDED_Q2048624" = "Richardson, Pamela (1740)",
    "THE_HISTORY_OF_TOM_JONES,_A_FOUNDLING_Q248096" = "Fielding, Tom Jones (1749)",
    "PRIDE_AND_PREJUDICE_Q170583"        = "Austen, Pride and Prejudice (1813)",
    "FRANKENSTEIN_Q150827"               = "Shelley, Frankenstein (1818)",
    "QUENTIN_DURWARD_Q2469230"           = "Scott, Quentin Durward (1823)",
    "VIVIAN_GREY_Q7937713"               = "Disraeli, Vivian Grey (1826)",
    "OLIVER_TWIST_Q164974"               = "Dickens, Oliver Twist (1838)",
    "ORLEY_FARM_(NOVEL)_Q16962094"       = "Trollope, Orley Farm (1861)",
    "HESTER_noWikiID"                    = "Oliphant, Hester (1883)",
    "THE_HEAVENLY_TWINS_noWikiID"        = "Grand, The Heavenly Twins (1893)",
    "LORD_JIM_Q727408"                   = "Conrad, Lord Jim (1900)",
    "THE_FORSYTE_SAGA_Q735319"           = "Galsworthy, The Forsyte Saga (1906)"),
  GER = c(
    "GROSZMUETHIGER_FELDHERR_ARMINIUS_noWikiID" = "Lohenstein, Arminius (1689)",
    "ASIATISCHE_BANISE_noWikiID"          = "Ziegler, Asiatische Banise (1689)",
    "SCHELMUFFSKY_Q107356648"             = "Reuter, Schelmuffsky (1696)",
    "DIE_INSEL_FELSENBURG_Q1664415"       = "Schnabel, Die Insel Felsenburg (1731)",
    "LEBEN_DER_SCHWEDISCHEN_GRAEFIN_VON_G_noWikiID" = "Gellert, Schwedische Gr\u00e4fin (1747)",
    "WILHELM_MEISTERS_LEHRJAHRE_Q1194031" = "Goethe, Wilhelm Meisters Lehrjahre (1794)",
    "DER_WINTERGARTEN_noWikiID"           = "Arnim, Der Wintergarten (1809)",
    "ARMUT,_REICHTUM,_SCHULD_UND_BUSSE_DER_GRAEFIN_DOLORES_Q689540" = "Arnim, Gr\u00e4fin Dolores (1810)",
    "DAS_JUNGE_EUROPA_noWikiID"           = "Laube, Das junge Europa (1833)",
    "NOVELLEN_AUS_OESTERREICH_noWikiID"   = "Saar, Novellen aus \u00d6sterreich (1877)",
    "EFFI_BRIEST_Q1296168"                = "Fontane, Effi Briest (1895)",
    "DER_BUETTNERBAUER_noWikiID"          = "Polenz, Der B\u00fcttnerbauer (1895)",
    "DER_UNTERTAN_Q476349"                = "Mann, Der Untertan")
)

# Common indegree scale for both networks, so that node sizes, colours and
# legend steps are directly comparable between the figures
max_indegree <- max(map_dbl(c("ENG", "GER"), function(l)
  max(read_csv(paste0("results/", l, "/network_nodes_", l, ".csv"),
               show_col_types = FALSE)$indegree)))
indegree_limits <- c(0, max_indegree)
indegree_breaks <- seq(0, max_indegree, by = 5)

plot_network <- function(lang, file) {
  nodes <- read_csv(paste0("results/", lang, "/network_nodes_", lang, ".csv"),
                    show_col_types = FALSE)
  edges <- read_csv(paste0("results/", lang, "/network_edges_", lang, ".csv"),
                    show_col_types = FALSE)

  g <- graph_from_data_frame(edges, directed = TRUE, vertices = nodes)

  # x fixed at publication year, y from a force-directed layout
  set.seed(1)
  yr <- V(g)$year
  lay <- layout_with_fr(to_undirected(g), niter = 2000,
                        minx = yr, maxx = yr,
                        weights = rep(1, ecount(g)))
  pos <- tibble(name = V(g)$name, x = yr,
                y = as.numeric(scale(lay[, 2])))

  e <- edges %>%
    left_join(pos, by = c("from" = "name")) %>%
    left_join(pos, by = c("to" = "name"), suffix = c("", "end"))

  n <- nodes %>%
    left_join(pos, by = "name") %>%
    arrange(indegree)                    # hubs drawn on top
  lab <- n %>%
    filter(name %in% names(labels[[lang]])) %>%
    mutate(label = labels[[lang]][name],
           label = ifelse(name == "DER_UNTERTAN_Q476349",
                          paste0(label, " (", year, ")"), label),
           # texts at the bottom-left edge: push their labels up and right
           nx = ifelse(year < 1700, 22, 0),
           ny = case_when(name == "OROONOKO_Q2453934" ~ 1.3,
                          name == "THE_HISTORY_OF_THE_NUN_Q7739821" ~ 0.7,
                          name == "GROSZMUETHIGER_FELDHERR_ARMINIUS_noWikiID" ~ 1.0,
                          name == "ASIATISCHE_BANISE_noWikiID" ~ -1.0,
                          name == "SCHELMUFFSKY_Q107356648" ~ 0.5,
                          name == "DIE_INSEL_FELSENBURG_Q1664415" ~ -0.6,
                          name == "LEBEN_DER_SCHWEDISCHEN_GRAEFIN_VON_G_noWikiID" ~ 0.7,
                          TRUE ~ 0))

  p <- ggplot() +
    geom_segment(data = e, aes(x = x, y = y, xend = xend, yend = yend),
                 colour = slate_blue, alpha = 0.12, linewidth = 0.15) +
    geom_point(data = n, aes(x = x, y = y, size = indegree, colour = indegree),
               alpha = 0.9, stroke = 0) +
    geom_point(data = lab, aes(x = x, y = y, size = indegree),
               shape = 21, colour = dark_grey, fill = NA, stroke = 0.4) +
    geom_text_repel(data = lab, aes(x = x, y = y, label = label),
                    nudge_x = lab$nx, nudge_y = lab$ny,
                    size = 2.2, colour = dark_grey,
                    bg.colour = "white", bg.r = 0.15,
                    segment.colour = dark_grey, segment.size = 0.25,
                    min.segment.length = 0, box.padding = 0.6, force = 3, force_pull = 0.5,
                    max.overlaps = Inf, seed = 1) +
    scale_colour_gradient(low = light_grey, high = dsh_teal, name = "Indegree",
                          limits = indegree_limits, breaks = indegree_breaks) +
    scale_size_continuous(range = c(0.4, 5), name = "Indegree",
                          limits = indegree_limits, breaks = indegree_breaks) +
    guides(colour = guide_legend(), size = guide_legend()) +
    scale_x_continuous(breaks = seq(1700, 1900, 25)) +
    labs(x = "Publication year", y = NULL) +
    theme_minimal(base_size = 8) +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major.y = element_blank(),
          panel.grid.major.x = element_line(colour = light_grey, linewidth = 0.3),
          axis.text.y  = element_blank(),
          axis.title   = element_text(colour = dark_grey),
          axis.text.x  = element_text(colour = dark_grey),
          legend.position = "bottom",
          legend.title = element_text(colour = dark_grey, size = 7),
          legend.text  = element_text(colour = dark_grey, size = 7))

  ggsave(file, p, dpi = 450, width = 17, height = 10, units = "cm", bg = "white")
}

plot_network("ENG", "Fig/fig7.png")
plot_network("GER", "Fig/fig8.png")

#------------------------------------------------------------------------------#
#------------------------------------------------------------------------------#

