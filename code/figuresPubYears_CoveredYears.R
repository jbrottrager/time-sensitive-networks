###################################  Figures ################################### 
#------------------------------------------------------------------------------#

#------------------------------------------------------------------------------#
## Required packages ----------------------------------------------------------#
#------------------------------------------------------------------------------#

library(ggplot2)

# Working directory = repository root (works with Rscript and in RStudio)
repo_root <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 1) return(dirname(dirname(normalizePath(f))))
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
    return(dirname(dirname(rstudioapi::getActiveDocumentContext()$path)))
  getwd()
}
setwd(repo_root())
dir.create("Fig", showWarnings = FALSE)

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

#### Two-dimensional temporal component of literary histories -----------------#

### Covered Years -------------------------------------------------------------#

## German ---------------------------------------------------------------------#

covered_years_ger <- read.csv("data/metadata/GER_covered_years.csv", sep = ";", 
                              encoding = "UTF-8")

covered_years_vec_ger <- c()

for (i in 1:nrow(covered_years_ger)) {
  count <- sum(covered_years_ger[i, -1], na.rm = TRUE)
  covered_years_vec_ger <- append(covered_years_vec_ger, 
                                  rep.int(covered_years_ger[i, 1], count))
}

df_ger <- data.frame(years = covered_years_vec_ger)
df_ger$lang <- "GER"

## English --------------------------------------------------------------------#

covered_years_eng <- read.csv("data/metadata/ENG_covered_years.csv", sep = ";", 
                              encoding = "UTF-8")

covered_years_vec_eng <- c()

for (i in 1:nrow(covered_years_eng)) {
  count <- sum(covered_years_eng[i, -1], na.rm = TRUE)
  covered_years_vec_eng <- append(covered_years_vec_eng, 
                                  rep.int(covered_years_eng[i, 1], count))
}

df_eng <- data.frame(years = covered_years_vec_eng)
df_eng$lang <- "ENG"

df <- rbind(df_ger, df_eng)

## Plotting -------------------------------------------------------------------#

p_coveredyears <- ggplot(df, aes(x = years)) +
                  geom_histogram(
                    bins = 40,
                    fill = dsh_teal,
                    colour = dark_grey,
                    linewidth = 0.2
                  ) +
                  facet_grid(. ~ lang) +
                  theme_dsh() +
                  xlab("Years covered in literary histories") +
                  ylab("Number of secondary sources")

ggsave("Fig/fig1.png", dpi = 360,
              width = 10, height = 6, units = "cm")

### Publication Years ---------------------------------------------------------#

## German ---------------------------------------------------------------------#

pub_years_ger <- read.csv("data/metadata/GER_pub_years.csv", sep = ";", 
                          encoding = "UTF-8")

pub_years_vec_ger <- c()

for (i in 1:nrow(pub_years_ger)) {
  count <- sum(pub_years_ger[i, -1], na.rm = TRUE)
  pub_years_vec_ger <- append(pub_years_vec_ger, 
                              rep.int(pub_years_ger[i, 1], count))
}

df_ger <- data.frame(years = pub_years_vec_ger)
df_ger$lang <- "GER"

## English --------------------------------------------------------------------#

pub_years_eng <- read.csv("data/metadata/ENG_pub_years.csv", sep = ";", 
                          encoding = "UTF-8")

pub_years_vec_eng <- c()

for (i in 1:nrow(pub_years_eng)) {
  count <- sum(pub_years_eng[i, -1], na.rm = TRUE)
  pub_years_vec_eng <- append(pub_years_vec_eng, 
                              rep.int(pub_years_eng[i, 1], count))
}

df_eng <- data.frame(years = pub_years_vec_eng)
df_eng$lang <- "ENG"

df <- rbind(df_ger, df_eng)

## Plotting -------------------------------------------------------------------#

p_pubyears <- ggplot(df, aes(x = years)) +
              geom_histogram(
                bins = 40,
                fill = dsh_teal,
                colour = dark_grey,
                linewidth = 0.2
              ) +
              facet_grid(. ~ lang) +
              theme_dsh() +
              xlab("Publication years of literary histories") +
              ylab("Number of secondary sources")


ggsave("Fig/fig2.png", dpi = 360,
              width = 10, height = 6, units = "cm")

#### Distribution of texts over time ------------------------------------------#

corpus_list_eng <- read.csv("data/metadata/ENG_corpus.csv", 
                            sep = ";", encoding = "UTF-8")
years_eng <- as.data.frame(corpus_list_eng$pub_year)
years_eng$lang <- "ENG"
names(years_eng) <- c("pub_year", "lang")

corpus_list_ger <- read.csv("data/metadata/GER_corpus.csv", 
                            sep = ";", encoding = "UTF-8")
years_ger <- as.data.frame(corpus_list_ger$pub_year)
years_ger$lang <- "GER"
names(years_ger) <- c("pub_year", "lang")

d <- rbind(years_eng, years_ger)

p_pubyears <- ggplot(d, aes(x = pub_year, group = lang, fill = lang)) +
              geom_density(alpha = 0.5) +
              scale_fill_manual(values=c(slate_blue, dsh_teal), name = NULL) +
              theme_dsh() +
              xlab("Publication years of corpus texts") +
              ylab("Density of num. of texts") +
              xlim(1685,1920) 

ggsave("Fig/fig3.png", 
              dpi = 360, width = 10, height = 6, units = "cm")


#### Distribution of mentions -------------------------------------------------#

### Mentions ------------------------------------------------------------------#

mentions_eng <- as.data.frame(corpus_list_eng$freq)
mentions_eng$lang <- "ENG"
names(mentions_eng) <- c("mentions", "lang")

length(which(mentions_eng$mentions <= 5))
length(which(mentions_eng$mentions >= 50))

mentions_ger <- as.data.frame(corpus_list_ger$freq)
mentions_ger$lang <- "GER"
names(mentions_ger) <- c("mentions", "lang")

length(which(mentions_ger$mentions <= 5))
length(which(mentions_ger$mentions >= 50))

d <- rbind(mentions_eng, mentions_ger)

p_mentions <- ggplot(d, aes(x = mentions)) +
  geom_histogram(
    binwidth = 1,
    fill = dsh_teal,
    colour = dark_grey,
    linewidth = 0.2
  ) +
  facet_grid(. ~ lang) +
  theme_dsh() +
  scale_x_sqrt() +
  xlab("Number of mentions (sqrt scale)") +
  ylab("Number of corpus texts")


ggsave("Fig/fig4.png", 
              dpi = 360, width = 10, height = 6, units = "cm")

#------------------------------------------------------------------------------#
#------------------------------------------------------------------------------#
