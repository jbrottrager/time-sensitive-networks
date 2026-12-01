# Modelling Text Similarity as Time-Sensitive Networks

Code, derived data and results for Brottrager, *Modelling Text Similarity as Time-Sensitive Networks* (Digital Scholarship in the Humanities).

## Structure

```
code/
  docEmbeddings_networks.ipynb     Part 1: preprocessing, doc2vec training, text vectors
                                   Part 2: similarity matrices, stability checks, network edges
                                   (runs from the saved text vectors; set `lang` to "ENG" or "GER")
  networkPeriodisation.R           networks, coherence ratio, boundaries, robustness and
                                   null models, network metrics, communities, network export,
                                   coherence-ratio figures (Figs. 9-10)
  networkFigures.R                 network figures (Figs. 7-8)
  figuresPubYears_CoveredYears.R   corpus figures (Figs. 1-4)
  environment.yml                  Python environment
data/
  metadata/                        corpus lists, covered and publication years of the sources
  derived/<lang>/                  text vectors, similarity matrices (main and control models),
                                   nearest-neighbour edge lists
results/<lang>/                    all outputs of networkPeriodisation.R, incl. the networks
                                   (network_<lang>.graphml, network_nodes/edges_<lang>.csv)
                                   and the R package versions (sessionInfo_<lang>.txt)
Fig/                               figures of the article
```

## Reproducing the results

1. `conda env create -f code/environment.yml`
2. Run the set-up cells and Part 2 of `code/docEmbeddings_networks.ipynb` for each language
   (optional: the derived files are included).
3. From any directory: `Rscript code/networkPeriodisation.R ENG` and
   `Rscript code/networkPeriodisation.R GER` (or open the script in RStudio, set `lang` and run it).
   The working directory is set to the repository root automatically.
   R packages: tidyverse, igraph, patchwork.
4. `Rscript code/networkFigures.R` (Figs. 7-8; needs step 3 for both languages; R package ggrepel)
   and `Rscript code/figuresPubYears_CoveredYears.R` (Figs. 1-4).
   Figs. 9-10 are `results/<lang>/networkPeriodisation_bw20_<lang>.png`.

The results of the permutation tests are cached in `results/<lang>/cache/`; the cache file names contain a hash of all analysis parameters and of the
input files, so any change triggers a recomputation.

All null models use a fixed seed (1); the Leiden algorithm is run with seeds 1-100, and the
partition with the highest modularity is reported together with the range across seeds. The
communities can differ slightly between igraph versions.

## Notes

- Similarities are computed per doc2vec model and then averaged over the five models. Text
  vectors are not averaged across models, because each model has its own coordinate system.
- The control models were trained with the same seeds as the main models; the Mantel test
  therefore checks reproducibility of training. Agreement between different seeds is reported
  separately in the notebook.
- Chunking discards the remainder after the last full chunk (less than 1% of the tokens of the
  median text).

## Not included

The full texts (`data/texts/`), the preprocessed chunks (`data/preprocessed/`) and the trained
doc2vec models (`models/`) are not included because of their size (about 5.7 GB). They are only
needed to re-run preprocessing and model training (Part 1 of `docEmbeddings_networks.ipynb`).
