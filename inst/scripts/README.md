# Scripts for the figures and tables of the article

This folder and `inst/sup_info/` contain the code that produces every figure,
table and number of the article. Computation and rendering are separated, so
that figures and tables can be changed without repeating the computation.

All scripts are run from the package root (open `adaptive2in1.Rproj`).

## Folder structure

```
inst/scripts/
  data_generate_main.R           computation  -> data/*.rds, data/csv/*.csv,
                                                 data/data_generate_main.log
  table_and_figure_manuscript.R  rendering    -> results/Figure*.eps,
                                                 results/table*.tex,
                                                 results/manuscript_numbers.csv,
                                                 results/slides/*.eps
  number_check.R                 check of the numbers in the manuscript
                                              -> number_check_output.txt
  number_locations.csv           positions of the numbers in the manuscript
                                 (maintained by hand)
  copy_results.R                 copy of figures and tables to the manuscript
                                 folders with MD5 verification
inst/sup_info/
  data_generate_supplement.R     computation  -> data/*.rds
  table_and_figure_supplement.R  rendering    -> results/FigureS*.eps,
                                                 results/tableS*.tex,
                                                 results/supplement_numbers.csv
```

## Order of execution

```r
devtools::load_all()
source("inst/scripts/data_generate_main.R")           # [[time]]
source("inst/scripts/table_and_figure_manuscript.R")  # [[time]]
source("inst/sup_info/data_generate_supplement.R")    # [[time]]
source("inst/sup_info/table_and_figure_supplement.R") # [[time]]
source("inst/scripts/copy_results.R")
source("inst/scripts/number_check.R")
```

## Random numbers

[[The seed of each script and how the random number streams are set, e.g.,
`data_generate_main.R` sets `set.seed(SETTINGS$SEED)` with SEED = 20260101
before each figure.]]

## Results and their sources

Each table, figure and number of the article, the script that produces it and
the data file it is computed from.

| Result in the article | Produced by | From |
|---|---|---|
| [[Figure 1]] | `table_and_figure_manuscript.R` | `data/fig1_data.rds` |
| [[Table 1]] | `table_and_figure_manuscript.R` | `data/[[file]].rds` |
| [[Numbers in the text]] | `table_and_figure_manuscript.R` (`add_num()`, `add_diff()`) | `results/manuscript_numbers.csv` |
| [[Figure S1]] | `table_and_figure_supplement.R` | `inst/sup_info/data/figS1_data.rds` |
