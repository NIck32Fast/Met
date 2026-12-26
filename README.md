# The Met: European Paintings Collection Research

An analysis in R of how The Metropolitan Museum of Art built its European Paintings collection.

## Research questions

- How concentrated is the collection among artists and identifiable donors?
- Has that concentration changed across accession decades?
- How were paintings acquired (gifts and bequests, purchases, funds)?

## Key findings

- **Artist concentration:** [top-10 share, HHI and trend]
- **Donor concentration:** [top-10 share and identification coverage]
- **Acquisition channels:** [philanthropic share and trend]

## Methods

- Artist identity from ULAN URL, then Wikidata URL, then display name
- Generic "Painter" labels removed from the artist analysis
- Acquisition channels and donors parsed from credit-line text
- Trend tests: OLS with HC3 errors and a log-volume control, Kendall's tau, and a quasibinomial model for the philanthropic share
- Robustness checks across sample and identity-key choices

## How to run

1. Download `MetObjects.csv` from [The Met Open Access repository](https://github.com/metmuseum/openaccess) (stored with Git LFS).
2. Save it as `data/MetObjects.txt`.
3. Install the packages:

```r
install.packages(c("tidyverse", "janitor", "gt", "sandwich", "showtext"))
```

4. Open the `.Rproj` file, restart R and run `analysis.R`.

Charts are saved to `output/charts/`. Tables appear in the RStudio Viewer. An internet connection is needed to load the Playfair Display font.

## Limitations

- Donor and channel classification is heuristic and depends on credit-line wording.
- Accession decade reflects when a work entered the collection, not when it was painted.
- The 2020s are incomplete and excluded from trend tests.
- The source data changes over time, so results depend on the download date.

**Data downloaded:** [date]
