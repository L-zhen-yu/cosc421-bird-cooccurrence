# Central Okanagan Bird Co-occurrence Networks

Reproducible COSC 421 analysis of eBird checklist co-occurrence in Central Okanagan, British Columbia, during April–July of 2021–2025. The comparison pools April–May versus June–July across five years: 20 calendar months, rather than a full annual seasonal cycle.

## Research questions

1. Which species rank highly by network centrality, and how do these rankings compare with checklist reporting frequency?
2. Which species connect different network communities, and how sensitive are these rankings to reporting frequency, sampled locality coverage and repeated subsampling?
3. Is community structure stronger than a fixed-margin randomization baseline, and do communities differ in species-level primary habitat composition?
4. How do the two seasonal windows differ before and after balancing sampled locations, years and checklist protocols, and how robust are the comparisons to parameter choices and individual years?

Nodes represent bird species. An edge represents shared checklist occurrence; it does not demonstrate direct interaction. Network drawing coordinates come from a force-directed layout and are not map coordinates. Habitat labels are joined after community detection; they are not inferred from node positions.

## Reproduce the analysis

Tested with R 4.4.2, Matrix 1.7-1 and igraph 2.3.0 on Windows. Install the required R packages if needed:

```r
install.packages(c("Matrix", "igraph"))
```

Open `COSC421_analysis.Rproj` and run:

```r
source("run_all.R", encoding = "UTF-8")
```

Alternatively, run `Rscript run_all.R` from this repository's root. The complete pipeline regenerates tables, GraphML networks, figures and validation output. No credentials, external downloads or Python packages are needed for this analysis. Repeated sampling and randomization may take several minutes or longer. Exact numerical agreement is assessed with the recorded software versions; stochastic community results can vary across versions or platforms. Fixed seeds are specified in the scripts. The executed environment is recorded in `results/sessionInfo.txt`.

## Repository contents

| Location | Contents |
| --- | --- |
| `data/checklists_all.csv` | 14,325 retained, shared-event-deduplicated complete checklist events |
| `data/species_presence_all.csv` | 264,744 unique event–species presence records, covering 267 species |
| `data/habitat_traits.csv` | Scientific names and primary habitat labels extracted from BIRDBASE |
| `data/cleaning_audit/` | Filtering counts, deduplication mappings, taxonomic mappings, exclusions and source hashes |
| `code/` | Input cleaning, graph estimation, matching, randomization, habitat analysis, figures and validation |
| `results/main/` | Raw and backbone summaries, species metrics, pair tests, edge lists and GraphML graphs |
| `results/supplementary/` | Matched draws and selected event IDs, bridge stability, parameter checks and initial null batch |
| `results/extended/` | Within-year comparisons, bridge coverage checks, effort balance, 99-draw null results and trading-length diagnostics |
| `results/habitat/` | Trait joins, unmatched species, contingency tables and habitat test results |
| `figures/` | Scientific figures in PNG and SVG formats |
| `DATA_DICTIONARY.md` | Observation units, fields and metric definitions |

The two event/presence CSVs are the canonical observation inputs; separate seasonal or annual copies are unnecessary. Twenty-three events with no retained species remain in the event denominator. `presence=1` means reported detection, not abundance. The generated `models.rds` cache is ignored by Git and rebuilt automatically.

## Pipeline and methods

`run_all.R` executes the following modules in dependency order:

1. `01_main.R`: construct raw and positive-association backbone networks and save pair tests, edges and species metrics.
2. `02_supplementary.R`: perform 100 paired stratified seasonal subsamples, bridge-ranking checks, parameter sensitivity, all-pair BH sensitivity and an initial batch of 19 null draws per season.
3. `03_habitat.R`: join BIRDBASE labels by exact scientific name and test community–habitat association using 9,999 Monte Carlo replicates.
4. `06_extended_validation.R`: perform 30 paired subsamples within each year, assess sampled locality/frequency associations, extend to 99 null draws per season and compare trading lengths.
5. `04_figures.R`: generate figures from the saved analysis outputs.
6. `05_validate.R`: check input integrity, graph invariants, edge definitions, table agreement and exact matching strata. See `results/validation.txt`.

`network_functions.R` defines the common estimation functions; `randomize.R` implements fixed-margin Curveball randomization. `effort_summary.R` summarizes remaining effort differences. `clean_ebird.py` reproduces upstream cleaning using Python's standard library and an independently obtained matching EBD/SED export:

```text
python code/clean_ebird.py PATH_TO_EBD_SED_DIRECTORY NEW_EMPTY_OUTPUT_DIRECTORY
```

Cleaning retains Central Okanagan (`CA-BC-CO`), 2021–2025, April–July, complete stationary/traveling checklists, valid dates/coordinates and accepted species-level records. Shared submissions are collapsed to a representative event; conflicting-date shared groups are excluded and logged. Species-level taxonomic mappings and all exclusions are retained in the audit tables. Original EBD/SED exports are not redistributed here.

For each seasonal graph, species require at least five checklist detections. Raw weights count shared checklists. The backbone retains positive associations with upper-tail hypergeometric scores, BH adjustment over observed pairs, adjusted p <= 0.01 and observed overlap greater than expected. Expected overlap is `f_i * f_j / N`, where `f_i` and `f_j` are species detection counts and `N` is the number of checklists. Backbone weight is lift: observed/expected. Adjustment over all possible pairs is also evaluated. This filter does not establish ecological false-discovery control under dependent observations.

Weighted betweenness uses inverse edge weight as distance. Participation measures how a species' unweighted neighbors are distributed across Leiden communities. Weighted Leiden modularity uses repeated starts. Mean local clustering assigns zero to degree-zero/one nodes. Degree centralization uses an explicit `loops=TRUE` reference normalizer. GraphML probability attributes are scientific-notation strings for parser compatibility; numeric pair/edge CSVs preserve the calculated probabilities.

Matching filters duration to (0,300] minutes and traveling distance to [0,5] km, then samples equal counts within year/locality/protocol strata. Each pooled draw contains 3,063 checklists per season and uses the same eligible species in both seasons. Empirical draw ranges describe subsampling variation, not population confidence intervals. Fixed-margin null matrices preserve checklist richness and species detection totals; 99 draws per season give a minimum plus-one p-value of 0.01, followed by Holm correction across seasons.

## Selected results and interpretation

The April–May backbone contains 236 species and 7,512 edges; June–July contains 206 species and 5,887 edges. The pooled matched comparison has higher mean degree in April–May and higher modularity in June–July. The degree contrast changes direction in some individual years, so the pooled direction should not be generalized to every year. Observed modularity exceeds all 99 fixed-margin null draws in each season (plus-one p = 0.01; Holm-adjusted p = 0.02).

Habitat labels match 231 of 235 non-isolated April–May species and 201 of 205 June–July species. Community habitat composition differs in the exploratory tests, but global species traits do not measure the actual habitat at observation locations.

Start with `network_summary.csv`, `matched_differences.csv`, `year_matched_differences.csv`, `bridge_stability.csv`, `bridge_correlations.csv`, `null_99_summary.csv` and `habitat_test_summary.csv` in their respective result directories. The figure filenames identify the corresponding comparisons.

Reporting effort and detectability remain unequal after matching, including duration and start time. Sampled locality counts do not estimate geographic range. Rank-adjusted participation is descriptive. Network associations do not identify ecological dependence, keystone species or conservation priorities. Null tests are conditional on the specified model; trading-length diagnostics do not prove stationary sampling. Habitat tests do not adjust for phylogenetic or network dependence. Community numbers are arbitrary labels within each fitted graph.

## Data attribution and permitted use

The derived eBird inputs originate from the Cornell Lab of Ornithology's eBird Basic Dataset, EBD_relSep-2026. Use is subject to the included `data/terms_of_use.txt`; cite `data/recommended_citation.txt`. These terms also accompany the derived tables and products. Obtain original-format EBD/SED exports directly from [eBird](https://ebird.org/data/download).

BIRDBASE v2025.1: [dataset](https://doi.org/10.6084/m9.figshare.27051040.v1), [data paper](https://doi.org/10.1038/s41597-025-05615-3), CC BY 4.0. The two retained columns, source workbook hash and attribution are documented in `data/habitat_source.txt`.

Method references: [Benjamini–Hochberg](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x), [Leiden](https://doi.org/10.1038/s41598-019-41695-z), [participation coefficient](https://doi.org/10.1038/nature03288), and [Curveball randomization](https://doi.org/10.1038/ncomms5114).
