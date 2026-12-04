# Data dictionary

## Checklist table

One row per retained shared-event-deduplicated checklist event. `event_id` joins to the presence table. `checklist_id` is the selected source submission. `year`, `season` and `observation_date` describe the event. `county_code` is CA-BC-CO. `locality_id`, `locality`, `latitude`, `longitude` are source location metadata. `start_time` is the source local start time. `protocol` is Stationary or Traveling. `duration_minutes` is in minutes; `effort_distance_km` in km; blank remains missing rather than zero. `number_observers` is the source party count. `all_species_reported` is 1. `group_id` identifies a shared submission group when present. `species_count` counts retained unique species, including zero after taxon filtering.

## Presence table

One row per event-species pair. `event_id`, `checklist_id`, `year`, `season`, `observation_date` retain linkage and time context. `species_id` is the parent species taxonomic concept identifier. `scientific_name` and `common_name` are the parent names from this export. `presence` is 1 (detected/reported), not individual abundance.

## Species metrics

`freq`: retained checklist reporting proportion, including zero-retained-taxon events in the denominator. `degree`: number of distinct graph neighbors. `strength`: sum of shared-checklist counts in raw graphs, sum of lift in backbone graphs. `betweenness`: normalized weighted shortest-path betweenness with distance=1/weight. `btw_unweighted`: the unweighted version. `participation`: one minus squared neighbor-community fractions, unweighted. `community`: arbitrary Leiden membership label within that graph. `observed_localities`: distinct sampled locality IDs recording the species, not true geographic range. `rank_adjusted_participation`: a descriptive residual of rank(participation) regressed on rank(freq) and rank(observed_localities); it does not establish ecological function.

## Pair and edge tables

`from`, `to`: species scientific names. `shared_checklists`: number of co-reporting events. `expected_overlap`: f_i*f_j/N. `lift`: shared/expected. `p_hypergeom`: upper-tail hypergeometric pair score. `p_bh_observed`: BH-adjusted over observed positive-overlap pairs (others assigned 1). `p_bh_all_pairs`: BH over all eligible pairs. `weight`: count in raw graphs, lift in backbones. `weight_definition` names this choice. Pair tables contain all possible pairs; edge tables contain only edges in that graph. GraphML stores probability attributes as text because some readers reject subnormal floating-point values; numeric CSVs preserve the calculated probabilities.

## Network summary

`checklists`: row count of the selected event matrix. `n`: eligible species, including isolates. `m`: undirected edges. `density`: 2m/[n(n-1)]. `mean_degree`: 2m/n. `clustering`: mean unweighted local clustering with degree-zero/one nodes assigned zero. `centralization`: normalized igraph degree centralization using the explicit loops=TRUE reference normalizer. `modularity`: weighted Q of the best retained Leiden start. `spearman_deg_freq`: Spearman rank association. `isolates`, `communities`, `nonisolated_communities`: separate counts; a singleton isolate can constitute its own community.

## Sampling and uncertainty

`draw` identifies a conditional subsample, not an independent ecological experiment. `q025`, `q975` are empirical subsampling quantiles rather than population confidence limits. Seasonal contrasts use June–July minus April–May. Each pooled matched draw contains 3,063 events per season. `matched_event_ids.csv.gz` records all selected IDs by draw and season. `eligible` in bridge stability is the number of draws in which a species passed the common-species filter. `top20_rate_all_draws` uses all 100 draws as denominator; `top20_rate_when_eligible` conditions on eligibility. These are different quantities.

The extended null table has 99 rows per season, generated in reproducible batches of 19 and 80 draws. `p_plus_one`=(1+exceedances)/(1+draws), followed by Holm correction for the two seasonal comparisons. The 1/5/20 trading-length diagnostic is sensitivity evidence, not a convergence certificate. BIRDBASE habitat tests concern species-level global labels and exclude isolated or unmatched taxa; they do not control phylogenetic/network dependence.
