# Analysis plan (v1.0) and deviations

The plan below was written and frozen on 6 December 2026, before any model was fitted and before any new effect
estimate was examined (only descriptive sample sizes were used). The reanalysis followed it; departures were allowed
only through the pre-specified fallbacks of Section 11 and are listed in Section 15.

## 0. Data preparation

`10_clean_data.R` builds `01_clean_data/` from `00_raw_data/` (see [DATA.md](DATA.md)). Reared mummies are used for
food webs, composition, hyperparasitism, diversity and coupling; plot counts only for primary parasitism. The two
data sets are treated as independent. Weeks are computed from dates (week 1 = week of 13 May 2024). Periods follow the
original study: oat P1 = weeks 3–7, P2 = weeks 8–14; cabbage P1 = weeks 8–11, P2 = 12–15, P3 = 16–17. Strips with the
same number in the two fields are position-matched by design, and `Position` is used as a block.

## 1. Inferential framework and wording

**Units.** There is one field per crop and configuration, so configuration and field are completely confounded. The
four strips are subsamples within a field and weeks are repeated observations in time; neither is an independent
replicate of the treatment. The study can estimate the difference between this pair of fields in this season, and how
large that difference is relative to variation among strips and weeks within fields. It cannot estimate an
intercropping effect. The null hypothesis of every test is "the two fields do not differ", not "configuration has no
effect".

**Wording rules** (results, discussion, abstract, legends):

| Situation | Use | Avoid |
|---|---|---|
| Describing a difference | "was lower in the intercropped field (OR …, 95% CI …; n = 4 strips per field)" | "intercropping reduced / caused" |
| Interpreting it | "is consistent with … but does not demonstrate …" | "shows that intercropping …" |
| No clear difference | "the estimate was close to zero but imprecise (CI …)" | "intercropping had no effect" |
| Comparing two responses | estimate their difference on a common scale, with an interval | "A was significant and B was not, so A is more sensitive" |
| P values | after the effect size and interval, as a supplement | "significant" as the basis of a conclusion |

## 2. Responses, model families and formulae

### 2.1 Common structure

Unit: strip × week counts. Fixed effects `Config × Period`; the quantities of interest are the configuration contrasts
within each period (emmeans). Full random-effect structure:

```
(1 | Position)       # 4 position blocks shared by the matched Mono and Inter strips
(1 | StripID)        # the strip itself, nested in Config (missing from the original analysis)
(1 | Week)           # seasonal shocks shared by both fields
(1 | Week:Config)    # each field's own deviation in each week: treats weeks as the replicates of the field
                     # contrast; without it standard errors are driven by the number of individuals
(1 | StripID:Week)   # observation-level random effect (OLRE) for overdispersion (binomial models)
```

Differences from the original thesis analysis: the original models had one row per aphid or mummy with only
`(1|Strip)` shared by both fields (pseudoreplication); cabbage period is now a fixed effect (strong seasonal change;
three levels cannot support a variance estimate).

### 2.2 Responses

| ID | Response | Data and unit | Main model | Alternatives / checks |
|---|---|---|---|---|
| R1 | Primary parasitism = mummies / (live aphids + mummies) | plots, strip × week | glmmTMB binomial, full structure | beta-binomial; plot-level model |
| R2 | Hyperparasitism = hyperparasitoids / (hyperparasitoids + emerged primaries) | reared mummies, strip × week | as R1 | beta-binomial |
| R3 | Oat hyperparasitism by host genus (*Aphidius*, *Ephedrus*), P2 | reared mummies, strip × week × host genus | binomial GLMM `Config × HostGenus`; difference of log-ORs estimated directly | separate models per genus |
| R4 | Pre-specified taxon shares (2.3) | reared mummies, strip × week | binomial GLMM `cbind(target, denominator − target)` | beta-binomial; strip × period units |
| R5 | Hill numbers q = 0, 1, 2 (q = 1 main) | strip × period and field × period | coverage-standardised, log scale, LMM | rarefaction to common n |
| R6 | Network metrics | strip × period and field × period | raw, rarefied and null-model values (Section 5) | — |
| R7 | Composition and between-crop coupling | reared mummies | PERMANOVA, shared species, cross-crop shares (Section 7) | — |

Oat P1 has very few hyperparasitoids, so oat hyperparasitoid responses are compared in P2 only (P1 descriptive).
Cabbage P3 primary-parasitoid numbers are small; P3 is estimated, flagged as imprecise, and dropped in a sensitivity
analysis. Primary parasitism is defined as the proportion of mummies at the time of sampling, not cumulative parasitism.

### 2.3 Pre-specified taxon shares (family B)

| Crop | Level | Numerator | Denominator | Periods |
|---|---|---|---|---|
| Oat | primary | specialist *Aphidius* (*A. rhopalosiphi* + *A. uzbekistanicus*) | emerged *Aphidius* | P1, P2 |
| Oat | primary | *Ephedrus plagiator* | emerged primary parasitoids | P1, P2 |
| Oat | hyper | *Alloxysta* | all hyperparasitoids | P2 |
| Oat | hyper | *Dendrocerus* | all hyperparasitoids | P2 |
| Cabbage | primary | *Diaeretiella rapae* | emerged primary parasitoids | P1–P3 |
| Cabbage | hyper | true hyperparasitoids (*Alloxysta*) | all hyperparasitoids | P1–P3 |
| Cabbage | hyper | *Alloxysta fuscicornis* | all hyperparasitoids | P1–P3 |
| Cabbage | hyper | *Asaphes* | all hyperparasitoids | P1–P3 |
| Cabbage | hyper | Asaphesinae | mummy (pseudo-) hyperparasitoids | P1–P3 |

## 3. Time

(a) **Main:** period strata, `Config × Period`, contrasts within periods.
(b) **Week as a continuous covariate:** `Config × poly(Week, 2)` in glmmTMB and `s(Week, by = Config, k = 4)` in brms
(without `(1|Week:Config)`, which is not separable from the by-Config smooth); window-averaged configuration
differences over the same weeks as (a) are compared with (a).
(c) **Crop age** (weeks since sowing or planting) as an alternative time axis for between-crop comparisons.

A result is robust to time handling when (a) and (b) agree in direction with largely overlapping intervals.
Residual temporal autocorrelation is tested strip by strip (DHARMa); if present, an `ar1` term is compared by AIC.

## 4. Random-effect stability

With 4 positions, 8 strips per crop and 5–7 weeks per period, singular fits are expected. A singular fit is not a
reason to drop a term: it is kept and reported; the Bayesian models (weakly informative priors on SDs) avoid boundary
estimates. Terms are dropped only for non-convergence, following Section 11. The original structure `(1|Strip)` is
refitted once for comparison only (S8).

## 5. Diversity and networks: sample-size dependence

Networks: oat aphid – primary (species – species), oat primary – hyperparasitoid (genus – species), cabbage aphid –
primary, cabbage aphid – hyperparasitoid. Metrics: weighted generality, vulnerability, linkage density, interaction
diversity, H2′ (as in `bipartite::networklevel`); connectance reported only. Diversity: parasitised aphids, primary
parasitoids, hyperparasitoids, per crop and period.

Three sets of values: (1) raw (supplement only); (2) rarefied to the smallest sample in the group (at least 8
interactions; 1,000 resamples) and, for diversity, iNEXT coverage standardisation (minimum coverage, at least 0.7,
extrapolation ≤ 2 × n); (3) null-model standardisation with 1,000 Patefield (`r2dtable`) and 1,000 `vaznull` networks,
z = (observed − null mean) / null SD.

Comparisons: strip level `metric ~ Config × Period + (1|Position) + (1|StripID)` (LMM, Kenward–Roger), log scale for
diversity, G, V and LD (reported as ratios); field level by hierarchical bootstrap (strips, then individuals; 2,000
replicates). Metric-versus-n plots go to the supplement.

## 6. Small-sample inference: four methods side by side

| Method | Procedure |
|---|---|
| Wald | glmmTMB estimate and Wald 95% CI |
| Small-sample correction | LMM: Kenward–Roger; GLMM: parametric bootstrap (1,000 simulate–refit) percentile CI and bootstrap LRT |
| Exact permutation | strip-level configuration difference within periods; sign-flip of the 4 position pairs (16 permutations, minimum two-sided P = 0.125) and relabelling of the 8 strips (70 permutations). Tests whether the field difference exceeds the variation among strips |
| Bayesian | brms, same structure; log-OR terms Normal(0, 1.5), intercept Normal(0, 2.5), SDs half-Normal(0, 1); 4 chains × 4,000 iterations (1,000 warm-up); posterior median, 95% CrI, P(effect < 0) |

Prior sensitivity: Normal(0, 0.5) (sceptical), Normal(0, 5) (nearly flat), Student-t(3, 0, 2.5) on configuration
terms; Exponential(1) on SDs. Consistency summary: a result is stated as an observation only if the four methods agree
in direction and precision; otherwise it is downgraded to "uncertain".

## 7. Between-crop coupling

1. Use the shared weeks 8–14 (alternative: crop age).
2. PERMANOVA on strip composition (Bray–Curtis and Jaccard), `adonis2(dist ~ Crop × Config, strata = Position,
   9,999 permutations)`, with `betadisper`. The Crop × Config interaction is the key quantity.
3. Shared-species table with pre-specified classes of minority-crop use: occasional (≤ 2 records or < 1%),
   substantive (≥ 5 records and ≥ 2%), intermediate otherwise.
4. Cross-crop taxon share: each species gets a main crop (≥ 80% of its records); the share of the other crop's taxa is
   compared between configurations with a binomial GLMM; sensitivity: main crop defined from monoculture fields only.

## 8. Hyperparasitoid groups and pre-specified differences

True versus pseudo-hyperparasitoids (identical here to endo- vs ectoparasitic and koino- vs idiobiont). Five
differences estimated directly on the log-odds scale (family F):

- F1: oat P2, log-OR of primary parasitism minus log-OR of hyperparasitism (independent data; Bayesian joint posterior and SE under independence).
- F2: oat P2, hyperparasitism log-OR of *Ephedrus* minus *Aphidius* mummies (R3 interaction).
- F3: weeks 8–14, hyperparasitism log-OR in oat minus cabbage (Crop × Config interaction of a joint model).
- F4: as F3 for primary parasitism.
- F5: cabbage, log-OR of the true-hyperparasitoid share minus that of the *Asaphes* share (bootstrap CI).

## 9. Multiplicity

| Family | Content |
|---|---|
| A | Parasitism rates (R1–R3) |
| B | Taxon shares (R4) |
| C | Diversity (q = 1) |
| D | Standardised network metrics |
| E | Coupling (PERMANOVA interactions, cross-crop shares) |
| F | Pre-specified differences F1–F5 |

All results are reported, including null results. Holm within families (main), Benjamini–Hochberg (supplement).
Hill numbers q = 0 and 2, raw network values and connectance are descriptive.

## 10. Effect sizes and reporting

Rates and shares: odds ratio (intercropped / monoculture) and risk difference; diversity: log ratio and ratio;
networks: difference in null-model z and log ratio of rarefied values; composition: PERMANOVA R² and pseudo-F.
Rounding: P to three decimals or "< 0.001"; proportions to one decimal place (%); effect sizes and intervals to two
significant figures. All numbers are registered and quoted through placeholders.

## 11. Diagnostics and fallback ladder

Usable model: positive-definite Hessian, no convergence warning; Bayesian R̂ < 1.01, bulk and tail ESS > 400, no
divergent transitions; DHARMa (250 simulations) uniformity and dispersion P > 0.05, plus residual plots and
autocorrelation by strip.

Fallbacks, in order (each step recorded; the Bayesian version is always reported):
1. binomial + OLRE over- or underdispersed → beta-binomial (no OLRE);
2. no convergence → drop `(1|Week:Config)`, then `(1|Position)`;
3. still no convergence or complete separation → Bayesian inference only; frequentist result "not estimable".

## 12. Sensitivity analyses (every main contrast)

| ID | Analysis |
|---|---|
| S1 | Drop strip × period units with ≤ 5 individuals |
| S2 | Inclusion thresholds n ≥ 3 and n ≥ 8 (strip-level diversity and networks) |
| S3 | Leave one position out (4 refits) |
| S4 | Shifted period boundaries (oat 6/7 and 8/9; cabbage ± 1 week; cabbage two periods) |
| S5 | Drop cabbage P3 |
| S6 | Plot-collected mummies only (timed-search effort was not recorded) |
| S7 | Drop genus-level host records (oat R3 and oat hyperparasitoid web) |
| S8 | Original model structure (individual level, `(1|Strip)`), for comparison with the thesis only |
| S9 | Week as a continuous covariate (Section 3b) |

Robustness summary: one row per observation, columns main + S1–S9 (direction; interval includes 0?). An observation is
downgraded if its direction flips in any analysis or its interval regularly includes the null.

## 13. Reconciliation with the original thesis

A claim-by-claim table: thesis value, value from the original model structure (S8), new main estimate, agreement and
reason for any disagreement. Needs `S0_fact_table.csv` (values reported in the thesis), which is not part of this repository.

## 14. Scripts

See [WORKFLOW.md](WORKFLOW.md). (The plan named `30_models_rates.R` and `31_models_composition.R`; both were merged
into `30_models_binomial.R`.)

## 15. Deviations from the plan

| Item | Deviation | Reason |
|---|---|---|
| Family B | 17 tests instead of 21 | the Asaphesinae share could only be estimated in the Bayesian model (separation); oat *Ephedrus* P1 was separated from P2 because of sparse data |
| Family D | 37 tests instead of 45 (rarefied G, V, LD and ID for 8 network × period combinations, H2′ for 5) | the number of network × period combinations with enough strips for a strip-level model; H2′ stays in the family but is interpreted descriptively only, because its field-level bootstrap intervals were unstable (some 0–∞) |
| Family E | 2 PERMANOVA + 4 crop-specific cross-crop contrasts instead of 2 + 2 | the cross-crop share was estimated separately for each crop |
| S7 | not applicable | oat hyperparasitoid host records are at genus level by design |
| Host-range grouping of hyperparasitoids | not analysed | only the true- vs pseudo-hyperparasitoid grouping was tested (R4, F5) |
| Bayesian sampling | 38 of 105 fits refitted with `adapt_delta = 0.999` | divergent transitions in the first fit |
| Added: post hoc contrast (`97_posthoc.R`) | change in the oat primary-parasitism contrast from P1 to P2 | added after the main results; labelled post hoc wherever quoted |
| Added: within- vs between-field comparison (`93_within_vs_between.R`) | descriptive yardstick for every contrast | added at the interpretation stage; no tests |
| Added: modularity of pooled webs (`98_modularity.R`) | descriptive supplement | no inference between configurations |
