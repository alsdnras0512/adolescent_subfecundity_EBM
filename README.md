# Mate assessment, adolescent subfecundity and adult fecundability

Analysis code and model-generated data for *How gains in offspring survival from mate assessment shape adolescent subfecundity and adult fecundability*. Model 1 optimizes the duration of adolescent subfecundity under lifelong monogamy. Model 2 optimizes monthly adolescent and adult conception probabilities under serial monogamy. Fitness is the expected lifetime number of children surviving to age five per woman entering the model. The files contain simulated or calculated outcomes and published parameter summaries. There are no individual human participant records.

## Start here

Run the following from the repository root to check the abstract against the archived numerical results. The command uses only the Python standard library and does not modify any files.

```sh
python verify_results.py
```

It should report Model 1 optimal durations of 5–8, 19–32 and 32–51 months for survival differences of 10, 20 and 40 percentage points at a common survival ceiling of 80%. In the 960 main Model 2 optimizations, 232 favor a positive adolescent probability below the adult value and 36 favor a joint interior optimum. Of these 36, 29 occur in combinations with mate value linked to bond duration. At the additional five-year dissolution probabilities of 0.60 and 0.70, the joint counts are 8 and 22 per 320 tested combinations, respectively. Counts describe the parameter grid.

## Files for each manuscript result

In the table below, `base/`, `analysis/` and `selection/` are under `03_outputs/fecundability_article_v2/`. Other paths start at the repository root. Keep the directory structure when copying this repository. The files under `publication_tables/` are CSV transcriptions of the final English manuscript tables, including printed rounding and section labels. Use the analysis CSVs for full-precision values.

| Manuscript result | Numerical source or analysis script |
|---|---|
| Table 1 | Model settings and published empirical anchors in `publication_tables/table_1.csv` |
| Tables 2, 3, B3 | `base/factorial.csv` (960 rows), `selection/joint_cases.csv` (36 strategies), and `audit.py` in the main article directory |
| Additional dissolution probabilities | `analysis/model2_p5_060_070/{factorial,dense_check}.csv`. Each file covers the same 640 additional combinations |
| Tables 4, 10 and B4 | `revision_dec06/extra_slices.py`, `table8_full.csv` and `table12_near.csv` in that folder |
| Tables 5 and 8 | Relative and absolute survival comparisons in `analysis/survival_balance.csv`. The Tsimane-based benchmark in the text is in `analysis/survival_external_benchmark.csv` |
| Tables 6 and 7 | `revision_dec06/fig3_tables/calculate.py` writes `table4.csv` and `table5.csv`, respectively. These filenames reflect earlier table numbers. Model 1 uses `analysis/model1_fixed_ceiling/coefficients.csv`; `verify_absolute.py` checks additional Model 2 fits |
| Table 9 | `base/sensitivity.csv` and `base/schedules.csv` |
| Tables A1–A4 | `analysis/dissolution_slices.csv`, `analysis/partial_curve.csv`, `analysis/ceiling.csv` and `base/near_optimum.csv` |
| Tables B1 and B2 | `revision_dec06/fig3_tables/partial_new.csv` (three reported survival pairs × two functions × 21 encounter levels, plus a separate comparison), `cap_new.csv` and `analysis/ceiling.csv` |
| Figure 1 | `analysis/model1_fixed_ceiling/compute.py` and `make_figure.py` |
| Figures 2 and A1 | `revision_dec06/fig2/recalculate.py`, `curves.csv` and `plot_curves.py` |
| Figure 3 | `revision_dec06/fig3_tables/calculate.py`, `partial_new.csv` and `make_figure3_three.py` |
| Section 3.7 | `03_outputs/model2_fecundability_100pct/` and `03_outputs/subfecundity_manuscript/` contain earlier implementations, sensitivity runs and individual-level validation. Current main-design checks are under `base/`; additional independent numerical checks are in `audit_dec07/` |

## Rebuild or inspect results

Install the numerical and plotting packages in `requirements.txt`. The Windows environment used to check the release had Python 3.14.5, NumPy 2.4.6, SciPy 1.18.0, pandas 3.0.3, Matplotlib 3.10.9 and Pillow 12.2.0. The core numerical fits also require a 64-bit C++17 compiler. The historical JavaScript implementation requires Node.js 18 or later. Rendering Korean text requires a Korean font. Plot layout may vary with fonts and rendering libraries.

```sh
python -m pip install -r requirements.txt
python 03_outputs/fecundability_article_v2/audit.py
python publication_figures/render.py --language en
```

The second command uses the archived numerical results to regenerate summaries in `selection/`. The third redraws the four final English figures. Use `--language ko` or `--language both` for the Korean figures or both sets. Saved figures are included in `publication_figures/`.

### Numerical fits from source

The following steps regenerate output files in place. Running them in a fresh checkout makes it easy to compare against the archived output. The two `cooperative.cpp` files implement different interfaces; compile the copy in each directory.

1. In **both** `base/` and `analysis/`, run `build.cmd` from a Visual Studio x64 Developer Command Prompt on Windows. On Linux or macOS, in each directory run `c++ -std=c++17 -O3 -shared -fPIC cooperative.cpp -o cooperative.so`. Also compile `c++ -std=c++17 -O3 -shared -fPIC shuffle.cpp -o shuffle.so` in `base/` only. The source loaders use the `.so` suffix on macOS as well.
2. In `base/`, run these Python scripts in order: `study.py`, `model1.py`, `supplement.py`, `schedules.py`, `shuffle_control.py`, `diagnostics.py`, `checks.py`. Retain `original_baseline.csv`, the archived reference for the nested implementation comparison.
3. In `analysis/`, run `run_scenarios.py`, `contrasts.py`, `partial.py`, `dissolution.py`, `survival_balance.py`. In `analysis/model1_fixed_ceiling/`, run `compute.py`. In `analysis/model2_p5_060_070/`, run `run.py`, then `check.py`, then `check.py --compare` with the same Python interpreter.
4. From the repository root, run `python 03_outputs/fecundability_article_v2/audit.py`. This writes summary inputs used by the revised analysis. Then run `python revision_dec06/fig2/recalculate.py`, `python revision_dec06/fig3_tables/calculate.py`, `python revision_dec06/fig3_tables/verify_absolute.py`, and `python revision_dec06/extra_slices.py`. Re-run the figure and abstract-check commands above.
5. For the historical mechanism test, in `03_outputs/model2_fecundability_100pct/` run `node model2.cjs --out .`. In `03_outputs/subfecundity_manuscript/`, compile `renewal.cpp` to `renewal.so` (Unix) or `renewal.dll` (Windows), then use Python to run `sensitivity.py`, `sensitivity.py --dense`, `gain_sweep.py` and `validation.py`. The historical outputs have their own denominators. Do not pool their rows with the main 960 combinations.

### Additional checks

From the repository root, `python audit_dec07/model1_check.py` independently checks Model 1 coefficients. For Model 2, `python audit_dec07/check_model2.py` checks the archived data against printed table values and `python audit_dec07/independent_model2.py --full-main` checks monthly transitions at saved strategies. `python 03_outputs/subfecundity_manuscript/check_section_3_7.py` summarizes the historical comparisons using the archived simulation and optimization results.

## Reading the main data

| Column | Meaning |
|---|---|
| `d`, `pJ`, `pA` | Duration in months of the adolescent phase and the two monthly probabilities of a conception leading to live birth, conditional on having a partner and being eligible to conceive |
| `s0`, `delta` | Baseline probability of survival to age five and the maximum additional survival probability for children of the higher-value mate type |
| `P5`, `realized_P5`, `r` | Five-year bond dissolution probability calibrated for the reference strategy, risk under the fitted strategy, and ratio of high-type to low-type monthly dissolution probabilities |
| `active`, `presence` | Encounter probability before recovery as a fraction of the usual probability; `presence=1` scales the survival benefit with paternal residence and `presence=0` retains it after dissolution |
| `N`, `W`, `high_births` | Expected births, expected children surviving to age five, and expected births with higher-value partners per woman |
| `W_zeroJ`, `W_fullA`, `W_reverse` | Reoptimized alternatives with zero adolescent fecundability, adult fecundability at its ceiling, or adolescent fecundability at least as high as adult fecundability |
| `gain_joint` | Percentage gain over the best of the three constrained alternatives. A value of 0.1 denotes a 0.1% gain |

A joint interior optimum in the main analysis has positive adolescent fecundability below adult fecundability, adult fecundability below one, and greater fitness than the constrained alternatives at the documented numerical tolerances. The individual probability pairs are in Table B3.
