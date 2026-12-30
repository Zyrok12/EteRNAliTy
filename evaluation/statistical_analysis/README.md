# Reproducing the statistical figures

See the [sequence and factor analyses](../../results/statistical_analysis/statistical_results.md), [framework comparisons](../../results/comparison/final_results.md) and [chemical probing results](../../supplementary/icshape/icshape_results.md).

## Run from the repository root

Use Python 3.11+ in a virtual environment. The R table requires R 4.1+ and the package gt (original export with gt 0.11.1).

```sh
cd evaluation/statistical_analysis
python -m pip install -r requirements.txt
python sequence_clustering.py
python statistical_tests.py
python plot_comparisons.py
Rscript -e 'if (!requireNamespace("gt", quietly=TRUE)) install.packages("gt", repos="https://cloud.r-project.org")'
Rscript statistical_table.R generated
```

The Python scripts write to a local generated directory. The R script writes statistical_associations.html in the working directory. Running it without an argument uses the original embedded adjusted values. For PNG output, see the optional webshot2 command in the script. Existing manuscript exports stay unchanged.

## Inputs and outputs

- The small benchmark_inputs.zip snapshot contains the two MVP target files, five model score tables and the shared target table from the supplied EteRNAliTy-main archive. To use another compatible repository ZIP, pass its absolute path as the first argument to both sequence_clustering.py and statistical_tests.py. Cohort size and consistency assertions protect the original design.
- sequence_clustering.py writes sequence_map and clusters plots for each cohort, along with target, distance and neighbourhood statistics. The repository names these plots pcoa and hierarchical_clustering.
- statistical_tests.py regenerates tests.csv, novelty_tests.csv and sensitivity.csv. The latter reports the change in adjusted fit when each family is left out. A negative adjusted partial R² means family indicators did not improve residual mean square after accounting for the fitted parameters.
- statistical_table.R formats adjusted results without applying a second correction. The two test families and sample sizes are documented in the statistical report.
- plot_comparisons.py redraws the Wilcoxon, timing and probing figures from fixed report summaries. It does not recompute the Wilcoxon tests, run the frameworks or read new probing measurements. Update these values separately if the benchmark changes. The six sign-test results are in [icshape_sign_tests.csv](../../supplementary/icshape/icshape_sign_tests.csv).

The supplied reference outputs are in [data](../../results/statistical_analysis/data/). The original report links to per-model reports and target-specific figures depend on the existing EteRNAliTy checkout.
