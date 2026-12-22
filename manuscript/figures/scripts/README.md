# Figure scripts

Scripts that build the DENV-4 nested-sampling figure (`../nsandmixture.pdf`)
and the H3N2 figure (`../H3N2.pdf`). They need Python 3 with numpy and
matplotlib.

## Rebuilding the figures

    python3 plot_denv4.py
    python3 plot_h3n2.py

These read only the small CSV files in `data/`, so the raw logs are not needed.

## Rebuilding the summary data

    python3 summarise.py /path/to/mixture_data/real

The argument is the `real/` directory of
<https://github.com/yxu927/mixture_data>. The script reads

- `D4/mixture/mixture_log.zip`: 20 independent DENV-4 mixture runs;
- `D4/NS/ns_clock.xlsx` (sheet `logZ_wide`): nested-sampling log marginal
  likelihoods for 20 replicate triplets under each of three settings;
- `H3N2/H3N2_245.log.zip`: the H3N2 mixture run.

and writes

| File | Contents |
|---|---|
| `data/denv4_mixture_runs.csv` | posterior model probabilities per mixture run |
| `data/denv4_nested_sampling.csv` | log marginal likelihoods and the model probabilities they imply under equal prior model probabilities, per replicate triplet |
| `data/h3n2_summary.csv` | clock-conditional and model-averaged medians and 95% HPD intervals |

`data/h3n2_reference.csv` is entered by hand from the published 980-sequence
strict-clock analysis of Vaughan et al. (2014).

## Conventions

- The first 10% of each run is discarded as burn-in (`BURNIN` in `mcmclog.py`).
- Posterior model probabilities are the means of the logged per-state
  responsibilities (`pStrict`, `pRelaxUC`, `pRelaxAC`).
- Clock-conditional summaries weight each posterior sample by the
  responsibility of that clock; HPD intervals are the shortest intervals
  containing 95% of the (weighted) sample.
