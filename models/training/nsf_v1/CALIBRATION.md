# NSF posterior calibration

The held-out density and R/PyTorch parity checks do not test credible interval
calibration. This validator compares the NSF and GM posterior draws on the v4
held-out networks using BDR's R posterior sampler. It reports central 50%, 80%,
90%, and 95% interval coverage, median bias, MAE, RMSE, relative 90% interval
width, posterior mass outside the prior support, and rank histograms. Metrics
are reported overall and separately for the six sampling-fraction classes.

Run from the BDR repository root on Habrok after the NSF and renamed GM model
files are present under `models/` and the production v4 holdout is available:

```bash
bash models/training/nsf_v1/submit_nsf_calibration.sh
squeue -u "$USER"
```

The array submits one job for species and one for population. The default run
uses all held-out networks and 1,000 posterior draws per network. If a job
approaches the 23:50 walltime, it checkpoints and submits its own continuation;
the next job resumes from the latest complete block. Results and Slurm logs go
to `models/training/v4/run/models_nsf/calibration/`.

For a quicker smoke run, submit a smaller random sample, for example:

```bash
NSF_OUT_ROOT="$(pwd)/models/training/v4/run/models_nsf_calibration_smoke" \
  CALIB_N=1000 CALIB_DRAWS=200 \
  bash models/training/nsf_v1/submit_nsf_calibration.sh
```

Use a separate output root for a smoke run; checkpoints intentionally reject
different sample sizes or draw counts so a partial run cannot be mixed with a
production run.

The production run writes, per data type (the published results were made with the v1 files, which had the same networks as v2 and were removed in BDR 1.0.32; their output files are named `NSF_<dd_type>_v1_...`):

* `NSF_species_v2_calibration_summary.csv` (or `population`): metric rows for
  NSF and GM, each parameter, and each sampling-fraction group.
* `NSF_species_v2_calibration_ranks.csv` (or `population`): ten-bin rank
  histograms for the same model, parameter, and group combinations.
* `NSF_species_v2_calibration.rds` (or `population`): both tables plus run
  metadata.

Review the 90% coverage values against 0.90, 50% against 0.50, and rank
histograms for systematic departures from uniformity. Compare NSF with GM on
the same rows and inspect every sampling-fraction group. This report is an
assessment aid; it does not apply an automatic publication threshold.
