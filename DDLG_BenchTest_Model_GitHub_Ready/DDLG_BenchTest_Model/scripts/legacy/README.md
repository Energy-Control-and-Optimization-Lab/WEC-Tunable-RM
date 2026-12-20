# Historical scripts — November 20 campaign

These scripts are included for provenance and are **not** fully compatible with the current November 24 calibration lookup (1.6–4.0 rad/s). `DDLG_batch_compare.m` explicitly tests frequencies as high as 12.566 rad/s, and `DDLG_LowFrequency_Predictions.m` reaches 5 rad/s. They will fail on out-of-domain calibration lookups. They also assume the historical raw CSV location. Adapt and re-review rather than treating their plots as validation of the new model.
