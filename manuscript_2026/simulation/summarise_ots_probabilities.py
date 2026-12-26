"""Combine and summarise the probabilistic-OTS calibration runs (sim_ots_probabilities.R, one run per number of
subjects, 50 replicates per setting).
Inputs: IN_DIR/sim_ots_prob_n{3,4,8}.csv and *_bins.csv.
Outputs (OUT_DIR): sim_ots_probabilities.csv (per replicate), sim_ots_probabilities_bins.csv (per replicate and bin),
sim_ots_probabilities_summary.csv (mean, SD, 2.5% and 97.5% quantiles over replicates per setting and method;
confidence minus accuracy; share of replicates in which the bootstrap's, or the unmoderated model's, ECE and log loss
were below the moderated model's).
Usage: python summarise_ots_probabilities.py IN_DIR OUT_DIR"""
import sys
import pandas as pd

IN, OUT = sys.argv[1], sys.argv[2]
runs = pd.concat([pd.read_csv(f"{IN}/sim_ots_prob_n{n}.csv") for n in (3, 4, 8)], ignore_index=True)
bins = pd.concat([pd.read_csv(f"{IN}/sim_ots_prob_n{n}_bins.csv") for n in (3, 4, 8)], ignore_index=True)
runs["conf_minus_acc"] = runs.mean_conf - runs.accuracy
runs.to_csv(f"{OUT}/sim_ots_probabilities.csv", index=False)
bins.to_csv(f"{OUT}/sim_ots_probabilities_bins.csv", index=False)
key = ["subjects", "noise_sd", "method"]
rows = []
for k, d in runs.groupby(key):
    r = dict(zip(key, k), n_rep=len(d))
    for m in ("ece", "brier", "log_loss", "accuracy", "conf_minus_acc", "seconds"):
        x = pd.to_numeric(d[m], errors="coerce")
        r.update({f"{m}_mean": x.mean(), f"{m}_sd": x.std(), f"{m}_q025": x.quantile(0.025), f"{m}_q975": x.quantile(0.975)})
    rows.append(r)
S = pd.DataFrame(rows)
w = runs.pivot_table(index=["subjects", "noise_sd", "rep"], columns="method", values=["ece", "log_loss"])
cmp = pd.DataFrame({"boot_ece_below_model": (w["ece"]["bootstrap"] < w["ece"]["model"]),
                    "boot_logloss_below_model": (w["log_loss"]["bootstrap"] < w["log_loss"]["model"]),
                    "unmod_ece_below_model": (w["ece"]["unmoderated"] < w["ece"]["model"]),
                    "unmod_logloss_below_model": (w["log_loss"]["unmoderated"] < w["log_loss"]["model"])}
                   ).groupby(level=[0, 1]).mean().reset_index()
S = S.merge(cmp, on=["subjects", "noise_sd"], how="left")
S.to_csv(f"{OUT}/sim_ots_probabilities_summary.csv", index=False)
pd.set_option("display.width", 200)
print(S[key + ["n_rep", "ece_mean", "ece_sd", "log_loss_mean", "log_loss_sd", "brier_mean", "brier_sd",
               "conf_minus_acc_mean", "conf_minus_acc_sd", "boot_ece_below_model", "boot_logloss_below_model", "unmod_ece_below_model", "unmod_logloss_below_model"]].round(3).to_string(index=False))
