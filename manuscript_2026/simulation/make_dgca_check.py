"""Write one simulated pooled-cell dataset and its Fisher-z p-values, so check_dgca.R can confirm
that the pooled-cell test in sim_networks.py gives the same p-values as DGCA::ddcorAll.
Usage (from the repository root): python simulation/make_dgca_check.py && Rscript simulation/check_dgca.R"""
import sys, numpy as np, pandas as pd
from scipy.stats import norm
sys.argv = ["x", "/dev/null"]
exec(open("simulation/sim_networks.py").read().split("if __name__")[0])
rng = np.random.default_rng(5)
LD = L0.copy(); LD[rewired, 0] *= -1
XH = np.vstack([simulate_unit(L0 + 0.1 * rng.normal(size=L0.shape), 300, rng) for _ in range(4)])
XD = np.vstack([simulate_unit(LD + 0.1 * rng.normal(size=L0.shape), 300, rng) for _ in range(4)])
pd.DataFrame(np.vstack([XH, XD]).T).to_csv("dgca_check_X.csv")
zH = np.arctanh(corr(XH)); zD = np.arctanh(corr(XD)); n = len(XH)
p = 2 * norm.sf(np.abs((zD - zH) / np.sqrt(2 / (n - 3))))
pd.DataFrame({"i": iu[0] + 1, "j": iu[1] + 1, "p_py": p}).to_csv("dgca_check_py.csv", index=False)
