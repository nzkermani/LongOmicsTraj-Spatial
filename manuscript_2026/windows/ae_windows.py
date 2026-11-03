"""
Autoencoder / image-segmentation windows, named by markers (no annotation used).

Per section:
  expr  : log-normalised 1,929 shared genes, averaged with Visium hex neighbours (spatial smoothing),
          dense autoencoder 1929-256-32-256-1929 (MSE); latent = 32-d.
  image : H&E hires patch (32x32 px, ~2 spot diameters) centred on each spot, convolutional autoencoder,
          latent = 16-d. Image only.
  both  : z-scored concat of expr and image latents.
Latent -> k-means with K = 7 (fixed for every section, so no annotation is used to choose K) ->
each cluster named upper / deep / WM by its strongest marker score (same rule as name_clusters.py).
Manual layers used only for evaluation (ARI vs the 3 windows; raw-cluster ARI vs 7 layers for reference).
Usage: python ae_windows.py {expr,image,both} OUT_CSV
"""
import sys, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp, torch, torch.nn as nn
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score

MODE, OUT = sys.argv[1], sys.argv[2]
torch.manual_seed(0); np.random.seed(0); torch.set_num_threads(8)
DATA = "data/dlpfc"; K = 7
MARK = {"upper": ["HPCAL1", "CARTPT", "LAMP5", "CALB1", "CUX2"], "deep": ["DIRAS2", "PCP4", "RORB", "TLE4"],
        "WM": ["MBP", "PLP1", "CNP", "MOBP", "MAG", "CLDN11"]}
CLASSES = ["upper", "deep", "WM"]; CODE = {"upper": "L1", "deep": "L5", "WM": "WM"}
SECS = ["151507", "151508", "151509", "151510", "151669", "151670", "151671", "151672",
        "151673", "151674", "151675", "151676"]
HV = pd.read_csv("dlpfc_out/lot/lot_expression.csv", index_col=0).index
WIN = {"Layer1": 0, "Layer2": 0, "Layer3": 0, "Layer4": 1, "Layer5": 1, "Layer6": 1, "WM": 2}
L7 = {"Layer1": 0, "Layer2": 1, "Layer3": 2, "Layer4": 3, "Layer5": 4, "Layer6": 5, "WM": 6}
HEX = [(0, 2), (0, -2), (1, 1), (1, -1), (-1, 1), (-1, -1)]


def train(model, X, epochs, bs=256, lr=1e-3):
    opt = torch.optim.Adam(model.parameters(), lr=lr); X = torch.tensor(X, dtype=torch.float32)
    for _ in range(epochs):
        for idx in torch.randperm(len(X)).split(bs):
            opt.zero_grad(); loss = ((model(X[idx]) - X[idx]) ** 2).mean(); loss.backward(); opt.step()
    with torch.no_grad():
        return model.enc(X).flatten(1).numpy()


class DenseAE(nn.Module):
    def __init__(s, d):
        super().__init__()
        s.enc = nn.Sequential(nn.Linear(d, 256), nn.ELU(), nn.Linear(256, 32))
        s.dec = nn.Sequential(nn.Linear(32, 256), nn.ELU(), nn.Linear(256, d))
    def forward(s, x): return s.dec(s.enc(x))


class ConvAE(nn.Module):
    def __init__(s):
        super().__init__()
        s.enc = nn.Sequential(nn.Conv2d(3, 16, 3, 2, 1), nn.ELU(), nn.Conv2d(16, 32, 3, 2, 1), nn.ELU(),
                              nn.Conv2d(32, 32, 3, 2, 1), nn.ELU(), nn.Flatten(), nn.Linear(32 * 16, 16))
        s.dec = nn.Sequential(nn.Linear(16, 32 * 16), nn.Unflatten(1, (32, 4, 4)), nn.ConvTranspose2d(32, 32, 4, 2, 1), nn.ELU(),
                              nn.ConvTranspose2d(32, 16, 4, 2, 1), nn.ELU(), nn.ConvTranspose2d(16, 3, 4, 2, 1))
    def forward(s, x): return s.dec(s.enc(x))


rows, stats = [], []
for s in SECS:
    a = ad.read_h5ad(f"{DATA}/{s}_filtered_feature_bc_matrix.h5ad")
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    lib = np.asarray(X.sum(1)).ravel(); keep = lib > 0
    Xn = sp.diags(1e4 / lib[keep]) @ X[keep]; Xn.data = np.log1p(Xn.data); Xn = Xn.tocsr()
    g = list(a.var_names); bcs = np.array(a.obs_names)[keep]
    msc = np.column_stack([((lambda M: (M - M.mean(0)) / (M.std(0) + 1e-6))(np.asarray(Xn[:, [g.index(x) for x in MARK[k]]].todense()))).mean(1)
                           for k in CLASSES])
    regs = a.obs["Region"].values[keep]
    man = np.array([WIN.get(str(x), -1) for x in regs]); man7 = np.array([L7.get(str(x), -1) for x in regs])
    feats = []
    if MODE in ("expr", "both"):
        E = np.asarray(Xn[:, [g.index(x) for x in HV if x in g]].todense())
        rr, cc = a.obs["array_row"].values[keep], a.obs["array_col"].values[keep]
        idx = {(r, c): i for i, (r, c) in enumerate(zip(rr, cc))}
        S = np.array([E[[i] + [idx[(r + dr, c + dc)] for dr, dc in HEX if (r + dr, c + dc) in idx]].mean(0)
                      for i, (r, c) in enumerate(zip(rr, cc))])
        S = (S - S.mean(0)) / (S.std(0) + 1e-6)
        feats.append(train(DenseAE(S.shape[1]), S, 60))
    if MODE in ("image", "both"):
        img = a.uns["spatial"][s]["images"]["hires"].astype(np.float32)
        if img.max() > 1.5: img /= 255.0
        sf = a.uns["spatial"][s]["scalefactors"]["tissue_hires_scalef"]
        xy = np.round(a.obsm["spatial"][keep] * sf).astype(int)          # (x = col, y = row) in hires pixels
        P = np.pad(img, ((16, 16), (16, 16), (0, 0)), mode="edge")
        patches = np.stack([P[y:y + 32, x:x + 32] for x, y in xy]).transpose(0, 3, 1, 2)
        patches = (patches - patches.mean((0, 2, 3), keepdims=True)) / (patches.std((0, 2, 3), keepdims=True) + 1e-6)
        feats.append(train(ConvAE(), patches, int(__import__("os").environ.get("IMG_EPOCHS", "15"))))
    Z = np.hstack([(f - f.mean(0)) / (f.std(0) + 1e-6) for f in feats])
    cl = KMeans(K, n_init=10, random_state=0).fit_predict(Z)
    name = {c: CLASSES[int(np.argmax(msc[cl == c].mean(0)))] for c in np.unique(cl)}
    lab = np.array([name[c] for c in cl]); z = np.array([CLASSES.index(x) for x in lab])
    ok = man >= 0
    stats.append(dict(section=s, ari=round(adjusted_rand_score(man[ok], z[ok]), 3), acc=round((man[ok] == z[ok]).mean(), 3),
                      ari_raw7=round(adjusted_rand_score(man7[ok], cl[ok]), 3),
                      frac=" ".join(f"{c}:{(lab == c).mean():.2f}" for c in CLASSES)))
    print(stats[-1], flush=True)
    rows.append(pd.DataFrame({"barcode": bcs, "section": s, "cluster": cl, "label": [CODE[x] for x in lab]}))
pd.concat(rows).to_csv(OUT, index=False)
S = pd.DataFrame(stats); S.to_csv(OUT.replace(".csv", "_eval.csv"), index=False)
print(f"{MODE}: median ARI {S.ari.median():.3f}, median accuracy {S.acc.median():.3f}, min ARI {S.ari.min():.3f}, "
      f"raw 7-cluster ARI vs 7 layers {S.ari_raw7.median():.3f}")
