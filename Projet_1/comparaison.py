import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# --- Chargement ---
# Le ".xls" de GEO est souvent un TSV déguisé ; on tente d'abord read_csv


try:
    a = pd.read_csv("Projet_1/GSE139659_IPvsctrl.complete.csv", sep=";")
except Exception:
    a = pd.read_excel("Projet_1/GSE139659_IPvsctrl.complete.xls")

b = pd.read_csv("Projet_1/resultats/deseq2_results.csv")

# --- Jointure sur le nom ---
m = a.merge(b, left_on="Name", right_on="name", suffixes=("_xls", "_csv"))
print(f"xls: {len(a)} | csv: {len(b)} | communs: {len(m)} "
      f"({len(m)/min(len(a), len(b)):.1%} du plus petit)")



# log2(baseMean) : on écarte les baseMean <= 0 (log indéfini)
m = m[(m["baseMean_xls"] > 0) & (m["baseMean_csv"] > 0)].copy()
for s in ("xls", "csv"):
    m[f"A_{s}"] = np.log2(m[f"baseMean_{s}"])

fig, ax = plt.subplots(1, 4, figsize=(20, 4.5))

# MA plots (axes partagés), significatifs (padj < 0.05) en rouge
for i, s in enumerate(("xls", "csv")):
    sig = m[f"padj_{s}"] < 0.05
    ax[i].scatter(m[f"A_{s}"][~sig], m[f"log2FoldChange_{s}"][~sig], s=3, c="grey", alpha=.4)
    ax[i].scatter(m[f"A_{s}"][sig], m[f"log2FoldChange_{s}"][sig], s=4, c="red", alpha=.6)
    ax[i].axhline(0, c="k", lw=.5)
    if s == "xls":
        title = "article"
    else:
        title = "Notre méthode"
    ax[i].set(title=f"MA plot – {title} \n  (n sig = {sig.sum()})",
              xlabel="log2(baseMean)", ylabel="log2FoldChange")
ax[1].sharex(ax[0]); ax[1].sharey(ax[0])

# Concordance point à point des log2FC
x, y = m["log2FoldChange_xls"], m["log2FoldChange_csv"]
lim = [min(x.min(), y.min()), max(x.max(), y.max())]
ax[2].scatter(x, y, s=3, c="grey", alpha=.4)
ax[2].plot(lim, lim, "r--", lw=1)
ax[2].set(title=f"log2FC article vs notre méthode \n (r = {x.corr(y):.3f})",
          xlabel="log2FC (article)", ylabel="log2FC (notre méthode)")


# Concordance point à point des baseMean (log2)
x, y = m["A_xls"], m["A_csv"]
lim = [min(x.min(), y.min()), max(x.max(), y.max())]
ax[3].scatter(x, y, s=3, c="grey", alpha=.4)
ax[3].plot(lim, lim, "r--", lw=1)
ax[3].set(title=f"baseMean article vs notre méthode\n  (r = {x.corr(y):.3f})",
          xlabel="baseMean (article)", ylabel="baseMean (notre méthode)")

plt.tight_layout()
plt.savefig("Projet_1/resultats/comparaison/comparaison_MA.svg")  # SVG, pratique pour l'assemblage sous Inkscape
plt.savefig("Projet_1/resultats/comparaison/comparaison_MA.png", dpi=300)
plt.show()





# --- Écarts point à point (z-score) ---
m["d_lfc"] = m["log2FoldChange_csv"] - m["log2FoldChange_xls"]
m["d_A"]   = m["A_csv"] - m["A_xls"]

for c in ("d_lfc", "d_A"):
    m[f"z_{c}"] = (m[c] - m[c].mean()) / m[c].std()

ZMAX = 3   # seuil en nombre d'écarts-types
diff = m[(m["z_d_lfc"].abs() > ZMAX) | (m["z_d_A"].abs() > ZMAX)]
diff = diff.reindex(diff["z_d_lfc"].abs().sort_values(ascending=False).index)

cols = ["Name", "baseMean_xls", "baseMean_csv", "log2FoldChange_xls",
        "log2FoldChange_csv", "d_lfc", "z_d_lfc", "d_A", "z_d_A"]
print(f"{len(diff)} points divergents (|z| > {ZMAX}) sur {len(m)}")
print(diff[cols].head(20).to_string(index=False))
diff[cols].to_csv("Projet_1/resultats/comparaison/points_divergents.csv", index=False)



# --- Gènes présents dans une seule table ---
only_xls = set(a["Name"]) - set(b["name"])
only_csv = set(b["name"]) - set(a["Name"])
print(f"\nSeulement dans xls: {len(only_xls)} | seulement dans csv: {len(only_csv)}")
print("Exemples xls:", sorted(only_xls)[:10])
print("Exemples csv:", sorted(only_csv)[:10])






# --- Comparaison par variable ---
for v in ["baseMean", "log2FoldChange"]:
    x, y = m[f"{v}_xls"], m[f"{v}_csv"]
    ok = x.notna() & y.notna()
    x, y = x[ok], y[ok]
    print(f"\n{v} (n={len(x)})")
    print(f"  Pearson r      : {np.corrcoef(x, y)[0, 1]:.4f}")
    print(f"  Spearman rho   : {x.corr(y, method='spearman'):.4f}")
    print(f"  RMSE           : {np.sqrt(((x - y) ** 2).mean()):.4g}")
    print(f"  Écart rel. méd.: {(abs(x - y) / (abs(x) + 1e-9)).median():.2%}")
    print(f"  Identiques (1e-3): {np.isclose(x, y, rtol=1e-3, atol=1e-6).mean():.1%}")

print("\n\n comparaison log2FC article (x) vs notre méthode (y) :")
x, y = m["log2FoldChange_xls"], m["log2FoldChange_csv"]

slope = np.polyfit(x, y, 1)[0]
print(f"Pente y~x          : {slope:.3f}")          # < 1 : csv plus « tassé » (shrinkage ?)
print(f"Biais moyen (d_lfc): {(y - x).mean():.3f}") # ≠ 0 : décalage systématique
print(f"Même signe         : {(np.sign(x) == np.sign(y)).mean():.1%}")

# Concordance par tranche d'expression
m["bin"] = pd.qcut(m["A_xls"], 4, labels=["Q1 faible", "Q2", "Q3", "Q4 fort"])
print(m.groupby("bin", observed=True).apply(
    lambda g: g["log2FoldChange_xls"].corr(g["log2FoldChange_csv"])))