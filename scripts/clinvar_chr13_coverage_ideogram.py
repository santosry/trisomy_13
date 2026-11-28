# -*- coding: utf-8 -*-
"""ClinVar Patau/T13 - cromossomo 13: cobertura cumulativa + ideograma."""
import csv, gzip, os, re
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
from matplotlib.lines import Line2D
from matplotlib import rcParams

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "outputs", "figures", "cellpress")
REF = os.path.join(ROOT, "data", "reference")
os.makedirs(OUT, exist_ok=True)

CP = dict(blue="#3C5488", red="#E64B35", teal="#00A087", sky="#4DBBD5",
          lilac="#8491B4", peach="#F39B7F", grey="#4D4D4D")
rcParams.update({
    "font.family": "Arial", "font.size": 7, "axes.linewidth": 0.4,
    "axes.edgecolor": "black", "axes.labelsize": 7, "axes.titlesize": 8,
    "axes.titleweight": "bold", "axes.titlelocation": "left",
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "xtick.major.width": 0.4, "ytick.major.width": 0.4,
    "xtick.major.size": 1.5, "ytick.major.size": 1.5,
    "legend.fontsize": 6.5, "legend.frameon": False,
    "figure.facecolor": "white", "savefig.facecolor": "white",
})

# ---------------- dados ----------------
def load(fname, src):
    rows = list(csv.reader(open(os.path.join(ROOT, fname), encoding="utf-8"), delimiter="\t"))
    head = rows[0][:24]
    out = []
    for r in rows[1:]:
        if any(r):
            d = dict(zip(head, (r + [""] * 24)[:24])); d["src"] = src; out.append(d)
    return pd.DataFrame(out)

df = pd.concat([load("patau_syndrome.tsv", "Patau"),
                load("trissomy_13.tsv", "T13")], ignore_index=True)

# liftover hg19 -> hg38 (cadeia UCSC, braco q do chr13)
def chain_blocks():
    path = os.path.join(REF, "hg19ToHg38.over.chain.gz")
    inside = False
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("chain"):
                p = line.split()
                inside = (len(p) > 10 and p[2] == "chr13" and p[7] == "chr13"
                          and p[4] == "+" and p[9] == "+")
                if inside:
                    t, q = int(p[5]), int(p[10])
                continue
            if inside and line.strip():
                v = list(map(int, line.split()))
                s = v[0]; dt = v[1] if len(v) > 1 else 0; dq = v[2] if len(v) > 2 else 0
                yield t, q, s
                t += s + dt; q += s + dq

BLOCKS = list(chain_blocks())
def lift(pos):
    for t, q, s in BLOCKS:
        if t <= pos < t + s:
            return q + (pos - t)
    return None

rows = []
for _, r in df.iterrows():
    name = r["Name"]
    if "13q" not in name:
        continue
    if r["GRCh38Location"] and "-" in r["GRCh38Location"]:
        a, b = [int(x) for x in re.split(r"\s*-\s*", r["GRCh38Location"])]
    elif r["GRCh37Location"] and "-" in r["GRCh37Location"]:
        a, b = [int(x) for x in re.split(r"\s*-\s*", r["GRCh37Location"])]
        a, b = lift(a), lift(b)
    else:
        continue  # rearranjo terminal complexo, sem intervalo simples
    band = re.search(r"13q[\d.]+(?:-[\d.]+)?", name).group(0)
    band = re.sub(r"-(\d+)$", r"–q\1", band)
    ngenes = r["Gene(s)"].count("|") + 1 if r["Gene(s)"] else 0
    cls = "Patogênico" if r["Germline classification"] == "Pathogenic" else "VUS"
    rows.append(dict(acc=r["Accession"], start=a / 1e6, end=b / 1e6,
                     band=band, cls=cls, genes=ngenes))
cnv = pd.DataFrame(rows).sort_values("start").reset_index(drop=True)
path = cnv[cnv["cls"] == "Patogênico"]
vus = cnv[cnv["cls"] == "VUS"]
CHR_END = 114.364328
min_start = path["start"].max()  # inicio da regiao minima compartilhada

# ============================================================
# H. Ideograma do chr13 com trilhas de CNVs
# ============================================================
BANDS = []
with open(os.path.join(REF, "cytoBand_hg38_chr13.tsv"), encoding="utf-8") as fh:
    for line in fh:
        c, s, e, name, stain = line.split()
        BANDS.append((int(s) / 1e6, int(e) / 1e6, name, stain))
BAND_COL = {"gneg": "#FFFFFF", "gpos25": "#D9D9D9", "gpos50": "#A6A6A6",
            "gpos75": "#6E6E6E", "gpos100": "#2B2B2B",
            "acen": CP["red"], "gvar": "#EDEDED", "stalk": "#F2F2F2"}

fig, ax = plt.subplots(figsize=(170 / 25.4, 82 / 25.4))
ax.set_xlim(0, CHR_END); ax.set_ylim(0, 1)
ax.axis("off")

# faixa da regiao critica (fundo)
ax.add_patch(Rectangle((min_start, 0.02), CHR_END - min_start, 0.96,
                       color=CP["peach"], alpha=0.13, lw=0, zorder=0))

# ideograma
y0, h = 0.70, 0.23
for s, e, name, stain in BANDS:
    ax.add_patch(Rectangle((s, y0), e - s, h, facecolor=BAND_COL.get(stain, "#FFFFFF"),
                           edgecolor="#BDBDBD", lw=0.25, zorder=3))
ax.add_patch(Rectangle((0, y0), CHR_END, h, fill=False, edgecolor="black", lw=0.5, zorder=5))

# rotulos de bandas (alternando acima/abaixo para nao colidir)
label_bands = {"q12.11", "q14.11", "q21.1", "q31.1", "q32.3", "q34"}
for s, e, name, stain in BANDS:
    if name in label_bands:
        up = name in {"q14.11", "q31.1", "q34"}
        yy = y0 + h + 0.035 if up else y0 - 0.035
        ax.text((s + e) / 2, yy, name, ha="center", va="bottom" if up else "top",
                fontsize=5.6, color="#333333")

# ZIC2 / regiao critica
ax.plot([99.98, 99.98], [0.04, 0.94], color=CP["teal"], lw=0.8, ls=(0, (3, 2)), zorder=2)
ax.text(99.98 + 0.8, 0.945, "ZIC2", fontsize=6.0, color=CP["teal"],
        ha="left", va="bottom")

# trilha: CNVs patogenicos (5 linhas)
ax.text(1, 0.612, "Duplicações patogênicas (n = 5)", fontsize=6.4, color=CP["red"],
        fontweight="bold", va="center")
for i, (_, r) in enumerate(path.iterrows()):
    yy = 0.575 - i * 0.065
    ax.plot([r["start"], r["end"]], [yy, yy], color=CP["red"], lw=2.0,
            solid_capstyle="round", alpha=0.9, zorder=4)
    ax.scatter([r["start"], r["end"]], [yy, yy], s=7, color=CP["red"], zorder=5, lw=0)
    ax.text(r["start"] - 1.2, yy, f'{r["band"]}', fontsize=5.2, color="#333333",
            ha="right", va="center")

# trilha: VUS
ax.text(1, 0.155, "VUS (n = 1)", fontsize=6.4, color=CP["blue"],
        fontweight="bold", va="center")
for _, r in vus.iterrows():
    ax.plot([r["start"], r["end"]], [0.085, 0.085], color=CP["blue"], lw=2.4,
            solid_capstyle="round", zorder=4)
    ax.scatter([r["start"], r["end"]], [0.085, 0.085], s=8, color=CP["blue"], zorder=5, lw=0)
    ax.text(r["end"] + 1.2, 0.085, f'{r["band"]} (60 genes)', fontsize=5.4,
            color=CP["blue"], ha="left", va="center")

# eixo genomico na base
ax.plot([0, CHR_END], [0.015, 0.015], color="black", lw=0.4, clip_on=False)
for x in range(0, 101, 20):
    ax.plot([x, x], [0.015, 0.003], color="black", lw=0.4, clip_on=False)
    ax.text(x, -0.035, str(x), ha="center", va="top", fontsize=6.0, clip_on=False)
ax.text(CHR_END / 2, -0.105, "Posição no cromossomo 13 (Mb)", ha="center",
        va="top", fontsize=6.8, clip_on=False)

fig.suptitle("", y=0.99)
fig.text(0.012, 0.955, "A", fontsize=10, fontweight="bold", ha="left", va="top")
fig.text(0.040, 0.955, "Idiograma do cromossomo 13 e distribuição das duplicações",
         fontsize=8, fontweight="bold", ha="left", va="top")
fig.text(0.040, 0.905,
         "Citobandas GRCh38; 6 CNVs com coordenadas; faixa laranja = região mínima compartilhada (13q32.3–q34)",
         fontsize=6.5, color="#5A5A5A", ha="left", va="top")
fig.subplots_adjust(left=0.024, right=0.985, top=0.83, bottom=0.19)
fig.savefig(os.path.join(OUT, "figA_clinvar_ideograma_chr13_cellpress.png"), dpi=600)
plt.close(fig)

print("OK")
print(cnv.to_string(index=False))
print("regiao minima:", min_start, CHR_END)