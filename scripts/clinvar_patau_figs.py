# -*- coding: utf-8 -*-
"""Figuras ClinVar - sindrome de Patau / trissomia 13, padrao Cell Press."""
import csv, re, os
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import rcParams
from matplotlib.lines import Line2D

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "outputs", "figures", "cellpress")
os.makedirs(OUT, exist_ok=True)

# ---------- paleta e estilo Cell Press ----------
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

def load(fname, src):
    rows = list(csv.reader(open(os.path.join(ROOT, fname), encoding="utf-8"), delimiter="\t"))
    head = rows[0][:24]
    out = []
    for r in rows[1:]:
        if not any(r):
            continue
        d = dict(zip(head, (r + [""] * 24)[:24]))
        d["src"] = src
        out.append(d)
    return pd.DataFrame(out)

df = pd.concat([load("patau_syndrome.tsv", "Patau"),
                load("trissomy_13.tsv", "T13")], ignore_index=True)

# cromossomo efetivo (GRCh38; usa GRCh37 quando ausente)
df["chr"] = df["GRCh38Chromosome"].replace("", pd.NA).fillna(
    df["GRCh37Chromosome"].replace("", pd.NA)).fillna("NI")
df["chr"] = df["chr"].replace({"NI": "Não inf."})
# rearranjo complexo sem coluna de cromossomo: extrai NC_000013 -> 13
nm = df["Name"].str.extract(r"NC_0000(\d{2})")[0].str.lstrip("0")
df.loc[df["chr"].eq("Não inf.") & nm.notna(), "chr"] = nm[df["chr"].eq("Não inf.") & nm.notna()]

def clean_class(x):
    return {"Pathogenic": "Patogênico",
            "Uncertain significance": "VUS",
            "Conflicting classifications of pathogenicity": "Conflitante",
            "Likely benign": "Provavelmente benigno"}.get(x, x)
df["classe"] = df["Germline classification"].map(clean_class)

# ============================================================
# B. Intervalos de CNV no cromossomo 13 (q arm)
# ============================================================
rows = []
for _, r in df.iterrows():
    if r["chr"] != "13":
        continue
    asm, loc = ("GRCh38", r["GRCh38Location"]) if r["GRCh38Location"] else ("GRCh37", r["GRCh37Location"])
    if not loc or "-" not in loc:
        continue
    a, b = [int(x) for x in re.split(r"\s*-\s*", loc)]
    band = re.search(r"13q[\d.]+(?:-[\d.]+)?", r["Name"])
    band = band.group(0) if band else "13q"
    band = re.sub(r"-(\d+)$", r"–q\1", band).replace("13q", "13q", 1)
    ngenes = r["Gene(s)"].count("|") + 1 if r["Gene(s)"] else 0
    rows.append(dict(acc=r["Accession"], asm=asm, start=a / 1e6, end=b / 1e6,
                     band=band, cls=clean_class(r["Germline classification"]),
                     genes=ngenes, vtype=r["Variant type"]))
cnv = pd.DataFrame(rows).sort_values(["start", "end"]).reset_index(drop=True)

fig, ax = plt.subplots(figsize=(170 / 25.4, 86 / 25.4))
y = range(len(cnv))
for i, r in cnv.iterrows():
    col = CP["red"] if r["cls"] == "Patogênico" else CP["blue"]
    ax.plot([r["start"], r["end"]], [i, i], color=col, lw=2.2, solid_capstyle="round", zorder=3)
    ax.scatter([r["start"], r["end"]], [i, i], s=9, color=col, zorder=4, linewidths=0)
    lab = f'{r["acc"]}  ·  {int(r["genes"]):,} genes'.replace(",", ".")
    ax.text(r["end"] + 1.5, i, lab, va="center", ha="left", fontsize=5.4, color="black")

# regiao critica 13q32.3-q34 e ZIC2
ax.axvspan(99.4, 115.1, color=CP["peach"], alpha=0.16, zorder=1, lw=0)
ax.axvline(99.98, color=CP["teal"], lw=0.7, ls=(0, (3, 2)), zorder=2)
ax.text(99.98, len(cnv) - 0.25, " ZIC2\n 13q32.3", color=CP["teal"], fontsize=5.8,
        va="top", ha="left")
ax.text(107, -0.95, "13q32.3–q34\n(região crítica)", color=CP["peach"], fontsize=5.8,
        ha="center", va="bottom", fontweight="bold")

ax.set_yticks(list(y))
ax.set_yticklabels([f'{r["band"]}  ({r["asm"]})' for _, r in cnv.iterrows()], fontsize=6.5)
ax.set_xlim(0, 150)
ax.set_ylim(-1.2, len(cnv) - 0.1)
ax.set_xticks(range(0, 121, 20))
ax.set_xlabel("Posição no cromossomo 13 (Mb)")
ax.set_ylabel(None)
ax.set_title("Duplicações/CNVs que envolvem o cromossomo 13", pad=8)
ax.text(0, 1.015, f"n = {len(cnv)} CNVs em 13q (5 patogênicos, 1 VUS); 4 atingem 13q34; barras = extensão genômica",
        transform=ax.transAxes, fontsize=6.5, color="#5A5A5A", va="bottom")
ax.text(-0.16, 1.075, "B", transform=ax.transAxes, fontsize=10, fontweight="bold",
        va="top", ha="left")
ax.spines[["top", "right"]].set_visible(False)
ax.tick_params(axis="y", length=0)
leg = [Line2D([0], [0], color=CP["red"], lw=2.2, label="Patogênico"),
       Line2D([0], [0], color=CP["blue"], lw=2.2, label="VUS")]
ax.legend(handles=leg, loc="lower left", bbox_to_anchor=(0.01, 0.02), ncol=2,
          handlelength=1.0, handletextpad=0.4)
fig.subplots_adjust(left=0.22, right=0.97, top=0.80, bottom=0.15)
fig.savefig(os.path.join(OUT, "figF_clinvar_chr13_cellpress.png"), dpi=600)
plt.close(fig)

print("OK ->", OUT)
print(cnv[["acc", "asm", "start", "end", "cls", "genes"]].to_string(index=False))
