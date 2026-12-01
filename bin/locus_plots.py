#!/usr/bin/env python3
"""
locus_plots.py - genome-browser-style figures of chosen loci (used by the LOCUS_PLOTS step).

For each region, top to bottom:
  * one coverage track per mark and cell type (RPGC bigWigs), the cell type's control (IgG) as a grey line;
    one y-scale per mark, shared across cell types, so heights are comparable; MACS2 peaks as bars under each track
  * gene models from the annotation (GTF: exons collapsed per gene; BED12: per transcript), arrow = strand
  * optional RNA-seq panel (--rna): expression of each gene in the region per cell type, bar = mean, dots = replicates
Writes <label>.pdf and <label>.png per region.

Regions file, one per line ('#' = comment), optional label after a TAB:
  chr7:27090000-27250000      coordinates
  TFAP2A                      a gene (GTF gene_name or gene_id, or BED name), +/- --flank around the gene
  regex:^HOXA[0-9]+$          span of all genes whose name matches, +/- --flank (e.g. a whole cluster)

Manifest (--manifest): tab-separated sample, cell_type, mark, is_control (true/false); files <sample>.bw and,
for marks, <sample>.macs2.bed in the working directory.

RNA table (--rna, optional): tab-separated, first column gene ID or name (a 'gene_name' column is also used if
present), other columns '<cell_type>_<replicate>' with normalised expression (e.g. CPM). --rna-log2 if the
values are log2(CPM).
"""
import argparse, os, re, sys, math
from collections import defaultdict
import numpy as np
import pyBigWig
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ap = argparse.ArgumentParser()
ap.add_argument("--manifest", required=True)
ap.add_argument("--annotation", required=True, help="GTF or BED(12), may be gzipped")
ap.add_argument("--regions", required=True)
ap.add_argument("--rna", default=None)
ap.add_argument("--rna-log2", action="store_true")
ap.add_argument("--flank", type=int, default=20000)
ap.add_argument("--bins", type=int, default=800)
ap.add_argument("--out", default=".")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7})
PALETTE = ["#1b9e77", "#7570b3", "#e7298a", "#d95f02", "#66a61e", "#e6ab02", "#a6761d", "#1f78b4"]

# ---------------- samples ----------------
samples = [l.rstrip("\n").split("\t") for l in open(a.manifest) if l.strip()]
CELLS = sorted({s[1] for s in samples})
MARKS = sorted({s[2] for s in samples if s[3].lower() != "true"})
COL = {c: PALETTE[i % len(PALETTE)] for i, c in enumerate(CELLS)}
track, control, peakfile = {}, {}, {}
for sid, cell, mark, ctrl in samples:
    if not os.path.exists(sid + ".bw"): print("WARNING: missing", sid + ".bw", file=sys.stderr); continue
    if ctrl.lower() == "true": control[cell] = pyBigWig.open(sid + ".bw")
    else:
        track[(cell, mark)] = pyBigWig.open(sid + ".bw")
        if os.path.exists(sid + ".macs2.bed"): peakfile[(cell, mark)] = sid + ".macs2.bed"

def load_bed(path):
    d = defaultdict(list)
    for l in open(path):
        f = l.split("\t")
        if len(f) >= 3 and not l.startswith(("#", "track")): d[f[0]].append((int(f[1]), int(f[2])))
    return d
peaks = {k: load_bed(p) for k, p in peakfile.items()}

# ---------------- annotation: genes with exons ----------------
import gzip
opener = gzip.open if a.annotation.endswith(".gz") else open
genes, exons = {}, defaultdict(list)
att = lambda s, k: (re.search(k + r' "([^"]+)"', s) or [None, None])[1]
with opener(a.annotation, "rt") as fh:
    for line in fh:
        if line.startswith(("#", "track", "browser")): continue
        f = line.rstrip("\n").split("\t")
        if len(f) >= 9 and "gene_id" in f[8]:                       # GTF
            if f[2] not in ("gene", "exon"): continue
            bt = att(f[8], "gene_biotype") or att(f[8], "gene_type") or "protein_coding"
            if bt not in ("protein_coding", "lncRNA", "lincRNA"): continue
            gid = att(f[8], "gene_id").split(".")[0]
            if f[2] == "gene":
                genes[gid] = dict(id=gid, name=att(f[8], "gene_name") or gid, chrom=f[0], start=int(f[3]) - 1,
                                  end=int(f[4]), strand=f[6], biotype=bt)
            else:
                exons[gid].append((int(f[3]) - 1, int(f[4])))
        elif len(f) >= 3:                                             # BED / BED12 (one entry per transcript)
            nm = f[3] if len(f) >= 4 else "{}:{}".format(f[0], f[1]); key = "{}@{}:{}".format(nm, f[0], f[1])
            s0, e0 = int(f[1]), int(f[2])
            genes[key] = dict(id=nm, name=nm, chrom=f[0], start=s0, end=e0, strand=f[5] if len(f) >= 6 else "+", biotype="protein_coding")
            if len(f) >= 12:
                for bs, bl in zip(f[11].strip(",").split(","), f[10].strip(",").split(",")):
                    exons[key].append((s0 + int(bs), s0 + int(bs) + int(bl)))
            else:
                exons[key].append((s0, e0))
for k, g in genes.items():
    if not exons[k]: exons[k] = [(g["start"], g["end"])]
by_name = defaultdict(list)
for k, g in genes.items(): by_name[g["name"]].append(k); by_name[g["id"]].append(k)

def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out

def parse_region(spec):
    m = re.match(r"^([\w.]+):([\d,]+)-([\d,]+)$", spec)
    if m: return m.group(1), int(m.group(2).replace(",", "")), int(m.group(3).replace(",", ""))
    if spec.startswith("regex:"):
        rx = re.compile(spec[6:]); hits = [g for g in genes.values() if rx.search(g["name"])]
    else:
        hits = [genes[k] for k in set(by_name.get(spec, []))]
    if not hits: return None
    chroms = [h["chrom"] for h in hits]; chrom = max(set(chroms), key=chroms.count)
    hits = [h for h in hits if h["chrom"] == chrom]
    return chrom, max(0, min(h["start"] for h in hits) - a.flank), max(h["end"] for h in hits) + a.flank

regions = []
for line in open(a.regions):
    line = line.strip()
    if not line or line.startswith("#"): continue
    parts = line.split("\t"); spec = parts[0]
    label = parts[1] if len(parts) > 1 else re.sub(r"[^\w.-]+", "_", spec.replace("regex:", ""))
    r = parse_region(spec)
    if r is None: print("WARNING: region not found:", spec, file=sys.stderr); continue
    regions.append((label, r))

# ---------------- RNA (optional) ----------------
rna, rna_cols = {}, {}
if a.rna:
    with open(a.rna) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        name_col = hdr.index("gene_name") if "gene_name" in hdr else None
        rna_cols = {c: [i for i, h in enumerate(hdr) if re.match("^" + re.escape(c) + r"_[^_]+$", h)] for c in CELLS}
        rna_cols = {c: v for c, v in rna_cols.items() if v}
        for l in fh:
            f = l.rstrip("\n").split("\t")
            rna[f[0].split(".")[0]] = f
            if name_col is not None: rna.setdefault(f[name_col], f)
    if not rna_cols: print("WARNING: no RNA columns named <cell_type>_<replicate> for", CELLS, file=sys.stderr)

def stats(b, chrom, s, e):
    if b is None or chrom not in b.chroms(): return np.zeros(a.bins)
    e = min(e, b.chroms()[chrom]); v = b.stats(chrom, s, e, type="mean", nBins=a.bins)
    return np.array([0 if x is None else x for x in v], dtype=float)

# ---------------- plot ----------------
for label, (chrom, s, e) in regions:
    xc = (np.linspace(s, e, a.bins + 1)[:-1] + np.linspace(s, e, a.bins + 1)[1:]) / 2
    sig = {k: stats(b, chrom, s, e) for k, b in track.items()}
    ctl = {c: stats(b, chrom, s, e) for c, b in control.items()}
    ymax = {mk: max([1e-9] + [np.percentile(sig[(c, mk)], 99.8) for c in CELLS if (c, mk) in sig]) * 1.1 for mk in MARKS}
    gin = sorted([(k, g) for k, g in genes.items() if g["chrom"] == chrom and g["end"] > s and g["start"] < e], key=lambda x: x[1]["start"])
    seen, expr_genes = set(), []
    for k, g in gin:                                              # genes with RNA data, one entry per gene name
        key = g["id"] if g["id"] in rna else (g["name"] if g["name"] in rna else None)
        if key and g["name"] not in seen and rna_cols: seen.add(g["name"]); expr_genes.append((g["name"], key))
    rows = []
    for k, g in gin:
        lab_end = g["end"] + (e - s) * 0.012 * len(g["name"])
        for r in rows:
            if r[-1][1] < g["start"]: r.append((k, lab_end)); break
        else: rows.append([(k, lab_end)])
    n_rows = max(1, len(rows)); tracks = [(mk, c) for mk in MARKS for c in CELLS if (c, mk) in sig]
    hr = [1.0] * len(tracks) + [0.35 * n_rows + 0.3, 0.25] + ([2.2] if a.rna else [])
    fig = plt.figure(figsize=(9, 0.62 * sum(hr) + 0.8))
    gs = fig.add_gridspec(len(hr), 1, height_ratios=hr, hspace=0.12)
    for i, (mk, c) in enumerate(tracks):
        ax = fig.add_subplot(gs[i])
        ax.fill_between(xc, sig[(c, mk)], color=COL[c], linewidth=0, step="mid")
        if c in ctl: ax.plot(xc, ctl[c], color="0.45", linewidth=0.5, drawstyle="steps-mid")
        for ps, pe in peaks.get((c, mk), {}).get(chrom, []):
            if pe > s and ps < e:
                ax.add_patch(Rectangle((max(ps, s), -0.09 * ymax[mk]), min(pe, e) - max(ps, s), 0.06 * ymax[mk], color="0.15", linewidth=0, clip_on=False))
        ax.set_xlim(s, e); ax.set_ylim(-0.1 * ymax[mk], ymax[mk])
        ax.set_yticks([0, round(ymax[mk] / 1.1, 1)]); ax.tick_params(axis="y", labelsize=6, length=2); ax.set_xticks([])
        for n, sp in ax.spines.items():
            if n in ("top", "right", "bottom"): sp.set_visible(False)
        ax.text(-0.01, 0.5, "{}\n{}".format(c, mk), transform=ax.transAxes, ha="right", va="center", fontsize=6.5, color=COL[c])
        if i == 0: ax.set_title("{}   {}:{:,}-{:,}  ({:.0f} kb)".format(label, chrom, s, e, (e - s) / 1000), loc="left", fontsize=9)
    ax = fig.add_subplot(gs[len(tracks)])
    for ri, r in enumerate(rows):
        for k, _ in r:
            g = genes[k]; colr = "0.1" if g["biotype"] == "protein_coding" else "0.55"
            gs_, ge_ = max(g["start"], s), min(g["end"], e)
            ax.plot([gs_, ge_], [-ri, -ri], color=colr, linewidth=0.6)
            for es, ee in merge(exons[k]):
                if ee > s and es < e: ax.add_patch(Rectangle((max(es, s), -ri - 0.25), min(ee, e) - max(es, s), 0.5, color=colr, linewidth=0))
            tss = g["start"] if g["strand"] == "+" else g["end"]
            if s <= tss <= e:
                d = (e - s) * 0.012 * (1 if g["strand"] == "+" else -1)
                ax.annotate("", xy=(tss + d, -ri + 0.45), xytext=(tss, -ri + 0.45), arrowprops=dict(arrowstyle="-|>", lw=0.6, color=colr, mutation_scale=5))
            ax.text(ge_ + (e - s) * 0.003, -ri, g["name"], fontsize=5.5, va="center", color=colr, style="italic", clip_on=True)
    ax.set_xlim(s, e); ax.set_ylim(-n_rows + 0.4, 0.9); ax.axis("off")
    ax = fig.add_subplot(gs[len(tracks) + 1])
    span = 10 ** int(math.log10(max(10, (e - s) / 4)))
    ax.plot([e - span, e], [0.5, 0.5], color="k", lw=1); ax.text(e - span / 2, 0.9, "{:g} kb".format(span / 1000), ha="center", fontsize=6)
    ax.set_xlim(s, e); ax.set_ylim(0, 1.2); ax.axis("off")
    if a.rna:
        ax = fig.add_subplot(gs[len(tracks) + 2]); cells_rna = [c for c in CELLS if c in rna_cols]
        if expr_genes and cells_rna:
            w = 0.8 / len(cells_rna)
            for ci, c in enumerate(cells_rna):
                for gi, (gname, key) in enumerate(expr_genes):
                    v = np.array([float(rna[key][i]) for i in rna_cols[c]]); v = 2 ** v if a.rna_log2 else v
                    xp = gi - 0.4 + w * (ci + 0.5)
                    ax.bar(xp, v.mean(), width=w * 0.9, color=COL[c], alpha=0.75, label=c if gi == 0 else None)
                    ax.scatter(np.full(len(v), xp), v, s=3, color="k", zorder=3, linewidths=0)
            ax.set_xticks(range(len(expr_genes))); ax.set_xticklabels([g for g, _ in expr_genes], rotation=60, ha="right", fontsize=6, style="italic")
            ax.set_yscale("symlog", linthresh=1); ax.set_ylabel("RNA expression\n(bar = mean, dots = replicates)", fontsize=6)
            ax.legend(fontsize=6, frameon=False, ncol=len(cells_rna), loc="upper left", bbox_to_anchor=(0, 1.18))
            ax.set_xlim(-0.6, len(expr_genes) - 0.4); ax.tick_params(axis="y", labelsize=6)
            for n in ("top", "right"): ax.spines[n].set_visible(False)
        else:
            ax.text(0.5, 0.5, "no gene with RNA data in this region", ha="center", va="center", fontsize=7); ax.axis("off")
    fig.text(0.01, 0.005, "Coverage: RPGC-normalised bigWigs (one y-scale per mark); grey line = control; black bars = MACS2 peaks (blacklist removed).",
             fontsize=5.5, color="0.3")
    fn = re.sub(r"[^\w.-]+", "_", label)
    fig.savefig(os.path.join(a.out, fn + ".pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(a.out, fn + ".png"), dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("plotted", label, "{}:{}-{}".format(chrom, s, e), "genes:", len(gin), "with RNA:", len(expr_genes))
