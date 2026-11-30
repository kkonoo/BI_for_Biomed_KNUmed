from gallery import *
import os
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "assets", "img", "w6") + "/"

# How the three quantification methods tell samples apart (illustrative):
# LFQ — no label, one run per sample, compare MS1 peak areas of the same peptide across runs;
# TMT — each sample gets a tag of the same total mass, so all samples sit in one MS1 peak; MS2 breaks off the
#       tags and each sample gives its own reporter ion;
# SILAC — cells grown with light or heavy Lys/Arg; the same peptide appears as a light/heavy pair in MS1.
# The peptide is LVNEVTEFAK (2+, m/z 575.31), as in ms1_scan.png and ms2_ladder.png; heavy Lys = +8.014 Da.
fig = plt.figure(figsize=(10.6, 6.4))
gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.05], hspace=0.62, wspace=0.3, top=0.74, bottom=0.09)
DARK = "#5E6670"; GREYF = "#B8BEC7"; MID = tint(0.5)

def schematic(ax):
    ax.set_xlim(0, 10); ax.set_ylim(0, 4); ax.axis("off")

def tube(ax, x, y, col, lab, w=1.1, h=0.7):
    ax.add_patch(mp.FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.18",
                                   fc=col, ec="none", zorder=3))
    ax.text(x, y, lab, ha="center", va="center", fontsize=8.2, color="white", fontweight="bold", zorder=4)

def box(ax, x, y, lab, w=3.6, h=0.7):
    ax.add_patch(mp.FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.1",
                                   fc=FAINT, ec=LINE, lw=0.9, zorder=3))
    ax.text(x, y, lab, ha="center", va="center", fontsize=8.6, color=TEXT, zorder=4)

def arr(ax, p, q):
    ax.annotate("", q, p, arrowprops=dict(arrowstyle="-|>", color="#9AA1AB", lw=1.1, mutation_scale=10,
                                          shrinkA=0, shrinkB=0), zorder=2)

def plot_style(a, xlabel):
    for sp in ("left", "bottom"): a.spines[sp].set_color(LINE)
    a.tick_params(colors=TEXT2, labelsize=8); a.set_yticks([])
    a.set_xlabel(xlabel, color=TEXT2, fontsize=8.6)

def title(ax, t, sub):
    ax.text(0, 5.0, t, fontsize=12.3, fontweight="semibold", color=TEXT, ha="left", va="bottom")
    ax.text(0, 4.45, sub, fontsize=9, color=TEXT2, ha="left", va="bottom")

# ---------------- (a) LFQ ----------------
s = fig.add_subplot(gs[0, 0]); schematic(s)
title(s, "(a) LFQ — label-free", "no label; one LC–MS run per sample")
for y, col, lab, run in ((2.9, GREYF, "sample A", "run 1"), (1.2, CRIMSON, "sample B", "run 2")):
    tube(s, 1.5, y, col, lab, w=3.0)
    arr(s, (3.1, y), (5.0, y))
    box(s, 6.9, y, "LC–MS " + run)
b = fig.add_subplot(gs[1, 0])
t = np.linspace(41, 43.4, 400)
for mu, h, col, lab in ((41.95, 0.55, GREYF, "run 1"), (42.25, 1.0, CRIMSON, "run 2")):
    y = h * np.exp(-0.5 * ((t - mu) / 0.13) ** 2)
    b.fill_between(t, 0, y, color=col, alpha=0.35, lw=0); b.plot(t, y, color=col, lw=1.3)
b.text(41.75, 0.62, "run 1", fontsize=8.4, color=DARK, ha="right")
b.text(42.45, 0.95, "run 2", fontsize=8.4, color=CRIMSON, ha="left")
b.text(0.02, 1.02, "compare the MS1 peak areas\nof the same peptide", transform=b.transAxes, fontsize=8.6,
       color=TEXT, va="bottom")
b.text(42.55, 0.35, "runs drift a little\n(retention time,\nsensitivity)", fontsize=8, color=TEXT2, ha="left")
b.set_xlim(41, 43.4); b.set_ylim(0, 1.15); plot_style(b, "retention time (min)")

# ---------------- (b) TMT ----------------
s = fig.add_subplot(gs[0, 1]); schematic(s)
title(s, "(b) TMT — same-mass tags", "each sample gets its own tag; then all are mixed")
cols = [GREYF, DARK, CRIMSON]
for k, (y, lab, rep) in enumerate(((3.3, "A", "126"), (2.05, "B", "127"), (0.8, "C", "128"))):
    tube(s, 0.75, y, cols[k], lab, w=0.9)
    s.add_patch(mp.Rectangle((1.3, y - 0.22), 2.1, 0.44, fc="white", ec=cols[k], lw=1.2, zorder=3))
    s.text(2.35, y, "tag " + rep, ha="center", va="center", fontsize=7.6, color=TEXT, zorder=4)
    arr(s, (3.5, y), (5.4, 2.05 + (y - 2.05) * 0.25))
box(s, 7.75, 2.05, "mixed → one run", w=4.5)
s.text(5.6, 0.55, "same total mass → the three\nsamples sit in one MS1 peak", fontsize=8, color=TEXT2,
       ha="left", va="center")
b = fig.add_subplot(gs[1, 1])
for mz, h, col in ((126.13, 0.5, GREYF), (127.12, 1.0, DARK), (128.13, 2.0, CRIMSON)):
    b.plot([mz, mz], [0, h], color=col, lw=4, solid_capstyle="butt")
    b.text(mz, h + 0.08, f"{h:g}", ha="center", va="bottom", fontsize=8.4, color=TEXT)
b.text(0.02, 1.02, "MS2 breaks the tags off: one reporter ion\nper sample, height = its amount",
       transform=b.transAxes, fontsize=8.6, color=TEXT, va="bottom")
b.set_xticks([126, 127, 128]); b.set_xticklabels(["126\n(A)", "127\n(B)", "128\n(C)"])
b.set_xlim(125.4, 128.8); b.set_ylim(0, 2.5); plot_style(b, "reporter ion m/z (MS2)")

# ---------------- (c) SILAC ----------------
s = fig.add_subplot(gs[0, 2]); schematic(s)
title(s, "(c) SILAC — heavy amino acids", "cells are grown in different media, then mixed")
for y, col, lab in ((2.9, GREYF, "light K/R"), (1.2, CRIMSON, "heavy K/R")):
    s.add_patch(mp.Ellipse((1.45, y), 2.4, 0.78, fc="white", ec=col, lw=1.6, zorder=3))
    for dx in (-0.55, 0, 0.55):
        s.add_patch(mp.Circle((1.45 + dx, y), 0.13, fc=col, ec="none", zorder=4))
    s.text(1.45, y - 0.62, lab, ha="center", va="center", fontsize=8.4, color=TEXT)
    arr(s, (2.75, y), (5.4, 2.05 + (y - 2.05) * 0.25))
box(s, 7.75, 2.05, "mixed → one run", w=4.5)
s.text(4.3, 0.4, "heavy K/R carries ¹³C and ¹⁵N:\nsame chemistry, more mass", fontsize=8, color=TEXT2,
       ha="left", va="center")
b = fig.add_subplot(gs[1, 2])
for mz, h, col, lab in ((575.31, 1.0, GREYF, "light"), (579.32, 0.5, CRIMSON, "heavy")):
    b.plot([mz, mz], [0, h], color=col, lw=4, solid_capstyle="butt")
    b.text(mz, h + 0.06, lab, ha="center", va="bottom", fontsize=8.4, color=DARK if lab == "light" else CRIMSON)
b.annotate("", (579.32, 0.78), (575.31, 0.78), arrowprops=dict(arrowstyle="<->", color=TEXT2, lw=0.9,
                                                                shrinkA=2, shrinkB=2))
b.text(577.3, 0.83, "+8 Da (heavy K)\n= +4 m/z at 2+", ha="center", va="bottom", fontsize=8, color=TEXT2)
b.text(0.02, 1.02, "the same peptide appears as a pair in MS1:\nheight ratio = amount ratio",
       transform=b.transAxes, fontsize=8.6, color=TEXT, va="bottom")
b.set_xlim(572.5, 582); b.set_ylim(0, 1.3); plot_style(b, "m/z (MS1)")

top = fig.add_axes([0.125, 0.885, 0.775, 0.001]); top.axis("off")
header(top, "Proteomics · quantification", "How each method tells the samples apart", dy=6, x1=1.0)
fig.savefig(OUT + "quant_methods.png"); print("ok p8 quant methods")
