from gallery import *
import os

# Affinity proteomics pipeline, in the look of the W3/W6 pipelines: two inputs (Olink, SomaScan) meet in one
# log2 protein × sample matrix → ① QC | ② statistical test → result. No spectra, no FDR, no protein inference.
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "assets", "img", "w6") + "/"
MONO = "DejaVu Sans Mono"; BG = "#F8F9FA"; ARROW = "#9AA1AB"

def row_h(det):
    nl = det.count("\n") + 1 if det else 0
    return 0.44 + 0.21 * nl

def steps_h(items):
    return sum(row_h(d) for _, d, *_ in items)

def panel(ax, x, ytop, w, h, title, sub):
    ax.add_patch(mp.FancyBboxPatch((x, ytop - h), w, h, boxstyle="round,pad=0,rounding_size=0.12",
                                   fc=BG, ec=LINE, lw=0.9, zorder=0))
    ax.text(x + 0.22, ytop - 0.30, title, ha="left", va="center", fontsize=12.5, fontweight="bold", color=TEXT)
    ax.text(x + 0.22, ytop - 0.56, sub, ha="left", va="center", fontsize=9.3, color=TEXT2)
    return ytop - 0.98

def steps(ax, x, y, w, items, n0=1):
    cx = x + 0.42; ys = []
    for k, (name, det, badge) in enumerate(items):
        ys.append(y)
        ax.scatter([cx], [y - 0.06], s=430, color=tint(0.16), zorder=3, linewidths=0)
        ax.text(cx, y - 0.06, str(n0 + k), ha="center", va="center", fontsize=10, fontweight="bold",
                color=CRIMSON, zorder=4)
        ax.text(cx + 0.32, y + 0.04, name, ha="left", va="center", fontsize=11, fontweight="semibold", color=TEXT)
        if det:
            ax.text(cx + 0.32, y - 0.09, det, ha="left", va="top", fontsize=9.2, color=TEXT2, linespacing=1.35)
        if badge:
            ax.text(x + w - 0.2, y + 0.04, badge, ha="right", va="center", fontsize=8.8, color=TEXT, family=MONO,
                    zorder=4, bbox=dict(boxstyle="round,pad=0.32,rounding_size=0.7", fc="white", ec=LINE, lw=0.9))
        y -= row_h(det)
    if len(ys) > 1:
        ax.plot([cx, cx], [ys[0] - 0.06, ys[-1] - 0.06], color=LINE, lw=1.1, ls=(0, (2, 2.5)), zorder=1)

def checks(ax, x, y, items):
    for name, det in items:
        ax.scatter([x + 0.42], [y + 0.04], marker="s", s=44, color=tint(0.55), zorder=3, linewidths=0)
        ax.text(x + 0.62, y + 0.04, name, ha="left", va="center", fontsize=10.8, fontweight="semibold", color=TEXT)
        if det:
            ax.text(x + 0.62, y - 0.09, det, ha="left", va="top", fontsize=9.2, color=TEXT2, linespacing=1.35)
        y -= row_h(det)

def arrow(ax, p, q):
    ax.annotate("", q, p, arrowprops=dict(arrowstyle="-|>", color=ARROW, lw=1.3, mutation_scale=13,
                                          shrinkA=0, shrinkB=0), zorder=2)

olink = [("Read-out", "DNA tags read by qPCR (Ct)\nor by sequencing (counts)", "Ct/counts"),
         ("Per-sample controls", "an extension control corrects each\nsample's own amplification", None),
         ("Between plates", "an inter-plate control lines the\nplates up", None),
         ("Log₂ scale", "NPX: +1 NPX ≈ twice as much", "NPX")]
soma = [("Read-out", "fluorescence of each aptamer\non an array", "RFU"),
        ("Hybridisation controls", "spiked-in controls correct each\nsample's array signal", None),
        ("Within and between plates", "median signal per plate; calibrator\nsamples line the plates up", None),
        ("Reference normalisation", "ANML to a reference population,\nthen log₂", "log₂ RFU")]
qc = [("Control flags", "Olink: incubation / detection controls\nSomaScan: scale factors out of range"),
      ("Below LOD", "share of samples under each assay's\nlimit of detection"),
      ("Plate effect", "medians and PCA by plate"),
      ("Bridge samples", "the same samples run in two batches\nshould agree")]
test = [("Differential abundance", "log₂ value ~ group (+ plate)\nlinear model · limma", "table"),
        ("Multiple testing", "BH FDR over the panel\n(~3,000–11,000 proteins)", None)]

W = 11.5; gap = 0.34; w2 = (W - gap) / 2
p1 = max(steps_h(olink), steps_h(soma)) + 1.02
p2 = max(steps_h(qc), steps_h(test)) + 1.02
mh = 0.62
H = 1.05 + 0.05 + p1 + 0.25 + mh + 0.3 + p2 + 0.25 + 0.78 + 0.08
fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([0, 0, 1, (H - 1.05) / H]); ax.set_xlim(0, W); ax.set_ylim(0, H - 1.05); ax.axis("off")
top = H - 1.1
xs = [0, w2 + gap]
steps(ax, xs[0], panel(ax, xs[0], top, w2, p1, "Pre-processing · Olink (PEA)", "antibody pairs → DNA tags → NPX"),
      w2, olink)
steps(ax, xs[1], panel(ax, xs[1], top, w2, p1, "Pre-processing · SomaScan", "aptamers → fluorescence → RFU"),
      w2, soma)
yb = top - p1; ym = yb - 0.25
for x in xs:
    ax.plot([x + w2 / 2, x + w2 / 2, W / 2], [yb, yb - 0.12, yb - 0.12], color=ARROW, lw=1.1)
arrow(ax, (W / 2, yb - 0.12), (W / 2, ym))
ax.add_patch(mp.FancyBboxPatch((W / 2 - 3.2, ym - mh), 6.4, mh, boxstyle="round,pad=0,rounding_size=0.08",
                               fc=tint(0.12), ec=tint(0.45), lw=1, zorder=2))
ax.text(W / 2, ym - mh / 2, "Protein × sample matrix  (log₂ scale)", ha="center", va="center", fontsize=12,
        fontweight="bold", color=CRIMSON, zorder=3)
t2 = ym - mh - 0.3
arrow(ax, (W / 2, ym - mh), (W / 2, t2 + 0.02))
checks(ax, xs[0], panel(ax, xs[0], t2, w2, p2, "① QC", "did the controls and plates behave?"), qc)
steps(ax, xs[1], panel(ax, xs[1], t2, w2, p2, "② Statistical test", "which proteins differ between groups?"),
      w2, test, n0=5)
arrow(ax, (xs[0] + w2 + 0.03, t2 - 0.30), (xs[1] - 0.03, t2 - 0.30))
yb2 = t2 - p2
ax.plot([xs[1] + w2 / 2, xs[1] + w2 / 2, W / 2], [yb2, yb2 - 0.12, yb2 - 0.12], color=ARROW, lw=1.1)
arrow(ax, (W / 2, yb2 - 0.12), (W / 2, yb2 - 0.25))
y = yb2 - 0.25; bw = 6.8
ax.add_patch(mp.FancyBboxPatch((W / 2 - bw / 2, y - 0.78), bw, 0.78, boxstyle="round,pad=0,rounding_size=0.06",
                               fc=CRIMSON, ec="none", zorder=2))
ax.text(W / 2, y - 0.28, "Proteins that differ — measured as binding, on a relative scale", ha="center",
        va="center", color="white", fontsize=12, fontweight="bold", zorder=3)
ax.text(W / 2, y - 0.57, "→ pQTLs · enrichment against the panel · biomarkers", ha="center", va="center",
        color=tint(0.18), fontsize=9.5, zorder=3)
header(ax, "Pipeline · affinity proteomics", "Affinity: two platforms, one log₂ matrix — no spectra, no inference")
fig.savefig(OUT + "affinity_pipeline.png"); print("ok p9 affinity pipeline")
