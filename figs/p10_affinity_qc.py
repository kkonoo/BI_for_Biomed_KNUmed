from gallery import *
import os
rng = np.random.default_rng(10)
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "assets", "img", "w6") + "/"

# Affinity pre-processing, three ideas (simulated / illustrative):
# (a) plates shift as a whole; normalising between plates lines them up;
# (b) a low-abundance protein: many samples fall below the assay's limit of detection (LOD);
# (c) NPX is relative: each assay has its own scale, so compare a protein between groups, not proteins with each other.
fig, axes = plt.subplots(1, 3, figsize=(10.6, 4.1), gridspec_kw={"wspace": 0.34, "width_ratios": [1.25, 1, 0.9]})
DARK = "#5E6670"; GREYF = "#B8BEC7"

def style(a, title, sub):
    for sp in ("left", "bottom"): a.spines[sp].set_color(LINE)
    a.tick_params(colors=TEXT2, labelsize=8.3)
    a.set_title(title, loc="left", fontsize=12.3, fontweight="semibold", color=TEXT, pad=22)
    a.text(0, 1.03, sub, transform=a.transAxes, fontsize=9, color=TEXT2)

# (a) plate effect
a = axes[0]
off = np.array([0.0, 0.7, -0.5, 0.35])
D = [6 + o + rng.normal(0, 0.55, 22) for o in off]
Dn = [d - np.median(d) + np.median(np.concatenate(D)) for d in D]
for M, x0, col in ((D, 0, GREYF), (Dn, 5, DARK)):
    bp = a.boxplot(M, positions=np.arange(4) + x0, widths=0.6, patch_artist=True, showfliers=False,
                   medianprops=dict(color=CRIMSON, lw=1.6), whiskerprops=dict(color=LINE), capprops=dict(color=LINE),
                   boxprops=dict(lw=0))
    for p in bp["boxes"]: p.set_facecolor(col)
a.set_xticks(list(range(4)) + list(range(5, 9)))
a.set_xticklabels(["P1", "P2", "P3", "P4"] * 2, fontsize=8.3, color=TEXT2)
a.text(1.5, 3.55, "before", ha="center", fontsize=9.3, color=TEXT)
a.text(6.5, 3.55, "after", ha="center", fontsize=9.3, color=TEXT)
a.set_ylim(3.3, 8.6); a.set_ylabel("NPX of one protein", color=TEXT2, fontsize=9)
style(a, "(a) Plate effect", "4 plates × 22 samples; red line = median")

# (b) below LOD
b = axes[1]
lod = 1.5
v = np.sort(rng.normal(1.9, 0.75, 80))
below = v < lod
b.axhspan(-0.5, lod, color=FAINT, zorder=0)
b.axhline(lod, color=TEXT2, lw=0.9, ls=(0, (3, 2)))
b.scatter(np.arange(80)[~below], v[~below], s=14, color=DARK, lw=0, zorder=3)
b.scatter(np.arange(80)[below], v[below], s=14, facecolor="white", edgecolor=CRIMSON, lw=0.9, zorder=3)
b.text(79, lod + 0.08, "LOD", fontsize=8.4, color=TEXT2, ha="right", va="bottom")
b.text(2, 4.0, f"{below.mean() * 100:.0f}% below LOD (open circles):\nstill a number, but mostly\nbackground noise",
       fontsize=8.3, color=CRIMSON, va="top")
b.set_xticks([]); b.set_xlabel("samples, sorted", color=TEXT2, fontsize=9)
b.set_ylim(-0.5, 4.2); b.set_ylabel("NPX", color=TEXT2, fontsize=9)
style(b, "(b) Below the detection limit", "a low-abundance protein, 80 samples")

# (c) NPX is relative
c = axes[2]
for k, (name, mu) in enumerate((("protein X", 3.0), ("protein Y", 9.0))):
    y = mu + rng.normal(0, 0.5, 30)
    c.scatter(k + rng.uniform(-0.15, 0.15, 30), y, s=12, color=[GREYF, DARK][k], lw=0)
    c.text(k, mu + 1.6, f"~{mu:.0f}", ha="center", fontsize=9, color=TEXT, fontweight="bold")
c.set_xticks([0, 1]); c.set_xticklabels(["protein X", "protein Y"], fontsize=9, color=TEXT)
c.set_xlim(-0.6, 1.6); c.set_ylim(0, 15); c.set_ylabel("NPX", color=TEXT2, fontsize=9)
c.text(0.5, 0.98, "9 − 3 = 6 NPX ≠ 64× more protein:\neach assay has its own scale", transform=c.transAxes,
       ha="center", va="top", fontsize=8.3, color=CRIMSON)
style(c, "(c) A relative unit", "compare groups, not proteins")

header(a, "Proteomics · affinity pre-processing", "Line up the plates, flag what is below the limit, compare within a protein",
       dy=40, x1=3.3)
fig.savefig(OUT + "affinity_qc.png"); print("ok p10 affinity qc", round(below.mean(), 2))
