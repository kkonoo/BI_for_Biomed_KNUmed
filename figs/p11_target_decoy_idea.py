from gallery import *
import os
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "assets", "img", "w6") + "/"

# The target–decoy idea (illustrative): (a) reverse every real sequence to make a decoy database of the same size
# and composition; (b) search every spectrum against both — a wrong match is as likely to land on a decoy as on a
# target; (c) sort the hits by score and count the decoys above the cut-off: that number estimates the wrong
# target hits above it. LVNEVTEFAK is the peptide used in ms1_scan.png and ms2_ladder.png.
fig = plt.figure(figsize=(11.2, 4.5))
gs = fig.add_gridspec(1, 3, wspace=0.16, top=0.665, bottom=0.03, left=0.02, right=0.99)
DARK = "#5E6670"; GREYF = "#B8BEC7"

def schematic(ax):
    ax.set_xlim(0, 10); ax.set_ylim(0, 5.6); ax.axis("off")

def title(ax, t, sub):
    ax.text(0, 6.35, t, fontsize=12.3, fontweight="semibold", color=TEXT, ha="left", va="bottom")
    ax.text(0, 5.85, sub, fontsize=9, color=TEXT2, ha="left", va="bottom")

# ---------------- (a) build the decoy ----------------
a = fig.add_subplot(gs[0, 0]); schematic(a)
title(a, "(a) Make a fake database", "reverse every real sequence")
for seq, y, fc, col, lab in (("LVNEVTEFAK", 4.3, FAINT, TEXT, "target (real peptide)"),
                             ("AFETVENVLK", 2.15, tint(0.14), CRIMSON, "decoy (reversed)")):
    a.text(0.3, y + 0.62, lab, fontsize=9.2, color=col, fontweight="semibold", va="bottom")
    for i, aa in enumerate(seq):
        x = 0.3 + i * 0.92
        a.add_patch(mp.FancyBboxPatch((x, y - 0.36), 0.8, 0.72, boxstyle="round,pad=0,rounding_size=0.1",
                                      fc=fc, ec=LINE if fc == FAINT else tint(0.4), lw=0.8))
        a.text(x + 0.4, y, aa, ha="center", va="center", fontsize=11, color=col, fontweight="bold",
               family="DejaVu Sans Mono")
a.annotate("", (4.9, 3.05), (4.9, 3.85), arrowprops=dict(arrowstyle="-|>", color="#9AA1AB", lw=1.2,
                                                         mutation_scale=11))
a.text(5.15, 3.45, "read backwards (last K stays)", fontsize=8.6, color=TEXT2, va="center")
a.text(0.3, 1.05, "same amino acids, same mass —\nbut found in no real protein", fontsize=9, color=TEXT, va="center")
a.text(0.3, 0.15, "database = 20,000 real + 20,000 reversed", fontsize=9, color=CRIMSON, va="center",
       fontweight="semibold")

# ---------------- (b) search against both ----------------
b = fig.add_subplot(gs[0, 1]); schematic(b)
title(b, "(b) Search every spectrum against both", "the best match may be a target or a decoy")
for x0, fc, ec, lab, col in ((0.3, FAINT, LINE, "target", TEXT), (5.2, tint(0.08), tint(0.4), "decoy", CRIMSON)):
    b.add_patch(mp.FancyBboxPatch((x0, 1.35), 4.5, 3.75, boxstyle="round,pad=0,rounding_size=0.15",
                                  fc=fc, ec=ec, lw=0.9))
    b.text(x0 + 2.25, 4.75, lab, ha="center", va="center", fontsize=10.5, fontweight="bold", color=col)
pts = [(c, r) for r in range(4) for c in range(5)]
for k, (c, r) in enumerate(pts[:20]):                       # 15 correct + 5 wrong in the target half
    x, y = 0.95 + c * 0.8, 4.05 - r * 0.72
    if k < 15:
        b.scatter(x, y, s=70, color=DARK, lw=0, zorder=3)
    else:
        b.scatter(x, y, s=70, facecolor="white", edgecolor=DARK, lw=1.2, zorder=3)
for c, r in pts[15:20]:                                      # 5 wrong in the decoy half
    b.scatter(5.85 + c * 0.8, 4.05 - r * 0.72, s=70, facecolor="white", edgecolor=CRIMSON, lw=1.2, zorder=3)
b.scatter(0.55, 0.85, s=60, color=DARK, lw=0); b.text(0.85, 0.85, "correct match", fontsize=8.8, color=TEXT2,
                                                         va="center")
b.scatter(3.75, 0.85, s=60, facecolor="white", edgecolor=DARK, lw=1.2)
b.text(4.05, 0.85, "wrong match", fontsize=8.8, color=TEXT2, va="center")
b.text(0.3, 0.15, "wrong matches split evenly: 5 in target, 5 in decoy", fontsize=9, color=CRIMSON,
       fontweight="semibold", va="center")

# ---------------- (c) count above the cut-off ----------------
c = fig.add_subplot(gs[0, 2]); schematic(c)
title(c, "(c) Count the decoys above the cut-off", "hits sorted by score, best on the left")
n, cut = 72, 51
decoy = {44} | {52, 54, 55, 58, 60, 61, 64, 66, 68, 70}
w = 9.4 / n
for i in range(n):
    c.add_patch(mp.Rectangle((0.3 + i * w, 3.3), w * 0.78, 1.1, fc=CRIMSON if i in decoy else GREYF, lw=0))
xc = 0.3 + cut * w - w * 0.11
c.plot([xc, xc], [3.0, 4.95], color=TEXT, lw=1.1, ls=(0, (3, 2)))
c.text(xc - 0.12, 4.75, "accept", fontsize=9, color=TEXT, ha="right", va="center", fontweight="semibold")
c.text(xc + 0.12, 4.75, "reject", fontsize=9, color=TEXT2, ha="left", va="center")
c.text(0.3, 2.95, "high score", fontsize=8.4, color=TEXT2, va="top")
c.text(9.7, 2.95, "low", fontsize=8.4, color=TEXT2, va="top", ha="right")
c.add_patch(mp.Rectangle((0.3, 2.1), 0.3, 0.3, fc=GREYF, lw=0)); c.text(0.75, 2.25, "target", fontsize=8.8,
                                                                         color=TEXT2, va="center")
c.add_patch(mp.Rectangle((2.3, 2.1), 0.3, 0.3, fc=CRIMSON, lw=0)); c.text(2.75, 2.25, "decoy", fontsize=8.8,
                                                                          color=TEXT2, va="center")
c.text(0.3, 1.35, "accepted: 50 target, 1 decoy\n→ about 1 of the 50 targets is also wrong", fontsize=9,
       color=TEXT, va="center")
c.text(0.3, 0.15, "FDR ≈ 1 ÷ 50 = 2%  → move the cut-off until it is 1%", fontsize=9, color=CRIMSON,
       fontweight="semibold", va="center")

header(a, "Proteomics · target–decoy", "Fake sequences tell you how many of the real hits are wrong", dy=54,
       x1=3.45)
fig.savefig(OUT + "target_decoy_idea.png"); print("ok p11 target-decoy idea")
