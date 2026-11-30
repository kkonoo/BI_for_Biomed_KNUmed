from gallery import *
import os
rng = np.random.default_rng(7)
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "assets", "img", "w6") + "/"

# MS1 (illustrative): (a) one MS1 scan = the m/z of every intact peptide eluting at that moment; one peak is
# picked for MS2. (b) Scanned again and again, the same peptide traces an elution peak; its area is the amount
# used for label-free quantification. LVNEVTEFAK 2+ (m/z 575.31) is the same peptide as in ms2_ladder.png.
fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.1), gridspec_kw={"wspace": 0.28, "width_ratios": [1.45, 1]})
DARK = "#5E6670"; GREYF = "#B8BEC7"

def style(a, title, sub):
    for sp in ("left", "bottom"): a.spines[sp].set_color(LINE)
    a.tick_params(colors=TEXT2, labelsize=8.3)
    a.set_title(title, loc="left", fontsize=12.3, fontweight="semibold", color=TEXT, pad=22)
    a.text(0, 1.03, sub, transform=a.transAxes, fontsize=9, color=TEXT2)

# (a) one MS1 scan
a = axes[0]
others = [(431.2, 0.35), (488.8, 0.55), (512.3, 0.22), (633.9, 0.68), (702.4, 0.42), (748.1, 0.18),
          (815.5, 0.62), (889.0, 0.3), (954.7, 0.15), (1021.6, 0.38), (1103.2, 0.12)]
for mz, h in others:
    a.plot([mz, mz], [0, h], color=GREYF, lw=1.6, solid_capstyle="butt")
PREC, PH = 575.31, 1.0
a.plot([PREC, PREC], [0, PH], color=CRIMSON, lw=2.4, solid_capstyle="butt")
a.text(PREC - 10, PH, "LVNEVTEFAK (2+)\nm/z 575.3", fontsize=8.6, color=CRIMSON, fontweight="semibold",
       va="top", ha="right")
a.text(PREC + 10, PH, "picked → broken into\nfragments → MS2 (③)", fontsize=8.4, color=CRIMSON, va="top", ha="left")
a.annotate("one peak = one intact peptide\nheight = how much is eluting now", (815.5, 0.62), (870, 0.86),
           fontsize=8.4, color=TEXT2, ha="left", va="center",
           arrowprops=dict(arrowstyle="-", color=TEXT2, lw=0.7))
a.set_xlim(390, 1150); a.set_ylim(0, 1.25)
a.set_xlabel("m/z (mass ÷ charge)", color=TEXT2, fontsize=9)
a.set_ylabel("intensity", color=TEXT2, fontsize=9); a.set_yticks([])
style(a, "(a) One MS1 scan", "everything eluting at 42.0 min, weighed whole")

# (b) the same peptide over retention time
b = axes[1]
t = np.arange(41.0, 43.0, 2 / 60)                 # one MS1 scan every 2 s
mu, sd = 42.0, 0.13
y = np.exp(-0.5 * ((t - mu) / sd) ** 2) * (1 + rng.normal(0, 0.03, t.size))
tt = np.linspace(41.0, 43.0, 400); yy = np.exp(-0.5 * ((tt - mu) / sd) ** 2)
b.fill_between(tt, 0, yy, color=tint(0.15), lw=0)
b.plot(tt, yy, color=CRIMSON, lw=1.2)
b.scatter(t, y, s=9, color=CRIMSON, zorder=3, lw=0)
b.axvline(mu, color=TEXT2, lw=0.8, ls=(0, (3, 2)))
b.text(mu + 0.03, 1.13, "the scan in (a)", fontsize=8.2, color=TEXT2, ha="left", va="center")
b.text(42.45, 0.5, "area = amount of\nthis peptide\n→ label-free\nquantification", fontsize=8.4,
       color=CRIMSON, ha="left", va="center")
b.text(41.05, 0.75, "dot = one\nMS1 scan\n(every ~2 s)", fontsize=8.2, color=TEXT2, ha="left", va="center")
b.set_xticks([41, 41.5, 42, 42.5, 43]); b.set_xlim(41.0, 43.0); b.set_ylim(0, 1.25); b.set_yticks([])
b.set_xlabel("retention time (min)", color=TEXT2, fontsize=9)
b.set_ylabel("intensity of m/z 575.3", color=TEXT2, fontsize=9)
style(b, "(b) The same peptide over time", "it elutes from the LC over ~30 s")

header(a, "Proteomics · MS1", "MS1 weighs whole peptides: which masses are there, and how much", dy=40, x1=1.98)
fig.savefig(OUT + "ms1_scan.png"); print("ok p7 ms1")
