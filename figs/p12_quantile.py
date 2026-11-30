from gallery import *
import os
from scipy.stats import gaussian_kde
rng = np.random.default_rng(12)
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "assets", "img", "w6") + "/"

# Quantile normalization. Top: the three steps on a 4 protein × 3 sample toy matrix (no ties); cell colour = rank
# within its sample, so the colour pattern before and after is identical — order kept, values replaced.
# Bottom (simulated, 4 samples × 3,000 proteins): median centring lines up the middles only; quantile
# normalization makes every distribution identical.
X = np.array([[5, 4, 3], [2, 1, 4], [3, 6, 10], [4, 2, 7]], float)     # rows A–D, columns S1–S3
R = X.argsort(0).argsort(0)                                            # rank 0..3 within each column
S = np.sort(X, 0); M = S.mean(1); Q = M[R]
assert (M == [2, 3, 5, 7]).all()

fig = plt.figure(figsize=(10.8, 6.9))
top = fig.add_axes([0.02, 0.50, 0.96, 0.34]); top.set_xlim(0, 13); top.set_ylim(0, 4.0); top.axis("off")
RC = [tint(0.07), tint(0.2), tint(0.4), tint(0.66)]
CW, CH = 0.62, 0.5

def table(x0, vals, ranks, cols, rows, title, sub):
    top.text(x0, 3.55, title, fontsize=11, fontweight="semibold", color=TEXT, va="bottom")
    top.text(x0, 3.2, sub, fontsize=8.8, color=TEXT2, va="bottom")
    xr = x0 + 0.55
    for j, cname in enumerate(cols):
        top.text(xr + j * CW + CW / 2, 2.78, cname, ha="center", va="center", fontsize=8.8, color=TEXT2)
    for i, rname in enumerate(rows):
        y = 2.3 - i * CH
        top.text(x0 + 0.25, y, rname, ha="center", va="center", fontsize=8.8, color=TEXT2)
        for j in range(len(cols)):
            r = ranks[i][j]
            top.add_patch(mp.Rectangle((xr + j * CW, y - CH / 2), CW, CH, fc=RC[r], ec="white", lw=1.5))
            v = vals[i][j]
            top.text(xr + j * CW + CW / 2, y, f"{v:g}", ha="center", va="center", fontsize=10.5,
                     color="white" if r == 3 else TEXT, fontweight="semibold")
    return xr + len(cols) * CW

def arr(x0, x1):
    top.annotate("", (x1, 1.55), (x0, 1.55), arrowprops=dict(arrowstyle="-|>", color="#9AA1AB", lw=1.2,
                                                             mutation_scale=11))

e0 = table(0.1, X, R, ["S1", "S2", "S3"], list("ABCD"), "Original", "colour = rank within a sample")
arr(e0 + 0.15, e0 + 0.75)
e1 = table(e0 + 0.85, S, [[i] * 3 for i in range(4)], ["S1", "S2", "S3"], ["1st", "2nd", "3rd", "4th"],
           "① Sort each sample", "smallest at the top")
arr(e1 + 0.15, e1 + 0.75)
e2 = table(e1 + 0.85, M[:, None], [[i] for i in range(4)], ["mean"], ["1st", "2nd", "3rd", "4th"],
           "② Average each rank", "across samples")
top.text(e2 + 0.12, 2.3, "(2 + 1 + 3) ÷ 3", fontsize=8.4, color=TEXT2, va="center")
top.text(e2 + 0.12, 0.8, "(5 + 6 + 10) ÷ 3", fontsize=8.4, color=TEXT2, va="center")
arr(e2 + 1.55, e2 + 2.15)
e3 = table(e2 + 2.25, Q, R, ["S1", "S2", "S3"], list("ABCD"), "③ Put back by rank", "same colours as the original")
top.text(e3, 0.15, "every sample now holds the same values: 2, 3, 5, 7",
         fontsize=9, color=CRIMSON, fontweight="semibold", va="center", ha="right")

# ---- bottom: distributions, simulated ----
n = 3000
base = rng.normal(0, 1, n)
samples = [24 + 2.0 * rng.normal(0, 1, n),
           25.2 + 2.0 * rng.normal(0, 1, n),
           24.4 + 2.7 * rng.normal(0, 1, n),
           23.8 + 1.6 * rng.normal(0, 1, n) + 0.8 * rng.gamma(2, 0.5, n)]
med = np.median(np.concatenate(samples))
centred = [s - np.median(s) + med for s in samples]
ref = np.mean([np.sort(s) for s in samples], 0)
quant = [ref[s.argsort().argsort()] for s in samples]
cols = ["#B8BEC7", "#8E959F", CRIMSON, "#5E6670"]
grid = np.linspace(15, 34, 400)
axs = [fig.add_axes([0.06 + k * 0.32, 0.08, 0.27, 0.28]) for k in range(3)]
for a, data, t, sub in zip(axs, (samples, centred, quant),
                           ("(a) Before", "(b) Median centring", "(c) Quantile normalization"),
                           ("4 samples, 3,000 proteins each", "middles line up, spreads still differ",
                            "every distribution identical")):
    for d, col in zip(data, cols):
        a.plot(grid, gaussian_kde(d)(grid), color=col, lw=1.6)
    for sp in ("left", "bottom"): a.spines[sp].set_color(LINE)
    a.tick_params(colors=TEXT2, labelsize=8.3); a.set_yticks([])
    a.set_xlabel("log₂ intensity", color=TEXT2, fontsize=9); a.set_xlim(15, 34); a.set_ylim(0, 0.27); a.set_xticks([16, 20, 24, 28, 32])
    a.set_title(t, loc="left", fontsize=12, fontweight="semibold", color=TEXT, pad=20)
    a.text(0, 1.03, sub, transform=a.transAxes, fontsize=8.8, color=TEXT2)
axs[2].text(0.97, 0.93, "4 lines on top\nof each other", transform=axs[2].transAxes, ha="right", va="top",
            fontsize=8.6, color=CRIMSON)

header(top, "Proteomics · normalization", "Quantile normalization: keep each sample's order, give every sample the same values",
       dy=4, x1=1)
fig.savefig(OUT + "quantile_norm.png"); print("ok p12 quantile", Q.tolist())
