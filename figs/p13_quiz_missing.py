from gallery import *
import os
rng = np.random.default_rng(13)
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "assets", "img", "w6") + "/"

# W6 quiz (simulated, values set by hand so the story is exact). Protein X, DDA, 10 controls and 10 patients.
# Controls: 7 of 10 are below the detection limit (missing not at random). Patients: 1 of 10 is missing although
# its value was high — DDA simply did not pick it (missing at random).
# quiz_missing.png shows what the analyst sees; quiz_missing_answer.png reveals the hidden values and the
# log2 fold change that each answer option gives.
LOD = 20.8
ctrl = np.array([18.9, 19.3, 19.6, 19.8, 20.0, 20.2, 20.5, 21.0, 21.3, 21.6])
pat = np.array([22.4, 22.7, 23.0, 23.1, 23.3, 23.5, 23.6, 23.9, 24.2, 23.2])
c_obs = ctrl > LOD
p_obs = np.ones(10, bool); p_obs[-1] = False                   # missed at random
xj = np.array([-0.2, 0.12, -0.05, 0.2, -0.14, 0.05, 0.17, -0.22, 0.0, 0.1])
xc = xj.copy(); xc[~c_obs] = np.linspace(-0.3, 0.3, (~c_obs).sum()); xc[c_obs] = [-0.12, 0.06, 0.2]
DARK = "#5E6670"; NAY = 17.7

truth = pat.mean() - ctrl.mean()
A = pat[p_obs].mean() - ctrl[c_obs].mean()
B = np.where(p_obs, pat, 0).mean() - np.where(c_obs, ctrl, 0).mean()
allobs = np.concatenate([ctrl[c_obs], pat[p_obs]]).mean()
C = np.where(p_obs, pat, allobs).mean() - np.where(c_obs, ctrl, allobs).mean()
fill_c = rng.normal(LOD - 1.0, 0.3, 10); fill_p = rng.normal(LOD - 1.0, 0.3, 10)
D = np.where(p_obs, pat, fill_p).mean() - np.where(c_obs, ctrl, fill_c).mean()
print("truth %.2f  A %.2f  B %.2f  C %.2f  D %.2f" % (truth, A, B, C, D))

def strip(ax, reveal):
    ax.axhspan(16.9, 18.45, color=FAINT, zorder=0)
    ax.axhline(LOD, color=TEXT2, lw=0.9, ls=(0, (3, 2)))
    ax.text(2.18, LOD + 0.12, "detection limit (≈)", fontsize=8.4, color=TEXT2, va="bottom", ha="right")
    ax.text(1.62, NAY, "not detected\n(no value)", fontsize=8.4, color=TEXT2, va="center", ha="left")
    for g, (v, obs, col) in enumerate(((ctrl, c_obs, DARK), (pat, p_obs, CRIMSON))):
        x = g + (xc if g == 0 else xj)
        ax.scatter(x[obs], v[obs], s=46, color=col, lw=0, zorder=3)
        ax.scatter(x[~obs], np.full((~obs).sum(), NAY), s=48, marker="x", color=col, lw=1.4, zorder=3)
        if reveal:
            ax.scatter(x[~obs], v[~obs], s=46, facecolor="white", edgecolor=col, lw=1.3, zorder=3)
            for xx, vv in zip(x[~obs], v[~obs]):
                ax.plot([xx, xx], [NAY + 0.25, vv - 0.2], color=col, lw=0.6, ls=(0, (1.5, 1.5)), zorder=2)
        ax.text(g, 25.3, f"{obs.sum()} / 10 detected", ha="center", fontsize=9.5, color=col, fontweight="semibold")
    ax.set_xticks([0, 1]); ax.set_xticklabels(["control", "patient"], fontsize=10, color=TEXT)
    ax.set_xlim(-0.55, 2.2); ax.set_ylim(16.9, 25.9)
    ax.set_yticks([19, 21, 23, 25]); ax.set_ylabel("log₂ intensity of protein X", color=TEXT2, fontsize=9)
    for sp in ("left", "bottom"): ax.spines[sp].set_color(LINE)
    ax.tick_params(colors=TEXT2, labelsize=8.5)

# ---- question ----
fig = plt.figure(figsize=(6.4, 4.7))
q = fig.add_axes([0.13, 0.1, 0.84, 0.62])
strip(q, reveal=False)
header(q, "Quiz · missing values", "How should the missing values be handled?", dy=8, x1=1)
fig.savefig(OUT + "quiz_missing.png"); plt.close(fig)

# ---- answer ----
fig = plt.figure(figsize=(10.8, 4.7))
a = fig.add_axes([0.07, 0.1, 0.42, 0.62]); b = fig.add_axes([0.66, 0.1, 0.32, 0.62])
strip(a, reveal=True)
a.set_title("(a) What the missing values really were", loc="left", fontsize=12.3, fontweight="semibold",
            color=TEXT, pad=22)
a.text(0, 1.03, "open circles = the hidden values", transform=a.transAxes, fontsize=9, color=TEXT2)
a.text(0.4, 19.4, "7 below the limit\n(missing not at random)", fontsize=8.4, color=DARK, va="center")
a.text(0.62, 23.2, "1 missed by chance\n(missing at random)", fontsize=8.4, color=CRIMSON, va="center",
       ha="right")
opts = [("A  observed values only", A), ("B  fill with 0", B), ("C  fill with the mean", C),
        ("D  fill with low values", D)]
XM = 5.2
for i, (lab, v) in enumerate(opts):
    y = 3 - i
    col = CRIMSON if lab.startswith("D") else DARK
    b.plot([0, min(v, XM)], [y, y], color=LINE, lw=1.2, zorder=1)
    if v > XM:
        b.annotate("", (XM + 0.25, y), (XM - 0.25, y), arrowprops=dict(arrowstyle="-|>", color=col, lw=1.3,
                                                                       mutation_scale=11), annotation_clip=False)
        b.text(XM - 0.35, y + 0.28, f"{v:.1f}", ha="right", fontsize=9, color=col, fontweight="semibold")
    else:
        b.scatter(v, y, s=60, color=col, zorder=3, lw=0)
        b.text(v, y + 0.28, f"{v:.1f}", ha="center", fontsize=9, color=col, fontweight="semibold")
b.axvline(truth, color=TEXT, lw=1, ls=(0, (3, 2)))
b.text(truth + 0.08, 3.62, f"truth {truth:.1f}", fontsize=8.8, color=TEXT, ha="left")
b.set_yticks(range(4)); b.set_yticklabels([o[0] for o in opts][::-1], fontsize=9.5, color=TEXT)
b.set_xlim(0, XM + 0.3); b.set_ylim(-0.5, 3.9)
b.set_xlabel("log₂ fold change, patient vs control", color=TEXT2, fontsize=9)
for sp in ("left", "bottom"): b.spines[sp].set_color(LINE)
b.tick_params(colors=TEXT2, labelsize=8.5); b.tick_params(axis="y", length=0)
b.set_title("(b) What each option gives", loc="left", fontsize=12.3, fontweight="semibold", color=TEXT, pad=22)
b.text(0, 1.03, "one protein, the values on the left", transform=b.transAxes, fontsize=9, color=TEXT2)
header(a, "Quiz · answer", "Most controls were missing because they were low — so treat them as low",
       dy=40, x1=2.18)
fig.savefig(OUT + "quiz_missing_answer.png"); print("ok p13 quiz")
