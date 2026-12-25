"""Draw Figures 1 to 3 of Article 04 from the bundled data. python3 -B repro/06_direction/figures.py
Figure 4 is drawn by ../03_texture_reading/figures.py. results.json must be up to date (verify.py)."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle
import verify as v
OUT, D = v.H.parents[1]/"figures", json.loads((v.H/"results.json").read_text())
INK, MUTED, GRID, FACE, SIDE = "#191919", "#666666", "#e6e6e6", "#257de0", "#f47230"
SIGNAL = "1,000 × ΔA / peak absorbance"
plt.rcParams.update({"font.family": ["Helvetica Neue", "Arial", "DejaVu Sans"], "font.size": 10.5, "axes.edgecolor": "#bdbdbd", "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "mathtext.fontset": "dejavusans"})
def panel(a, letter, title=""): a.text(-.02, 1.04, letter, transform=a.transAxes, fontweight="bold", fontsize=13, ha="right", family="Arial"); a.set_title(title, loc="left", fontsize=11, color=INK, pad=8)
def rows(a, axis="y"): getattr(a, axis+"axis").grid(True, color=GRID, lw=.7); a.set_axisbelow(True)
def save(f, name): f.savefig(OUT/f"{name}.png", dpi=200, facecolor="white"); plt.close(f)

def excitons():
    f, (a, b, c) = plt.subplots(1, 3, figsize=(12.4, 4.5), gridspec_kw=dict(width_ratios=[1, 1.3, .95], wspace=.42)); f.subplots_adjust(.03, .15, .985, .88)
    a.axis("off"); a.set(xlim=(0, 10.6), ylim=(0, 10)); panel(a, "a", "Two ways through the crystal")
    for y in (2.6, 4.5, 6.4):
        a.add_patch(Rectangle((2.6, y), 4.2, .9, fc="#dcdcdc", ec="#b5b5b5", lw=.8))
        for x in np.linspace(2.95, 6.45, 6): a.plot([x, x], [y+.9, y+1.55], color="#cfcfcf", lw=2)
    arrow = lambda p, q, col: a.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=16, color=col, lw=2.4))
    arrow((4.7, 10), (4.7, 8.2), FACE); a.text(5, 9.3, "face-on", color=INK, va="center"); arrow((.2, 4.95), (2.3, 4.95), SIDE); a.text(.15, 5.45, "side-on", color=INK)
    both = lambda p, q: a.annotate("", q, p, arrowprops=dict(arrowstyle="<->", color=INK, lw=1.6))
    both((4.9, 3.05), (6.4, 3.05)); a.text(7, 3.05, "lower group:\nin the layers", va="center", fontsize=9.5, color=INK); both((3.5, 6.45), (3.5, 7.25)); a.plot([3.7, 6.9], [6.85, 6.85], color=MUTED, lw=.7, ls=":"); a.text(7, 6.85, "upper group:\nacross layers", va="center", fontsize=9.5, color=INK)
    a.text(2.6, 1.6, "lead iodide layers and organic spacers", fontsize=9, color=MUTED)
    x, side, face = v.full_reference(); panel(b, "b", "Calculated signal, (S-MBA)₂PbI₄ at 298 K"); b.axhline(0, color="#bdbdbd", lw=.8); b.plot(x, side, color=SIDE, lw=2.2); b.plot(x, face, color=FACE, lw=2.2); rows(b)
    b.text(-58, .62, "side-on", ha="right", color=INK); b.text(-132, -.08, "face-on", color=INK); b.set(xlim=(-140, 105), ylim=(-.72, .95), xlabel="Energy from the face-on absorption peak (meV)", ylabel=SIGNAL)
    p = D["pair"]["t298|fix20|6"]; panel(c, "c", "Opposite side-on strengths"); at = np.arange(2)
    for shift, key, col in ((-.17, "side", SIDE), (.17, "face", FACE)):
        val = [p[k][key] for k in ("main", "second")]; c.bar(at+shift, val, .32, color=col)
        for q, w in zip(at+shift, val): c.text(q, w+(30 if w > 0 else -30), f"{w:+.0f}".replace("-", "−"), ha="center", va="bottom" if w > 0 else "top", color=INK, fontsize=10)
    c.axhline(0, color="#bdbdbd", lw=.8); c.set(ylim=(-880, 880), ylabel="Rotational strength (10⁻⁶ eV²)"); c.set_xticks(at, ["lower group\n(in the layers)", "upper group\n(across layers)"]); c.tick_params(length=0); rows(c); save(f, "04_two_excitons")

def versions():
    names = [("(S-MBA)₂PbI₄, 298 K", "t298"), ("200 K", "t200"), ("200 K, adjusted H positions", "t200_hn"), ("100 K", "t100"), ("symmetrised relaxation, Jana et al.", "jana"), ("relaxed, Pols et al.", "scan"), None, ("(S-3-Br-MBA)₂PbI₄", "br3"), ("(S-1-Me-HA)₂PbI₄", "mha"), ("(S-4-NH₃-MBA)PbI₄", "dai"), ("(S-4-Cl-MBA)₂PbBr₄", "clbr"), ("(S-NEA)₂PbBr₄", "nea"), ("(S-MBA)₂SnI₄", "snr")]
    key = lambda t: t+"|fix20|6"; f, (a, b) = plt.subplots(1, 2, figsize=(13, 5.9), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=.26)); f.subplots_adjust(.215, .115, .985, .885)
    for i, r in enumerate(names):
        if r is None: continue
        s = D["shape"][key(r[1])]; low, up = (s["side_high"], s["side_low"]) if s["high_at"] < s["low_at"] else (s["side_low"], s["side_high"]); lab = lambda t: t if i == 0 else None
        a.plot([low, up], [-i, -i], color="#f7c3a5", lw=5, solid_capstyle="round", zorder=1); a.scatter([low], [-i], s=62, color=SIDE, ec="white", lw=1.5, zorder=3, label=lab("side-on, lobe below the peak"))
        a.scatter([up], [-i], s=48, color="white", ec=SIDE, lw=1.9, zorder=3, label=lab("side-on, lobe above the peak")); a.scatter([s["face"]], [-i], s=62, color=FACE, ec="white", lw=1.5, zorder=4, label=lab("face-on extremum"))
    a.axvline(0, color="#bdbdbd", lw=.9, zorder=0); a.set_yticks([-i for i, r in enumerate(names) if r], [r[0] for r in names if r]); a.tick_params(axis="y", length=0, labelcolor=INK); a.spines["left"].set_visible(False); rows(a, "x"); a.set_xlabel(SIGNAL+" (σ = 40 meV)")
    a.legend(loc="lower center", bbox_to_anchor=(.42, 1.0), ncol=3, handletextpad=.1, columnspacing=1.1, fontsize=9.3); a.text(-.44, 1.06, "a", transform=a.transAxes, fontweight="bold", fontsize=13, family="Arial")
    b.plot([280, 16000], [280, 16000], color="#bdbdbd", lw=1.2, zorder=1); tags = dict(br3=("3-Br-MBA iodide", 9, -13), nea=("NEA bromide", 9, -4), clbr=("4-Cl-MBA bromide", -9, 6), dai=("diammonium iodide", -9, 6), mha=("Me-HA iodide", 9, -12))
    for r in filter(None, names):
        if key(r[1]) not in D["partners"]: continue
        x, y = (D["partners"][key(r[1])][k] for k in ("in_plane", "cross_layer")); b.scatter([abs(x)], [abs(y)], s=66 if x > 0 else 58, color=SIDE if x > 0 else "white", ec="white" if x > 0 else SIDE, lw=1.5 if x > 0 else 1.9, zorder=3)
        if r[1] in tags: n, dx, dy = tags[r[1]]; b.annotate(n, (abs(x), abs(y)), textcoords="offset points", xytext=(dx, dy), ha="left" if dx > 0 else "right", fontsize=9.3, color=INK)
    b.annotate("MBA lead iodide,\nsix versions", (760, 760), textcoords="offset points", xytext=(16, -22), fontsize=9.3, color=INK); b.scatter([], [], s=66, color=SIDE, ec="white", label="in-plane positive, cross-layer negative"); b.scatter([], [], s=52, color="white", ec=SIDE, lw=1.9, label="in-plane negative, cross-layer positive")
    T = [500, 1000, 2000, 5000, 10000]; b.set(xscale="log", yscale="log", xlim=(280, 16000), ylim=(280, 16000), xlabel="In-plane magnitude (10⁻⁶ eV²)", ylabel="Cross-layer magnitude (10⁻⁶ eV²)")
    for s in (b.set_xticks, b.set_yticks): s(T, [f"{w:,}" for w in T])
    b.minorticks_off(); b.grid(True, color=GRID, lw=.7); b.set_axisbelow(True); b.legend(loc="lower center", bbox_to_anchor=(.45, 1.0), handletextpad=.1, fontsize=9.3); b.text(-.16, 1.06, "b", transform=b.transAxes, fontweight="bold", fontsize=13, family="Arial"); save(f, "04_every_version")

def films():
    f, (a, b) = plt.subplots(1, 2, figsize=(10.4, 4.4), gridspec_kw=dict(wspace=.27)); f.subplots_adjust(.08, .14, .985, .88)
    x, y = v.sister_film(); m = (x > -132) & (x < 112); e, _, n, _, s = v.film_spectrum("br3", 20, 30., 2.55); o = np.argsort(x[m])
    panel(a, "a", "3-Br-MBA iodide, face-on calculation"); a.axhline(0, color="#bdbdbd", lw=.8); a.plot(x[m][o], y[m][o], color=INK, lw=2, label="R film, measured, sign reversed"); a.plot(e, n/s.max(), color=FACE, lw=2.2, label="S crystal, calculated face-on"); rows(a)
    a.legend(loc="upper left", fontsize=9.5); a.set(xlim=(-130, 110), ylim=(-.29, .13), xlabel="Energy from the absorption peak (meV)", ylabel=SIGNAL)
    t, scale, share = v.bromide_scan(True); j = share.argmax(); panel(b, "b", "NEA bromide, fit at each tilt"); b.plot(t, 100*share, color=SIDE, lw=2.2); b.plot(t[j], 100*share[j], "o", ms=8, color=SIDE, mec="white"); rows(b)
    b.annotate(f"best fit, {t[j]:.2f}: {100*share[j]:.0f}%", (t[j], 100*share[j]), textcoords="offset points", xytext=(10, 4), color=INK, fontsize=9.5); b.plot(0, 100*share[0], "o", ms=8, color=FACE, mec="white", zorder=4); b.annotate(f"face-on only: {100*share[0]:.0f}%", (0, 100*share[0]), textcoords="offset points", xytext=(12, -4), color=INK, fontsize=9.5)
    b.set(xlim=(-.02, 1.02), ylim=(0, 106), xlabel="Mean squared sine of tilt", ylabel="Share of the film signal explained (%)"); save(f, "04_sister_films"); assert (scale > 0).all()

if __name__ == "__main__": excitons(); versions(); films(); print("Figures 1 to 3 of Article 04 drawn")
