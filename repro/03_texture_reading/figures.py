"""Draw Figures 1 to 3 and Figure S1 of Article 03 from the bundled data. Figure 1 is also Figure 4 of Article 04.
python3 -B repro/03_texture_reading/figures.py   (calculated_sheets.json and results.json must be up to date)"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import calculated_sheets as cs, flat_search as fs, flat_twist as fl, orientation_limits as ol, tables as lee, texture as tx
OUT, R = cs.H.parents[1]/"figures", cs.S["results"]
ORANGE, PALE, TEAL, VIOLET, INK, GREY = "#f4722b", "#fbd0ba", "#00b894", "#6c4be0", "#1a1a1a", "#8a8a8a"
plt.rcParams.update({"font.family": ["Helvetica Neue", "Arial", "DejaVu Sans"], "font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#bbbbbb", "axes.grid": True,
                     "grid.color": "#e4e4e4", "axes.axisbelow": True, "xtick.color": "#555555", "ytick.color": "#555555", "ytick.major.size": 0, "legend.frameon": False, "legend.fontsize": 9, "lines.linewidth": 2.1})
def panel(ax, letter, title): ax.text(-.02, 1.05, letter, transform=ax.transAxes, weight="bold", family="Arial", ha="right", fontsize=13); ax.text(0, 1.05, title, transform=ax.transAxes, fontsize=11)
def save(f, name): f.savefig(OUT/(name+".png"), dpi=200); plt.close(f)

def ceiling():
    f, ax = plt.subplots(1, 2, figsize=(9, 4.1)); f.subplots_adjust(.075, .14, .985, .88, .25); x = np.arange(-130, 41); low, high = ol.envelope(40., x)   # exciton lines are stored to 160 meV
    for a, films in zip(ax, (("C",), ("M", "H"))):
        a.axhline(0, color="#aaaaaa", lw=1); a.fill_between(x, low, high, color=PALE, lw=0, label="calculated crystal, every orientation")
        for k in films:
            i = slice(150, 261); od = lee.A[k][i]; e = 1239840/lee.nm[i]
            a.plot(e-e[od.argmax()], lee.mean[k][i]/32.98/od.max(), color=dict(C=INK, M=TEAL, H=VIOLET)[k], label=dict(C="spin-coated control, measured", M="0.3 M gel film, measured", H="1.0 M gel film, measured")[k])
        a.set(xlim=(-130, 105), xlabel="Energy from the absorption peak (meV)", ylabel="1,000 × dissymmetry"); a.grid(axis="x", visible=False)
    ax[0].set_ylim(-1.3, 2.3); ax[1].set_ylim(-6.5, 16.5); ax[0].legend(loc="lower left"); ax[1].legend(loc="upper left"); panel(ax[0], "a", "Spin-coated control"); panel(ax[1], "b", "Ionic-gel films"); save(f, "03_crystal_ceiling")

def stack():
    f, ax = plt.subplots(1, 2, figsize=(9.3, 4.2)); f.subplots_adjust(.08, .135, .985, .88, .25); W = json.loads((cs.H/"witnesses.json").read_text()); i = fl.B1
    for a, k, name, top in ((ax[0], "M", "0.3 M gel film", 310), (ax[1], "H", "1.0 M gel film", 990)):
        x, m, s = fl.NM[i], fl.CD[k][i], fl.SD[k][i]; a.axhline(0, color="#aaaaaa", lw=1); a.fill_between(x, m-s, m+s, color="#dddddd", lw=0); a.plot(x, m, color=INK, label="measured, mean and spread of six traces")
        c = fs.spectra(np.array([W["shared_flex_4_4_"+k]["x"]]), k, "flex", 4)[0][0]; a.plot(x, c[i], "--", color=VIOLET, label="four twisted sheets, fitted anisotropy")
        if k == "H": a.plot(x, cs.best_spectrum()["cd"][i], color=ORANGE, label="twisted sheets, calculated anisotropy (298 K)")
        a.set(xlim=(450, 560), ylim=(-.42*top, top), xlabel="Wavelength (nm)", ylabel="Circular dichroism (mdeg)"); a.grid(axis="x", visible=False); a.legend(loc="upper right", handlelength=2.4, fontsize=8.6)
        panel(a, "ab"[k == "H"], name)
    save(f, "03_twisted_stack")

def anisotropy():
    f, (a, b) = plt.subplots(1, 2, figsize=(10.2, 4.3)); f.subplots_adjust(.105, .14, .985, .87, .2)
    for y, k in ((1, "M"), (0, "H")):
        for t in cs.MEASURED+cs.RELAXED: full = t in cs.MEASURED; a.plot(R["largest_cd500"][k+" "+t], y, "o", ms=8, mfc=ORANGE if full else "white", mec=ORANGE, mew=1.8, zorder=3, label=dict(t298="sheet model maximum, measured structures", jana="sheet model maximum, relaxed structures").get(t) if y else None)
        v = R["measured_cd500"][k]; a.plot(v, y, "D", ms=9, color=INK, zorder=3, label="film, measured mean" if y else None); a.text(v, y+.09, f"{v:.0f}", ha="center")
    a.set(xlim=(0, 640), ylim=(-.45, 1.75), yticks=[0, 1], yticklabels=["1.0 M", "0.3 M"], xlabel="Circular dichroism at 500 nm (mdeg)"); a.grid(axis="y", visible=False); a.legend(loc="upper right", ncols=1); panel(a, "a", "Sheets with the crystal's calculated anisotropy")
    split = lambda t: cs.sheet(t)[0]
    for t in cs.MEASURED+cs.RELAXED: full = t in cs.MEASURED; b.plot(R["crystal_difference_600"][t], split(t), "o", ms=8, mfc=ORANGE if full else "white", mec=ORANGE, mew=1.8, label=dict(t298="calculated, measured structures", jana="calculated, relaxed structures").get(t), zorder=3)
    put = lambda v, m, c, face, label=None: b.plot(v["index_difference_600"], v["split"], m, ms=9, mec=c, mfc=face, mew=1.6, label=label, zorder=4)
    for n, c in (("0.3 M", TEAL), ("1.0 M", VIOLET)): put(R["plotted_stacks"][n], "s", c, "white", f"{n} exciton band, four sheets"); put(R["stacks_checked"][n], "D", c, "white", f"{n} exciton band, shift held")
    for j, v in enumerate([*R["full_band"].values(), *R["ito_stacks"]["1.0 M, 450 to 700 nm"].values()]): put(v, "^", VIOLET, VIOLET, "1.0 M, 450–700 nm" if j == 0 else None)
    b.set(xscale="log", xlim=(.009, .45), ylim=(0, 21.5), yticks=[0, 5, 10, 15], xticks=[.01, .03, .1, .3], xticklabels=["0.01", "0.03", "0.1", "0.3"], xlabel="In-plane index difference at 600 nm", ylabel="Splitting or fitted shift (meV)"); b.minorticks_off(); b.legend(loc="upper left", ncols=2, fontsize=7.6, columnspacing=.8, handletextpad=.3); panel(b, "b", "Crystal and fitted stacks"); save(f, "03_sheet_anisotropy")

def bound():
    f, (a, b) = plt.subplots(1, 2, figsize=(10, 4.2)); f.subplots_adjust(.075, .135, .985, .88, .22); (ring, beside), G = tx.brightness(1), tx.curve(1)
    for k, c, n in zip(range(3), (GREY, TEAL, VIOLET), ("control", "0.3 M", "1.0 M")):
        a.semilogy(tx.T3, G[k]/np.nanmedian(G[k][tx.T3 > 46]), color=c, label=n+", exported curve"); a.semilogy(tx.T3, ring[k]/beside[k], "--", color=c, label=n+", deposited picture")
    a.set(xlabel="Tilt on one side of the detector (degrees)", ylabel="(002) ring, relative"); a.grid(axis="x", visible=False); a.legend(fontsize=8, handlelength=2.4); panel(a, "a", "Same ring in two deposited records")
    folder = cs.H.parent/"03_texture_bound"; counts = json.loads((folder/"results.json").read_text())["bounds"]["floor"]["value"]; seen = json.loads((folder/"observations.json").read_text())["data"]
    m, s = seen["peak_mean"][1], seen["peak_sd"][1]; rows = json.loads((cs.H/"results.json").read_text())["readings"]
    b.axhspan(m-s, m+s, color=TEAL, alpha=.22, lw=0, label=f"0.3 M film, measured, {m:.2f} ± {s:.2f}"); b.axhline(counts, color=INK, lw=1.2, label=f"pictures read as counts, {counts:.2f}")
    b.plot([r["misfit"] for r in rows], [r["floor"] for r in rows], "o", ms=7, color=VIOLET, mec="white", label=f"{len(rows)} inversions of the display curve")
    b.set(xlabel="Misfit to the exported curve (ln units)", ylabel="Smallest 0.3 M signal, 1,000 × G", ylim=(0, 10.6)); b.grid(axis="x", visible=False); b.legend(loc="upper left", fontsize=8); panel(b, "b", "The bound depends on the reading"); save(f, "03_bound_vs_reading")

if __name__ == "__main__": ceiling(); stack(); anisotropy(); bound(); print("Figures 1 to 3 and S1 drawn")
