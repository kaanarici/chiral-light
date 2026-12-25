"""Checks for the paper on the direction of circular dichroism. python3 -B repro/06_direction/verify.py [--write]   (numpy only, a few seconds)
Rebuild near-edge results from lines, and check full spectra and film comparisons against results.json. Six band-edge integrals are copied, not
recomputed, and results.json says which."""
import json, sys
if not __debug__: sys.exit('Assertions required')
from pathlib import Path
import numpy as np
H = Path(__file__).resolve().parent; sys.path.insert(0, str(H.parent))
from printed.stored import differences, rounded, sizes
Z = np.load(H/"lines.npz"); RUN = json.loads((H/"runs.json").read_text())
HC, N, E = 1973.269804, 2.2, np.arange(-160., 71., 1.)           # eV Angstrom, refractive index, meV from the lowest exciton (near-edge analysis uses lines below 160 meV)
def lines(k): return {c: np.concatenate([Z[f"{k}|{c}|{s}"].astype(float) for s in ("1", "-1")], 1) for c in "xyz"}
def spectra(k, width=40., photon=2.45, grid=E):
    R, S = {}, {}
    for c, (e, r, s) in lines(k).items(): g = np.exp(-.5*((grid[:, None]-e)/width)**2)/np.sqrt(2*np.pi)/(width/1e3); R[c], S[c] = g@r*1e-6, g@s
    f = 1e3*N*photon/HC; return f*(R["x"]+R["y"])/2, f*R["z"], (S["x"]+S["y"])/2, S["z"]
def shape(k, **o):
    s, n, a, b = spectra(k, **o); i = np.abs(n).argmax(); return dict(side_high=s.max()/a.max(), side_low=s.min()/a.max(), high_at=E[s.argmax()]-E[b.argmax()], low_at=E[s.argmin()]-E[b.argmax()], face=n[i]/b.max())
def reported(k):
    t = k.split("|")[0]; v = shape(k, photon=PHOTON.get(t, 2.45))
    return v if HAND.get(t, 1) == 1 else dict(side_high=-v["side_low"], side_low=-v["side_high"], high_at=v["low_at"], low_at=v["high_at"], face=-v["face"])
def pair(k):
    L = lines(k); out = {}
    for name, lo, hi in (("main", -1, 15), ("second", 15, 75)):
        m = {c: (L[c][0] > lo) & (L[c][0] < hi) for c in "xyz"}; S = {c: L[c][2][m[c]].sum() for c in "xyz"}; T = dict(x=S["y"]+S["z"]-S["x"], y=S["x"]+S["z"]-S["y"], z=S["x"]+S["y"]-S["z"])
        out[name] = dict(side=(L["x"][1][m["x"]].sum()+L["y"][1][m["y"]].sum())/2, face=L["z"][1][m["z"]].sum(), across_layers=T["z"]/sum(T.values()), energy=np.average(np.r_[L["x"][0][m["x"]], L["y"][0][m["y"]]], weights=np.r_[L["x"][2][m["x"]], L["y"][2][m["y"]]]))
    return out
def ceiling(k, width=40.):
    """Upper bound for incoherent mixtures using absorption at a common energy (zero) as denominator"""
    f = 1e3*N*2.45/HC; v = []
    for c, (e, r, s) in lines(k).items(): g = np.exp(-.5*((E[:, None]-e)/width)**2)/np.sqrt(2*np.pi)/(width/1e3); R, S = g@r*1e-6, g@s; v.append(f*np.abs(R).max()/S[np.abs(E).argmin()])
    return max(v)
def full_reference(file="spectra_298K.npz", photon=2.45):
    """Figure 1b. The first exciton peak sets the denominator for each geometry."""
    with np.load(H/file) as z:
        e = 1000*(z["eV"]+z["binding_eV"][2])
        m = (e>=-160)&(e<=70)
        R, S = 1e3*N*photon/HC*z["R"], z["S"]
        x = e-e[m][S[2,m].argmax()]
        if file=="spectra_298K.npz": np.testing.assert_allclose(x,z["offset_meV"])
        return x, R[:2].mean(0)/S[:2,m].mean(0).max(), R[2]/S[2,m].max()

def film_spectrum(tag, mesh, width, photon):
    """Broaden complete 10 meV solver spectra by adding Gaussian variances."""
    with np.load(H/"film_spectra.npz") as z:
        e, binding, R, S = (z[f"{tag}_fix{mesh}_{k}"] for k in ("eV","binding_eV","R","S"))
    x = 1000*(e+binding[2])
    w = np.sqrt(width**2-10**2)
    g = np.exp(-.5*((x[:,None]-x)/w)**2)*np.diff(x)[0]/(np.sqrt(2*np.pi)*w)
    R, S = 1e3*N*photon/HC*(R@g), S@g
    m = (x>=-160)&(x<=70)
    return x-x[m][S[2,m].argmax()], R[:2].mean(0), R[2], S[:2,m].mean(0), S[2,m]

def sister_film():
    """The 3-Br-MBA film: energy from its absorption peak (meV) and mean of four scans, baseline removed, sign reversed from R to S"""
    d, a = Z["film|br3|cd_R"].astype(float), Z["film|br3|absorbance"].astype(float); w = d[:, 0]; y = d[:, 1:].mean(1); y = -(y-y[(w > 540) & (w < 600)].mean()); q = (a[:, 0] > 470) & (a[:, 0] < 505); p = a[q][a[q][:, 1].argmax()]; x = 1e3*(1239.84/w-1239.84/p[0]); g = y/32980/p[1]*1e3
    return x, g
def film_half_height():
    """3-Br-MBA film: absorption points nearest half height on each side of the peak, and the first below it on the low side (meV)"""
    w, a = Z["film|br3|absorbance"].astype(float)[:, :2].T; p = w[np.where((w > 470) & (w < 505), a, 0).argmax()]; x = 1e3*(1239.84/w-1239.84/p); a = a/a[w == p][0]
    side = lambda s: x[np.where((s*x > 0) & (abs(x) < 150), abs(a-.5), 9).argmin()]; low = x[(x < 0) & (x > -150) & (a < .5)].max(); return dict(peak_nm=p, low=side(-1), high=side(1), first_below=low)
def sister(mesh=20, full=False):
    x, g = sister_film()
    if full:
        x0, _, n, _, b = film_spectrum("br3", mesh, 30., 2.55)
    else:
        grid = np.arange(-160., 131., 1.)
        _, n, _, b = spectra(f"br3|fix{mesh}|6", 30., 2.55, grid)
        x0 = grid-grid[b.argmax()]
    m = np.abs(x)<105
    c = np.interp(x[m],x0,n/b.max())
    return dict(scale=(c@g[m])/(c@c), explained=1-((c-g[m])**2).sum()/(g[m]**2).sum(), measured_peak=g[m].min(), calculated_peak=c.min())
def bromide_scan(full=False):
    """Mean squared sine of tilt (401 values), best amplitude at each and share of the squared film signal it explains."""
    fit = RUN["nea_film_fit"]
    if full:
        x0,s,n,a,b = film_spectrum("nea",20,49,3.16)
    else:
        grid = np.arange(-400.,400.,2.)
        s,n,a,b = spectra("nea|fix20|6",49,3.16,grid)
        x0 = grid-grid[b.argmax()]
    C = np.array([np.interp(fit["offsets_meV"],x0,r) for r in (n,s)])
    tilt = np.linspace(0,1,401)
    weights = np.column_stack((1-tilt,tilt))
    cross = weights @ fit["full_projected_signal" if full else "projected_signal"]
    norm = ((weights @ C)**2).sum(1)
    explained = cross**2 / norm / fit["squared_signal"]
    scale = cross/norm * (weights @ np.array([b,a])).max(1)
    return tilt, scale, explained
def tilted_bromide(full=False):
    tilt, scale, explained = bromide_scan(full); j = explained.argmax()
    return dict(tilt=tilt[j],scale=scale[j],explained=explained[j],explained_face_on_only=explained[0])

def near_gap(k):
    def total(field):
        r = sum(Z[f"band|{k}|{axis}|{field}"].astype(float) for axis in "xy")
        e = -.3 + .004*np.arange(len(r))
        return r[(e>-.05)&(e<.1)].sum()
    gap = RUN["band_integrals_1e6eV2"][k]["x"]["gap"]
    return 1e3*N*gap/HC*total("R")/total("S_E")

def oblique(index):
    s,n,a,b = spectra("t298|fix20|6")
    q = (np.sin(np.radians(60))/index)**2
    y = ((1-q)*n+q*s)/((1-q)*b+q*a).max()
    return dict(lower=y.max(),upper=y.min())

VERSIONS = [k for k in RUN["runs"] if k.split("|")[0] in ("t298", "t200", "t200_hn", "t100", "jana", "scan") and k.endswith("|fix20|6")]
PHOTON = dict(br3=2.55, nea=3.16, clbr=3.10, snr=2.74)           # assumed photon energies in eV; 2.45 for the other lead iodides
HAND = dict(clbr=-1, snr=-1)                                      # R crystals, reported as their S mirror images
def axes_spectra(k, width=40., photon=2.45):
    f = 1e3*N*photon/HC; D = {}
    for c, (e, r, s) in lines(k).items(): g = np.exp(-.5*((E[:, None]-e)/width)**2)/np.sqrt(2*np.pi)/(width/1e3); D[c] = f*(g@r)*1e-6, g@s
    return D
def mixture(D, w):
    """signal for light whose squared direction cosines on the crystal axes are w; also the position of its absorption peak"""
    R, S = (sum(a*D[c][i] for a, c in zip(w, "xyz")) for i in (0, 1)); return R/S.max(), int(S.argmax())
def partners(k, top=120., join=3.):
    """Group the excitons below top (meV) by energy, joining neighbours at most join (meV) apart, call a group cross-layer if more than 80% of its strength is polarised across the layers,
    and sum the side-on rotational strength of the two kinds. Signs are for the S crystal."""
    L = lines(k); h = HAND.get(k.split("|")[0], 1); big = max(L[c][2].max() for c in "xyz"); e = np.sort(np.concatenate([L[c][0][(L[c][0] < top) & (L[c][2] > .004*big)] for c in "xyz"]))
    groups = np.split(e, np.nonzero(np.diff(e) > join)[0]+1); out = dict(in_plane=0., cross_layer=0.); w = dict(in_plane=[0., 0.], cross_layer=[0., 0.])
    for g in groups:
        m = {c: (L[c][0] >= g[0]-.5) & (L[c][0] <= g[-1]+.5) for c in "xyz"}; S = {c: L[c][2][m[c]].sum() for c in "xyz"}; T = (S["x"]+S["y"]-S["z"])/2; total = sum(S.values())/2
        kind = "cross_layer" if T > .8*total else "in_plane"; out[kind] += h*(L["x"][1][m["x"]].sum()+L["y"][1][m["y"]].sum())/2; w[kind][0] += total*g.mean(); w[kind][1] += total
    if w["cross_layer"][1] < .02*w["in_plane"][1]: return None      # no separate bright cross-layer group: the tin iodide, where it mixes with the in-plane excitons
    return dict(out, gap=w["cross_layer"][0]/w["cross_layer"][1]-w["in_plane"][0]/w["in_plane"][1])
def cancellation(k, top=120.):
    """Side-on rotational strength of all excitons below top (meV), broadened by 2 meV: sum of the positive part, of the negative part, and what is left of the two"""
    L = lines(k); h = HAND.get(k.split("|")[0], 1); e = np.arange(-20., top+.1, 1.); p = np.zeros(len(e)); s = 0.
    for c in "xy": m = L[c][0] < top; s += h*L[c][1][m].sum()/2; p += h*(np.exp(-.5*((e[:, None]-L[c][0][m])/2)**2)@L[c][1][m])/(2*2*np.sqrt(2*np.pi))
    a, b = p[p > 0].sum(), p[p < 0].sum(); return dict(positive=a, negative=b, residue=abs(s)/max(a, -b))
def orientations():
    """sample orientations of six versions of the reference crystal, on a grid of direction cosines"""
    G = [(a, b, 1-a-b) for a in np.linspace(0, 1, 21) for b in np.linspace(0, 1-a, 21)]; out = dict(ceiling={}, red_side={}, random=0., control_tilt=0., oblique={})
    for w in (20, 30, 40, 50): out["ceiling"][str(w)] = max(np.abs(mixture(D, m)[0]).max() for D in (axes_spectra(k, w) for k in VERSIONS) for m in G)
    q = (np.sin(np.radians(60))/N)**2
    for k in VERSIONS:
        D = axes_spectra(k); out["red_side"][k] = {}
        for w in (40, 50): out["red_side"][k][str(w)] = min(y[p-63] for y, p in (mixture(axes_spectra(k, w), m) for m in G) if p >= 63)   # 63 meV below the absorption peak
        out["random"] = max(out["random"], mixture(D, (1/3, 1/3, 1/3))[0].max()); out["control_tilt"] = max(out["control_tilt"], mixture(D, (.1, .1, .8))[0].max())
        out["oblique"][k] = {n: [float(f(mixture(D, w)[0])) for f in (np.max, np.min)] for n, w in (("film", (q/2, q/2, 1-q)), ("toward_a", (q, 0, 1-q)), ("toward_b", (0, q, 1-q)))}
        out["oblique"][k] = {n: dict(lower=v[0], upper=v[1]) for n, v in out["oblique"][k].items()}
    return out
def in_plane(k):
    """splitting (meV) and strength ratio of the two excitons polarised in the layers, along a and along b"""
    v = {}
    for c in "xy": e, _, s = lines(k)[c]; m = (e > -1) & (e < 15); v[c] = np.average(e[m], weights=s[m]), s[m].sum()   # light along a sees b, and the reverse
    return dict(split=abs(v["x"][0]-v["y"][0]), ratio=max(v["x"][1], v["y"][1])/min(v["x"][1], v["y"][1]))
def gap_sensitivity():
    """lobe height of an equal and opposite pair whose strengths go as one over the gap, relative to a 34 meV gap"""
    x = np.arange(-300, 300, .25); g = lambda e: np.exp(-.5*(e/40)**2); h = {d: np.abs((g(x+d/2)-g(x-d/2))/d).max() for d in (2, 34, 50)}; return {str(d): h[d]/h[34] for d in (2, 50)}

def band_integrals():
    """Face-on band-edge integrals (1e-6 eV^2). ../04_crystals recomputes three from their lines. The other six are copied from runs.json."""
    v = RUN["face_on_band_integrals_1e6eV2"]; lines = json.loads((H.parent/"04_crystals/results.json").read_text()); same = dict(t298="full_intact_so25", t298_hn="hn_intact_so25", ours_relaxed="rel_intact_so25")
    for k, name in same.items(): assert round(v[k], 4) == lines[name], k
    return dict(recomputed_in_04_crystals={k: v[k] for k in same}, copied_from_runs_json={k: x for k, x in v.items() if k not in same})

def compute():
    out = dict(input_sizes=sizes(H, "lines.npz", "spectra_298K.npz", "film_spectra.npz", "spectra_clbr.npz", "runs.json", "t100_hn.json"), shape={k: reported(k) for k in RUN["runs"]}, pair={k: pair(k) for k in RUN["runs"]}, ceiling={k: ceiling(k) for k in RUN["runs"] if k.split("|")[0] in ("t298", "t200", "t200_hn", "t100", "jana", "scan")}, sister=sister(), face_on_band_integrals=band_integrals())
    out.update(orientations=orientations(), in_plane={k: in_plane(k) for k in RUN["runs"] if k.endswith("|fix20|6")}, gap_sensitivity=gap_sensitivity(), partners={k: v for k, v in ((k, partners(k)) for k in RUN["runs"] if k.endswith("|fix20|6")) if v}, cancellation={k: cancellation(k) for k in RUN["runs"] if k.endswith("|fix20|6")})
    out.update(nea=tilted_bromide(), sister24=sister(24),
               near_gap={k:near_gap(k) for k in RUN["band_integrals_1e6eV2"]},
               oblique={str(i):oblique(i) for i in (2.,2.6)},
               narrow={str(w):shape("t298|fix20|6",width=w)["side_high"] for w in (20,30)})
    x,s,n = full_reference()
    m = (x>=-150)&(x<=65)
    out["full"] = dict(sister=sister(full=True),sister24=sister(24,full=True),nea=tilted_bromide(full=True),
                       side_high=max(s[m]),side_low=min(s[m]),face=max(abs(n[m])),
                       side_105=np.interp(105,x,s),side_155=np.interp(155,x,s))
    with np.load(H/"spectra_clbr.npz") as z:
        e = 1000*(z["eV"]+z["binding_eV"][2])
    _,s,n = full_reference("spectra_clbr.npz",PHOTON["clbr"])
    m = (e>=-160)&(e<=70)
    out["full"]["clbr_ratio"] = max(abs(s[m]))/max(abs(n[m]))
    return out

def main():
    out = compute(); f = H/"results.json"
    if "--write" in sys.argv: f.write_text(json.dumps(rounded(out), indent=1)+"\n")
    bad = differences(out, json.loads(f.read_text()))
    if bad: sys.exit("Mismatch:\n"+"\n".join(bad[:10]))
    for k, v in out["shape"].items(): print("%-20s side-on %+.2f and %+.2f, face-on %+.3f" % (k, v["side_high"], v["side_low"], v["face"]))
    print("Direction checks passed: %d exciton runs, full-spectrum scores %.1f%% (iodide, unscaled), %.1f%% (bromide, fitted)" % (len(out["shape"]), 100*out["full"]["sister"]["explained"], 100*out["full"]["nea"]["explained"]))
if __name__ == "__main__": main()
