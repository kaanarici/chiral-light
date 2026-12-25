"""Other explanations on the same spectra, and the predicted 60 degree test. CD in mdeg, (S-R)/2, mean of six
aligned columns per preparation (the control has five distinct ones). A holds the separate Fig. 4 absorbance, mean of R and S."""
from tables import *
from scipy.optimize import least_squares
LOBES = (I500, I516)
MDEG = 32980

def measured():
    return {k: dict(at500=[mean[k][I500], sd[k][I500]], at516=[mean[k][I516], sd[k][I516]], tail=mean[k][300:].mean(),
                    flip=abs(T['flip_'+k][180:231, 4:]).max(), absorbance=A[k][I500]) for k in 'CMH'}

def position_needed():
    """Where the mdeg signal of M sits between C and H, at 500 and at 516 nm separately, if one linear tilt law holds.
    Percentiles from resampling the six columns of each preparation."""
    rng = np.random.default_rng(0)
    t = []
    for _ in range(4000):
        b = {k: aligned[k][:, rng.integers(0, 6, 6)].mean(1)[list(LOBES)] for k in 'CMH'}
        t.append((b['M']-b['C'])/(b['H']-b['C']))
    return np.percentile(t, [50, 2.5, 97.5], axis=0).T.tolist()

def singles():
    """Linear dichroism needed at 500 nm for modulator errors of 2, 1 and 0.5%, and the tail scaled as wavelength**-4 from 650 nm."""
    return dict(linear_dichroism=[mean['H'][I500]/MDEG/e for e in (.02, .01, .005)],
                scattering={k: [mean[k][300:].mean()*(650/x)**4 for x in (500, 516)] for k in 'MH'})

def gaps_alone():
    """Clear area that would dilute the control down to 19 mdeg if its true 500 nm signal were that of M or H."""
    t = 10**-A['C']
    cd = {k: (T['CD_'+k][:, 2]-T['CD_'+k][:, 1])/2 for k in 'CMH'}
    out = dict(ceiling_percent=100*t.min(), ceiling_nm=int(nm[t.argmin()]))
    for k in 'MH':
        f = t[I500]*(1-cd['C'][I500]/cd[k][I500])
        out[k] = dict(clear_percent=100*f, predicted_516=cd['C'][I516]*t[I516]/(t[I516]-f))
    return out

def ranking():
    y = np.array([[mean[k][i] for i in LOBES] for k in 'CMH'])
    s = np.array([[sd[k][i] for i in LOBES] for k in 'CMH'])
    tilt = lambda t: lambda x: [x[:2], x[:2]+t*(x[2:]-x[:2]), x[2:]]
    models = dict(tilt_linearized=(tilt(.309), [19, 3, 570, -250]), tilt_picture=(tilt(.728), [19, 3, 570, -250]),
                  intrinsic_one_shape=(lambda x: [x[3]*x[:2], x[2]*x[:2], x[:2]], [570, -250, .3, .03]),
                  intrinsic_own_shape_in_C=(lambda x: [x[3:], x[2]*x[:2], x[:2]], [570, -250, .3, 19, 3]))
    out = {}
    for name, (f, x0) in models.items():
        r = least_squares(lambda x: ((np.array(f(x))-y)/s).ravel(), x0, x_scale=np.abs(x0))
        out[name] = 2*r.cost+len(x0)*np.log(6)
    return out

def oblique(textures):
    """Control and 1.0 M at 60 degrees outside the film, linear tilt law fixed by the normal-incidence values.
    A linear extrapolation in mdeg, with no path-length or Fresnel correction."""
    rows = []
    for cos2 in textures:
        slope = (mean['H'][I500]-mean['C'][I500])/(cos2[2]-cos2[0])
        edge = mean['C'][I500]-slope*cos2[0]
        for n in (2.0, 2.3, 2.6):
            s2 = (np.sin(np.radians(60))/n)**2
            C, H = (edge+slope*(u*(1-s2)+(1-u)/2*s2) for u in (cos2[0], cos2[2]))
            rows.append(dict(index=n, angle_in_film=float(np.degrees(np.arcsin(s2**.5))), C=C, H=H,
                             face_on=edge+slope, edge_on=edge))
    return rows
