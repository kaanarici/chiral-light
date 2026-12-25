"""Draw Figure 2 from the forward solver and archived comparison fits."""
import csv
from verify import HERE, check_inband_cotton_and_real_mueller
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

def records(file):
    with (HERE / file).open() as stream:
        return list(csv.DictReader(stream))

ink, blue, orange, teal = '#16283b', '#275398', '#b04a18', '#00736f'
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 10, 'axes.titleweight': 'bold',
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': '#87939e',
                     'text.color': ink, 'axes.labelcolor': ink, 'legend.frameon': False,
                     'legend.fontsize': 8, 'ytick.labelsize': 8})
fig, (a,b,c) = plt.subplots(1, 3, figsize=(13.4, 4.15), layout='constrained')
for ax, title in zip((a,b,c), ('a   Simulated normal transmission', 'b   Simulated peak errors',
                              'c   Measured nanotube spectra')):
    ax.set_title(title, loc='left', pad=12)
    ax.grid(axis='y', color='#e2e8ed', lw=.6)
    ax.set_axisbelow(True)
lam, target, stack = check_inband_cotton_and_real_mueller(curves_only=True).T
a.plot(lam, 1000*target, color=blue, lw=2.3, label='Chiral target')
a.plot(lam, 1000*stack, color=orange, ls='--', lw=1.7, label='20 layers, K = 0')
a.set(xlim=(470,550), xlabel='Wavelength (nm)', ylabel=r'$(m_{03}+m_{30})/2$  ($10^{-3}$)')
cases = records('cotton_comparisons.csv')
y = np.arange(len(cases))[::-1]
x,z = np.array([[float(r[k]) for k in ('chiral_peak_error','homogeneous_fit_peak_error_45_wavelengths')] for r in cases]).T
b.hlines(y,x,z,color='#bfcdd8',lw=2)
b.scatter(x,y,color=blue,s=36,label='Chiral comparison')
b.scatter(z,y,facecolor='none',edgecolor=orange,lw=1.5,s=65,label='K = 0 slab, fitted')
b.axvline(.001, ls=':', color='#526679')
b.text(.0011, 5.46, 'Reference 0.001', fontsize=8)
b.set(xscale='log', yticks=y, yticklabels=[r['case'] for r in cases], ylim=(-.48,5.9),
      xlabel='Largest normalized Mueller difference')
films = records('nanotube_fits.csv')
y = np.arange(len(films))[::-1]
for name, color, marker, label in [('ordinary',orange,'o','K = 0 slab'), ('two',teal,'s','Two plates'),
                                  ('free_chiral',blue,'o','Free chiral fit'), ('three',ink,'|','Three plates')]:
    c.scatter([float(r[name]) for r in films], y, color=color, marker=marker,
              s=110 if marker=='|' else 40, label=label, lw=1.5 if marker=='|' else .5)
c.set(yticks=y, yticklabels=[r['spectrum'].replace('_um',' µm').replace('_domain2',', domain 2') for r in films],
      xlabel='RMS error in 15 normalized elements', xlim=(0,.145), ylim=(-.48,7.48))
for ax in (a,b,c):
    ax.legend(loc='upper center',bbox_to_anchor=(.5,-.18),ncol=2,columnspacing=1)
fig.savefig(HERE.parents[1]/'figures/02_inband_cotton_and_real_mueller.png', dpi=210)
