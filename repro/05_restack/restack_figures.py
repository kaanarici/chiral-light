"""Draw the six figures of article 05 into external/restack-figures."""
from graphics import plt,panel,save,BLUE,TEAL,ORANGE,PURPLE,INK,GREY
from restack_band import D
from restack_optics import turned
from twist_harmonic import ratio
from compute_rho_gap import cavity
from moo_data import load_mo
import csv,json
import numpy as np

def rows(key,**filters):
    return [r for r in csv.DictReader((D/(key+'.csv')).open()) if all(r[k]==str(v) for k,v in filters.items())]
def col(z,k):return np.array([float(t[k]) for t in z])
def two(t1,t2,height=2.16):
    fig,ax=plt.subplots(1,2,figsize=(6.22,height),gridspec_kw={'wspace':.35})
    for x,k,s in zip(ax,'ab',(t1,t2)):panel(x,k,s,x=-.21)
    return fig,*ax
def spectrum():
    fig,x,y=two('Working window, no allowance','Range over 36 wavelengths')
    z=rows('band');summary=json.loads((D/'band_summary.json').read_text())
    v=np.array([float(t['movement'] or 'nan') for t in z])
    x.plot(col(z,'nm'),v,'.-',color=ORANGE,ms=4)
    x.set(ylabel='Shift needed (degrees)',ylim=(0,15),xlabel='Wavelength (nm)',xticks=[500,550,600,650])
    ranges=[('Measured,\nno allowance',summary['working_window']['0'],ORANGE),('Measured,\nextra 0.05',summary['working_window']['0.05'],BLUE),
            ('Simulated,\nno allowance',[0,summary['simulated_largest']],TEAL)]
    for i,(label,(a,b),c) in enumerate(ranges):
        if b:y.plot([i,i],[a,b],color=c,lw=9,solid_capstyle='butt');y.text(i+.17,b,f'{b:.2f}°',va='top',fontsize=6.8);y.text(i+.17,a+.2,f'{a:.2f}°',va='bottom',fontsize=6.8)
        else:y.plot([i],[0],'o',color=c,ms=5,clip_on=False,zorder=5);y.text(i+.17,.15,'0°',va='bottom',fontsize=6.8)
    for u in (x,y):u.axhline(1.,color=INK,ls=':',lw=.85)
    y.set(xticks=range(3),xticklabels=[r[0] for r in ranges],xlim=(-.5,2.6),ylim=(0,15),ylabel='Shift needed (degrees)')
    y.tick_params(axis='x',labelsize=6.6,length=0)
    save(fig,'restack_band')

def theorem():
    fig,(x,y)=plt.subplots(1,2,figsize=(6.22,2.75),gridspec_kw={'wspace':.95,'width_ratios':[1,.92]})
    panel(x,'a','Contrast at opposite twists',x=-.24);panel(y,'b','Distance from sign reversal',x=-.72)
    names=[('two_sheets','Two sheets'),('reflected_power','Two sheets, reflected light'),('three_to_six_sheets','Three to six sheets'),
           ('fixed_thickness_patches','Fixed thickness patches'),('oblique_in_mirror_plane','Oblique, in mirror plane'),('centred_cone','Centred cone of rays'),
           ('one_degree_misplacement','One angle off by 1°'),('patch_weights_change','Patch weights change'),('tilted_single_ray','One ray tilted by 10°'),
           ('magnetized_sheets','Magnetized sheets'),('elliptical_light','Elliptical light'),('crossed_absorption_axes','No vertical mirror')]
    x.plot([-1,1],[1,-1],color=GREY,lw=.6,zorder=0)
    for i,(key,label) in enumerate(names):
        z=rows('mirror_points',case=key);c=BLUE if i<6 else ORANGE
        x.scatter(col(z,'plus'),col(z,'minus'),s=1.6,color=c,lw=0,alpha=.55,zorder=3 if i<6 else 2,label={0:'Mirror-related tests',6:'Changed comparisons'}.get(i))
        e=np.maximum(col(z,'even'),1e-18)
        y.scatter(e,i+np.linspace(-.3,.3,len(e)),s=1.2,color=c,lw=0,alpha=.55)
    x.set(xlim=(-1,1),ylim=(-1,1),xticks=[-1,0,1],yticks=[-1,0,1],xlabel=r'Contrast at $+\theta$',ylabel=r'Contrast at $-\theta$')
    x.set_box_aspect(1);x.set_anchor('N')
    x.legend(loc='upper right',fontsize=6.2,markerscale=4,borderpad=.25,handletextpad=.1,frameon=True,framealpha=1,edgecolor='none')
    y.set(xscale='log',xlim=(1e-18,2),ylim=(11.6,-.6),yticks=range(12),yticklabels=[n[1] for n in names],xticks=[1e-15,1e-10,1e-5,1],
          xlabel=r'Even part, $|C(+\theta)+C(-\theta)|/2$')
    y.tick_params(axis='y',length=0,labelsize=6.6);y.grid(axis='y',visible=False);y.minorticks_off()
    save(fig,'mirror_theorem')

def polymer():
    z=np.load(D.parents[2]/'05_hardware/pedot_ccby.npz')
    w,a,c=z['grid_nm'],z['angles_deg'],100*z['extinction']
    fig,x,y=two('Measured at opposite twists','Even and odd parts')
    for t,s in [(15,PURPLE),(30,BLUE),(45,TEAL),(60,ORANGE)]:
        p,m=c[:,a==t].ravel(),c[:,a==-t].ravel()
        x.plot(w,p,color=s,label=f'±{t}°');x.plot(w,m,color=s,ls='--')
        y.plot(w,(p-m)/2,color=s);y.plot(w,(p+m)/2,color=s,ls=':',lw=1.4)
    x.axhline(0,color=GREY,lw=.6)
    x.set(xlabel='Wavelength (nm)',ylabel='Transmission contrast (%)',ylim=(-5.6,4))
    x.legend(loc='lower center',ncol=4,fontsize=6.5,columnspacing=.8,handlelength=1.1)
    y.plot([],[],color=INK,label='Odd');y.plot([],[],color=INK,ls=':',lw=1.4,label='Even')
    y.set(xlabel='Wavelength (nm)',ylabel='Transmission contrast (%)',ylim=(-.6,4));y.legend(loc='upper left')
    save(fig,'polymer_mirror')

def calculated_roots():
    tensor=load_mo()['fig1B'];out=[]
    for order in json.loads((D.parents[2]/'05_hardware/results.json').read_text())['second_tensor_and_pedot']['second_tensor']['orders'].values():
        out+=[q['abs_rho'] for q in order['anchors'].values()]
    for nm in (600,650):
        n=np.sqrt([np.interp(nm,tensor[:,0],tensor[:,k]+1j*tensor[:,k+1]) for k in (1,3)])
        out+=[abs(cavity(n,nm,d,1.)[0]) for d in ((70,230),(230,70))]
    return min(out),max(out)
def alternatives():
    fig,x,y=two('Fixed weights, labelled zero','Three models after a 90° turn')
    for nm,c in [(600,BLUE),(650,ORANGE)]:
        z=json.loads((D/'proof.json').read_text())['rho_floor'][str(nm)]
        x.plot([float(t) for t in z],list(z.values()),'.-',color=c,label=f'Lower bound, {nm} nm')
    # Calculated roots at 600 and 650 nm, both tensors and both flake orders (Table S5)
    x.axhspan(*calculated_roots(),color=GREY,alpha=.45,lw=0,label='Calculated, 70 and 230 nm')
    x.set(ylim=(0,1),xlabel='Extra contrast allowance',ylabel=r'Cavity root $|\rho|$')
    x.legend(loc='lower left',bbox_to_anchor=(0,.13),fontsize=6.3,borderpad=.1)
    saved={v['case']:v for v in json.loads((D/'examples.json').read_text()) if 'coefficients' in v}
    a=np.arange(-90,90,.25)
    y.plot(a,ratio(saved['general']['coefficients'],a),color=INK,ls='--',lw=.9,zorder=5,label='All three before the turn')
    for mode,c,label in [('general',BLUE,'Circular, general entrance element'),('0.21',ORANGE,'Elliptical, origin shifted'),('gain',TEAL,'Elliptical, unequal gains')]:
        y.plot(a,turned(saved[mode],a),color=c,label=label)
    for v in (-45,45):y.axvline(v,ls=':',color=GREY,lw=.9)
    y.set(xlim=(-90,90),ylim=(-1.36,.86),xticks=[-90,-45,0,45,90],xlabel='Relative twist (degrees)',ylabel='Contrast at 650 nm')
    y.legend(loc='lower left',fontsize=6.1,borderpad=.1,labelspacing=.15)
    save(fig,'restack_alternatives')

def cnt():
    fig,x,y=two('Two layers at 45°','What a face average can hide')
    z=rows('cnt_band');e=col(z,'energy')
    for k,c,lab in [('observed45',INK,'Measured'),('front45',BLUE,'Calculated, front'),('mean45',ORANGE,'Calculated, face mean')]:
        x.plot(e,col(z,k),color=c,label=lab)
    x.legend(loc='upper left',fontsize=6.6);x.set(xlabel='Energy (eV)',ylabel='Ellipticity (mdeg/nm)')
    q=json.load(open(D/'cnt.json'));a=np.array([15,45,60])
    l=q['opposite']
    y.axhline(0,color=GREY,lw=.6)
    for k,c,lab in [(0,BLUE,'Front'),(1,ORANGE,'Back')]:
        y.scatter(a,np.array(l['faces'])[:,k],s=20,color=c,label=lab)
    y.scatter(a,q['y'][:3],color=INK,marker='D',s=15,label='Mean')
    y.set(xlim=(10,65),ylim=(-1150,850),xticks=[15,30,45,60],xlabel='Labelled twist (degrees)',ylabel='Ellipticity (mdeg/nm)')
    y.legend(loc='lower center',ncol=3,fontsize=6.5,handletextpad=.08,columnspacing=.5)
    save(fig,'restack_cnt')

def workbooks():
    fig,x,y=two('Single-layer phase','Workbook and printed curves')
    source=json.loads((D/'source.json').read_text())
    errors=[source['fig2'][k]['rms'] for k in ('unshifted','shifted')]
    bars=x.bar(['Same row','Three-row shift'],errors,color=[ORANGE,TEAL],width=.56)
    x.set(yscale='log',ylim=(1e-9,1),ylabel='RMS difference (rad)')
    x.bar_label(bars,labels=[f'{v:.2g}' for v in errors],padding=3,fontsize=7)
    for k,c in [('C',ORANGE),('D',TEAL)]:
        y.plot([32,52,70],[source['fig4'][k+str(t)]['miss'] for t in (32,52,70)],
               'o-',ms=4,color=c,label='Fig. 4'+k.lower())
    y.set(xticks=[32,52,70],ylim=(-4,60),xlabel='Colour threshold',ylabel='Readings outside, of 58')
    y.legend(loc='center')
    save(fig,'restack_audit')
if __name__=='__main__':
    theorem();polymer();spectrum();alternatives();cnt();workbooks()
