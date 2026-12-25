"""Static figures from the reported records, no model fitting."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import PercentFormatter, FixedLocator
import numpy as np
from causal_impostor import target
from hard_benchmark import interval

ink,teal,amber,blue,slate = '#16283b','#00736f','#b04a18','#275398','#526679'
plt.rcParams.update({'font.size':9,'axes.titlesize':10,'axes.titleweight':'bold',
    'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':'#87939e','axes.linewidth':.7,'lines.linewidth':1.55,
    'text.color':ink,'axes.labelcolor':ink,'xtick.color':slate,'ytick.color':slate,
    'axes.titlecolor':ink,'legend.frameon':False,'legend.fontsize':8,'legend.handlelength':2.,
    'xtick.labelsize':8,'ytick.labelsize':8,'mathtext.fontset':'dejavusans'})


def axis(ax,title):
    ax.set_title(title,loc='left',pad=10)
    ax.grid(axis='y',color='#dce4e9',lw=.6)
    ax.set_axisbelow(True)


def save(f,name):
    f.savefig(name+'.png',dpi=320,facecolor='white')
    plt.close(f)


def causal(r):
    f,((a,b),(c,d))=plt.subplots(2,2,figsize=(8.1,5.8))
    f.subplots_adjust(left=.10,right=.976,top=.925,bottom=.095,wspace=.32,hspace=.52)
    v = r['curves']
    nm = np.array(v['nm'])
    trace = target(nm)[:,:3,3:].trace(axis1=-2,axis2=-1)/1j
    axis(a,'a   Intrinsic target')
    a.plot(nm,trace.real*1e3,c=blue,label='Real')
    a.plot(nm,trace.imag*1e3,c=amber,ls='--',label='Imaginary')
    a.set(ylabel=r'Trace of $K$  ($10^{-3}$)',xlabel='Wavelength (nm)',xlim=(435,699))
    a.legend(loc='center left')
    axis(b,'b   Finished film')
    for key,color,name,style in [('normal',amber,'Normal','-'),('diagonal',blue,'45° azimuth','--'),
                                ('peak',teal,'Fitted azimuths','-'),('rms',slate,'Fitted RMS',':')]:
        b.semilogy(nm,v[key],color=color,label=name,ls=style)
    b.set(xlabel='Wavelength (nm)',ylabel=r'Field error  $|\Delta S|$',ylim=(2e-6,7e-3),xlim=(435,699))
    b.legend(loc='center',bbox_to_anchor=(.5,.49),ncol=2,columnspacing=1.,handlelength=1.6)
    axis(c,'c   Dielectric stack')
    end = np.cumsum(r['depth'])
    angles = np.rad2deg(np.array(r['parameters'])[:,-2])
    angles = (angles+90)%180-90
    c.bar(end-np.array(r['depth'])/2,angles,width=r['depth'],color=np.where(angles>0,blue,amber),
          linewidth=.6,edgecolor='white')
    c.axhline(0,lw=.65,c=slate)
    c.set(xlim=(0,108),ylim=(-90,90),yticks=[-90,-45,0,45,90],xlabel='Deposited thickness (nm)',ylabel='First axis (degrees)')
    axis(d,'d   Matched growth stops')
    d.semilogy(end,v['prefix_peak'],color=teal,marker='o',ms=3.3)
    d.scatter(end[-1],v['prefix_peak'][-1],color=amber,s=25,zorder=4)
    d.annotate('Finished pair',xy=(end[-1],v['prefix_peak'][-1]),xytext=(48,1.1e-4),
               color=amber,fontsize=8,arrowprops=dict(arrowstyle='->',color=amber,lw=.8))
    d.set(xlim=(0,113),ylim=(1.6e-5,.15),xlabel='Deposited thickness (nm)',ylabel=r'Peak $|\Delta S|$')
    save(f,'causal_impostor_spectra')


def benchmark(b,pitch):
    f = plt.figure(figsize=(8.1,6.1))
    gs = f.add_gridspec(2,2,left=.117,right=.973,top=.927,bottom=.094,hspace=.52,wspace=.35,
                        height_ratios=[1,.94])
    labels = ['Local K','Default','Twist']
    for i,p in enumerate(['finished','growth']):
        ax = f.add_subplot(gs[0,i])
        block = b['main'][p]
        counts = np.array(block['confusion'])
        assert counts[:,3].sum()==0
        ax.imshow(counts[:,:3],vmin=0,vmax=80,cmap=LinearSegmentedColormap.from_list('cells',['#f1f6f7',teal]),aspect='auto')
        ax.set_title(('a   Finished film' if i==0 else 'b   Growth')+f"   ·   {block['correct']}/240",loc='left',pad=10)
        ax.set(xticks=range(3),xticklabels=labels,yticks=range(3),yticklabels=['Local K','LD–LB','Twist'],xlabel='Decision')
        if i==0:
            ax.set_ylabel('Simulated class')
        ax.tick_params(length=0,pad=5)
        for y in range(3):
            for x in range(3):
                n = counts[y,x]
                ax.text(x,y,str(n),ha='center',va='center',fontsize=12,color='white' if n>43 else ink)
        for spine in ax.spines.values():
            spine.set_visible(False)
    a = f.add_subplot(gs[1,0])
    axis(a,'c   False local K calls on weak twists')
    for j,(p,c,name) in enumerate([('finished',amber,'Finished'),('growth',teal,'Growth')]):
        for i,key in enumerate(['weak','weak_low','weak_high']):
            row = b[key][p]['calls']
            y = row['k']/row['n']
            x = i+(j-.5)*.23
            a.errorbar(x,y,yerr=np.abs(np.array(row['ci95'])-y)[:,None],color=c,fmt='o',capsize=3,
                       markersize=5,lw=1.2,label=name if i==0 else None)
    a.set(xticks=range(3),xticklabels=['All','3–12','12–80'],xlabel='Total twist magnitude (mrad)',
          ylim=(-.025,.58),xlim=(-.44,2.44))
    a.yaxis.set_major_formatter(PercentFormatter(1))
    a.legend(loc='upper left',handlelength=1)
    d = f.add_subplot(gs[1,1])
    axis(d,'d   Growth calls on stepped helices')
    h = [r['pitch'] for r in pitch]
    z = np.array([r['twist']/len(r['calls']) for r in pitch])
    ci = np.array([interval(r['twist'],len(r['calls']))['ci95'] for r in pitch]).T
    d.set_xscale('log')
    d.errorbar(h,z,yerr=abs(ci-z),fmt='o-',ms=4,c=teal,capsize=2,elinewidth=1,lw=1.2)
    d.yaxis.set_major_formatter(PercentFormatter(1))
    ticks = [20,40,80,160,320,640]
    d.xaxis.set_major_locator(FixedLocator(ticks))
    d.set(xticks=ticks,xticklabels=ticks,ylim=(-.05,1.07),xlabel='Full helical pitch (nm)',ylabel='Called twist')
    d.minorticks_off()
    d.set_xlim(16,805)
    save(f,'hard_benchmark_comparison')


if __name__=='__main__':
    r = json.load(open('results.json'))
    causal(r['causal']['D2'])
    benchmark(r['benchmark']['summary'],r['pitch'])
