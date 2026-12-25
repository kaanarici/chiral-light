"""Shared plotting conventions for print. No resampling of measured signals."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'
FIG=ROOT.parents[1]/'external'/'restack-figures'
FIG.mkdir(parents=True,exist_ok=True)
INK='#152F3A'
BLUE='#156596'
TEAL='#007E71'
ORANGE='#C65528'
GOLD='#B1780D'
PURPLE='#794384'
GREY='#6D7B81'
GRID='#DCE2E4'
plt.rcParams.update({'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans','font.size':8.1,
     'axes.edgecolor':'#64747A','axes.labelcolor':INK,'text.color':INK,'xtick.color':INK,'ytick.color':INK,
     'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,
     'axes.axisbelow':True,'xtick.major.width':.65,'ytick.major.width':.65,'xtick.major.size':2.7,
     'ytick.major.size':2.7,'xtick.labelsize':7.6,'ytick.labelsize':7.6,'legend.fontsize':7.35,
     'axes.labelsize':8.,'legend.frameon':False,'axes.labelpad':3.0,'legend.handlelength':1.7,
     'legend.handletextpad':.5,'legend.columnspacing':1.15,'lines.linewidth':1.25,
     'axes.prop_cycle':plt.cycler(color=[BLUE,ORANGE,TEAL,PURPLE,GOLD,GREY])})


def table(n,**f):
    with open(OUT/(n+'.csv')) as file:
        return [r for r in csv.DictReader(file) if all(r[k]==str(v) for k,v in f.items())]


def arr(rows,*keys):
    return np.array([[float(r[k]) for r in rows] for k in keys])


def panel(ax,letter,title=None,x=-.18,y=1.055):
    ax.text(x,y,letter,transform=ax.transAxes,ha='left',va='bottom',fontsize=10.2,fontweight='bold')
    if title:ax.text(0,y,title,transform=ax.transAxes,ha='left',va='bottom',fontsize=8.25,fontweight='bold')
    ax.grid(axis='y',lw=.45,color=GRID)


def save(fig,name):
    fig.savefig(FIG/(name+'.pdf'),bbox_inches='tight',pad_inches=.035,
                metadata={'CreationDate':None,'ModDate':None,'Creator':'Matplotlib'})
    fig.savefig(FIG/('05_'+name+'.png'),dpi=400,metadata={'Title':name},bbox_inches='tight',pad_inches=.035)
    plt.close(fig)
