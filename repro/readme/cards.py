"""Draw the five README cards from the results in this folder: python3 -B repro/readme/cards.py"""
import json,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from pathlib import Path
from PIL import Image,ImageDraw
R=Path(__file__).resolve().parents[1]; O=R.parent/'figures/readme'
BG,GOLD,BLUE,INK,MUT,LINE='#0b0d22','#ffa630','#58a6ff','#f2f3fa','#a3a8c3','#2a2e52'
plt.rcParams.update({'font.family':['Helvetica Neue','Arial','DejaVu Sans'],'font.size':17,'axes.edgecolor':LINE,'xtick.color':MUT,'ytick.color':MUT,'axes.labelcolor':MUT,'text.color':INK,'axes.spines.top':False,'axes.spines.right':False})
def card():
    f=plt.figure(figsize=(8,5),dpi=150,facecolor=BG); a=f.add_axes([.13,.17,.81,.74],facecolor=BG); a.tick_params(length=0); return f,a
def tag(f,s): f.text(.965,.935,s,color=MUT,ha='right',va='center',fontsize=14)
def glow(a,x,y,c,lw=4):
    for w,al in ((18,.05),(12,.08),(8,.13)): a.plot(x,y,color=c,lw=w,alpha=al,solid_capstyle='round')
    a.plot(x,y,color=c,lw=lw,solid_capstyle='round')
def save(f,n):
    f.savefig(O/f'{n}.png',facecolor=BG); plt.close(f); im=Image.open(O/f'{n}.png').convert('RGBA'); s=4; m=Image.new('L',(im.width*s//2,im.height*s//2),0); ImageDraw.Draw(m).rounded_rectangle((0,0,m.width-1,m.height-1),56,fill=255); im.putalpha(m.resize(im.size,Image.LANCZOS)); im.quantize(256,method=Image.Quantize.FASTOCTREE).save(O/f'{n}.png',optimize=True)
# 04: side-on against face-on
z=np.load(R/'06_direction/spectra_298K.npz'); E=(z['eV']+z['binding_eV'][0])*1e3; w=(E>=-160)&(E<=120); E=E[w]; g=1e3*2.2*2.45/1973.269804  # rows of R and S: light along x, y, z
Rs,Ss=((z[k][0]+z[k][1])/2 for k in 'RS'); side=g*Rs[w]/Ss[w].max(); face=g*z['R'][2][w]/z['S'][2][w].max(); print('side-on',side.max().round(3),side.min().round(3),'face-on',np.abs(face).max().round(3))
f,a=card(); a.axhline(0,color=LINE,lw=1.5); glow(a,E,side,GOLD); glow(a,E,face,BLUE); a.set_xlim(-160,120); a.set_ylim(-.85,1.08); a.set_yticks([-.5,0,.5,1],['−0.5','0','+0.5','+1']); a.set_xticks([-100,0,100],['−100','0','+100']); a.set_xlabel('photon energy from the lowest exciton (meV)'); a.set_ylabel('signal (parts per thousand)')
i=int(np.argmax(side)); a.text(30,.62,'light from the side\n(two-axis average)',color=GOLD,linespacing=1.35,weight='bold',va='center'); a.text(-152,-.13,'light through the face',color=BLUE,weight='bold'); tag(f,'calculated'); save(f,'hidden')
# 03: what twisting the crystal reaches against the film
s=json.load(open(R/'03_texture_reading/calculated_sheets.json'))['results']; m=max(s['largest_cd500']['H '+t] for t in ('t298','t200','t200_hn','t100')); x=max(v for k,v in s['largest_cd500'].items() if k[0]=='H'); q=s['measured_cd500']['H']; print('amplified',m,x,q)
f,a=card(); a.set_position([.06,.17,.88,.74]); a.spines['left'].set_visible(False)
for y,v,c,t in ((2,q,GOLD,'1.0 M gel preparation, measured mean (Lee et al.)'),(1,x,BLUE,'largest from twisted-sheet model, relaxed structures'),(0,m,BLUE,'largest from twisted-sheet model, measured structures')): a.barh(y,v,.34,color=c); a.text(0,y+.27,t,color=INK,va='bottom'); a.text(v+10,y,f'{v:.0f}',color=c,weight='bold',va='center')
a.set_yticks([]); a.set_ylim(-.4,2.75); a.set_xlim(0,660); a.set_xticks([0,200,400,600]); a.set_xlabel('circular dichroism at 500 nm (mdeg)'); a.text(655,0,'model films up to 500 nm\nthick, on bare glass',color=MUT,ha='right',va='center',fontsize=14,linespacing=1.35); tag(f,'measured and calculated'); save(f,'amplified')
# 02: the growth test
v=json.load(open(R/'02_chiral_optics/results.json'))['causal']['D2']; P=v['curves']['prefix_peak']
d=np.cumsum(v['depth'])
f,a=card(); glow(a,d,P,GOLD,3.4); a.plot(d,P,'o',color=GOLD,ms=8,mec=BG,mew=1.5); a.plot(d[-1],P[-1],'o',color=BLUE,ms=15,mec=BG,mew=2); a.set_yscale('log'); a.set_ylim(1.2e-5,.4); a.set_yticks([1e-4,1e-2],['0.0001','0.01']); a.minorticks_off(); a.set_xlim(0,114); a.set_position([.17,.17,.77,.74]); a.set_xlabel('film thickness during simulated growth (nm)'); a.set_ylabel('largest difference in light fields'); a.text(4,.19,'while growing',color=GOLD,weight='bold'); a.text(d[-1]-5,P[-1]*1.05,'finished film',color=BLUE,weight='bold',ha='right',va='center'); print('growth',max(P),min(P[:-1]),P[-1]); tag(f,'simulated'); save(f,'impostor')
# 05: measured spectra of stretched-polymer films, Duan, Chen and Jonsson, CC BY 4.0
z=np.load(R/'05_hardware/pedot_ccby.npz'); nm,an,X=z['grid_nm'],z['angles_deg'],z['extinction']*1e2; f,a=card(); a.axhline(0,color=LINE,lw=1.5)
for j,q in enumerate(an): glow(a,nm,X[:,j],GOLD if q>0 else BLUE,2.6)
top=np.abs(X).max(); a.set_xlim(nm[0],nm[-1]); a.set_ylim(-1.32*top,1.32*top); a.set_xlabel('wavelength (nm)'); a.set_ylabel('left minus right, share of total (%)'); a.text(nm[0]+8,1.12*top,'twisted by +15° to +60°',color=GOLD,weight='bold'); a.text(nm[0]+8,-1.22*top,'twisted by −15° to −60°',color=BLUE,weight='bold'); print('twist',an,top, 'largest even part',np.abs(X+X[:,::-1]).max()/2); tag(f,'measured'); save(f,'twist')
# 01: one dot per hundred patterns
s=json.load(open(R/'01_opxrd/reproduce_summary.json')); bad=29105+s['archive_subsets']['LBNL-B']; n=round(s['archive_entries']/100); k=round(bad/100); print('archive',bad,s['archive_entries'],n,k); w=37; f,a=card(); a.set_position([.05,.05,.9,.76]); a.axis('off'); x=np.arange(n)
order=np.arange(n)//25,np.arange(n)%25; a.scatter(order[0],-order[1],s=52,c=[GOLD if i<k else '#3b4170' for i in x]); a.set_xlim(-.8,37.8); a.set_ylim(-24.9,.9); f.text(.055,.9,'57,870 patterns stored on a mismatched scale',color=GOLD,weight='bold'); f.text(.055,.845,'out of 92,552 in the archive. Each dot is about 100 patterns.',color=MUT,fontsize=14); save(f,'archives')
