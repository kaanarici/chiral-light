import math
import sys

import numpy as np
from .common import HERE, data, fmt, rows, values

sys.path.insert(0,str(HERE/'05_restack'))
from compute_rho_gap import CITED,cavity


def span(x):
    x=np.ravel(x); return min(x),max(x)


def twists(m,s):
    folder,path='05_hardware','05_restack/results/restack'
    hw=data(folder); fits=data(folder,'fits.json'); z=fits['zhang']; archived=fits['archived_only']

    # Random stacks
    mirror=data(path,'mirror.json')
    inside=[k for k,r in mirror.items() if r.get('inside')]
    outside=[k for k,r in mirror.items() if r.get('inside') is False]
    total=sum(mirror[k]['stacks'] for k in inside); worst=max(mirror[k]['max_even'] for k in inside)
    assert worst<3e-13 and len(inside)==len(outside)==6
    m.paragraph('Two non-chiral anisotropic sheets stacked',f'{total}','3e-13')
    reflect=mirror['two_sheets']['reflectance_median_max'][0]
    m.paragraph('We tested the theorem and',math.floor(100*reflect),total,*fmt('.1e',worst),1,
                *fmt('.3f',mirror['one_degree_misplacement']['median_even'],mirror['crossed_absorption_axes']['median_even']))
    m.paragraph('**Figure 1.',400,mirror['two_sheets']['stacks'])
    assert len(rows(path+'/mirror_points.csv'))==12*400
    order=['two_sheets','reflected_power','three_to_six_sheets','fixed_thickness_patches','oblique_in_mirror_plane','centred_cone',
           'one_degree_misplacement','patch_weights_change','tilted_single_ray','magnetized_sheets','elliptical_light','crossed_absorption_axes']
    for i,k in enumerate(order,1):
        r=mirror[k]; even=values(r,'median_even max_even')
        s.row(1,i,*fmt('.3f',r['median_abs_contrast']),*(fmt('.1e',*even) if r['inside'] else fmt('.4f',even[0])+fmt('.3f',even[1])),start=2)
    law=mirror['angular_law']; assert max(values(law,'max_error max_error_without_reflection'))<3e-15
    s.paragraph('Every pair with',law['stacks'],'3e-15')
    assert max(mirror['solver'].values())<1e-13

    # Flake order and twist origin
    extra=archived['joint_order_and_agnw']; origin=extra['beam_order_and_s20_origin']; panels=origin['panels']
    for i,k in enumerate(['3d','4c','S18d','S20b','S20c'],1):
        r=panels[k]['crossed' if i>3 else 'parallel']
        s.row(2,i,*fmt('.4f' if i==1 else '.3f',r['thin']),*fmt('.3f',origin['thick_first_free_sign'][k],r['thick']),start=2)
    thin={k:panels[k]['crossed' if k[:3]=='S20' else 'parallel']['thin'] for k in panels}
    factor=min(origin['thick_first_free_sign'][k]/thin[k] for k in thin)
    pair=origin['paired_forward_backward_free_sign']
    s.paragraph('In all five comparisons',f'{math.floor(10*factor)/10}',*fmt('.3f',*(pair[k][t] for k in ('3d','S18d') for t in ('thin','thick')),
                thin['4c'],panels['4c']['crossed']['thin'],thin['S20b'],panels['S20b']['parallel']['thin'],thin['S20c'],panels['S20c']['parallel']['thin']))

    # Published scans
    # Quoted from Fig. S20 of Zhang et al. compute_rho_gap.py ties them to the floors and, after --extract, to the figure.
    contrasts=lambda nm: fmt('+.3f',*CITED[int(nm)])
    m.paragraph('Two non-chiral anisotropic sheets stacked',*fmt('.1f',100*hw['second_tensor_and_pedot']['pedot_ccby']['extinction']['even_over_odd']),*contrasts('600'))
    metal=extra['silver_nanowires_derived_only']; materials=hw['second_tensor_and_pedot']; polymer=materials['pedot_ccby']
    blue,edge,red=values(metal,'blue_shift_range_deg blue_370_nm_shift_deg red_shift_range_deg')
    chu=fits['chu']['ranges']
    ratio,(even,odd),zero=z['measured']['ratio'],values(z['measured'],'even odd'),z['measured']['zero']
    transmitted,reflected=polymer['extinction'],polymer['reflection']
    m.paragraph('The polymer data of Duan',490,850,*fmt('.1f',100*transmitted['even_over_odd'],100*reflected['even_over_odd']))
    shifts=[span(transmitted['witness_shifts_deg']),chu['free_zero'],(*blue,*red),span([z['markers'][f'experiment {n}'] for n in (600,650)])]
    ratios=[[transmitted['even_over_odd']],[fits['chu']['ratio']],values(metal,'blue_even_over_odd red_even_over_odd'),[ratio]]
    for i,(r,t) in enumerate(zip(ratios,shifts,strict=True),1):
        shown=fmt('.1f' if i==4 else '.2f',*t)
        if i==3: shown[2:2]=[*fmt('.2f',edge),round(metal['blue_nm'][-1])]
        m.row(1,i,*fmt('.3f',*r),*shown,start=2)
    offsets=sorted(map(abs,chu['origin']))
    m.paragraph('Table 1 adds',*fmt('.3f',fits['chu']['ratio']),200,800,500,750,*fmt('.1f',*offsets),*fmt('.2f',shifts[1][1]),
                *fmt('.1f',shifts[2][1]),370,*fmt('.1f',edge,*shifts[2][2:]))
    band=rows(path+'/band.csv'); brackets=data(path,'band_summary.json')
    fixed,wide=(brackets['working_window'][k] for k in ('0','0.05')); above=brackets['above_one_degree_with_0_05']
    s.paragraph('- **Metal-organic framework',*fmt('.3f',fits['chu']['ratio']),65960,fmt('.2f',100*fits['chu']['spread'])[0],fits['chu']['floor_mdeg'],*fmt('.1f',*chu['labelled_zero']),*fmt('+.1f',max(chu['origin']),min(chu['origin'])),*fmt('.2f',*chu['free_zero']),
                *fmt('+.1f',fits['chu']['shared'][0]),73,440,800,*fmt('.3f',*fits['chu']['shared'][1:]),*fmt('.1f',chu['swapped_45'][0]))
    bundled=np.load(HERE/'05_hardware/pedot_ccby.npz')
    def full(a):
        a,b=a[:,:4],a[:,4:][:,::-1]; return np.sqrt(np.mean((a+b)**2)/np.mean((a-b)**2))
    s.paragraph('- **Stretched PEDOT',*fmt('.4f',transmitted['even_over_odd']),transmitted['n'],*fmt('.4f',reflected['even_over_odd']),reflected['n'],
                *fmt('.4f',full(bundled['extinction']),full(bundled['reflection'])),*fmt('.3f',max(transmitted['witness_shifts_deg'])))
    s.paragraph('- **Silver nanowires',262,1001,664.4,716.6,*fmt('.3f',metal['red_even_over_odd'],*(metal['red_even_over_odd_by_pair'][k] for k in ('25','45'))),157,401,370,423.4,
                *fmt('.4f',metal['blue_even_over_odd']),*fmt('.3f',metal['red_even_over_odd_all_rows'],metal['blue_even_over_odd_all_rows']))
    s.paragraph('- **Restacked',*fmt('.4f',even),*fmt('.3f',odd,ratio),*contrasts('600'),*contrasts('650'),*fmt('.2f',*(z['markers'][f'experiment {n}'] for n in (600,650))))
    s.row(3,1,*fmt('.3f',*ratios[1]),*fmt('.2f',*shifts[1]),start=3,end=5)
    s.row(3,2,*fmt('.4f',*ratios[0],reflected['even_over_odd']),*fmt('.2f',*shifts[0]),start=3,end=5)
    s.row(3,3,*fmt('.4f',*ratios[2]),*fmt('.2f',*shifts[2][:2],edge),round(metal['blue_nm'][-1]),*fmt('.2f',*shifts[2][2:]),start=3,end=5)
    s.row(3,4,*fmt('.3f',*ratios[3]),*fmt('.1f',*shifts[3]),*fmt('.2f',*fixed),start=3,end=5)

    # Restacked crystal
    m.paragraph('Zhang et al. describe a peel',*fmt('.3f',even,odd),*contrasts('600'))
    m.paragraph('Figure 3 expresses',*fmt('.2f',*fixed,wide[0]),len(band),*fmt('.1f',*shifts[3]))
    assert brackets['simulated_largest']==0 and brackets['widest_bracket']<.001 and brackets['wavelengths']==len(band)
    joint=sum(int(r['compared']) for r in band),sum(int(r['disjoint']) for r in band)
    simulated=[r for r in rows(path+'/transfer.csv') if r['target']=='c' and r['face']=='0' and r['sign']=='1']
    s.paragraph('Neither published permittivity reproduces',*fmt('.3f',*(float(next(r['rms'] for r in simulated if r['model'].startswith(k))) for k in ('axes','axes_41.'))),41,115)
    s.paragraph('The curves of Supplementary Fig. S20b,c',*joint,*fmt('.3f',brackets['rms_all']))
    s.paragraph('Table S4 gives',len(band),*fmt('.2f',*fixed,*wide),1,above['working'],above['wide'])
    assert above['narrow']==above['working']==len(band)
    for i,r in enumerate([r for r in band if int(r['nm'])%25==0],1):
        s.row(4,i,*values(r,'nm disjoint compared rms'),*filter(None,[r['movement']]),start=0)
    s.paragraph('The photographs of S20a',*fmt('.1f',*archived['S20a photo RMS deg'],*archived['max deg'],archived['edge uncertainty deg'],*archived['residual shift deg']),
                *fmt('.3f',archived['overlap brightness constant, cos2, sin2'][0]),*fmt('+.3f',*archived['overlap brightness constant, cos2, sin2'][1:]),*fmt('.3f',archived['overlap brightness SE constant, cos2, sin2'][1]),
                *fmt('.1f',z['measured']['shared_origin'][0]),*fmt('.3f',*z['measured']['shared_origin'][1:]))

    # Cavity roots and patches
    proof=data(path,'proof.json'); tensor=np.load(HERE/'05_restack/inputs/mo_source.npz')['fig1B']
    floors=[]; every=[]
    for i,nm in enumerate(('600','650'),1):
        roots=[]
        for j,(a,b) in enumerate([(70,230),(230,70)],1):
            eps=[np.interp(int(nm),tensor[:,0],tensor[:,k]+1j*tensor[:,k+1]) for k in (1,3)]
            rho,products=zip(*(cavity(np.sqrt(eps),int(nm),(a,b),ref) for ref in (1.,1.45,2.,3.)))
            alt=materials['second_tensor']['orders'][f'{a}_{b}']['anchors'][nm]
            roots.append([abs(rho[0]),alt['abs_rho']])
            s.row(5,2*i-2+j,nm,a,b,*fmt('.3f',*np.column_stack((products,alt['P'])).ravel(),*roots[-1]),start=0)
        lower=fmt('.3f',*(proof['rho_floor'][nm][key] for key in ('0','0.02','0.025','0.03','0.05','0.08')))
        floors.append(lower[4]); every+=np.ravel(roots).tolist()
        s.row(6,i,nm,*lower,*fmt('.3f',*np.transpose(roots).ravel()),start=0)
    second=materials['second_tensor']; low_high=lambda o: [o[k][1] for k in ('band_min','band_max')]
    ours=[abs(cavity(np.sqrt([np.interp(n,tensor[:,0],tensor[:,k]+1j*tensor[:,k+1]) for k in (1,3)]),n,d,1.)[0]) for d in ((70,230),(230,70)) for n in range(500,676)]
    s.paragraph('Table S5 compares',*fmt('.1f',*(100*v for v in second['max_abs_real_ratio_minus_one'])),
                *fmt('.4f',*span(ours),*span([low_high(o) for o in second['orders'].values()])))
    ratio_to=lambda r: span([float(f)/v for f,row in zip(np.repeat(floors,2),r) for v in [row]])
    s.paragraph('For the $\\pm45^\\circ$ markers with',*fmt('.2f',*ratio_to(every[0::2]),*ratio_to(every[1::2])))
    m.paragraph('Thickness patches deserve','0.05',floors[0],600,floors[1],650,*fmt('.3f',*span(every)))
    m.row(2,3,1,'0.05',floors[1],*fmt('.3f',*span(every)),start=1)
    s.paragraph('For the $\\pm45^\\circ$ markers with',floors[0],600,floors[1],650)

    # One or two errors
    best=hw['summary']['best']
    top=max(v[0] for k,v in best.items() if k.endswith(' 1'))
    m.row(2,5,math.ceil(100*top),start=2)
    assert not any(v[0]>=.8 or v[1]<=.03 for k,v in best.items() if k.endswith(' 1'))
    assert sum(v[0]>=.8 and v[1]<=.03 for k,v in best.items() if k.endswith(' 2'))==2
    tilt=hw['tilt']
    m.row(2,4,*fmt('.3f',tilt['3 deg']['free_azimuth']),start=2)
    for i,key in enumerate('plate_az plate+gain plate+origin plate thick1 stray gap_angle gain a gap1 origin strain1 thick2'.split(),1):
        out=[]
        for level in (' 1',' 2'):
            value,rms=best[key+level]
            out+=fmt('.2f',value)
            if i in (10,12): out+=fmt('.2f',best[('gap1.5' if i==10 else 'strain2')+level][0])
            else: out+=fmt('.3f',rms)
        s.row(7,i,*out,end=3)
    s.row(7,14,*fmt('.4f',tilt['3 deg']['free_azimuth']),3,*fmt('.4f',tilt['10 deg']['free_azimuth']),10,*fmt('.3f',tilt['30 deg']['free_azimuth']),30,end=3)
    s.paragraph('Zhang et al. report 0.85',*fmt('.5f',tilt['3 deg']['free_azimuth']),3,*fmt('.4f',tilt['10 deg']['free_azimuth']),10,
                *fmt('.5f',tilt['full cone, tilt 3']['even']),*fmt('.4f',tilt['full cone, tilt 10']['even']))
    panels0=span([v[0] for k,v in z['panels'].items() if k.startswith('plate')])
    par=z['inputs']['plate 7.5 0']['par']; plate_ends=fmt('.1f',*(par['e0']+par['e1']*(w-587.5)/87.5 for w in (500,675)))
    turning=lambda name: max(v[0] for k,v in z['sweep'].items() if k.split()[0] in name and k.split()[2:3]==['1'])
    s.paragraph('Every fitted entry',math.floor(100*turning(('plate','plate_az','zero','plate+origin'))+.5),math.floor(100*turning(('plate+gain',))+.5),
                7.5,2,*fmt('.3f',z['controls']['plate 7.5 2'][1]),plate_ends[0],500,plate_ends[1],675,*fmt('.3f',zero,*(z['panels'][k][0] for k in ('plate 7.5 0','plate 10 0','generic 0.22 0','generic 0.3 0'))))

    # Joint fits
    full_fits=data(folder,'joint.json'); listed=rows(folder+'/joint_fits.csv')
    held=[r for r in listed if r['entrance_flake'] in ('fixed','turning')]
    below=[r for r in listed if float(r['zero'])<.02]
    assert not any(r in held for r in below) and all(r['entrance_flake']=='free per assembly' for r in below)
    m.row(2,6,len(held),0,'0.020',start=1); m.paragraph('**Fits.**',len(listed))
    s.paragraph('[`joint_fits.csv`]',len(listed),len(held),len(held),'0.020'); assert len(below)==3
    pooled=[r['p0'] for key in ('fixed','turning') for r in full_fits[key].values()]; assert len(pooled)==8
    m.paragraph('Imperfect circular light',7.5,2,round(100*z['controls']['plate 7.5 2'][0]),plate_ends[1],*fmt('.3f',zero,*panels0,*span(pooled)))
    for i,key in enumerate(['fixed','turning','above'],1):
        group=list(full_fits[key].values())
        bounds=lambda k: span([r[k] for r in group])
        removed=span([100*r['even_removed'] for r in group])
        s.row(8,i,*fmt('.3f',*bounds('all'),*bounds('p0'),*bounds('pm90')),*fmt('.0f',*removed),*fmt('.3f',*bounds('even')),end=5)
    free=extra['joint_s20c_in_spec']
    for i,key in enumerate(['in_sample','cv_full_data_seeded','cv_training_only','cv_both_states_bounded_training_only'],4):
        r=free['free_remount_'+key]
        s.row(8,i,*fmt('.4f',*values(r,'all p0 pm90')),*fmt('.1f',100*r['even_removed']),*fmt('.4f',r['even']))
    bic=free['bic_free_minus_fixed_polarizer']
    s.paragraph('The four fits in each',*fmt('.4f',free['free_remount_in_sample']['worst_trace']),*free['near_bound_of_non_angle'],bic['N60'],-bic['N420'])

    # Quarter-turn
    saved={r['case']:r for r in data(path,'examples.json') if 'coefficients' in r}
    models=[list(zip(saved[c]['nominal45'],saved[c]['turned45'])) for c in ('general','0.21','gain')]
    assert np.ptp([[v[0] for v in r] for r in models],0).max()<1e-12
    m.paragraph('Figure 4b shows',650,*fmt('+.2f',*(v[1] for r in models for v in r)))
    s.paragraph('In Fig. 4b',*fmt('.3f',*(r[1][1] for r in models)))
    predictions=hw['prediction']['polarization']; assert len(predictions)==8
    vals=lambda k: np.abs([r[k] for r in predictions])
    linear=fmt('.2f',*span(vals('linear_part_600'))); swing=fmt('.2f',*span(vals('single187_swing'))); small=fmt('.2f',vals('single43_swing').mean())
    m.row(3,1,*linear,start=1,end=2); m.row(3,2,*swing,start=1,end=2)
    s.paragraph('- **Empty beam.**',*linear,*fmt('.3f',math.sin(math.radians(3.6))))
    s.paragraph('- **Single flake.**',187,*swing,43,*small)
    m.paragraph('With the spot, the illumination',*small,*swing)
    for i,key in enumerate(['m45','p45'],3):
        pair=[vals(key),vals(key+'_turned90')]
        m.row(3,i,*fmt('.2f',*(v.mean() for v in pair)),start=1,end=2)
        s.paragraph(f'- **Stack at ${"-" if i==3 else "+"}45',*fmt('.2f',*[v for a in pair for v in (a.mean(),*span(a))]))
    power,mean=vals('even_after_90_power_average'),vals('even_after_90_average')
    m.row(3,5,*fmt('.3f',power[:,2].max()),start=1,end=2)
    s.paragraph('up to the sense chosen',*fmt('.4f',power.max(),power[:,2].max()))
    s.paragraph('- **Averages over the two',*fmt('.3f',vals('even_before')[:,2].mean()),*fmt('.4f',mean[:,2].mean(),mean[:,2].max(),mean.max()))
    s.paragraph('- **Other signatures.**',*fmt('.2f',hw['prediction']['thickness']['T +45 / T -45 for d1 60 vs 80 nm']),
                *fmt('.1f',100*hw['prediction']['stray']['share needed to turn 0.732 into 0.500, of incident']),*fmt('.3f',hw['prediction']['stray']['bilayer T600']))

    # Nanotubes
    cnt=data(path,'cnt.json'); y=cnt['y']; faces=cnt['opposite']['faces'][1]
    m.paragraph('**Figure 5.',45,*fmt('.2f',*span([float(r['energy']) for r in rows(path+'/cnt_band.csv')])),*fmt('.2f',cnt['energy']),15,45,60)
    miss=y[3]-cnt['opposite']['pred30']
    assert cnt['pair_rows']==701
    m.paragraph('Doumani et al. averaged',30,*fmt('.3f',cnt['pair_even_over_odd']),*fmt('+.0f',*faces),*fmt('.1f',y[1]),*fmt('.1f',miss))
    s.paragraph('At 4.76923 eV',*fmt('.5f',cnt['energy']),*fmt('.2f',*y[:3]),*fmt('.3f',cnt['3']['one'][0],cnt['opposite']['peak_product']),
                *fmt('+.1f',*faces),*fmt('.2f',cnt['opposite']['pred30'],y[3],miss),*fmt('.4f',cnt['refit_error']))
    s.paragraph('measured each film at two azimuths',*fmt('.3f',cnt['pair_even_over_odd']),cnt['pair_rows'])

    # Linked workbooks
    source=data(path,'source.json'); two,three,four=values(source,'fig2 fig3 fig4')
    s.paragraph('1. **Fig. 2b,c.**',*fmt('.2e',two['shifted']['rms']),two['shifted']['n'],*fmt('.5f',two['shift_nm']),*fmt('.4f',two['unshifted']['rms']),two['unshifted']['n'])
    s.paragraph('2. **Fig. 3d, forward.**',*fmt('.6f',*three['D0']['implied']),three['D0']['direct']['n'],*fmt('.4f',three['D0']['direct']['rms']))
    misses=[four['C'+t]['miss'] for t in ('32','52','70')]
    s.paragraph('3. **Fig. 4c,d.**',four['D52']['n'],*fmt('.4f',four['D52']['rms']),*span(misses),*fmt('.3f',four['C52']['rms']))
