import importlib
import math
import sys

import numpy as np
from .common import HERE, data, fmt, rows, values

sys.path.insert(0,str(HERE/'03_texture_reading'))
import tables as lee


def film_signals():
    band=(lee.nm>480)&(lee.nm<520)
    heights,red,offset=[],[],[]
    for k in 'CMH':
        a=lee.A[k][band]
        y=lee.mean[k][band]/32.98/a.max()
        energy=1239840/lee.nm[band]
        x=energy-energy[a.argmax()]
        heights.append(y[y.argmax() if k=='C' else a.argmax()])
        red.append(np.interp(-63,x[::-1],y[::-1]))
        offset.append(-x[y.argmax() if k=='C' else y.argmin()])
    return heights,red,list(map(round,offset))


def film_library():
    """Size, range, and the layer-reflection widths of the films above one part per thousand."""
    samples=[(float(r['tilt_spread_deg']),abs(float(r['1000g']))) for r in rows('03_texture_reading/moral.csv')]
    signal=[v for _,v in samples]
    strong=[t for t,v in samples if v>1]
    assert len(strong)==6
    return [len(samples),*fmt('.3f',min(signal)),*fmt('.2f',max(signal))],fmt('.1f',min(strong),max(strong))


def crystal_ranges(d):
    keys=d['orientations']['red_side']
    parts=[d['in_plane'][k] for k in keys]
    splits=[p['split'] for p in parts]
    differences=[100*(p['ratio']-1) for p in parts]
    return [*fmt('.1f',min(splits),max(splits)),round(min(differences)),round(max(differences))]


def sheet_results(m,s,d):
    sheet=data('03_texture_reading','calculated_sheets.json')
    r=sheet['results']
    tensor=sheet['dielectric_tensor']
    indices=np.sqrt(tensor)
    measured=['t298','t200','t200_hn','t100']
    relaxed=['jana','scan']
    diff=r['crystal_difference_600']
    limits=fmt('.3f',min(diff[k] for k in measured),max(diff[k] for k in measured),max(diff[k] for k in relaxed))
    static=r['static_difference']
    coarse=np.sqrt(sheet['dielectric_tensor_coarse_mesh'])
    assert abs(static-(indices[0]-indices[1]))<1e-8 and coarse[0]<coarse[1]
    fine=np.sqrt(sheet['dielectric_tensor_fine_mesh']); fine=fine[0]-fine[1]; loose=np.sqrt(sheet['dielectric_tensor_coarse_mesh_loose'])
    m.paragraph('Does the crystal have',*crystal_ranges(d),298,*fmt('.3f',*indices[:2],static),600,*limits)
    s.paragraph('**Anisotropy calculated for the crystal',*crystal_ranges(d),data('06_direction','runs.json')['parent_atoms'],298,
                *fmt('.3f',*tensor,*indices),*fmt('.4f',static,coarse[1]-coarse[0],fine,abs((loose[1]-loose[0])-(coarse[1]-coarse[0]))),600,*limits)
    other=r['largest_cd500_other_static']
    def largest(keys):
        return [round(max(r['largest_cd500'][film+' '+k] for k in keys)) for film in 'MH']
    observed=[round(r['measured_cd500'][f]) for f in 'MH']
    top=largest(measured)
    m.paragraph('**Crystal calculations.',188,298,50,*fmt('.4f',static,fine),top[1],round(other['fine mesh']),*fmt('.4f',coarse[1]-coarse[0]),round(other['coarse mesh']))
    m.paragraph('We gave the sheets',60,500,top[0],top[1],*observed,*largest(relaxed))
    s.paragraph('**Sheets with that anisotropy',500,*top,*largest(relaxed),*observed)
    ito=[[v[f+' measured'] for v in r['largest_cd500_on_ito'].values()] for f in 'MH']
    finer=r['largest_cd500_finer']
    m.paragraph('This shortfall is robust',*(round(max(v)) for v in ito),298,750,1000,round(finer['H 750 nm']),round(finer['H 1000 nm']),round(other['three times']))
    s.row(6,1,*top)
    s.row(6,2,*(round(f(v)) for v in ito for f in (min,max)))
    s.row(6,3,round(max(v for k,v in finer.items() if k[0]=='M')),round(finer['H 500 nm']))
    s.row(6,4,round(finer['H 750 nm']),round(finer['H 1000 nm']))
    s.row(6,5,round(other['fine mesh']),round(other['coarse mesh'])); s.row(6,6,round(other['twice']),round(other['three times']))
    # Fitted stacks: splitting left free, then limited to the calculated range, on glass and on ITO.
    whole=[*r['full_band'].values(),*r['ito_stacks']['1.0 M, 450 to 700 nm'].values()]
    spread=[v['index_difference_600'] for v in whole]
    low,high=r['stacks_checked']['0.3 M'],r['stacks_checked']['1.0 M']
    assert 2<=min(spread)/max(diff[k] for k in measured) and max(spread)/max(diff[k] for k in measured)<5.5
    m.paragraph('The fitted stacks show',600,*fmt('.2f',min(spread),max(spread),high['index_difference_600'],low['index_difference_600']),*fmt('.1f',low['misfit']))
    assert max(low['misfit'],high['misfit'])<=1.9
    limit=sheet['fit_limits']; top=format(math.ceil(10*max(low['misfit'],high['misfit']))/10,'.1f')
    s.paragraph('**Limiting the anisotropy',*limit['split_meV'],*limit['dichroism_2p32_to_2p62_eV'],'2.32','2.62',*fmt('.2f',limit['dichroism_above_2p62_eV'],limit['dichroism_below_2p3_eV']),'2.3',
                low['sheets'],*fmt('.2f',low['index_difference_600']),600,top,high['sheets'],*fmt('.2f',high['index_difference_600']),top,round(high['tail']))
    search,sheets=(importlib.import_module(k) for k in ('flat_search','calculated_sheets'))
    s.paragraph('where $U(E) = F(E)',*fmt('.2f',*search.KNOT6,*search.KNOT))
    s.paragraph('**Sheets with that anisotropy',*sheets.SHEETS,*(format(v,'g') for f in 'MH' for v in sheets.DEPTHS[f]))
    start=r['starting_curve_error']
    s.paragraph('**Model.** A stack',*[v for k in 'MH' for v in (*fmt('.3f',start[k]['largest']),round(start[k]['at_nm']))])
    assert max(v['misfit_to_700'] for v in r['ito_stacks']['1.0 M, 450 to 700 nm'].values())<1.005
    below=[v['misfit_300_to_449'] for v in (*r['full_band'].values(),*r['ito_stacks']['1.0 M, 450 to 700 nm'].values())]
    m.paragraph('The crystal range assumes',450,300,449,math.floor(min(below)))
    contrast=[1e3*v['reflected'] for v in r['reflection'].values()]
    assert len(contrast)==6 and all(v['opposite'] for v in r['reflection'].values())
    m.paragraph('The model makes predictions',600,700,round(min(contrast)),round(max(contrast)))
    m.row(2,1,round(min(contrast)),round(max(contrast)),end=3,start=2)
    m.row(2,2,*fmt('.2f',min(spread),max(spread)),600,start=2,end=3)
    bound=format(math.ceil(100*max(diff.values()))/100,'.2f')
    m.row(2,2,bound,2,start=3)
    s.paragraph('Reflected contrast is',*fmt('.1f',*contrast[:2]))
    for i,t in enumerate(('50','100','150','200'),1):
        a,b,c=(r['ito_stacks'][k][t] for k in ('1.0 M, 450 to 700 nm','1.0 M','0.3 M'))
        s.row(5,i,t,*fmt('.2f',a['misfit_to_700']),*fmt('+.1f',a['tail']),*fmt('.3f',a['index_difference_600']),*fmt('.1f',a['split'],1e3*r['reflection']['ITO '+t]['reflected']),
              *fmt('.2f',b['misfit'],b['index_difference_600'],c['misfit']),*fmt('.3f',c['index_difference_600']),start=0)
    ranges=[v['split'] for v in r['ito_stacks']['1.0 M, 450 to 700 nm'].values()]
    s.paragraph('**Stacks on indium tin oxide',*fmt('.1f',min(ranges),max(ranges)))
    every=r['every_orientation']; narrow=r['narrow_lines']; flank=[round(r['red_flank_width'][k]) for k in 'MH']
    s.paragraph('**Exact range over orientations',*fmt('.3f',every['40']['largest'],every['50']['largest']),63,*fmt('.3f',every['40']['lowest_63_below'],every['50']['lowest_63_below']),*flank,
                *fmt('.1f',d['orientations']['ceiling']['20']),20,*fmt('.1f',narrow['2'],narrow['1.5']))
    assert abs(d['orientations']['ceiling']['20']-3.1)<.03 and narrow['2']<10.4<narrow['1.5']
    m.paragraph('Random orientation supplies',*fmt('.2f',d['orientations']['random']),40,3.1,20,*fmt('.1f',narrow['2']),2,*fmt('.1f',narrow['1.5']),1.5,*flank)
    return every


def films(m,s):
    d,t=data('03_texture_reading'),data('03_texture_bound')
    bw=d['berreman_three_way']; w=bw['flat_twist_witnesses']; measured=d['measured']
    (control,mid,high),red,offset=film_signals()
    library,strong=film_library()
    direction=data('06_direction')
    o=direction['orientations']
    every=sheet_results(m,s,direction)
    limits=fmt('.1f',every['40']['largest'],every['50']['largest'])
    floors=fmt('.2f',every['40']['lowest_63_below'],every['50']['lowest_63_below'])
    peaks=fmt('.1f',mid,high)
    troughs=fmt('.1f',*red[1:])
    low=format(control,'.2f')
    assert max(red[1:])/every['50']['lowest_63_below']>10      # both films, more than ten times deeper
    ratio=t['observations']['peak_mean'][2]/t['observations']['peak_mean'][0]
    gain=round(ratio)
    m.paragraph('Films of methylbenzylammonium',gain,limits[0],40,*peaks,100,round(measured['H']['at500'][0]))
    m.paragraph('Growth can raise',gain,library[0])
    pairs=[direction['pair'][k] for k in o['red_side']]
    gaps=[p['second']['energy']-p['main']['energy'] for p in pairs]
    m.paragraph('Our [companion study](04_hidden',round(min(gaps)),round(max(gaps)))
    m.paragraph('Tilting the crystal therefore',limits[0],40,50,limits[1],offset[2],floors[0],40,floors[1],50)
    m.paragraph('Both gel films leave',*peaks,*fmt('.1f',mid/every['40']['largest'],high/every['40']['largest']),offset[2],*troughs,low)
    m.paragraph('The spin-coated library places',*library,*strong)
    m.paragraph('The spectra to match',500,*[round(measured[k]['at500'][0]) for k in 'CMH'],516,
                *fmt('.1f',measured['C']['at516'][0]),*[round(measured[k]['at516'][0]) for k in 'MH'])
    m.paragraph('Four sheets reproduce',450,560,*fmt('.2f',max(w['shared_flex_4_4_'+k]['z450'] for k in 'MH')))
    m.paragraph('The stronger film carries',*fmt('+.1f',measured['H']['tail']),600,700,*fmt('.2f',w['H_tail_flex']['zall'],w['H_tail_six']['zall']))
    m.row(1,1,40,limits[0],floors[0],start=0); m.row(1,2,50,limits[1],floors[1],start=0)
    m.row(1,3,low,format(red[0],'+.2f'),start=1,end=3)
    for i,v in enumerate(peaks): m.row(1,i+4,v,troughs[i],start=1,end=3)
    m.row(1,6,*library[1:]); m.row(1,6,library[0],start=0,end=1,exact=False)
    s.paragraph('**Two normalisations',low,offset[0],*peaks,*troughs,offset[2],*fmt('.2f',ratio),gain)
    s.paragraph('**Spin-coated library',*library,*strong)
    distinct=bw['control_replicates']
    s.paragraph('**Source of the spectra',*(format(v,p) for k in ('distinct_500','distinct_516') for v,p in zip(distinct[k],('+.1f','.1f'))))
    fall=d['control_fall']; area=d['ring_ratios_pictures']
    s.paragraph('**Two records of one ring',*fmt('.2f',*area),*(round(v['curve']) for v in fall),*fmt('.1f',*(v['picture'] for v in fall)))
    known=[d['planted'][k] for k in ('true_2_0','true_2_5','true_9_2','true_6_6')]
    back=[[x for v in pair for x in v['linearized']] for pair in (known[:2],known[2:])]
    s.paragraph('**Bounds from 24',*fmt('.1f',known[0]['truth'],known[1]['truth'],min(back[0]),max(back[0]),known[2]['truth'],known[3]['truth'],min(back[1]),max(back[1])))
    s.paragraph('**Fits.**',*fmt('.2f',measured['M']['flip'],measured['H']['flip']),*fmt('.2f',importlib.import_module('flat_search').TAIL_FLIP))
    samples=data('03_texture_reading','survivor_ranges.json')
    s.paragraph('**A further test at 60',sum(v['samples'] for v in samples.values()))
    twisted=bw['flat_twist_60_ranges']['C']; floor=bw['C60_500_tensor_floor_by_dH']; weak=bw['C60_516_weakest_2sd_and_dH500']
    s.paragraph('Under a shared tilt response',516,*fmt('+.1f',*twisted['516']),math.floor(-weak[0]),round(-weak[1]),*fmt('.1f',*(floor[k] for k in ('250','300','350','500')),twisted['500'][1]))
    pem=bw['pem_strain_pairing']; left=[pem['paired_by_detector_pol'][k] for k in ('0.01','0.05')]
    s.paragraph('**Modulator strain',*fmt('.1f',pem['unpaired_racemate_mdeg'],*(v['racemate'] for v in left)),*fmt('.2f',*(v['hand_difference'] for v in left)))
    s.paragraph('**Bounds from 24',len(d['readings']),*fmt('.2f',d['summary']['floor'][0],d['summary']['floor'][1]),d['summary']['at_or_below_it'],len(d['readings']),*fmt('.2f',d['summary']['measured_mean_plus_sd']))
    obs=t['observations']
    s.row(1,1,*fmt('.3f',*np.array([obs['peak_mean'],obs['peak_sd']]).T.ravel()))
    s.row(1,2,*fmt('.3f',*obs['g500_mean']))
    for i,key in enumerate(('at500','at516'),3):
        s.row(1,i,*[format(v,'+.1f' if j==0 else '.1f') for k in 'CMH' for j,v in enumerate(measured[k][key])])
    for i,(key,spec) in enumerate([('tail','+.1f'),('flip','.1f'),('absorbance','.4f')],5):
        s.row(1,i,*fmt(spec,*(measured[k][key] for k in 'CMH')))
    s.row(1,8,*data('03_texture_bound','observations.json')['thickness_nm'][:2])
    tail=bw['H_tail_600_700']
    s.paragraph('**The red tail',*fmt('+.2f',*tail['S_columns'],*tail['R_columns'],*tail['racemic']))
    b=t['bounds']; grid=t['grid']['main']; search=t['search']
    positive=[v['positive_peak'] for v in b['variants'].values() if v['positive_peak']]
    c,middle,h=b['u']
    s.row(2,1,*fmt('.3f',c,middle,h),*fmt('.2f',(c-middle)/(c-h)),exact=False)
    s.row(2,2,*fmt('.3f',b['ratio_max'],b['ratio_target'],b['floor']['value'],b['envelope']['floor']),len(b['variants']),len(positive),*fmt('.3f',min(positive)),exact=False)
    s.row(2,3,*fmt('.3f',*(b['families'][k]['3.29']['value'] for k in ('free','8','2'))),exact=False)
    passing=[v for r in data('03_texture_bound','search.json') for q in r['trials'] if q['exact'] for v in q['spectral'].values() if all(v['within_sd'])]
    assert len(passing)==search['positive_pass'] and {(round(v['abs03'],2),v['nm03']) for v in passing}=={(148.90,518.)}
    s.row(2,4,grid['OD'],*fmt('.3f',*values(grid['screened'],'min max'),min(v['screened']['min'] for v in t['grid'].values())),exact=False)
    s.row(2,5,search['exact'],len(passing),search['spectra'],*fmt('.2f',passing[0]['abs03']),518,exact=False)
    h=w['shared_flex_4_4_H']
    s.row(3,1,*fmt('.2f',w['shared_flex_4_4_M']['z450']),*fmt('.1f',h['tail'],h['z600']),*fmt('.2f',w['H_tail_flex']['zall'],w['H_tail_six']['zall']),exact=False)
    s.row(3,2,len(pairs),limits[0],*floors,50,offset[2],exact=False)
    edge=[r['edge_on'] for r in d['oblique_60']]
    s.row(3,3,*fmt('+.0f',round(min(edge),-1),round(max(edge),-1)),*fmt('+.0f',*{round(r['face_on'],-1) for r in d['oblique_60']}),exact=False)
    tw=d['twist']
    s.row(3,4,tw['reach_573'],tw['stacks'],573,tw['negative_516'],tw['stacks'],exact=False)
    back=[tw['reversed'][k] for k in ('-0.15','-0.20','-0.25','-0.30')]
    s.paragraph('**Tilted uniaxial grains',*(v['both_lobes'] for v in back),54,*(v['within_2sd'] for v in back))
    scatter=d['singles']['scattering']
    s.row(3,5,*fmt('+.0f',scatter['H'][0]),round(measured['H']['at500'][0]),round(100*scatter['H'][0]/measured['H']['at500'][0]),*fmt('+.0f',scatter['H'][1]),exact=False)
    s.row(3,6,*fmt('.2f',min(d['singles']['linear_dichroism']),max(d['singles']['linear_dichroism']),measured['H']['absorbance']),exact=False)
    params=data('03_texture_reading','witnesses.json')
    for name in ('shared_flex_4_4_M','H_tail_flex','H_tail_six'):
        eta=params[name]['x'][5:]
        s.paragraph('- `'+name.removesuffix('_M')+'`',len(eta),*fmt('+.4f',*eta))
    s.paragraph('- `M_two_10_SEM_thickness`',*fmt('+.4f',*params['M_two_10_SEM_thickness']['x'][5:],*params['shared_two_5_4_M']['x'][5:]))
    for i,name in enumerate('shared_flex_4_4_M shared_flex_4_4_H H_tail_flex H_tail_six M_two_10_SEM_thickness shared_two_5_4_M'.split(),1):
        keys=[name]+(['shared_two_5_4_H'] if i==6 else [])
        x=params[name]['x']; r=w[name]
        result=[*fmt('+.3f',*(params[k]['x'][0] for k in keys),x[1]),*fmt('+.5f',*x[2:4]),*fmt('.2f',*(params[k]['x'][4] for k in keys),*(v for k in keys for v in (w[k]['z450'],w[k]['z600'])))]
        if i in (3,4): result+=fmt('.2f',r['zall'])
        result+=fmt('+.1f',*(w[k][col] for col in ('cd500','cd516','tail') for k in keys))
        if i in (3,4): result += [*fmt('+.1f',r['tail_reflection_part_mdeg'])]
        s.row(4,i,*result,*fmt('.2f',*(w[k]['flip'] for k in keys)))
    for i,(sample,nm) in enumerate([('C','516'),('C','500'),('M','500'),('M','516'),('H','500'),('H','516')],1):
        for j,model in enumerate('AB',1):
            v=[v for kind in ['tensor','grains'] for v in bw['oblique_envelopes'][kind][nm][model+'_'+sample]]
            if (i,j)==(1,1): s.row(7,i,*fmt('.0f',*v),*fmt('.1f',max(bw['C60_516_weakest_2sd_and_dH500'])),500,end=2)
            else: s.row(7,i,*fmt('+.1f' if i==1 else '.0f',*v),start=j,end=j+1)
        s.row(7,i,*fmt('+.1f' if i==1 else '.0f',*bw['flat_twist_60_ranges'][sample][nm]),start=3,end=4)
