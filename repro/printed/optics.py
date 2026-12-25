from functools import cache
from importlib import import_module
import math
import numpy as np
from .common import HERE, data, fmt, values, rows


@cache
def cotton_percent():
    solver=import_module('02_extensions.verify')
    return format(100*solver.check_inband_cotton_and_real_mueller(peak_ratio_only=True),'.1f')


@cache
def circular_percent():
    solver=import_module('02_extensions.verify')
    _,target,stack=solver.check_inband_cotton_and_real_mueller(curves_only=True).T
    return format(100*np.abs(stack).max()/np.abs(target).max(),'.1f')


def optics(m,s,replay=None):
    d = data('02_chiral_optics') if replay is None else replay
    x = data('02_extensions')
    live,arch=x['live'],x['archived']
    cot=live['inband_cotton_and_real_mueller']
    measured=arch['resonant_comparison_fits']
    real=arch['simulated_stacks_tabulated_indices']
    peak,bound,opp=values(cot,'ideal_20layer_rt_peak target_normal_ordinary_bound out_of_grid_T60_az225_peak')
    normal=live['tabulated_t0_stack']['ordinary_symmetric_jones_floor']
    floor=measured['ideal_homogeneous_45lam_fit']
    m.row(1,1,*fmt('.6f',peak),*fmt('.5f',floor),start=3)
    m.row(1,2,*fmt('.5f',opp),start=3)
    assert fmt('.5f',normal)==fmt('.5f',real[0]['ordinary_24lam'])
    m.row(1,3,*fmt('.5f',real[0]['ordinary_24lam']),start=3)
    ten=measured['tabulated_t0_10layer_couplet']
    m.row(1,4,*fmt('.6f',ten['free_45_peak']),*fmt('.5f',ten['ordinary_45_bound']),start=3)
    for i,r in enumerate(real,1):
        band='6lam' if i==6 else '24lam'
        a,b=r['chiral_'+band],r['ordinary_'+band]
        s.row(4,i,*fmt('.0e' if i==1 else '.1e',a),*fmt('.1e',b),*(fmt('.3e',normal) if i==1 else []),start=2,end=4)
        if i>=5: m.row(1,i,*fmt('.4f' if i==5 else '.5f',a),*fmt('.4f',b),start=3)
    m.paragraph('Using tabulated indices',*fmt('.6f',ten['free_45_peak']),45,*fmt('.6f',ten['free_44_mid_peak']),44,89,*fmt('.6f',max(ten['causal_89_chiral_peaks'])),*fmt('.3f',ten['causal_89_dense_1057_peak']),*fmt('.4f',real[4]['chiral_24lam'],real[4]['chiral_6lam']),*fmt('.5f',real[5]['chiral_6lam']))
    figure=rows('02_extensions/cotton_comparisons.csv')
    for r,limit in ((figure[0],bound),(figure[3],ten['ordinary_45_bound'])):
        assert fmt('.3g',float(r['homogeneous_fit_peak_error_45_wavelengths']))==fmt('.3g',limit)==fmt('.3g',float(r['symmetry_bound']))
    a,b,c,e=[r['kmax_108nm'] for r in x['archived']['second_order_bound_555nm']]
    k=live['kmax_transmission']
    s.paragraph(r'nm}$ and $\lambda = 555\text{ nm}$',*fmt('.1e',a,b,c),*fmt('.0e',e),*fmt('.2f',k['calcite_30nm']['ratio_over_4port'],k['calcite_108nm']['ratio_over_4port'],k['rutile_30nm_air']['ratio_over_low_index_T']))
    s.row(5,1,*fmt('.2e',cot['ideal_10layer_t0_both_ways_peak'],bound),start=2)
    s.row(5,2,*fmt('.2e',peak,floor),60,225,*fmt('.2e',opp),start=2)
    for i,r in enumerate((ten,measured['tabulated_t0_5layer_single']),3):
        s.row(5,i,*fmt('.2e',*values(r,'free_45_peak free_44_mid_peak ordinary_45_bound ordinary_44_mid_bound')),
              89,*fmt('.2e',max(r['causal_89_chiral_peaks'])),*fmt('.3f',r['causal_89_dense_1057_peak']),
              *(fmt('.2e',measured['tabulated_t0_5layer_couplet_peak']) if i==4 else []),start=2)
    s.row(5,5,*fmt('.2e',*(measured[k][p+'_peak'] for p in ('chiral','ordinary') for k in
          ('tabulated_t_oblique_10layer_couplet','tabulated_rt_10layer_couplet'))),start=2,end=4)
    faults=d['checks']['physics']['faults']
    ranks=d['checks']['physics']['ranks']
    s.row(1,3,ranks[0],ranks[-1])
    assert faults['single_azimuth_rejected'] and faults['branch_rejected']
    for i,k in enumerate('missing_transpose swap_azimuths - missing_magnetic_loss unstable_pole gain order unregistered_phase'.split(),1):
        if i!=3: s.row(1,i,*fmt({4:'.2e',5:'+.2f'}.get(i,'#.3g'),-faults[k] if i==4 else faults[k]),exact=i!=6)
    for i,k in enumerate(('scalar','D2b','D2','short'),1):
        r=d['causal'][k]; errors=r['errors']
        a,b=values(d['challenge'][k],'target stack')
        calls=[sum(v[j]==label for v in seq) for seq,j,label in [(a,0,'K'),(b,0,'K'),(a,1,'K'),(b,1,'twist')]]
        calls.append(sum(u[1]=='K' and v[1]=='twist' for u,v in zip(a,b,strict=True)))
        s.row(2,i,*([2] if i>2 else []),*fmt('g',*(v*1000 for v in r['coupling'])),len(r['depth']),*fmt('.3f',min(r['depth'])),
              *fmt('.5e',*values(errors['band'],'max rms'),errors['null']['max']),*[n for v in calls for n in (v,len(a))],start=0)
    extra=d['additional']; e=d['causal']['D2']['errors']; q=extra['optics']['D2']
    for i,r in enumerate([e['glass'],e['fit'],e['band'],q['blue'],e['diagonal'],q['polar_65'],q['polar_20'],e['normal'],e['growth']],1):
        arr=[r,extra['optics']['scalar']['blue']] if i==4 else [r]
        s.row(3,i,*fmt('.5e',*(item[k] for k in ['max','rms'] for item in arr)),end=3)
    s.row(3,2,*fmt('.2f',q['19']['s']),*fmt('.1f',100*q['19']['error']),start=3)
    s.row(3,3,*fmt('.1f',q['1057']['s']),*fmt('.2e',q['1057']['error']),start=3)
    curve=d['causal']['D2']['curves']
    waves=1+4*(len(curve['nm'])-1)  # every fourth wavelength is saved
    internal=curve['prefix_peak'][:-1]
    lower,upper=fmt('.3f',min(internal),max(internal))
    final=format(curve['prefix_peak'][-1],'.6f')
    assert min(internal)>500*curve['prefix_peak'][-1]
    m.paragraph('We fitted a 108 nm',waves,final,*fmt('.4f',e['normal']['max']))
    m.paragraph('**Figure 1.',waves,45,len(internal),upper,final)
    m.paragraph('Peak discrepancy at',lower)
    m.paragraph('At the 19 internal',len(internal),upper,500,final)
    m.paragraph('the growth difference ranges',lower)
    low=cot['out_of_grid_R15_az22p5_peak']
    extra_t=cot['out_of_grid_T_15_45_70_max']
    rms=cot['ptb_ccby_cross_rms_min_med_max']
    m.paragraph('At normal incidence the simulated stack',circular_percent(),21,0,45,90,135,30,60,55,65,75,waves,*fmt('.5f',peak),
                *fmt('.4f',cot['largest_coupling_change_in_fitted_reflection'],cot['smallest_coupling_change_in_fitted_transmission']),
                *fmt('.4f',min(rms),max(rms)),*fmt('.5f',extra_t),*fmt('.5f',low),15,*fmt('.5f',cot['normal_reflection_peak']),
                *[x for a in (30,60) for x in (*fmt('.4f',*[f(v for k,v in cot['opposite_azimuth_peaks'].items() if k.startswith(f'T{a}')) for f in (min,max)]),a)],
                *fmt('.5f',cot['T80_az225_peak']),80,225)
    assert cot['opposite_azimuth_peaks']['T60_az225']==opp
    ratios=[min(c[:-1])/c[-1] for c in (d['causal'][k]['curves']['prefix_peak'] for k in ('D2','short','D2b','scalar'))]
    s.paragraph('**Additional directions.',*fmt('.1e',next(x['peak'] for x in arch['ideal_reoptimized_tilted'] if x['ang']=='A5')),*[round(x) for x in ratios])
    m.paragraph('**Figure 2.',circular_percent(),'0.001')
    s.paragraph('The stack optimization used',*fmt('.2e',cot['target_6x6_min_eig'],cot['layer_min_electric_loss']),
                cotton_percent(),circular_percent(),*fmt('.2e',peak,bound,floor,extra_t,cot['out_of_grid_R70_max'],opp,low))
    for i,r in enumerate(values(extra['distances'],'film_minima all_stops'),1): s.row(6,i,r['n'],*r['counts'],start=0)
    stats=d['benchmark']['summary']; screens=['finished','growth']
    for i,r in enumerate(values(stats,'main main_active main_faint main_LD main_grains main_helix'),1):
        s.row(7,i,r['n'],*[z for k in screens for z in ([r[k]['correct'],format(100*r[k]['correct']/r['n'],'.1f')] if i==1 else [r[k]['correct']])])
    s.row(7,7,sum(stats[k]['n'] for k in ('main_LD','main_grains','main_helix')),*[sum(row[0] for row in stats['main'][k]['confusion'][1:]) for k in screens])
    subs=values(stats,'main_FTO main_ITO main_glass')
    s.row(7,8,*[r['n'] for r in subs],*[r[k]['correct'] for k in screens for r in subs])
    for i,r in enumerate(values(stats,'weak_low weak_high weak'),9):
        out=[r['n']]
        for screen in screens:
            call=r[screen]['calls']; lo,hi=np.array(call['ci95'])*100
            out.extend([call['k'],format(100*call['k']/call['n'],'.2f'),format(lo,'.3f' if 0<lo<.1 else '.2f') if lo else 0,format(hi,'.2f')])
        s.row(7,i,*out)
    m.paragraph('**Figure 3.',*[v for k in screens for v in (stats['main'][k]['correct'],stats['main']['n'])],
        *[v for k in screens for v in values(stats['weak'][k]['calls'],'k n')],
        20,100,min(p['pitch'] for p in d['pitch'] if p['twist']==len(p['calls'])))
    m.paragraph('Polycrystalline simulations',stats['main']['n'],stats['weak']['n'],
                sum(row[0] for row in stats['main']['finished']['confusion'][1:]),stats['main_faint']['n'],
                *[v for k,spec in zip(screens,['.1f','.2f']) for v in
                  [*values(stats['weak'][k]['calls'],'k n'),format(100*stats['weak'][k]['calls']['k']/stats['weak']['n'],spec)]])
    # Operating points without a false call: printed thresholds are rounded up and must give the same calls.
    zero={k:max((r for r in extra['post_hoc'] if r['screen']==k and r['weak']==0),key=lambda r:(r['active'],-r['threshold'])) for k in screens}
    up={k:math.ceil(r['threshold']*1e10)/1e10 for k,r in zero.items()}
    assert not any(r['screen']==k and zero[k]['threshold']<r['threshold']<=up[k] for r in extra['post_hoc'] for k in screens)
    s.paragraph('**Cohort results, weak twists',stats['weak']['n'],*fmt('.10f',*up.values()),zero['finished']['active'],60,zero['growth']['active'],60)
    points=[r for r in extra['post_hoc'] if r['threshold'] in (.00032,.001,.001438,.0015)]
    assert len(points)==8
    for i,r in enumerate(points,1):
        s.row(8,i,*fmt('.6f' if i in (5,6) else '.5f',r['threshold']),*values(r,'weak negative active faint'))
    new,old=live['drift_blind_recount'],arch['static_calibration_fit']
    rev=old['RT3_static']['depth_profiles']
    s.row(9,4,rev['active_found'],rev['active_n'],rev['reversal_found'],rev['active_n']//3,start=2,end=3)
    for i,k in enumerate('clean_and_columns rear_full_and_partial drift_and_wander depth_profiles combined all'.split(),1):
        for j,col in enumerate([new['RT3_new'],old['RT3_static'],new['R6_new'],old['R6_static']],1):
            r=col[k]
            s.row(9,i,*[r[z] for z in 'active_found active_n active_refused inactive_false inactive_n inactive_refused'.split()
                          if r[z] is not None and (not z.endswith('refused') or r[z] and k!='all')],start=j,end=j+1,exact=False)
    limits=arch['drift_limits']; wobble=limits['wobble_rms_tolerated_deg']; window=limits['window_strain_0p5_false']
    sweep=rows('02_extensions/rt3_sweeps.csv')
    def level(key,x):
        r,=[r for r in sweep if r['sweep']==key and float(r['level'])==x]
        return [int(r[k]) for k in ('fp','N','tp','P')]
    high=round(limits['wavelength_independent_wander_tolerated_deg'])
    assert level('line',high)==level('wander',high)
    s.row(10,1,high,*level('line',high))
    s.row(10,2,int(limits['seq_total_tolerated_deg']),*fmt('.2f',limits['seq_per_step_deg']),*level('seq',2)[:2],2,*level('seq',1)[:2],1,100,5)
    assert [int(x['inactive_refused'])+int(x['active_refused']) for x in sweep if x['sweep']=='seq' and float(x['level'])==5]==[100]
    s.row(10,3,wobble,*level('wobble',wobble),*level('wobble',0.2),0.2)
    s.row(10,4,80,*fmt('.1e',*values(limits,'K80_RT3_nodrift K80_RT3_new')))
    s.row(10,5,*values(window,'k n'),exact=False)
    s.row(10,6,*values(limits['messy_films_RT3_new'],'active_found active_n inactive_false inactive_n refused_total total_n'))
    ramp=limits['chromatic_1_over_lambda_RT3']
    s.row(10,7,*[v for k in ['0.05','0.1','0.2'] for v in values(ramp[k],'false_calls n')],*fmt('.2f',ramp['0.2']['median_misfit']),'0.2',start=2)
    chrom=live['chromatic_fto_blind']; pairs=[]
    for k in ('RT3_new','R6_new'):
        pairs.append(values(new[k]['all'],'active_found active_n inactive_false inactive_n'))
    for k in ['all','cotton_all']: pairs.append(values(chrom[k],'tp P fp N'))
    for i,(tp,p,fp,n) in enumerate(pairs,1): m.row(2,i,*fmt('.1f',100*tp/p,100*fp/n),start=2)
    a,b=pairs[:2]
    tp,p,fp,n=pairs[2]
    m.paragraph('A stack of dielectric layers',108,20,*fmt('.7f',d['causal']['D2']['curves']['prefix_peak'][-1]),
                len(internal),500,*fmt('.5f',peak),435,699,21,*fmt('.5f',opp),21,
                *a[:2],*fmt('.1f',100*a[0]/a[1]),a[3],*fmt('.1f',100*tp/p,100*fp/n))
    m.paragraph('A scalar coupling of',a[1]+a[3],*fmt('.1f',100*a[0]/a[1]),a[3],*fmt('.1f',100*b[0]/b[1]))
    m.paragraph('A separate test on 384',p+n,*fmt('.1f',100*tp/p,100*fp/n),*chrom['offband_reversal_found'])
    s.row(11,1,tp,p,*fmt('.1f',100*tp/p),fp,n,*fmt('.2f',100*fp/n),end=3)
    s.row(11,2,*[v for k in ('tp P','fp N') for r in values(chrom['by_substrate'],'glass FTO ITO') for v in values(r,k)],end=3)
    with np.load(HERE/'02_extensions/chromatic_blind.npz') as z:
        c=z['blind_case']
        calls=z['blind_scores']>chrom['threshold']
    for i,k in enumerate(['cotton','offband'],3):
        masks=[(c[:,3]==(k=='cotton')) & (c[:,4]==rev) & (c[:,-1]==0) for rev in (0,1)]
        s.row(11,i,*chrom[k+'_uniform_found'],*chrom[k+'_reversal_found'],*[n for mask in masks for n in (calls[mask].sum(),mask.sum())],end=3)
    s.row(11,5,*chrom['supplemental_ramp_false'],end=3)

    fits=rows('02_extensions/nanotube_fits.csv')
    assert len(fits)==8
    ratios=[float(r['two'])/float(r['free_chiral']) for r in fits]
    assert all(round(float(r['three'])/float(r['free_chiral']),3)==1 for r in fits)
    passed=[r for r in fits if float(r['two'])<=1.10*float(r['fixed_chiral']) and
            float(r['ordinary'])>=2*float(r['fixed_chiral'])]
    assert [r['spectrum'] for r in passed]==['2.7_um_domain2']
    m.paragraph('A third comparison', '1.000', *fmt('.2f',min(ratios),max(ratios)))
    s.paragraph('**Measured spectra.', '1.000', *fmt('.2f',min(ratios),max(ratios)), 10,2,'2.7',
                *fmt('.3f',float(passed[0]['two'])/float(passed[0]['fixed_chiral']),
                     float(passed[0]['ordinary'])/float(passed[0]['fixed_chiral'])))
