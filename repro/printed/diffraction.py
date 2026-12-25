from collections import Counter
from .common import data, fmt, rows, values


def diffraction(m,s):
    survey = data('01_survey')
    op,cr = survey['opxrd'],survey['crystal']
    cod,rr,census = cr['COD'],cr['RRUFF'],cr['cod_corpus']
    axis, swapped = op['axis'],census['continuous_1317']
    peaks=data('01_opxrd','reproduce_summary.json')['wavelength']
    matches=census['weight_match']
    both=census['weight_match_both_columns']
    assert set(matches['right'])=={'none','observed'} and set(matches['swapped'])=={'none','calculated'}
    dbias=fmt('.1f',100*(1-1.23984/1.54439))
    m.paragraph('# Numerical fingerprints expose',axis['count'])
    m.paragraph('Two entries decide what',axis['count'],axis['n'],'1.54439','1.23984',*fmt('.2f',*peaks['LBNL-B_Cu']['d_Cu']),*dbias,'57.8','33.0',swapped['count'],swapped['n'],matches['swapped']['calculated'],cod['CNRS']['count'])
    m.paragraph('Two of the opXRD subsets',peaks['total_runs'],peaks['inspected_entries'])
    m.paragraph('The conversion leaves',*fmt('.0e',2e-15),*fmt('.1e',4.9e-7),200001)
    b_cu,b_beam=(peaks['LBNL-B_Cu'][k] for k in ('d_Cu','d_10keV'))
    m.paragraph('The physics agrees',*fmt('.2f',*b_cu,*b_beam),'14.09','11.38')
    m.paragraph('Sixty-seven of the 85',axis['count'],*fmt('.1f',axis['pct'],100*(1.54439/1.23984-1)),*dbias)
    m.paragraph('None of the 57,870 patterns',op['distinct'])
    m.paragraph('A second irregularity in the opXRD',op['reversed_total']['count'],op['reversed_total']['count']-9578,9578,op['reversed_lines']['INT Ga beta'])
    assert sum(n for k,n in op['reversed_lines'].items() if k.startswith('INT '))==9578
    m.paragraph('A powder refinement file',census['paired_files'],swapped['n'])
    m.paragraph('In 41 of these',swapped['count'],swapped['n'],*fmt('.1f',swapped['pct']),survey['crystal']['column evidence']['integers'],swapped['count'],census['classifications']['right'],census['classifications']['undecided'])
    m.paragraph('A second record in the same',matches['right']['observed'],matches['swapped']['calculated'],swapped['count'])
    assert matches['undecided']['calculated']==11
    m.paragraph('The 41 files come from 20',census['papers']['count'],census['software_files']['missing']['count'],census['software_files']['other']['n'],census['software_files']['other_undecided'])
    assert census['software_files']['TOPAS']['count']==9
    m.paragraph('The swapped curves travel',swapped['count'],cod['swapped_distinct_profiles'],cod['CNRS']['count'],cod['CNRS']['n'],*fmt('.1f',cod['CNRS']['pct']),cod['overlap']['RealBind']['count'],cod['CNRS']['count'])
    assert cod['CNRS_distinct_profiles']==37 and cod['overlap']['RealBind']['count']==cod['overlap']['Paschapur']['count']
    m.paragraph('Elsewhere, mismatches',*values(cod['axis_mismatch'],'count n'),rr['axis_flags'],rr['axis_mismatch']['n'],survey['small']['patterns'])
    m.paragraph('We decoded all',axis['n'],axis['n']-op['exact'],op['exact'],op['rescaled'])
    plant=survey['planted']['opxrd_10keV_label']
    # Round once from the evaluated cohort. The supplementary table retains two decimals.
    cohort=[r for r in rows('01_survey/planted.csv') if r['opxrd_10keV_label']]
    def pct(bit,key):
        return 100*sum(bool(int(r[key]) & bit) for r in cohort)/len(cohort)
    majority=100*max(Counter(r['system_group'] for r in cohort).values())/len(cohort)
    cs,sg=([pct(bit,key) for key in ('correct','opxrd_10keV_label')] for bit in (1,2))
    m.paragraph('To measure what the error',len(cohort),*fmt('.1f',cs[0],sg[0],100*(1-1.23984/1.54439),cs[1],sg[1],majority))
    doses=survey['planted']
    base=doses['ka2']
    s.paragraph('**OpenAlphaDiffract.**',*fmt('.1f',base['crystal_system']['ref'],base['space_group']['ref']),base['crystal_system']['n'],
                *fmt('.2f',majority),len(cohort),plant['crystal_system']['clusters'],
                *fmt('.2f',-plant['crystal_system']['diff'],*cs),227,226,*fmt('.2f',majority,-plant['space_group']['diff'],*sg))
    s.paragraph('We also tested twelve',*fmt('.2f',doses['dose_-1.00%']['space_group']['diff']),
                *fmt('.3f',doses['dose_-1.00%']['space_group']['p']),
                *fmt('.2f',*(doses[k][axis_name]['diff'] for k in ('dose_-2.00%','dose_+5.00%')
                             for axis_name in ('crystal_system','space_group'))))
    runs = rows('01_opxrd/overlay/runs.csv')
    sets = [[r for r in runs if r['subset']==name and r['action']==action]
            for name,action in [('LBNL-A','recover_q'),('LBNL-B','recover_q'),('LBNL-A','retain'),('LBNL-A','review')]]
    beam=sets[0][0]['declared']
    m.paragraph('**Figure 1.',len(runs),sets[0][0]['declared'],sets[0][0]['axis_wavelength'],sets[0][0]['declared'])
    for i,group in enumerate(sets+[runs],1):
        counts = len(group),sum(int(r['entries']) for r in group)
        m.row(1,i,*counts,end=3)
        s.row(1,i,*counts,sum(int(r['new_distinct']) for r in group),end=4)
    for i,group in enumerate(sets,1):
        if i<4:
            peak='Cu' if i<3 else '10keV'
            angles=[float(r['cu_angle' if i<3 else 'native_angle']) for r in group if r['peak']==peak]
            extra=[len({r['grid_sha256'] for r in group}),len(angles),len(group)]
            if i==3: extra.append(10)
            extra+=fmt('.3f' if i<3 else '.2f',min(angles),max(angles))
            if i==1: extra.extend('A'+r['run'] for r in group if r['peak']!=peak)
        else: extra=sorted({int(r['n_angles']) for r in group})
        s.row(1,i,*[str(v).lstrip('A') for v in extra],group[0]['axis_wavelength'] or group[0]['declared'],start=4,exact=False)
    s.row(1,5,*[z for part in [sets[:2],sets[2:]] for z in
                (sum(map(len,part)),sum(int(r['entries']) for group in part for r in group))],start=4)
    for i,r in enumerate([axis,cod['axis_mismatch'],swapped,cod['CNRS'],
                          dict(n=survey['small']['patterns'],count=survey['small']['pairs']['count'])],1):
        m.row(2,i,r['n'],r['count'],format(100*r['count']/r['n'],'.2f' if i==2 else '.1f'),start=2)
    s.row(2,1,axis['count'],op['labelled'],start=1)
    natural = survey['natural']
    for i,group in [(2,natural),(4,survey['planted']['opxrd_10keV_label']),(5,survey['planted']['ka2'])]:
        x,y = values(group,'cs sg' if i==2 else 'crystal_system space_group')
        stats = [x['n'],x['clusters'],natural['reversed'] if i==2 else group['majority_system']['pct']] if i!=5 else [x['n'],x['clusters']]
        for r in (x,y):
            stats.extend(fmt('.2f',r['ref'],r['alt']))
            stats.extend(format(z,'+.2f' if z else '.2f') for z in [r['diff'],*r['ci']])
        s.row(2,i,*stats)
    n=natural['cs']['n']
    s.row(2,3,n,n-natural['extra'],*[v for k in ('cs','sg') for v in
          (*fmt('.2f',natural[k]['ref'],natural[k]['dedup']),format(natural[k]['dedup_change'],'+.2f'))])
    groups=op['by_subset']
    for i,k in enumerate('LBNL-A LBNL-B LBNL-D EMPA USC HKUST-A HKUST-B IKFT total INT CNRS LBNL-C total'.split(),1):
        if k=='total':
            count,distinct = (sum(g[q] for name,g in groups.items() if i==13 or name not in ('INT','CNRS','LBNL-C')) for q in ('n','distinct'))
        else: count,distinct=values(groups[k],'n distinct')
        s.row(3,i,count,distinct,count-distinct,end=4)
    source=data('01_opxrd','reproduce_summary.json')
    emp,usc=source['empa'],source['usc']
    alloy=usc['alloy_check']
    phase=[usc['al_sg25'],*fmt('.3f',alloy['pearson_r'],alloy['intercept_A'])]
    m.paragraph('Two labelled subsets',*values(emp['candidate'],'hits n'),emp['positive']['n'],usc['al_sg25'],*fmt('.3f',alloy['pearson_r']),*fmt('.4f',alloy['intercept_A']))
    m.paragraph('**Figure 4.',*[v for k in ['candidate','216-240','41-81'] for v in values(emp[k],'hits n')],usc['al_sg25'],*fmt('.3f',alloy['pearson_r']))
    s.paragraph('Every one of the 95',usc['al_sg25'],*fmt('.3f',*alloy['a_range']))
    s.paragraph('a = 3.6146',*fmt('.4f',alloy['intercept_A'],alloy['slope_A']),*fmt('.3f',alloy['pearson_r']))
    s.paragraph('**USC.** Of the 338',groups['USC']['n'],usc['al_fraction_by_group']['25']+usc['al_fraction_by_group']['missing'],usc['al_sg25'],*fmt('.4f',*alloy['fraction_range']),alloy['host_cubic_cell'])
    review=rows('01_opxrd/overlay/usc.csv')
    assert len(review)==usc['al_sg25'] and {(r['action'],r['deposited_al_spacegroup']) for r in review}=={('review','25')}
    len_entries_b=sum(int(r['entries']) for r in sets[1])
    s.row(3,1,axis['count']-len_entries_b,op['dat_floors'][1],start=4,exact=False)
    s.row(3,2,len_entries_b,start=4,exact=False)
    s.row(3,4,*values(source['empa']['candidate'],'hits n'),start=4,exact=False)
    s.row(3,5,source['usc']['al_sg25'],start=4,exact=False)
    s.row(3,7,op['HKUST_B'][0],start=4,exact=False)
    s.row(3,10,*fmt('+d',op['rescaled']),sum(n for k,n in op['reversed_lines'].items() if k.startswith('INT ')),op['INT'][3],groups['INT']['short_flat'],start=4,exact=False)
    s.row(3,10,op['label_classes']['INT']['ordered Cu'],op['label_classes']['INT']['ordered Mo'],op['label_classes']['INT']['missing'],start=4,exact=False)
    s.row(3,11,*[op['label_classes']['CNRS'][k] for k in ('ordered Cu','ordered Mo','missing')],start=4,exact=False)
    s.row(3,11,cod['CNRS']['count'],start=4,exact=False)
    s.row(3,12,groups['LBNL-C']['short_flat'],groups['LBNL-C']['n'],start=4,exact=False)
    s.row(3,13,*fmt('+d',op['rescaled']),op['exact']+op['rescaled'],*fmt('.2f',100*(op['exact']+op['rescaled'])/axis['n']),op['cross_subset'],start=4)
    wavelengths=source['source']['primary_secondary']
    ga=next(key for key in source['prior']['metadata_counts'] if key.startswith('`1.208'))
    wavelengths['Ga beta']=[float(v) for v in ga.split('`')[1::2]]
    lines=op['reversed_lines']
    # The three INT copper pairs differ slightly from the lookup entry.
    int_cu={(float(r['w1']),float(r['w2'])) for r in rows('01_survey/archive.csv')
            if r['record'].startswith('INT/') and r['w2'] and float(r['w1'])>float(r['w2'])>0 and abs(float(r['w1'])-1.544)<.001}
    (int_a,int_b),=int_cu
    for i,element in enumerate(['Cu','Ga beta','Co','Mo','Cr'],1):
        count=sum(n for k,n in lines.items() if k.endswith(' '+element))
        if i<5:
            a,b=wavelengths[element]
            extra=fmt('.5f',int_b) if i==1 else []
            s.row(4,i,*fmt('.5f',a,b),*extra,*fmt('.5f',b,a),*extra,*fmt('+.3f',100*(a/b-1)),*(fmt('+.3f',100*(int_a/int_b-1)) if i==1 else []),start=2,end=5)
        else:
            metal=values(wavelengths,'Cr Fe Ag')
            bias=[100*(a/b-1) for a,b in metal]
            s.row(4,i,*[v for j,pair in enumerate(metal) for v in fmt('.6f' if j==2 else '.5f',*pair)],*fmt('+.3f',min(bias)),*fmt('.3f',max(bias)),start=2,end=5)
        s.row(4,i,count,*([count-lines['INT Cu'],lines['INT Cu']] if i==1 else []),start=5)
    def interval(r):
        return [format(r['pct'],'.2f'),*[format(x,'.2f') if x else '0' for x in r['ci95']]]
    for i,k in enumerate('grid scale rescale regrid clip smooth floor'.split(),1):
        g=survey['scale'] if k=='scale' else survey['heldout'][k]
        s.row(5,i,*[v for r in values(g,'false_positive miss') for v in (r['count'],r['n'],*interval(r))],end=3)
    for i,r,flags in [(1,cod['axis_mismatch'],cod['axis_flags']),(2,cod['swapped_columns'],cod['noise_flags']),
                      (3,swapped,None),(4,cod['clipped'],cod['clipped']['count']),(5,rr['axis_mismatch'],rr['axis_flags']),(7,cr['copies'],cr['copies']['count'])]:
        stats=interval(r)
        if i in (4,5): stats[1]=format(r['ci95'][0],'.2f')
        s.row(6,i,r['n'],*([flags] if flags is not None else []),r['count'],*stats,start=2,end=6)
    # Restrict every subgroup to continuous profiles, including at paper level.
    loops=rows('01_survey/columns.csv')
    continuous={r['cod']:r for r in loops if r['cod'] not in census['peak_tables']}
    assert len(continuous)==swapped['n']
    swapped_ids={r['cod'] for r in loops if r['cod'] in continuous and
                 {r[k] for k in ('integers','poisson') if r[k]}=={'swapped'} and
                 (r['smooth_observed'],r['smooth_calculated'])==('1','0')}
    assert len(swapped_ids)==swapped['count']
    outside={c for c,r in continuous.items() if r['in_crystaldb']=='0'}
    papers={r['paper'] for r in continuous.values()}
    affected={continuous[c]['paper'] for c in swapped_ids}
    groups=[len(swapped_ids & outside),len(outside),len(affected),len(papers)]
    inside=len(continuous)-len(outside)
    outside_undecided=census['outside_classifications']['undecided']
    s.row(6,3,census['paired_files'],len(census['peak_tables']),census['classifications']['undecided'],*groups[:2],outside_undecided,start=6)
    s.paragraph('**Column order in the COD.**',census['paired_files'],len(loops),*census['peak_tables'],swapped['n'],len(loops)-len(census['peak_tables']))
    s.paragraph('The rule calls 41',swapped['count'],census['classifications']['right'],census['classifications']['undecided'],
                *fmt('.2f',100*len(swapped_ids-outside)/inside),inside,*fmt('.2f',swapped['pct']),swapped['count'],swapped['n'],*fmt('.2f',*census['continuous_1317_paper_bootstrap95']),
                *groups[2:],*fmt('.2f',100*len(affected)/len(papers)),census['swapped_author_groups'],sum(census['swapped_files_by_group'][:2]),len(swapped_ids))
    und=matches['undecided']; five=census['layout5']
    s.paragraph('**Least-squares weights.**',matches['right']['observed'],matches['swapped']['calculated'],both['right'],matches['right']['observed'],both['swapped'],matches['swapped']['calculated'],und['observed'],und['calculated'],five['files'],*values(five['classifications'],'swapped undecided'))
    assert five['undecided_weight_match']['calculated']==und['calculated']
    soft,by_paper=census['software_files'],census['software_papers']
    s.paragraph('**Software.**',soft['TOPAS']['n'],soft['other']['n'],soft['missing']['n'],soft['TOPAS']['count'],soft['other']['n'],soft['other_undecided'],soft['missing']['count'],
                *values(by_paper['TOPAS'],'count n'),*fmt('.2f',by_paper['TOPAS']['pct'],*by_paper['TOPAS']['ci95']),by_paper['other']['n'],*fmt('.2f',by_paper['other']['ci95'][1]),*fmt('.1e',by_paper['fisher_p']))
    s.paragraph('**Reuse.**',swapped['count'],cod['CNRS']['n'],cod['CNRS']['count'],*fmt('.2f',cod['CNRS']['pct'],*cod['CNRS']['ci95']),cod['CNRS_distinct_profiles'],*values(cod['overlap']['RealBind'],'count n'),*values(cod['overlap']['Paschapur'],'count n'))
    s.row(6,6,rr['copies']['n'],rr['clipped']['n'],*[rr[k]['count'] for k in ('copies','clipped')]*2,*interval(rr['copies']),start=2,end=6)
    s.row(6,6,rr['noise_flags'],rr['noise_judged'],start=6)
    s.row(6,8,cr['POWBASE']['n'],cr['DARA']['n'],0,0,0,0,'0.00',0,cr['POWBASE']['ci95'][1],0,format(cr['DARA']['ci95'][1],'.2f'),start=2,end=6)
    s.row(6,9,survey['small']['patterns'],0,0,'0.00',*values(survey['small']['pairs'],'n count'),*interval(survey['small']['pairs'])[1:],start=2)
    hk=data('01_opxrd','peak_fits/results.json')['HKUST_B']
    total=hk['totals']['all']
    m.paragraph('The HKUST-B subset',total['n'],total['normalized'],hk['partition']['three_plus']['n'],total['normalized'])
    other=hk['partition']['none_other']
    s.paragraph('In 414 of the 499',total['normalized'],total['n'],total['zero_Q25'],other['n'],*fmt('.3f',100*other['roughness_range'][0]),*fmt('.2f',100*other['roughness_range'][1],100*other['zero_share_range'][1]))
    for i,r in enumerate(values(hk['partition'],'three_plus one_two none_normalized none_other angle_resets')+[hk['totals']['all']],1):
        s.row(7,i,*values(r,'n normalized zero_Q25 over_30pct'))
