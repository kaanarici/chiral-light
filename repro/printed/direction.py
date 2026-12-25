from .common import HERE, data, fmt, rows, values
from functools import cache
from importlib import import_module
import math
import re
import unicodedata
from .films import crystal_ranges, film_signals


@cache
def flat_signals():
    solver=import_module('06_direction.verify')
    return {k:max(abs(solver.mixture(solver.axes_spectra(k),(.001,.001,.998))[0])) for k in solver.VERSIONS}


def compound_tables(m,s,d,meta,parents):
    partners=d['partners']
    lead=[k for k in partners if k not in parents[1:]]
    mixed=[k for k in d['cancellation'] if k not in partners]      # no separate cross-layer group
    keys=lead+mixed
    words='zero one two three four five six seven eight nine ten'.split()
    count=words[len(keys)]
    for doc in (m,s):
        for phrase in ('chiral layered halides','compounds'):
            prefix=r'(?:all |and )' if doc is m and phrase=='compounds' else ''
            matches=re.findall(r'(?i)\b'+prefix+r'(\w+) '+phrase,r' '.join(doc.lines))
            found=[x.lower() for x in matches if x.lower() in words or x.isdigit()]
            if not found or set(found)!={count}:
                doc.errors.append(f'{doc.path} {phrase}: expected {count}, found {found}')
    m.paragraph(count+'-compound tables',2,5)
    m.paragraph('and '+words[len(keys)-1]+' other halides',2)
    m.paragraph('## '+words[len(lead)].capitalize()+' chiral lead halides')
    residue=math.ceil(100*max(r['residue'] for r in d['cancellation'].values()))
    for k in mixed:
        r=d['shape'][k]; pair=fmt('+.2f',r['side_high'],r['side_low'])
        if r['high_at']>r['low_at']: pair.reverse()
        m.paragraph('Replacing lead by tin',residue,*pair,round(max(r['side_high'],-r['side_low'])/abs(r['face'])))
    def mismatch(k,p=None):
        a,b=values(p or partners[k],'in_plane cross_layer')
        return 100*abs(a+b)/max(abs(a),abs(b))
    def formula(name):
        return unicodedata.normalize('NFKC',name).split(',')[0].split(' [')[0].strip()
    by_name={formula(meta[k]['crystal']).replace('(R-', '(S-'):k for k in keys}
    for doc,table in [(m,1),(s,4)]:
        seen=[]
        for i,row in enumerate(doc.tables[table-1],1):
            label=formula(row[0])
            if label not in by_name: continue
            seen.append(label)
            k=by_name[label]; r=d['shape'][k]; p=partners.get(k)
            lobes=values(r,'side_high side_low')
            if r['high_at']>r['low_at']: lobes.reverse()
            strength=fmt('+.0f',*values(p,'in_plane cross_layer')) if p else []
            if not p and doc.tables[table-1][i-1].count(' mixed ')!=(2 if doc is m else 3): doc.errors.append(f'{doc.path} table {table}: {label} must read mixed')
            if doc is m:
                face=format(r['face'],'+.3f' if k==parents[0] else '+.2f')
                spec='+.1f' if max(map(abs,lobes))>=1 and k!=parents[0] else '+.2f'
                doc.row(table,i,face,*fmt(spec,*lobes),*strength)
            else:
                doc.row(table,i,*fmt('+.3f',r['face']),*fmt('+.2f',*lobes),*fmt('.3f',meta[k]['binding_eV']),
                        *([round(p['gap']),*strength,round(mismatch(k))] if p else [round(100*d['cancellation'][k]['residue'])]))
        if sorted(seen)!=sorted(by_name) or len(seen)!=len(doc.tables[table-1]) or len(seen)!=len(keys):
            doc.errors.append(f'{doc.path} table {table}: expected {sorted(by_name)}, found {[r[0] for r in doc.tables[table-1]]}')
    gaps=[r['gap'] for r in partners.values()]
    bound=math.ceil(max(map(mismatch,partners)))
    m.paragraph('Three features are common',round(min(gaps)),round(max(gaps)),bound)
    s.paragraph('**The balance between',120,3,'0.4',80,bound,120,residue,round(min(gaps)),round(max(gaps)))
    s.paragraph('In the tin iodide the two in-plane',120,residue)
    solver=import_module('06_direction.verify')
    worst=[max(mismatch(k,solver.partners(k,**o)) for k in partners) for o in (dict(top=160.),dict(join=2.))]
    s.paragraph('The selection matters',160,round(worst[0]),2,3,round(worst[1]))
    s.paragraph('**Supplementary Table 4 |',1000,40,meta[parents[0]]['screening'])



def film_spreads():
    """Signal range and diffraction widths of the 62 spin-coated films: flattest two, strongest twelve, widest."""
    samples=sorted((float(r['tilt_spread_deg']),abs(float(r['1000g']))) for r in rows('03_texture_reading/moral.csv'))
    tilt,signal=zip(*samples)
    strong=sorted(samples,key=lambda p:-p[1])[:12]
    broad=[v for t,v in samples if t>7]
    assert fmt('.2f',*tilt[:2])==['1.43','1.48']
    return ([len(samples),*fmt('.3f',min(signal)),*fmt('.2f',max(signal))],
            fmt('.1f',*tilt[:2]),fmt('.2f',*signal[:2]),
            fmt('.1f',min(strong)[0],max(strong)[0]),[len(broad),7,*fmt('.2f',max(broad))])


def labels(doc,table,*expected):
    """The first column must name the rows in this order, so a value cannot sit under another label."""
    found=[row[0].strip() for row in doc.tables[table-1]]
    if found!=list(expected): doc.errors.append(f'{doc.path} table {table}: expected rows {list(expected)}, found {found}')


def direction(m,s):
    d=data('06_direction'); run=data('06_direction','runs.json'); crystals=data('04_crystals')
    meta=run['runs']; shapes=d['shape']; pairs=d['pair']
    parents=[k+'|fix20|6' for k in ('t298','t200','t200_hn','t100','jana','scan')]
    ref=parents[0]; br='br3|fix20|6'; nea='nea|fix20|6'
    mesh=meta[ref]['mesh']
    m.paragraph('Ground-state densities were calculated',run['parent_atoms'],mesh,mesh,'0.17')
    m.paragraph('Signals represent',40,2.2)
    s.paragraph('Throughout these notes',1000,1000,40,2.2)
    s.paragraph('Ground-state electronic-structure calculations',run['parent_atoms'],mesh,mesh)
    temps=[int(k[1:4]) for k in parents[:4]]
    m.paragraph('Repeating the calculation across',temps[0],temps[1],temps[3],temps[2])
    s.paragraph('We evaluated six versions',temps[0],temps[1],temps[3],temps[2])
    def lobes(k):
        return fmt('+.2f' if k in parents or k.startswith('t200') else '+.1f',*values(shapes[k],'side_high side_low'))
    def face(k): return format(shapes[k]['face'],'+.3f' if k not in (br,nea) else '+.2f')
    compound_tables(m,s,d,meta,parents)
    versions=['Measured, 298 K [5]','Measured, 200 K [5]','200 K, adjusted H positions','Measured, 100 K [5]','Symmetrised relaxation of Jana and co-workers [5]','Relaxed by Pols and co-workers [6]']
    labels(s,2,*versions)
    labels(s,3,versions[0],'298 K, adjusted H positions',versions[1],versions[2],versions[3],'100 K, adjusted H positions',*versions[4:],'Relaxed in measured unit cell (this work)')
    square=lambda n: rf'${n} \times {n}$'
    labels(s,1,f'Reference: {square(20)} mesh, 4v + 4c bands, screening 6.0',f'Finer zone sampling: {square(24)} mesh',f'Coarser zone sampling: {square(16)} mesh',f'{square(16)} mesh, half photon-momentum step',f'{square(16)} mesh, 8 valence bands',f'{square(16)} mesh, screening 5.5 (binding 0.185 eV)')
    tests=['t200|'+k for k in ('fix20|6','fix24|6','fix16|6','q25|6','v8|6','fix16|5.5')]
    for i,k in enumerate(tests,1):
        r=meta[k]
        controls={1:[r['valence_bands'],r['conduction_bands'],r['screening']],5:[r['valence_bands']],6:[r['screening'],*fmt('.3f',r['binding_eV'])]}
        s.row(1,i,r['mesh'],r['mesh'],*controls.get(i,[]),*lobes(k),face(k),start=0)
    assert meta[tests[3]]['momentum_step']*2==meta[tests[2]]['momentum_step']
    binding=[meta[k]['binding_eV'] for k in parents]
    energies=[round(pairs[k]['second']['energy']) for k in parents]
    for i,k in enumerate(parents,1):
        s.row(2,i,*lobes(k),face(k),*fmt('.3f',binding[i-1]),*fmt('+.0f',*(pairs[k][q]['side'] for q in ('main','second'))),energies[i-1])
    integrals={**d['face_on_band_integrals']['recomputed_in_04_crystals'],**d['face_on_band_integrals']['copied_from_runs_json']}
    for i,k in enumerate('t298 t298_hn t200 t200_hn t100 t100_hn jana scan ours_relaxed'.split(),1):
        s.row(3,i,*fmt('+.1f',integrals[k]))
    r=shapes[ref]; ratio=round(r['side_high']/r['face'])
    o=d['orientations']; cap=fmt('.1f',*values(o['ceiling'],'40 50'))
    m.paragraph('**Figure 1 |',temps[0])
    m.paragraph('**Figure 4 |',40,'0.3','1.0')
    m.paragraph('**Table 1 |',1000,40)
    peaks=[lobes(ref)[0],round(-r['high_at']),lobes(ref)[1],round(r['low_at'])]
    full=d['full']
    solver=import_module('06_direction.verify')
    x,y,z=solver.full_reference()
    mask=(x>=-150)&(x<=65)
    full_peaks=[format(full['side_high'],'+.2f'),round(-x[mask][y[mask].argmax()]),
                format(full['side_low'],'+.2f'),round(x[mask][y[mask].argmin()])]
    assert round(full['side_high']/full['face'])==ratio
    m.paragraph('The calculated spectrum of',1000,40,round(40*math.sqrt(8*math.log(2))),2.2,temps[0],format(full['face'],'+.3f'),*full_peaks,ratio)
    spacing=[]
    for width in (40,20):
        side=solver.spectra(ref,width=width)[0]
        spacing.append(int(side.argmin()-side.argmax()))
    m.paragraph('Second, the temperature dependence',temps[0],40,20,*spacing)
    strengths=[format(pairs[ref][k][q],'+.0f') for q in ('side','face') for k in ('main','second')]
    gap=round(pairs[ref]['second']['energy']-pairs[ref]['main']['energy'])
    second=[energies[0],format(pairs[ref]['second']['across_layers']*100,'.1f')]
    m.paragraph('Two orthogonal kinds',temps[0],round(d['in_plane'][ref]['split']),second[0],gap,second[1],*strengths[:2])
    m.paragraph('Face-on light lacks',*strengths[2:])
    s.paragraph('main bright exciton',temps[0],*second,gap,*[z+'e-6' for z in strengths],40,*peaks,face(ref)[1:],ratio)
    widths=fmt('+.2f',*values(d['narrow'],'30 20'))
    m.paragraph('**Table 1 |',peaks[2],full_peaks[2],*fmt('+.0f',d['partners'][ref]['cross_layer']),strengths[1],15,75)
    sensitivity=d['gap_sensitivity']
    change=round(100*(1-sensitivity['50']/sensitivity['2']))
    m.paragraph('Published values differ',gap,temps[0],2,50,change,temps[0],lobes(ref)[0],40,widths[0],30,widths[1],20)
    s.paragraph('In an idealised pair, let',2,50,change,*crystal_ranges(d),temps[0],lobes(ref)[0],40,widths[0],30,widths[1],20)
    s.paragraph('**Supplementary Table 1 | Numerical convergence',1000,40)
    s.paragraph('**Supplementary Table 3 | Single-particle','-0.55','+0.30')
    limits=[format(v,spec) for key,spec in [('side_high','+.2f'),('side_low','+.2f'),('face','+.3f')]
            for fn in ([max,min] if key=='side_low' else [min,max]) for v in [fn(shapes[k][key] for k in parents)]]
    ratios=[max(shapes[k]['side_high'],-shapes[k]['side_low'])/abs(shapes[k]['face']) for k in parents]
    limits.extend(fmt('.1f',min(ratios),max(ratios)))
    def contrast(k):
        r=shapes[k]
        return max(r['side_high'],-r['side_low'])/abs(r['face'])
    variants=[contrast(k) for k in tests]
    uncertainty=[round(min(variants)),round(max(variants))]
    other=[contrast(k+'|fix20|6') for k in ('br3','nea','clbr','mha','dai')]
    s.paragraph('The tables and orientation survey',full_peaks[2],'+'+str(full_peaks[3]),
                *fmt('.1f',other[2],full['clbr_ratio']))
    survey=run['band_survey']
    band={k:abs(v['in_plane']/v['normal']) for k,v in survey.items()}
    lead=[v for k,v in band.items() if not k.startswith('snr')]
    passed=[k for k in band if not k.endswith('_hn') and min(band[k],band[k+'_hn'])>=3
            and survey[k]['in_plane']*survey[k+'_hn']['in_plane']>0]
    assert passed==['clbr']
    s.paragraph('A separate band-only survey',*fmt('.1f',min(lead),max(lead),band['snr'],band['snr_hn']))
    m.paragraph('The contrast between directions',ratio,*fmt('.1f',*other,min(lead),max(lead)))
    bound=math.ceil(max(100*abs(v['in_plane']+v['cross_layer'])/max(abs(v['in_plane']),abs(v['cross_layer'])) for v in d['partners'].values()))
    m.paragraph('Averaged over the two in-plane directions, light',temps[0],ratio,*limits[-2:],round(contrast('snr|fix20|6')),*fmt('.1f',min(other),max(other)),bound)
    m.paragraph('Across all six versions',min(energies),max(energies),*limits,temps[1],*uncertainty)
    s.paragraph('In every crystal version',min(energies),max(energies),*limits)
    s.paragraph('Exciton energies, wavefunctions',meta[ref]['screening'],*fmt('.3f',min(binding),max(binding)),'0.17')
    s.paragraph('Supplementary Table 1 documents',temps[1],mesh,mesh,format(math.ceil(1000*max(abs(shapes[k]['face']) for k in tests))/1000,'.3f'),*uncertainty)
    caesium=fmt('+.1f',*values(crystals,'full_intact_so25 cs_intact_so25'))
    m.paragraph('The atomic coordinates also affect',*caesium)
    s.paragraph('Replacing the chiral organic',*[v+'e-6' for v in caesium],round(100*crystals['nea_cs']/crystals['nea_intact']))
    near=d['near_gap'].copy()
    bands=run['band_integrals_1e6eV2'].copy()
    bands['t100_hn']=extra=data('06_direction','t100_hn.json')
    def weight(field):
        return sum(v for axis in extra.values() for i,v in enumerate(axis[field])
                   if -.05<axis['E0']+axis['dE']*i<.1)
    near['t100_hn']=1000*2.2*extra['x']['Eg']/1973.269804*weight('R')/weight('S_E')
    assert len(bands)==7 and bands.keys()==near.keys()
    side=[(r['x']['I']+r['y']['I'])/2 for r in bands.values()]
    near=near.values()
    s.paragraph('When electron-hole attraction', '-0.55','+0.30',*fmt('+.1f',min(side),max(side)),'0.05','0.10',*fmt('.2f',min(near),max(near)))
    s.paragraph('Pseudopotential cross-check',*[str(round(run['test_layer_1e6eV2'][p][axis]))+suffix for axis in 'yx' for p,suffix in [('SG15',''),('PseudoDojo','e-6')]])
    limit,=re.findall(r'^LIMIT=(\S+)$',(HERE/'06_direction/check_pair_equations.py').read_text(),re.M)
    s.paragraph('Independent coupled-exciton solver',limit)      # the limit enforced by that test, not an error it measured
    sister=d['sister']; signals=fmt('.2f',*values(sister,'measured_peak calculated_peak'))
    fit=[*fmt('.2f',sister['scale']),round(100*sister['explained'])]
    depth=int(round(100*sister['calculated_peak']/sister['measured_peak'],-1))
    full_score=round(100*full['sister']['explained'])
    assert signals==fmt('.2f',*values(full['sister'],'measured_peak calculated_peak'))
    assert depth==int(round(100*full['sister']['calculated_peak']/full['sister']['measured_peak'],-1))
    m.paragraph('Testing calculated face-on',face(br),40,30,depth,*signals[::-1],full_score)
    m.paragraph('**Figure 3 |',30,depth)
    half=solver.film_half_height()
    s.paragraph('The calculation used the experimental',round(half['peak_nm']),round(half['low']),'+'+str(round(half['high'])),round(-half['first_below']),round(-half['first_below']/math.sqrt(2*math.log(2))),30,105)
    gaps=[meta[k]['pbe_gap_eV'] for k in shapes if k.endswith('|fix20|6')]
    m.paragraph('The calculated band gaps are',*fmt('.2f',min(gaps),max(gaps),meta[ref]['pbe_gap_eV']))
    energy=solver.PHOTON
    s.paragraph('**Supplementary Table 4 |','2.45',*fmt('.2f',*(energy[k] for k in ('br3','clbr','nea','snr'))))
    fine=meta['br3|fix24|6']['mesh']
    s.paragraph('The calculation used the experimental',40,*lobes(br),face(br),signals[1],30,signals[0],full_score,*fmt('.2f',full['sister']['scale']),mesh,mesh,*fmt('.2f',full['sister24']['scale']),fine,fine,*fit,fine,fine,*fmt('.2f',d['sister24']['scale']))
    tilt=[*fmt('.2f',*values(d['nea'],'tilt scale')),round(100*d['nea']['explained'])]
    full_tilt=[*fmt('.2f',*values(full['nea'],'tilt scale')),round(100*full['nea']['explained'])]
    alone=round(100*full['nea']['explained_face_on_only'])
    m.paragraph('The NEA bromide film',*full_tilt,alone)
    m.paragraph('**Figure 3 |',49,alone)
    s.paragraph('Using the same fixed screening',*lobes(nea),face(nea),*full_tilt,alone,*tilt)
    heights,red,offset=film_signals()
    library,angles,flat,strong,broad=film_spreads()
    control=[*fmt('.2f',heights[0])]
    gel=fmt('.1f',*heights[1:])
    floors=fmt('.2f',*(min(v[w] for v in o['red_side'].values()) for w in ('40','50')))
    continuous=data('03_texture_reading','calculated_sheets.json')['results']['every_orientation']
    assert cap==fmt('.1f',*(continuous[w]['largest'] for w in ('40','50')))
    assert floors==fmt('.2f',*(continuous[w]['lowest_63_below'] for w in ('40','50')))
    tilt_limit=format(o['control_tilt'],'.2f')
    flat_calc=flat_signals()
    m.paragraph('Maximising over orientations for each',cap[0],40,cap[1],50,*library,angles[1],*flat[::-1],*strong,
                *fmt('.2f',flat_calc[ref]),*broad,*control,tilt_limit)
    m.paragraph('the twelve strongest films',*strong)
    s.paragraph('The twelve strongest films',*strong)
    m.paragraph('The gel films reach',*gel,offset[2],*fmt('.1f',*red[1:]),floors[1],50)
    s.paragraph('Single-crystal orientation survey.',cap[0],1000,40,temps[1],cap[1],50,*fmt('.1f',o['ceiling']['30']),30,
                *fmt('.1f',o['ceiling']['20']),20,*fmt('.1f',o['random']))
    s.paragraph('Moral and co-workers',*library,*angles,*flat,*strong,strong[1],'0.002',
                *fmt('.2f',max(flat_calc.values()),flat_calc[ref]),temps[0],*broad)
    s.paragraph('For Lee and co-workers',*control,offset[0],tilt_limit,*gel,offset[2],floors[0],40,floors[1],50)
    def extrema(kind,lobe):
        ranked=sorted((o['oblique'][k][kind][lobe] for k in parents),key=abs)
        return [ranked[0],ranked[-1]]
    v=extrema('film','lower')+extrema('film','upper')
    predictions=[*fmt('+.2f',*v),*[round(abs(x)*1.6*32.98) for x in v],'1.6']
    b=fmt('+.2f',*extrema('toward_b','lower'))
    shallow,deep=extrema('toward_a','upper')
    a=[*fmt('+.2f',extrema('toward_a','lower')[-1]),*fmt('.3f',shallow),*fmt('.2f',deep)]
    m.paragraph('Two benchtop experiments',60,2.2,*predictions,9.3,*b,8.9,*a)
    q=(math.sin(math.radians(60))/2.2)**2
    s.paragraph('For oblique illumination',60,2.2,*fmt('.3f',q),*predictions,9.31,temps[0],*b,'8.90',*a)
