"""Regenerate evidence, challenge independent formulations and inject physical faults."""
import json
import platform
import numpy as np
import scipy
import matplotlib
from scipy.stats import binomtest
import forward as fw
import hard_benchmark as bench
import causal_impostor as ci
from fields import tr,scatter,slab,material,star,layer_s,transfer,generator
from inverse import Q,design,recover,increments,classify
from resolution import sweep,challenge

if not __debug__:
    raise RuntimeError('assertions required')


def peak(a):
    return float(np.max(abs(a)))


def poles(widths):
    return np.concatenate([np.roots([1,1j*w,-1]) for w in widths])


def check_synthesis(designs):
    assert set(designs)==set(ci.DESIGNS)
    assert poles(ci.WIDTHS).imag.max()<0
    assert min(ci.STRENGTH)>0 and min(ci.EINF)>1
    checks = {}
    for name,obj in designs.items():
        coupling,double,_ = ci.DESIGNS[name]
        x = np.array(obj['parameters'])
        assert len(x)==(20 if double else 10)
        assert x[:,:15:5].min()>=1 and np.isfinite(x).all()
        assert np.allclose(coupling,obj['coupling'])
        assert np.min(np.sum(x[:,:15].reshape(len(x),3,5)[:,:,1:]**2,axis=-1))>0
        lam = np.linspace(435.,699.,1057)
        assert peak(ci.target(-lam,coupling)-ci.target(lam,coupling).conj())<1e-13
        assert peak(ci.library(-lam)-ci.library(lam).conj())<1e-13
        mats,d = ci.layers(x,lam)
        assert abs(d.sum()-ci.D)<1e-11 and min(d)>0
        assert peak(mats[...,:3,3:])==0
        assert ci.loss_min(mats[...,:3,:3])>0 and ci.loss_min(ci.target(lam,coupling))>0
        assert obj['min_trace']>1.e-3 and obj['sigma_max']<1
        assert obj['recovered_K']<2.e-10 and obj['recovered_stack_error']<2.e-9
        assert obj['recovered_target_error']<2.e-9
        # Independent modal check for all wavelengths, including the backing.
        e = 1239.841984/lam
        ox = 2.83+1.12*6.1**2/(6.1**2-e*e-1j*.073*6.1*e)-1.28**2/(e*e+.18j*e)
        b = fw.evolve(*fw.modes(fw.medium(ox[:,None,None]*np.eye(3)),Q),615,lam)
        s = fw.observe(b@fw.evolve(*fw.modes(ci.target(lam,coupling),Q),ci.D,lam),Q)
        p = b
        for c,h in zip(mats,d,strict=True):
            p = p@fw.evolve(*fw.modes(c,Q),h,lam)
        t = fw.observe(p,Q)
        err = ci.metric(s-t)
        for key in err:
            assert abs(err[key]-obj['errors']['band'][key])<1e-10
        assert err['max']<1e-4 and err['rms']<.1*obj['errors']['null']['rms']
        assert all(obj['errors'][tag]['max']>4*err['max'] for tag in ['normal','diagonal','growth'])
        assert peak(np.linalg.svd(t,compute_uv=False))<1
        # Compare the whole spectrum, beyond two summary statistics.
        a,g = ci.series(x,lam,Q,coupling,False)
        check = max(peak(a[0]-t),peak(g[0]-s))
        assert check<1e-10
        checks[name] = dict(independent=err,solver_gap=check)
    return checks


def physics():
    rng = np.random.default_rng(9883)
    cases = [Q[:1],np.vstack([Q[0],-Q[0]]),np.array([[0.,0.],Q[0]]),
             np.array([[.2,0],[.45,0],[.72,0]]),Q]
    ranks = [int(np.linalg.matrix_rank(design(q))) for q in cases]
    assert ranks==[15,15,18,18,21]
    faults = {}
    residuals = []
    for _ in range(24):
        a = rng.normal(size=(3,3))
        b = rng.normal(size=(3,3))
        k = .025*rng.normal(size=(3,3))
        c = material(3.9*np.eye(3)+.12*(a+a.T),k,np.eye(3)+.04*(b+b.T))
        g = generator(c,Q)
        p = slab(c,Q,.63)
        s = scatter(p,Q,1,1.52)
        sr = scatter(slab(c,-Q,.63),-Q,1,1.52)
        two = layer_s(c,Q,.315)
        composed = star(star(two,two),scatter(np.eye(4),Q,1,1.52))
        residuals.append([peak(recover(g)-c),peak(s-tr(sr)),peak(tr(s).conj()@s-np.eye(4)),
                          peak(transfer(s,Q,1,1.52)-p),peak(composed-s)])
    assert np.max(residuals)<1e-10
    bad = c.copy()
    bad[3:,:3] = -1j*k
    faults['missing_transpose'] = peak(scatter(slab(bad,Q,.63),Q,1,1.52)-
                                         tr(scatter(slab(bad,-Q,.63),-Q,1,1.52)))
    faults['swap_azimuths'] = peak(recover(g[::-1])-c)
    try:
        recover(g[:1],Q[:1])
    except ValueError:
        faults['single_azimuth_rejected'] = True
    assert faults.get('single_azimuth_rejected')
    a = material(4*np.eye(3))
    u = np.array([0.,.15])
    aa = a.copy()
    aa[:2,:2] += np.outer(u,u)
    aa[:2,5] = 1j*u
    aa[5,:2] = -1j*u
    assert peak(generator(a,cases[3])-generator(aa,cases[3]))<1e-13
    assert peak(generator(a,Q)-generator(aa,Q))>.01
    t = ci.target(ci.TRAIN)
    t[:,3:,3:] = np.eye(3)
    faults['missing_magnetic_loss'] = -ci.loss_min(t)
    faults['unstable_pole'] = float(poles([-ci.WIDTHS[0]]).imag.max())
    bad = material(np.eye(3)*(3.5-.03j))
    faults['gain'] = peak(np.linalg.svd(scatter(slab(bad,Q,.5),Q),compute_uv=False))-1
    p = ci.backing(ci.TRAIN,Q)
    old = scatter(p,Q,1,1.52)
    new = scatter(p@slab(c,Q,2*np.pi*25/ci.TRAIN[:,None]),Q,1,1.52)
    correct = recover(increments(np.stack([old,new]),Q,ci.TRAIN)[0]/25)
    assert peak(correct-c)<1e-10
    prev,nxt = transfer(np.stack([old,new]),Q)
    faults['order'] = peak(nxt@np.linalg.inv(prev)-np.linalg.solve(prev,nxt))
    wrong = new.copy()
    wrong[...,:2,:2] *= np.exp(.03j)
    faults['unregistered_phase'] = peak(recover(increments(np.stack([old,wrong]),Q,ci.TRAIN)[0]/25)-c)
    try:
        increments(np.stack([old,scatter(p@slab(a,Q,1.56),Q,1,1.52)]),Q,ci.TRAIN)
    except ValueError as e:
        faults['branch_rejected'] = 'cut' in str(e)
    assert faults.get('branch_rejected')
    assert all(v>1e-7 for v in faults.values())
    return dict(ranks=ranks,round_trip_residual_max=np.max(residuals,axis=0).tolist(),faults=faults)


def validate_benchmark(b):
    assert b['freeze']['sources']==bench.hashes()
    rows = b['records']
    assert len(rows)==480 and len({r['sha256'] for r in rows})==480
    assert len({r['seed'] for r in rows})==480
    assert bench.summarize(rows)==b['summary']
    obs = np.load('.observations.npz')
    lam = obs['lam']
    decisions = json.load(open('predictions.json'))
    assert np.array_equal(lam,ci.TRAIN)
    assert len(decisions)==len(rows)
    for r,y,d,p in zip(rows,obs['y'],obs['depth'],decisions,strict=True):
        assert bench.digest(y.tobytes()+d.tobytes()+lam.tobytes())==p['sha256']==r['sha256']
        assert r['min_gap_nm']>0 and r['contact_nm']>0 and r['xz']>0
        assert .02<=r['spread']<=.05 and 1e-4<=r['drift']<=3e-4
        if r['sub']=='FTO':
            assert r['delta_nm'] and r['delta_index']
        if r['truth']=='K':
            assert min(r[k] for k in ['offsym','zz','trace'])>0
        else:
            assert r['trace']==0
        for key in bench.PROTOCOLS:
            assert p[key]==r[key]
        if r['cohort']=='weak':
            assert r['truth']=='twist' and .003<=abs(r['angle_rad'])<=.08
    main = [r for r in rows if r['cohort']=='main']
    assert [sum(r['truth']==v for r in main) for v in bench.CLASSES]==[80]*3
    assert [sum(r['kind']==v for r in rows) for v in ['low','high']]==[120,120]
    assert sum(r['sub']=='FTO' for r in rows)==160
    correct = np.array([[r[k]['decision']==r['truth'] for k in bench.PROTOCOLS] for r in main])
    discord = [int(np.sum(correct[:,i]&~correct[:,1-i])) for i in range(2)]
    # Test the physical input-to-decision route, including a repeatable real draw.
    y,d,_ = fw.simulate(rows[0]['seed'],rows[0]['kind'],rows[0]['sub'])
    assert bench.digest(y.tobytes()+d.tobytes()+lam.tobytes())==rows[0]['sha256']
    assert classify(y,d,lam)==rows[0]['growth']
    assert classify(y[:,[0,-1]],d[-1:],lam)==rows[0]['finished']
    # Poisoned stop and opaque sample must fail closed.
    for mut,why in [('nan','invalid exposure'),('opaque','transmission')]:
        bad = y.copy()
        if mut=='nan':
            bad[0,2,0,0,0,0] = np.nan
        else:
            bad[...,:2,2:] = 0
        try:
            classify(bad,d,lam)
        except ValueError as exc:
            assert str(exc)==why
        else:
            raise AssertionError(mut)
    return dict(correct_only=discord,paired_correct_p=float(binomtest(discord[0],sum(discord)).pvalue),
                bad_frame_rejected=True,opaque_rejected=True)


if __name__=='__main__':
    a = json.load(open('causal.json'))
    b = json.load(open('benchmark.json'))
    checks = dict(physics=physics(),synthesis=check_synthesis(a),benchmark=validate_benchmark(b))
    print(checks,flush=True)
    sweep_data = sweep()
    print([(r['pitch'],r['twist'],r['K'],r['rejects']) for r in sweep_data])
    versions = dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
                    matplotlib=matplotlib.__version__)
    bench.dump('results.json',dict(versions=versions,causal=a,benchmark=b,checks=checks,pitch=sweep_data,challenge=challenge(a)))
