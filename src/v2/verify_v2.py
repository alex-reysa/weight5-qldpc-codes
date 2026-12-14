"""Single offline V2 replay. No cloud calls and no sampling in the verifier."""
from codes import ROOT,OUT,read
import time,sys
def theorems():
    import class_bound,curve_opt,multi_proof,multi_compare,high_dimension,shear_bound
    class_bound.verify_all()
    curve_opt.verify_fixed()
    multi_proof.verify_multiple()
    multi_compare.check()
    high_dimension.verify()
    shear_bound.verify()
    import fibre_proof
    fibre_proof.verify()
    fibre_proof.audit()
    import endpoint_audit
    endpoint_audit.verify()
    import period_four_check
    period_four_check.verify()
    import dihedral_proof,dihedral_curve
    dihedral_proof.verify()
    dihedral_curve.verify()
    import low_result,leaf_proof,four_static
    low_result.verify()
    leaf_proof.verify()
    four_static.verify()
    import four_promote
    four_promote.take()
    import tower_masks,tower_three
    tower_masks.audit()
    tower_three.verify()
    import exchange
    exchange.chosen()
    import periodic_marks,four_signs,stagger_test
    periodic_marks.chosen()
    import cyclic_marks
    cyclic_marks.audit()
    import cycle_transport
    cycle_transport.verify()
    import three_arrays,three_proof,three_abelian
    three_arrays.classify()
    three_proof.run(verify=True)
    three_abelian.work(check=True)
    for name,fields,counts in (
        ('budget',['primitive','simple','positive','consider'],[1447975,1286766,55217,36285]),
        ('budget-ab',['primitive','simple','inspect','positive','consider'],[169701,144559,30697,7666,5459])):
        records=read(three_arrays.D/(name+'.json'))
        assert [sum(v.get(k,0)for v in records)for k in fields]==counts
    four_signs.verify()
    stagger_test.check('7_22_18')
    import colour_interval,colour_search,colour_check,flow_map,trefoil
    colour_interval.bounds(21,20)
    colour_search.search(7,18,16)
    for name in ('10_21_21','7_21_17','7_27_22','7_30_23'):colour_check.run(name)
    for s,L,n in ((7,18,36),(7,21,7),(10,21,18)):flow_map.check(s,L,n)
    trefoil.audit()
    import flow_read,flow_filter,jump_flow
    flow_read.verify()
    for n in (7,10):
        for step in (True,False):flow_filter.check(n,step)
    for L in (18,21):jump_flow.check(7,L)
    import mixed_probe
    mixed_probe.audit()

def evidence():
    import cached_inputs
    cached_inputs.verify()
    import ledger,budgets,screen_proof
    ledger.verify()
    budgets.verify()
    import orbit_check
    orbit_check.verify()
    import audit_parallel
    audit_parallel.lower_audit()
    screen_proof.verify()
    import leaf_archive,leaf_promote
    leaf_archive.replay()
    leaf_promote.release()

def science():
    import catalog_v2,verify_static,circuit_checks
    catalog_v2.shelf()
    verify_static.check_static(7)
    theorems()
    circuit_checks.verify()
    import audit_timeline
    audit_timeline.verify()

def sampling():
    import stats,cs_stats,expanded_stats,coarse_audit
    coarse_audit.coverage()
    _,main=stats.verify()
    cs_stats.verify_cs()
    ext=expanded_stats.verify_expanded(main)
    assert len(main+ext)==3024 and sum(v['shots']for v in main+ext)==246644736
    opt=expanded_stats.verify_selective(main,ext)
    assert len(main+ext+opt)==3220 and sum(v['shots']for v in main+ext+opt)==252116992
    import marks_stats
    original=main+ext+opt
    merged=original+marks_stats.verify(original)
    assert len(merged)==3472 and sum(v['shots']for v in merged)==271974400
    import strong_stats
    full=merged+strong_stats.audit()
    before=read(OUT/'mc/residue/preflight_2_orders.json')
    assert len(before)==96 and read(OUT/'mc/residue/jobs.json')[:len(before)]==before
    assert len(full)==3556 and sum(v['shots']for v in full)==276692992
    import trial_index
    trial_index.verify()
    print('PASS fixed sampling, seed and packed-failure audit',flush=True)

def publication():
    import package,paper_assets
    package.bundle()
    paper_assets.static(False)
    import read_tables,read_notes
    read_tables.verify()
    read_notes.verify()
    import memory_results,plots_mc
    memory_results.verify()
    import audit_rates,grid_check
    audit_rates.audit()
    grid_check.verify()
    plots_mc.figures(False)
    import publication_check
    publication_check.manifest()
    publication_check.links()

def verify():
    t=time.monotonic()
    print('V2 verifying archived evidence, static codes, finite proofs, memories and publications',flush=True)
    evidence()
    science()
    sampling()
    publication()
    print('PASS V2 offline replay',round(time.monotonic()-t,2),'s',flush=True)
if __name__=='__main__':
    if len(sys.argv)==1:verify()
    for name in sys.argv[1:]:
        {'science':science,'theorems':theorems,'publication':publication,
         'evidence':evidence,'sampling':sampling}[name]()
