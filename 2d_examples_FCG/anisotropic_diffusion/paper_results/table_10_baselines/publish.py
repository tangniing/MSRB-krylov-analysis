from pathlib import Path
import csv
import math
from statistics import mean, median
import h5py
from scipy.io import loadmat

project = Path(__file__).resolve().parents[4]
results = project / '2d_example_results'
root = results / 'FCG' / 'anisotropic_diffusion'
base = root / 'paper_results' / 'table_10_baselines'
online = base/'online_isolated'
# New paired runs use the paper name. The original baseline retains its run ID.
benchmarks = sorted(base.glob('table_09_direct_vs_incremental_*/ROM-adaptive/offline'))
if benchmarks:
    bench = benchmarks[-1]
else:
    bench, = base.glob('cholesky_*/ROM-adaptive/offline')
out = results/'output'
out.mkdir(exist_ok=True)
def rows(path, sep=','):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter=sep))
def check(x,y):
    assert math.isclose(float(x),float(y),rel_tol=1e-10,abs_tol=1e-16),(x,y)
def row(*cells):
    return ' & '.join(map(str,cells))+r' \\'
def table(path,lines):
    temp=path.with_suffix('.tex.tmp')
    temp.write_text('\n'.join(lines)+'\n');temp.replace(path)
def caption_seconds(x): return f'{x:.2f}'+r'\,\mathrm{s}'
# Combine the one common CG/GMG baseline and the three separately resident ROMs.
order=['CG','GMG-FCG','ROM-loose','ROM-adaptive','ROM-tight']
for filename in ('online_per_sample.csv','table10_online.csv'):
    by_variant={n:rows(online/n/filename) for n in order[2:]}
    baseline=[r for r in by_variant['ROM-adaptive'] if r['method'] in order[:2]]
    for dataset in by_variant.values():
        assert [r for r in dataset if r['method'] in order[:2]]==baseline
    data=baseline+[r for n,dataset in by_variant.items() for r in dataset if r['method']==n]
    if filename=='table10_online.csv':
        models=[r for r in data if r['method'].startswith('ROM-') and int(r['all_converged'])]
        for r in models:
            x,y=int(r['basis_vectors']),float(r['total_seconds'])
            dominated=any(int(v['basis_vectors'])<=x and float(v['total_seconds'])<=y and
                          (int(v['basis_vectors'])<x or float(v['total_seconds'])<y) for v in models)
            r['pareto_optimal']=str(int(not dominated))
    data.sort(key=lambda r:(int(r.get('sample',0)),order.index(r['method'])))
    with (online/filename).open('w') as f:
        w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
methods=rows(online/'table10_online.csv')
per=rows(online/'online_per_sample.csv')
mn={m['method']:m for m in methods}
assert list(mn)==['CG','GMG-FCG','ROM-loose','ROM-adaptive','ROM-tight']
assert len(per)==30*5
cg=float(mn['CG']['total_seconds'])
failed=[r for r in per if r['method']=='CG' and not int(r['converged'])]
assert len(failed)==int(mn['CG']['failed_count'])
for method,m in mn.items():
    p=[r for r in per if r['method']==method]
    assert sorted(int(r['sample']) for r in p)==list(range(1,31))
    for key,raw in [('mean_iterations','iterations'),('mean_true_relative_residual','true_relative_residual'),('total_seconds','total_seconds')]:
        check(m[key],mean(float(r[raw]) for r in p))
    check(m['speedup_vs_cg'],cg/float(m['total_seconds']))
with h5py.File(root/'snapshots/snapshot_matrix.mat') as f:
    times=f['solve_times'][()].ravel()
    assert len(times)==600
    snapshot=math.fsum(times)
ranks={}
for method in list(mn)[2:]:
    m=mn[method]
    c=loadmat(base/method/'config.mat',simplify_cells=True)['c']
    assert c['gmg_smoother']=='weighted-jacobi' and c['memory']==c['baseline_memory']==2
    check(c['gmg_jacobi_weight'],2/3)
    assert c['ntest']==30 and c['maxit']==1000 and c['validation_sample_count']==10 and c['reference_tol']==1e-12
    off=rows(next((base/method).glob('rank_summary*')),'\t')
    ranks[method]=tuple(int(x['rank']) for x in off)
    assert len(off)==3 and sum(ranks[method])==int(m['basis_vectors'])
    if c['update_mode']=='fixed':
        tol=1e-3 if method=='ROM-loose' else 1e-5
        assert all(float(o['fixed_pod_tolerance'])==tol for o in off)
    else:
        assert all(int(o['target_met'])==1 and int(o['evaluation_count'])==10 for o in off)
    check(snapshot,m['snapshot_seconds'])
    check(float(m['offline_seconds']),snapshot+float(m['rom_training_seconds']))
    if int(m['all_converged']):
        investment=float(m['offline_seconds'])+float(m['startup_seconds'])-float(mn['CG']['startup_seconds'])
        saving=cg-float(m['total_seconds'])
        if saving>0: assert math.ceil(investment/saving)==int(m['N_BE_vs_cg'])
        else: assert math.isinf(float(m['N_BE_vs_cg']))
    assert int(m['test_count'])==30

summary=rows(next(bench.glob('rank_summary*.txt')),'\t')
costs=rows(bench/'table9_offline_costs.csv')
replays=rows(bench/'rank_evaluator_repeats.csv')
assert len(replays)==18 and len(summary)==len(costs)==3
nine=[f'% Source: {bench.relative_to(project)}', f'% CG reference: {cg:.12f} s, from the five-method online comparison.',r'\begin{table}[htbp]',r'\centering',
      r'\caption{Basis selection and relative offline costs for the anisotropic diffusion problem with $N_w=3$, $t=2$, $N_{\mathrm{eva}}=10$, and $\tau_{\mathrm{rel},i}=10^{-4}\times10^{i-1}$. Costs are normalized by the mean total CG time in Table~\ref{tab:santo-online} ($\bar T_{\mathrm{CG}}='+caption_seconds(cg)+r'$). Direct rebuilds each candidate. Incremental reuses operator blocks and Cholesky factors. Each reported selector time is the median of three timings on the same data. Selection speedup is the ratio of $T_{\mathrm{eva}}+T_{\mathrm{operator}}$ for Direct to that for Incremental.}',
      r'\label{tab:santo_offline_incremental}',r'\small',r'\setlength{\tabcolsep}{4pt}',r'\begin{tabular}{cccccccccc}',r'\toprule',
      r'& & & & & \multicolumn{2}{c}{Direct} & \multicolumn{2}{c}{Incremental} & \\',r'\cmidrule(lr){6-7}\cmidrule(lr){8-9}',
      row('Level $i$',r'$\epsilon_{\mathrm{svd},i}$',r'$r_{\mathrm{svd},i}$',r'$T_{\mathrm{basis}}$',r'$\bar T_{\mathrm{FCG}}$',r'$T_{\mathrm{eva}}$',r'$T_{\mathrm{operator}}$',r'$T_{\mathrm{eva}}$',r'$T_{\mathrm{operator}}$',r'\shortstack{Selection\\speedup}'),r'\midrule']
for i,(o,c) in enumerate(zip(summary,costs),1):
    assert int(o['evaluation_count'])==10 and int(o['active_count'])==600 and int(o['target_met'])==1
    check(float(o['tau_rel_target']),1e-4*10**(i-1))
    check(float(o['fcg_seconds'])/600,c['fcg_mean_seconds'])
    rank=int(o['rank'])
    assert int(c['rank'])==rank
    exp=round(math.log10(float(o['expansion_pod_tolerance'])))
    seconds=[float(c['svd_seconds']),float(c['fcg_mean_seconds'])]
    for strategy in ('naive','incremental'):
        rr=[r for r in replays if int(r['level'])==i and r['evaluator']==strategy]
        assert sorted(int(r['repeat']) for r in rr)==[1,2,3]
        for r in rr:
            assert int(r['selected_rank'])==rank and all(int(r[k])==1 for k in ('same_rank','same_candidates','same_target_status'))
            check(r['total_seconds'],float(r['operator_seconds'])+float(r['evaluation_seconds']))
        seconds.extend([median(float(r[k]) for r in rr) for k in ('evaluation_seconds','operator_seconds')])
    speed=sum(seconds[2:4])/sum(seconds[4:6])
    nine.append(row(i,'$10^{'+str(exp)+'}$',rank,*[f'{x/cg*100:.2f}'+r'\%' for x in seconds],'$'+f'{speed:.2f}'+r'\times$'))
nine.extend([r'\bottomrule',r'\end{tabular}',r'\end{table}'])
failuretext=''
if failed:
    fail_limit=all(int(r['iterations'])==1000 and r['status']=='iteration-limit' for r in failed) if 'status' in failed[0] else all(int(r['iterations'])==1000 for r in failed)
    failuretext=(f' CG reached the 1,000-iteration limit on {len(failed)} of 30 test parameters.' if fail_limit else f' CG did not converge for {len(failed)} of 30 test parameters.')+' Averages include their measured elapsed times.'
ten=[f'% Source: {(online/"table10_online.csv").relative_to(project)}',f'% Recorded snapshot solves: {snapshot:.9f} s. Break-even includes snapshot solves, ROM training and relative startup costs.',
     r'\begin{table}[htbp]',r'\centering',
     r'\caption{Online performance for the anisotropic diffusion problem with $N_w=3$, $t=2$, and weighted Jacobi smoothing (weight $2/3$) for GMG. The loose and tight MSRB-FCG methods use fixed POD tolerances of $10^{-3}$ and $10^{-5}$, respectively. AD-MSRB-FCG uses the level targets $\tau_{\mathrm{rel},i}=10^{-4}\times10^{i-1}$.'+failuretext+'}',
     r'\label{tab:santo-online}',r'\begin{tabular}{lccccc}',r'\toprule',row('Method',r'$r_{\mathrm{svd}}$',r'$\overline{\mathcal R}_2$',r'$\bar n_{\mathrm{iter}}$','Speedup',r'$N_{\mathrm{BE}}$'),r'\midrule']
labels=['CG','GMG-FCG','MSRB-FCG (loose)',r'\textbf{AD-MSRB-FCG}','MSRB-FCG (tight)']
for m,l in zip(methods,labels):
    name=m['method']
    rk='$('+','.join(map(str,ranks[name]))+')$' if name in ranks else '--'
    coeff,exp=f"{float(m['mean_true_relative_residual']):.2e}".split('e')
    residual='$'+coeff+r'\times10^{'+str(int(exp))+'}$'
    speed=f"{float(m['speedup_vs_cg']):.2f}"+r'\times'
    if name=='ROM-adaptive':speed=r'\mathbf{'+speed+'}'
    val=float(m['N_BE_vs_cg']);n=str(int(val)) if math.isfinite(val) else (r'$\infty$' if math.isinf(val) else '--')
    ten.append(row(l,rk,residual,f"{float(m['mean_iterations']):.1f}",'$'+speed+'$',n))
ten.extend([r'\bottomrule',r'\end{tabular}',r'\end{table}'])
table(out/'table_09_direct_vs_incremental_baseline.tex',nine)
table(out/'table_10_anisotropic_baseline.tex',ten)
print('CG',cg,'failed samples',[r['sample'] for r in failed], 'snapshot',snapshot)
for lines in (nine,ten): print('\n'.join(lines[lines.index(r'\midrule')+1:lines.index(r'\bottomrule')]))
