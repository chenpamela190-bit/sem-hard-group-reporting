"""Independent truth-calculation checks only; NO model fitting or validation.

LCA uses reversed mixed-radix response enumeration, direct probability products
and chunked aggregation. It does not import the original truth calculator.
Gaussian checks use independently seeded Monte Carlo draws under known inputs.
"""
import os
for _var in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
             'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_var] = '1'
from pathlib import Path
import hashlib
import json
import time
import numpy as np

ROOT = Path(__file__).resolve().parent
N_GAUSSIAN = 200_000
LCA_ABSOLUTE_TOLERANCE = 1e-10
GAUSSIAN_MC_SE_MULTIPLIER = 5.0
CHUNK = 16_381  # different from full original enumeration
CHECK_SEED_BASE = 9_626_102_301

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def lca_check(scenario, reference):
    pi = np.asarray(scenario['pi'], dtype=np.longdouble)
    rho = np.asarray(scenario['response_probabilities'], dtype=np.longdouble)
    k,j,c = rho.shape
    total = c**j
    q = np.zeros(k, dtype=np.longdouble)
    moments = np.zeros((k,j,c), dtype=np.longdouble)
    total_mass = np.longdouble(0)
    # Reversed pattern order and long-double sums check numerical aggregation.
    for end in range(total,0,-CHUNK):
        codes = np.arange(end-1,max(0,end-CHUNK)-1,-1,dtype=np.int64)
        patterns = np.empty((len(codes),j),dtype=np.int16)
        working = codes.copy()
        for item in range(j-1,-1,-1):
            patterns[:,item] = working % c
            working //= c
        component = np.ones((len(codes),k),dtype=np.longdouble)
        for group in range(k):
            for item in range(j):
                component[:,group] *= rho[group,item,patterns[:,item]]
        joint = component*pi[None,:]
        mass = joint.sum(axis=1)
        # Maximizing joint is exactly equivalent to maximizing posteriors.
        assigned = joint.argmax(axis=1)
        total_mass += mass.sum(dtype=np.longdouble)
        for group in range(k):
            sel = assigned == group
            q[group] += mass[sel].sum(dtype=np.longdouble)
            for item in range(j):
                for category in range(c):
                    moments[group,item,category] += mass[sel & (patterns[:,item]==category)].sum(dtype=np.longdouble)
    hard = moments/q[:,None,None]
    delta = hard-rho
    category = scenario['target_category_0_based']
    item = scenario['target_item_1_based']-1
    orient = scenario['contrast_orientation']
    target = np.asarray([q[0]-pi[0],delta[0,item,category],
                         orient*(delta[-1,item,category]-delta[0,item,category])],dtype=float)
    errors = {
        'total_probability_error':float(abs(total_mass-1)),
        'maximum_q_absolute_error':float(np.max(abs(q-np.asarray(reference['q'])))),
        'maximum_hard_response_probability_absolute_error':float(np.max(abs(hard-np.asarray(reference['hard_response_probabilities'])))),
        'maximum_primary_target_absolute_error':float(np.max(abs(target-np.asarray(reference['target_S'])))),
    }
    return {'id':scenario['id'],'response_patterns':total,
            'enumeration':'reversed integer mixed-radix, direct products, long-double chunk sums',
            'q_recomputed':np.asarray(q,dtype=float).tolist(),
            'primary_S_recomputed':target.tolist(),'errors':errors,
            'absolute_tolerance':LCA_ABSOLUTE_TOLERANCE,
            'passed':all(value <= LCA_ABSOLUTE_TOLERANCE for value in errors.values())}

def gaussian_check(scenario, reference, index):
    pi = np.asarray(scenario['pi'],dtype=float)
    mu = np.asarray(scenario['means'],dtype=float)
    covariance = np.asarray(scenario['common_covariance'],dtype=float)
    k,j = mu.shape
    seed = CHECK_SEED_BASE+index*101
    rng = np.random.default_rng(seed)
    generator_classes = rng.choice(k,N_GAUSSIAN,p=pi)
    x = rng.standard_normal((N_GAUSSIAN,j))@np.linalg.cholesky(covariance).T+mu[generator_classes]
    inverse = np.linalg.inv(covariance)
    # Common terms cancel, so this is an independent linear discriminant form.
    coefficients = mu@inverse
    score = x@coefficients.T-.5*np.sum(coefficients*mu,axis=1)[None,:]+np.log(pi)[None,:]
    assigned = np.argmax(score,axis=1)
    count = np.bincount(assigned,minlength=k)
    q = count/N_GAUSSIAN
    q_se = np.sqrt(q*(1-q)/N_GAUSSIAN)
    hard = np.full((k,j),np.nan)
    hard_se = np.full((k,j),np.nan)
    for group in range(k):
        subset = x[assigned==group]
        hard[group] = subset.mean(axis=0)
        # Ratio estimator SE: conditional within-region SD / sqrt(n_region).
        hard_se[group] = subset.std(axis=0,ddof=1)/np.sqrt(len(subset))
    center = pi@mu
    sd = np.sqrt(np.diag(covariance)+pi@((mu-center[None,:])**2))
    item = scenario['target_item_1_based']-1
    orient = scenario['contrast_orientation']
    delta = (hard-mu)/sd[None,:]
    primary = np.array([q[0]-pi[0],delta[0,item],orient*(delta[-1,item]-delta[0,item])])
    primary_se = np.array([q_se[0],hard_se[0,item]/sd[item],
                           np.sqrt(hard_se[-1,item]**2+hard_se[0,item]**2)/sd[item]])
    q_error = q-np.asarray(reference['q'])
    hard_error = hard-np.asarray(reference['hard_means'])
    target_error = primary-np.asarray(reference['target_S'])
    q_z = abs(q_error)/q_se
    hard_z = abs(hard_error)/hard_se
    target_z = abs(target_error)/primary_se
    sd_error = float(np.max(abs(sd-np.asarray(reference['population_SD']))))
    max_z = float(max(np.max(q_z),np.max(hard_z),np.max(target_z)))
    return {'id':scenario['id'],'independent_seed':seed,'check_draws':N_GAUSSIAN,
            'simulation':'known Gaussian DGP, known-parameter assignment; no estimation',
            'q_MC':q.tolist(),'q_MC_SE':q_se.tolist(),
            'hard_means_MC':hard.tolist(),'hard_mean_ratio_MC_SE':hard_se.tolist(),
            'primary_S_MC':primary.tolist(),'primary_S_MC_SE':primary_se.tolist(),
            'maximum_q_standardized_error':float(np.max(q_z)),
            'maximum_hard_mean_standardized_error':float(np.max(hard_z)),
            'maximum_primary_target_standardized_error':float(np.max(target_z)),
            'maximum_population_SD_absolute_error':sd_error,
            'predetermined_MC_SE_multiplier':GAUSSIAN_MC_SE_MULTIPLIER,
            'passed':bool(max_z <= GAUSSIAN_MC_SE_MULTIPLIER and sd_error <= LCA_ABSOLUTE_TOLERANCE)}

def main():
    started = time.monotonic()
    names = ['analysis_specification.json','LCA_design_truth.json','LPA_design_truth.json']
    hashes_before = {name:sha(ROOT/name) for name in names}
    config = json.loads((ROOT/names[0]).read_text())
    categorical = {s['id']:s for s in json.loads((ROOT/names[1]).read_text())}
    gaussian = {s['id']:s for s in json.loads((ROOT/names[2]).read_text())}
    scenarios = [s for s in config['scenario_design'] if s['role']=='correct_specification_benchmark']
    lca_results,lpa_results = [],[]
    for scenario in scenarios:
        if scenario['family']=='LCA':
            result = lca_check(scenario,categorical[scenario['id']])
            lca_results.append(result)
        else:
            result = gaussian_check(scenario,gaussian[scenario['id']],len(lpa_results)+1)
            lpa_results.append(result)
        print(result['id'],'PASS' if result['passed'] else 'FAIL',flush=True)
    hashes_after = {name:sha(ROOT/name) for name in names}
    report = {
        'purpose':'Independent numerical verification of known-population truth calculations only.',
        'not_validation':'No model fits, no pilot datasets, no fitted validation results and no decision-performance evidence.',
        'scope':{'categorical_core_scenarios':len(lca_results),'gaussian_core_scenarios':len(lpa_results),
                 'Gaussian_draws_each':N_GAUSSIAN,'threads_requested':1},
        'input_SHA256':hashes_before,'inputs_unchanged_during_run':hashes_before==hashes_after,
        'script_SHA256':sha(Path(__file__)),
        'LCA_exact_recomputation':lca_results,'LPA_independent_MC_crosscheck':lpa_results,
        'elapsed_seconds':time.monotonic()-started,
        'all_passed':bool(hashes_before==hashes_after and len(lca_results)==8 and len(lpa_results)==8 and
                          all(s['passed'] for s in lca_results+lpa_results)),
        'interpretation':'A five-MC-SE check is a numerical diagnostic, not simultaneous formal coverage proof or validation of HADI.'}
    (ROOT/'population_truth_verification.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('ALL PASSED:',report['all_passed'],flush=True)
    if not report['all_passed']:
        raise SystemExit(1)

if __name__=='__main__':
    main()
