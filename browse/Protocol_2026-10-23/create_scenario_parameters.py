"""Deterministic proposed scenario matrices; no fitted-data simulation or tuning.

Run with the bundled Python. This is a design check, not validation evidence.
"""
from pathlib import Path
import json
import numpy as np

OUT = Path(__file__).resolve().parent

# index, K, J, category count, N, rare, shape, categorical signal, Gaussian signal
CORE = [
    (1, 2, 6, 2, 400, False, 'severity', .65, .40),
    (2, 2, 12, 3, 1200, True, 'severity', 1.25, .80),
    (3, 3, 9, 2, 800, False, 'pattern', 1.25, .80),
    (4, 3, 6, 3, 400, True, 'severity', .65, .40),
    (5, 4, 12, 2, 1200, False, 'pattern', .65, .40),
    (6, 4, 9, 3, 800, True, 'pattern', 1.25, .80),
    (7, 3, 12, 3, 1200, False, 'severity', 2., 1.20),
    (8, 4, 6, 2, 400, True, 'pattern', 2., 1.20),
]

def proportions(k, rare):
    if not rare:
        return np.repeat(1/k, k)
    r = .10 if k == 2 else .08
    return np.array([r] + [(1-r)/(k-1)] * (k-1))

def skeleton(k, j, shape):
    if shape == 'severity':
        z = np.linspace(-1., 1., k)
        z /= np.sqrt(np.mean(z*z))
        return np.repeat(z[:, None], j, axis=1)
    rows = {3: [[-1,-1,1], [-1,1,-1], [1,-1,-1]],
            4: [[1,1,1], [1,-1,-1], [-1,1,-1], [-1,-1,1]]}
    return np.repeat(np.array(rows[k], dtype=float), j//3, axis=1)

def response_probs(s, c, d):
    k, j = s.shape
    # A small deterministic asymmetry prevents exact posterior ties induced by
    # otherwise perfectly symmetric item intercepts; no outcome tuning is used.
    a = np.linspace(-.8, .8, j) + .031*(np.arange(1,j+1)/j)**2
    eta = a[None, :] + d*s
    if c == 2:
        p = 1/(1+np.exp(-eta))
        return np.stack([1-p, p], axis=2), a
    v = np.array([-1., 0., 1.])
    w = np.array([-.25, .5, -.25])
    logits = w[None,None,:] + eta[:,:,None]*v[None,None,:]
    logits -= logits.max(axis=2, keepdims=True)
    p = np.exp(logits)
    return p/p.sum(axis=2,keepdims=True), a

def exact_truth(pi, rho):
    k,j,c = rho.shape
    # 531,441 rows at largest; full exact response-space summation.
    patterns = np.indices((c,)*j, dtype=np.int16).reshape(j,-1).T
    logf = np.zeros((len(patterns), k))
    for cl in range(k):
        for item in range(j):
            logf[:,cl] += np.log(rho[cl,item,patterns[:,item]])
    joint = np.exp(logf) * pi[None,:]
    mass = joint.sum(axis=1)
    post = joint/mass[:,None]
    assignment = np.argmax(post,axis=1)  # declared lower-index exact tie rule
    largest = post.max(axis=1,keepdims=True)
    ties = np.sum(post == largest,axis=1) > 1
    q = np.bincount(assignment, weights=mass, minlength=k)
    hard = np.full_like(rho, np.nan)
    for cl in range(k):
        sel = assignment == cl
        if q[cl] > 0:
            for item in range(j):
                hard[cl,item] = np.bincount(patterns[sel,item],weights=mass[sel],minlength=c)/q[cl]
    delta = hard-rho
    audit = {
        'patterns': len(patterns), 'sum_mass': float(mass.sum()),
        'q': q.tolist(), 'delta_prevalence': (q-pi).tolist(),
        'hard_response_probabilities': hard.tolist(),
        'delta_response_probabilities': delta.tolist(),
        'maximum_absolute_response_discrepancy': float(np.nanmax(abs(delta))),
        'maximum_item_total_variation': float(np.nanmax(abs(delta).sum(axis=2)/2)),
        'population_normalized_entropy': float(1+np.sum(mass[:,None]*post*np.log(post))/np.log(k)),
        'bayes_accuracy': float(np.sum(mass*post.max(axis=1))),
        'exact_tied_pattern_mass': float(mass[ties].sum()),
        'empty_population_assignment_regions': (q == 0).tolist(),
    }
    assert abs(mass.sum()-1) < 1e-10
    assert abs(q.sum()-1) < 1e-10
    assert np.max(abs(rho.sum(axis=2)-1)) < 1e-12
    return audit

def main():
    lca,lpa,truth = [],[],[]
    for idx,k,j,c,n,rare,shape,dc,dg in CORE:
        pi = proportions(k,rare)
        s = skeleton(k,j,shape)
        rho,a = response_probs(s,c,dc)
        rec = {'id':f'C{idx:02d}','role':'correctly_specified_inferential_core',
               'K':k,'J':j,'categories':c,'N':n,'pi':pi.tolist(),
               'shape':shape,'amplitude':dc,'item_intercept':a.tolist(),
               'skeleton':s.tolist(),'response_probabilities':rho.tolist(),
               'fitted_model':'unrestricted_local_independence_LCA_fixed_K'}
        lca.append(rec)
        tr = exact_truth(pi,rho)
        tr['id'] = rec['id']
        truth.append(tr)
        # Common covariance models avoid component-specific singularities.
        sigma = np.eye(j)
        covariance_model = 'EII'
        if idx in (3,6):
            sigma = np.full((j,j), .30)
            np.fill_diagonal(sigma,1.)
            covariance_model='EEE'
        inv = np.linalg.inv(sigma)
        distances = [np.sqrt((s[a]-s[b])@inv@(s[a]-s[b])) for a in range(k) for b in range(a)]
        mu = s * (dg*np.sqrt(j)/min(distances))
        achieved = min(np.sqrt((mu[a]-mu[b])@inv@(mu[a]-mu[b])) for a in range(k) for b in range(a))
        assert abs(achieved-dg*np.sqrt(j)) < 1e-10
        lpa.append({'id':f'G{idx:02d}','role':'correctly_specified_inferential_core',
                    'K':k,'J':j,'N':n,'pi':pi.tolist(),'shape':shape,
                    'minimum_mahalanobis_separation_per_sqrt_J':dg,
                    'means':mu.tolist(),'common_covariance':sigma.tolist(),
                    'fitted_model':covariance_model})
    payload = {
        'status':'PROPOSED_DESIGN_ONLY_NOT_A_FROZEN_VALIDATION_PROTOCOL',
        'categorical_note':'Amplitudes are logit/softmax inputs, not matched classification accuracy.',
        'LCA_core':lca,'LPA_core':lpa,
        'LCA_stress':[
            {'id':'C09','role':'misspecification_only','base':'C03','N':800,
             'pairs':[[1,2],[4,5],[7,8]],'equal_category_loglinear_coefficient':.7,
             'fitted_model':'unrestricted_local_independence_LCA_K3'},
            {'id':'C10','role':'misspecification_only','base':'C06','J_override':6,'N':400,
             'pairs':[[1,2],[3,4],[5,6]],'equal_category_loglinear_coefficient':.7,
             'fitted_model':'unrestricted_local_independence_LCA_K4'},
            {'id':'C11','role':'continuous_latent_trait_negative_control','J':12,'N':1200,
             'categories':2,'fitted_K':3,'latent_trait':'standard_normal',
             'intercepts':'linspace(-.8,.8,J)+.031*(arange(1,J+1)/J)^2','loadings':'linspace(.7,1.3,J)'},
            {'id':'C12','role':'continuous_latent_trait_negative_control','J':9,'N':800,
             'categories':3,'fitted_K':3,'latent_trait':'standard_normal',
             'intercepts':'linspace(-.8,.8,J)+.031*(arange(1,J+1)/J)^2','loadings':'linspace(.7,1.3,J)'}],
        'LPA_stress':[
            {'id':'G09','role':'misspecification_only','base':'G03',
             'DGP':'independent_t5_errors_scaled_by_sqrt(3/5)_plus_base_means',
             'fitted_model':'Gaussian_EEE_fixed_K3'},
            {'id':'G10','role':'misspecification_only','base':'G06',
             'DGP':'Gaussian_with_base_common_correlated_covariance',
             'fitted_model':'Gaussian_EII_fixed_K4'},
            {'id':'G11','role':'continuous_latent_factor_negative_control','J':12,'N':1200,
             'DGP':'X_j=lambda_j*Z+sqrt(1-lambda_j^2)*epsilon_j; all latent variables independent N(0,1)',
             'loadings':'linspace(.5,.8,J)','fitted_model':'Gaussian_EII_fixed_K3'},
            {'id':'G12','role':'continuous_latent_factor_negative_control','J':9,'N':800,
             'DGP':'same Gaussian one-factor DGP as G11',
             'loadings':'linspace(.5,.8,J)','fitted_model':'Gaussian_EII_fixed_K4'}]
    }
    (OUT/'proposed_scenario_parameters.json').write_text(json.dumps(payload,indent=2)+'\n')
    (OUT/'LCA_exact_design_truth.json').write_text(json.dumps(truth,indent=2)+'\n')
    for tr in truth:
        print(tr['id'],tr['patterns'], 'q_min', min(tr['q']),
              'max_profile_delta',tr['maximum_absolute_response_discrepancy'],
              'entropy',tr['population_normalized_entropy'],
              'tie_mass',tr['exact_tied_pattern_mass'])

if __name__ == '__main__':
    main()
