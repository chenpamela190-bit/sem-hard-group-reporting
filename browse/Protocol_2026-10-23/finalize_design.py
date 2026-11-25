"""Prospective design inputs only. Does not sample or fit validation datasets."""
from pathlib import Path
import json,csv,copy,hashlib
import numpy as np
from create_scenario_parameters import proportions,skeleton,response_probs
B=Path(__file__).resolve().parent
p=json.loads((B/'proposed_scenario_parameters.json').read_text())
nested={'G01','G02','G03','G08','C01','C02','C03','C08'}
sc=[]
for family,key in [('LPA','LPA_core'),('LCA','LCA_core')]:
 for v in p[key]:
  d=copy.deepcopy(v);d['family']=family
  d['role']='correct_specification_benchmark';d['nested_inference']=d['id'] in nested
  d['replications']=500
  d['target_classes_1_based']=[1,d['K']];d['target_item_1_based']=1
  if family=='LPA':
   d['contrast_orientation']=1 if d['means'][-1][0]>d['means'][0][0] else -1
  else:
   d['target_category_0_based']=d['categories']-1
   d['contrast_orientation']=1 if d['response_probabilities'][-1][0][-1]>d['response_probabilities'][0][0][-1] else -1
  sc.append(d)
lookup={d['id']:d for d in sc}
for family,key in [('LPA','LPA_stress'),('LCA','LCA_stress')]:
 for v in p[key]:
  id=v['id'];base=copy.deepcopy(lookup[v['base']]) if 'base' in v else {}
  d=base;d.update(copy.deepcopy(v));d['family']=family;d['nested_inference']=False;d['replications']=500
  if id=='G09':
   d['DGP']='X=mu_C + L z; z_j independent t5*sqrt(3/5), L L^T=common_covariance'
   d['design_revision']='Preserve base covariance by Cholesky transformation; replaces earlier independent-I-error proposal.'
  if id=='C10':
   d['J']=6;d['K']=4;d['categories']=3;d['amplitude']=1.25;d['shape']='pattern'
   r,a=response_probs(skeleton(4,6,'pattern'),3,1.25)
   d['response_probabilities']=r.tolist();d['item_intercept']=a.tolist();d['skeleton']=skeleton(4,6,'pattern').tolist()
   d.pop('J_override',None)
  if id in ['C09','C10']:
   rho=np.array(d['response_probabilities']);j=d['J'];k=d['K'];c=d['categories'];actual=rho.copy();pairtables=[]
   for a,b in d['pairs']:
    joint=rho[:,a-1,:,None]*rho[:,b-1,None,:]*np.exp(.7*np.eye(c))[None,:,:]
    joint/=joint.sum(axis=(1,2),keepdims=True)
    actual[:,a-1,:]=joint.sum(2);actual[:,b-1,:]=joint.sum(1)
    pairtables.append({'items_1_based':[a,b],'probability_by_class':joint.tolist()})
   d['pair_tables']=pairtables;d['actual_component_marginals']=actual.tolist()
   d['role']='local_dependence_stress_no_class_specific_coverage_claim'
  if id in ['C11','C12']:
   j=d['J'];d['item_intercepts']=(np.linspace(-.8,.8,j)+.031*(np.arange(1,j+1)/j)**2).tolist()
   d['loadings']=np.linspace(.7,1.3,j).tolist();d['K']=d['fitted_K']
   d['category_scores']=[-1,0,1] if d['categories']==3 else [0,1]
   d['category_intercepts']=[-.25,.5,-.25] if d['categories']==3 else [0,0]
  if id in ['G11','G12']:
   d['K']=3 if id=='G11' else 4;d['loadings']=np.linspace(.5,.8,d['J']).tolist()
  sc.append(d)
sc=sorted(sc,key=lambda x:(x['family'],x['id']))
for i,d in enumerate(sc,1):
 d['scenario_index']=i;d['seed_data_base']=700000000+i*20000000
 d['seed_formula']='data=data_base+replication*20000; fitting=data+1; bootstrap_resample=data+1000+2*b; bootstrap_fitting=data+1001+2*b; b=1..999'
 d['correct_K_for_fit']=d['K']
pilots=[]
for family in ['LPA','LCA']:
 for idx in [1,2,3,4,6,8]:
  v=copy.deepcopy(lookup[('G' if family=='LPA' else 'C')+f'{idx:02d}'])
  v['id']='P'+v['id'];v['role']='development_only';v['N']=250 if idx in [1,4,8] else 600
  v['replications']=25;v['nested_inference']=False
  if family=='LPA':
   v['means']=(np.array(v['means'])*.85).tolist()
   v['base_template_signal']=v['minimum_mahalanobis_separation_per_sqrt_J']
   v['minimum_mahalanobis_separation_per_sqrt_J']*=.85
  else:
   v['amplitude']*=.85;r,a=response_probs(np.array(v['skeleton']),v['categories'],v['amplitude']);v['response_probabilities']=r.tolist()
  v['seed_data_base']=100000000+(len(pilots)+1)*20000000
  pilots.append(v)
config={
 'version':'1.0 pre-pilot analysis specification','date':'2026-10-23',
 'status':'PARAMETERS_SPECIFIED; NO_FITTED_VALIDATION_RESULTS; NOT_PREREGISTERED',
 'pilot':{'datasets':300,'configurations':12,'replications_each':25,'timing_interval_datasets':['PG01 reps1-5','PG03 reps1-5','PC01 reps1-5','PC03 reps1-5'],'bootstrap_max_each':999,'bootstrap_candidates_prefix':[199,499,999],'cpu_hour_cap':12,'repeat_pilot':False,'starts_rule':'choose5 only if at least95percent of all300 pilot cases have admissible5start and10start fits, per-observation LL gain<=1e-6, and all3 discrepancy changes<=.02*fixed_tau; otherwise choose10 if at least95percent have admissible10start fits; otherwise withhold inferential release','B_rule':'among20designated datasets require at least18 finite B999 endpoints; choose smallest199or499 with all3 90percent endpoints and primary95 endpoints within .1*fixed_tau of999 in at least18of20; otherwise999 if18of20 reference endpoints finite; otherwise withhold inferential release'},
 'validation':{'configurations':24,'replications_each':500,'base_datasets':12000,'nested_ids':sorted(nested),'nested_datasets':4000,'bootstrap_B_selected_once_in_pilot':[199,499,999],'cpu_hour_cap':120,'workers_max':4,'wallclock_hour_cap':72,'replication_extension':False},
 'targets':{'S':['pi_1 hard minus weighted','profile class1 item1 hard minus weighted','oriented (classK minus class1) item1 hard-versus-weighted contrast change'],'LPA_scale':'population functional divided by SD_F(X1); estimator and every bootstrap recompute empirical SD','LCA_category':'highest labelled category C_j-1, with no numeric category mean','fixed_tolerances':{'prevalence':.02,'LPA_profile':.10,'LPA_contrast':.10,'LCA_profile':.05,'LCA_contrast':.05},'boundary_grid_lambda':[.8,1,1.25],'boundary_primary_tolerance':'lambda*abs(T_contrast); nuisance tau=max(fixed_tau,4*abs(T_nuisance))'},
 'fitting':{'starts_candidates':[5,10],'selected_once_in_pilot':True,'iterations_max':2000,'relative_likelihood_tolerance':1e-9,'convergence_required':True,'nonconverged_finite_candidates':'record as failed; ineligible for best-fit selection','best_replicated_ll_tolerance':1e-4,'minimum_weight':1e-8,'LCA_probability_lower_bound':0,'LCA_probability_upper_bound':1,'LCA_boundary_flag':1e-8,'LCA_boundary_action':'record boundary probabilities; do not clip or automatically exclude; assess finite-sample performance','gaussian_covariance_eigenvalue_min_relative_to_mean_diagonal':1e-6,'gaussian_covariance_condition_max':1e8,'posterior_row_sum_tolerance':1e-8,'loglik_recompute_absolute_per_observation_tolerance':1e-7,'exact_ties':'lowest fixed component identity; report tie mass','near_tie_threshold':1e-10},
 'matching':{'distance_LPA':'mean squared mean differences scaled by original-sample SDs','distance_LCA':'mean over items of sum over categories squared sqrt-probability differences','best_permutation':'exhaustive K! for K<=4; deterministic tie handling','ambiguity_ratio_min':.05,'ambiguity_ratio':'(second_best_total_cost-best_total_cost)/max(second_best_total_cost,1e-12)','maximum_matched_distance_over_minimum_original_pair_distance':.5,'original_minimum_pair_distance':{'LPA':.1,'LCA':.02},'minimum_modal_count':5,'minimum_weighted_count':20,'scope':'engineering availability gates, not proven statistical identification tests'},
 'intervals':{'type':'percentile empirical inverse-CDF type1, same nested family for90 and95','failed_refits':'retain B in denominator; failed values assigned -infinity for lower endpoints and +infinity for upper endpoints','availability':'all required90 endpoints and primary95 endpoints finite and original fit/target/matching gates pass','global_adequate':'all3 signed90 intervals strictly inside their tolerances','confirmed_inadequate':'primary contrast95 interval entirely outside its tolerance; no simultaneous cellwise claim','otherwise':'indeterminate; unavailable if fitting/identity/numerical prerequisites fail'},
 'comparators':{'P0':'hard whenever defined; direct fitted fallback if hard summaries unavailable; no report if original fit failed','P1':'hard if normalized entropy>=.80, otherwise direct fitted','P2':'hard if AvePP for relevant classes1andK each>=.70, otherwise direct fitted','P3':'hard if entropy>=.80 and relevant AvePP>=.70 and max whole-vector prevalence discrepancy<=.02, otherwise direct fitted','P4':'hard if all3 observed target discrepancies within fixed tolerances, otherwise direct fitted','P5':'hard only if global inferential adequacy established for fixed tolerances; all other states fall back to direct fitted','P6':'always direct fitted; reference, not a diagnostic competitor','P3_plus':'P3 AND absolute observed profile and contrast discrepancies within their fixed tolerances; secondary no-new-fit ablation'},
 'reporting_outcomes':{'primary_truth':'generating oriented component contrast, not sample HADI','LPA_contrast_scale':'cR=orientation*(theta_R_K1-theta_R_11)/s_N; c0=orientation*(mu0_K1-mu0_11)/s0; both dimensionless','interpretation_margins':'c0 +/- .05 dimensionless for LPA, c0 +/- .025 probability for LCA','secondary_fixed_margins':{'LPA':.5,'LCA':.20},'wrong_interpretation':'I[(reported_contrast>margin)!=(true_contrast>margin)]','loss':'squared contrast error and full profile/prevalence errors, separately','no_report':'separate outcome; not coded as a correct report; conditional risks and denominators shown'},
 'release_screen':{'error_counts_max_of500':37,'unavailable_count_max_of500':25,'pointwise_coverage90_min':'ceil(.90*m-2.5*sqrt(.09*m))','primary_coverage95_min':'ceil(.95*m-2.5*sqrt(.0475*m))','m500_coverage_counts':[434,463],'claim':'operational Monte Carlo screen, not proof of exact5percent control','domain_rule':'all8prespecified nested configurations must pass; failure withholds blanket release; no favourable-domain selection'},
 'freeze':{'before':'any sampling/fitting of validation data','requires':['pilot_decisions.json','oracle_truth.json with precision check','selected starts andB','exact code and design hashes','signed target set and comparator rules','resource projection'],'may_change_after':'documented code bugs only; rerun all affected configurations with same seeds; method changes require a separate fresh validation decision'},
 'component_identity_assumption':'externally anchored component correspondence shared by all policies; true-parameter alignment supplies idealised correspondence, not numerical truth as decision predictors; operational discovery of target labels is not validated',
 'practical_claims':{'co_primary_pair':'P4 minus P3 whole-policy comparison','outcome_specific':'97.5percent interval entirely below zero for own loss difference','joint_dominance':'both97.5percent upper endpoints below zero','secondary_incremental_ablation':'P3_plus minus P3','MC_intervals':'2000 stratified paired resamples within configuration; equal weight16correct configurations'},
 'scenario_design':sc,'pilot_design':pilots,
}
(B/'analysis_specification.json').write_text(json.dumps(config,indent=2,allow_nan=False)+'\n')
fields=['id','family','role','N','K','J','categories','shape','nested_inference','replications','seed_data_base']
with (B/'scenario_design.csv').open('w',newline='') as out:
 w=csv.DictWriter(out,fieldnames=fields);w.writeheader()
 for d in sc:w.writerow({k:d.get(k,'') for k in fields})
with (B/'pilot_design.csv').open('w',newline='') as out:
 w=csv.DictWriter(out,fieldnames=fields);w.writeheader()
 for d in pilots:w.writerow({k:d.get(k,'') for k in fields})
print('Specified',len(sc),'validation and',len(pilots),'pilot configurations; no validation samples fitted.')
