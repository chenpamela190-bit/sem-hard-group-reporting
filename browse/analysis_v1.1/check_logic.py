# Independent Python check of the HADI target formulas against stored design truth (true posteriors, no fitting).
import json, sys, numpy as np
SRC=sys.argv[1]
spec=json.load(open(SRC+'/analysis_specification.json'))
truth={c['id']:c for f in ('LPA_design_truth.json','LCA_design_truth.json') for c in json.load(open(SRC+'/'+f))}
rng=np.random.default_rng(20261113); N=2_000_000; worst=0
for s in spec['scenario_design']:
    if s['role']!='correct_specification_benchmark': continue
    K=s['K']; pi=np.array(s['pi']); z=rng.choice(K,size=N,p=pi); a=s['contrast_orientation']
    if s['family']=='LPA':
        mu=np.array(s['means']); S=np.array(s['common_covariance']); L=np.linalg.cholesky(S)
        X=mu[z]+rng.standard_normal((N,s['J']))@L.T
        Si=np.linalg.inv(S); ll=np.stack([-0.5*np.einsum('ij,jk,ik->i',X-mu[k],Si,X-mu[k])+np.log(pi[k]) for k in range(K)],1)
        g=X[:,0]; scale=g.std(ddof=1)
    else:
        rho=np.array(s['response_probabilities']); J=s['J']; X=np.empty((N,J),dtype=np.int8)
        for j in range(J):
            cp=np.cumsum(rho[:,j,:],1)[z]; X[:,j]=(rng.random(N)[:,None]>cp[:,:-1]).sum(1)
        ll=np.stack([np.log(pi[k])+sum(np.log(rho[k,j,X[:,j]]) for j in range(J)) for k in range(K)],1)
        g=(X[:,0]==s['target_category_0_based']).astype(float); scale=1.0
    p=np.exp(ll-ll.max(1,keepdims=True)); p/=p.sum(1,keepdims=True); h=p.argmax(1)
    H=lambda k:g[h==k].mean(); W=lambda k:(p[:,k]*g).sum()/p[:,k].sum()
    T=[(h==0).mean()-p[:,0].mean(),(H(0)-W(0))/scale,a*((H(K-1)-H(0))-(W(K-1)-W(0)))/scale]
    ref=truth[s['id']]['target_S']; dmax=max(abs(x-y) for x,y in zip(T,ref)); worst=max(worst,dmax)
    print(s['id'],np.round(T,4),np.round(ref,4),'maxdiff %.4f'%dmax)
print('WORST',worst)
