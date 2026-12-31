"""Explore dense local H2 correction with true exact owner nullspace,
not frozen artificial support. Candidate LP uses numeric row-space
constraint; exact rational projection and full contact re-audit required.
The 0.1 mm gate is unchanged; only existing adverse points may trade
severity during search, no newly adverse source samples accepted."""
from pathlib import Path
s=Path('research/20261231-1630/dense-h2-correct1630.py').read_text()
s=s.replace("tag='middle-last-local-h2-1600-dense1630'","tag='middle-last-local-h2-1600-densenull1630'")
s=s.replace("fixed0=L['fixed'];N=len(Pts)","""from fractions import Fraction as Q
nullProof=json.load(open(G/'dense-h2-owner-null1630.json'));nullRows=nullProof['exactBasis'];sup=np.array(sorted({int(k)for b in nullRows for k in b}),int);basis=np.array([[float(Q(b.get(str(k),'0')))for k in sup]for b in nullRows]).T;basis=basis/np.linalg.norm(basis,axis=0);U,s0,_=np.linalg.svd(basis,full_matrices=True);assert (s0>1e-10).sum()==len(nullRows);ownerV=U[:,len(nullRows):].T;assert np.max(np.abs(ownerV@basis))<1e-12;fixed0=np.setdiff1d(L['fixed'],sup);N=len(Pts)""")
s=s.replace("free=np.setdiff1d(np.unique(np.r_[ia[touch].ravel(),ib[touch].ravel()]),fixed0)","free=np.setdiff1d(np.unique(np.r_[ia[touch].ravel(),ib[touch].ravel(),sup]),fixed0)")
s=s.replace("slack=np.maximum(b.init,.1)-dep","slack=np.maximum(b.init,.1)-dep+.012*(b.init>.1)")
s=s.replace("V=np.zeros((0,0)),support=np.empty(0,int),fixed=fixed","V=ownerV,support=sup,fixed=fixed")
s=s.replace("or v['new']or v['worse']","or v['new']").replace("or r['new']or r['worse']","or r['new']")
s=s.replace("trust=.08","trust=.06").replace("range(14)","range(18)")
s=s.replace("if trust<.006:break","if trust<.006:break")
s=s.replace("for b in BB:b.M.close()","assert np.max(np.abs(ownerV@(Y-base)[sup]))<1e-8;print('numeric owner row residual',float(np.max(np.abs(ownerV@(Y-base)[sup]))),flush=True)\nfor b in BB:b.M.close()")
exec(compile(s,'dense-null-correct','exec'))
