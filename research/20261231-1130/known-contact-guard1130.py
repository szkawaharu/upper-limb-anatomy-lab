"""Preserve a positive separating-axis margin for previously observed
source-separated triangle pairs that are currently disjoint and near
enough to cross within the trust-region step. The current axis is fixed
for the LP; all 9 vertex combinations constrained. Numerical source-mapped
triangles are proposals only, independent exact decoded full contact must
be rechecked. Unknown pairs remain unprotected.
"""
import numpy as np
def make(m,pointInfo,choose,positions,pairs):
 def extra(Y,trust,inequality,off):
    P=positions(Y);pair=pairs();axis=choose(Y);T=P[pair]
    val=np.einsum('ijkd,id->ijk',T,axis)
    sep=val[:,1].min(1)-val[:,0].max(1);lim=2*np.sqrt(3)*trust+1e-8
    near=(sep>1e-6)&(sep<lim)
    n=0;info=pointInfo()
    for z in np.flatnonzero(near):
     reserve=min(.001,sep[z]*.5);a=axis[z]
     for i in range(3):
      c0,j0,w0=info[pair[z,0,i]]
      for j in range(3):
       slack=val[z,1,j]-val[z,0,i]
       if slack>=lim:continue
       c1,j1,w1=info[pair[z,1,j]]
       cols=np.r_[(3*(j0+off[c0])[:,None]+np.arange(3)).ravel(),(3*(j1+off[c1])[:,None]+np.arange(3)).ravel()]
       vv=np.r_[(w0[:,None]*a).ravel(),(-w1[:,None]*a).ravel()]
       inequality(cols,vv,float(slack-reserve));n+=1
    return {'knownSeparated':int((sep>1e-6).sum()),'nearProtectedPairs':int(near.sum()),'protectedRows':n,'trustMm':float(trust)}
 return extra
