"""Exact rational nullspace of H4 and H2 original owner equations, with
exact sample barycentric rows for remaining adverse fully supported
source points. Rank deficiency is not inferred from a single prime.
No actual owner constraint changed."""
from pathlib import Path
s=Path('research/20261231-1530/middle-owner-support-resolution1530.py').read_text().replace('for h0 in [16,12,8,4,2]:','for h0 in [4,2]:')
i=s.index(";rows.append(r);print(r,flush=True)")
extra="""
 from sympy.polys.matrices import DomainMatrix
 from sympy import QQ
 dok={(i,col[k]):QQ(v.numerator,v.denominator)for i,q in enumerate(rational)for k,v in q.items() if v}
 A=DomainMatrix.from_dok(dok,(len(rational),len(ss)),QQ);N=A.nullspace(divide_last=False);N0=N.to_Matrix();exactRank=len(ss)-N.shape[0]
 assert A.matmul(N.transpose()).is_zero_matrix
 def samplePoint(i):
  if i<len(W):return canonical(X[i])
  i-=len(W)
  ids=E[i] if i<len(E) else F[i-len(E)]
  return [sum(canonical(X[j])[k]for j in ids)/len(ids)for k in range(3)]
 def sampleRow(x):
  t=[(x[i]-lo[i])/h for i in range(3)];c=[min(int(n[i])-2,t[i]//1)for i in range(3)];u=[t[i]-c[i]for i in range(3)];assert all(0<=v<=1 for v in u);order=sorted(range(3),key=lambda k:-u[k]);a,b,d=[u[k]for k in order];ww=[1-a,a-b,b-d,d];j=[(c[0]*int(n[1])+c[1])*int(n[2])+c[2]];stride=[int(n[1]*n[2]),int(n[2]),1]
  for k0 in order:j.append(j[-1]+stride[k0])
  return {int(i):v for i,v in zip(j,ww)if v}
 witness=[]
 for i in np.flatnonzero(non):
  row=sampleRow(samplePoint(int(i)));assert set(row)<=set(ss)
  vals=[sum(Q(row.get(k,0))*Q(int(N0[t,j].p),int(N0[t,j].q))for j,k in enumerate(ss))for t in range(N.shape[0])]
  witness.append({'sampleIndex':int(i),'rawOrEdgeOrFace':'raw' if i<len(W)else 'edge'if i<len(W)+len(E)else 'face','extraMm':float(diff[i]),'dependsOnNullspace':any(v!=0 for v in vals),'response':[str(v)for v in vals]})
 r.update(exactRationalRank=exactRank,nullspaceDim=N.shape[0],adverseRows=witness,exactNecessaryAdverse=int(sum(not x['dependsOnNullspace']for x in witness)),nullspaceSupport=[ss[i]for i in range(len(ss))if any(N0[t,i]!=0 for t in range(N.shape[0]))],nullspaceBasis=[{str(ss[i]):str(N0[t,i])for i in range(len(ss))if N0[t,i]!=0}for t in range(N.shape[0])])
"""
s=s[:i]+extra+" "+s[i+1:]
s=s.replace('middle-owner-support-resolution1530.json','middle-support-nullspace1530.json')
exec(compile(s,'middle-support-nullspace','exec'))
