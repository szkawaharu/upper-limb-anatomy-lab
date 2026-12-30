"""Diagnostic initial interpolation of free residual fields at measured
actual rig. Actual true owner reference from harmonic target, never
interpolation of actual bone transforms. Only independent audits accept."""
from pathlib import Path
import numpy as np,sys
D=Path('work1930advance');a=float(sys.argv[1]);b=float(sys.argv[2]);x=float(sys.argv[3]);m=sys.argv[4];t=(x-a)/(b-a);assert 0<t<1
keys=['mapped','mapped','displacement'];blocks=['main','local','fine']
def paths(a,k):
 if a==.84375:A=Path('work1900advance');tag='disjunctive' if m=='fixed' else 'minslack'
 elif a in [.875,.9375]:A=D;tag='bonefix' if m=='slide' else 'minslack'
 else:raise ValueError(a)
 return A/(f'{tag}-field-{m}-{a:g}-{k}.npz' if k!='fine' else f'{tag}-fine-{m}-{a:g}.npz')
newH=np.load(D/f'harmonic-{m}-{x:g}.npz');h0=np.load(D/f'harmonic-{m}-{a:g}.npz')['mapped'];h1=np.load(D/f'harmonic-{m}-{b:g}.npz')['mapped']
for k,key in zip(blocks,keys):
 p=np.load(paths(a,k));q=np.load(paths(b,k));assert np.array_equal(p['origin'],q['origin']) and np.array_equal(p['sourceShape'],q['sourceShape']) and p['step']==q['step']
 v=(1-t)*p[key]+t*q[key] if k!='main' else newH['mapped']+(1-t)*(p[key]-h0)+t*(q[key]-h1)
 fn=f'bridge-field-{m}-{x:g}-{k}.npz' if k!='fine' else f'bridge-fine-{m}-{x:g}.npz'
 o={key:v,'sourceShape':p['sourceShape'],'origin':p['origin'],'step':p['step']}
 if k=='main':o['position']=newH['position']
 np.savez_compressed(D/fn,**o)
print(m,x,'actual-owner raw prediction')
