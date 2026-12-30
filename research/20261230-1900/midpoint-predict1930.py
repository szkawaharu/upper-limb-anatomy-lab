"""Diagnostic actual .828125 initial estimate, NOT a passed sample.
Interpolate free-field residuals relative to harmonic actual rig, not
rig/true owner transforms. No direct tent nudges or release."""
from pathlib import Path
import numpy as np,json,sys
D=Path('work1930advance');A=Path('work1830fit');B=Path('work1900advance');m=sys.argv[1];tag='disjunctive' if m=='fixed' else 'minslack';keys=['mapped','mapped','displacement'];blocks=['main','local','fine']
newH=np.load(D/f'harmonic-{m}-0.828125.npz');h0=np.load(f'work1800/harmonic-{m}-0.8125.npz')['mapped'];h1=np.load(B/f'harmonic-{m}-0.84375.npz')['mapped']
for k,key in zip(blocks,keys):
 fname0=f'disjunctive-field-{m}-0.8125-{k}.npz' if k!='fine' else f'disjunctive-fine-{m}-0.8125.npz'
 fname1=f'{tag}-field-{m}-0.84375-{k}.npz' if k!='fine' else f'{tag}-fine-{m}-0.84375.npz'
 a=np.load(A/fname0);b=np.load(B/fname1);assert np.array_equal(a['origin'],b['origin']) and np.array_equal(a['sourceShape'],b['sourceShape'])
 v=(a[key]+b[key])*.5 if k!='main' else newH['mapped']+((a[key]-h0)+(b[key]-h1))*.5
 fn=f'midpoint-field-{m}-0.828125-{k}.npz' if k!='fine' else f'midpoint-fine-{m}-0.828125.npz'
 q={key:v,'sourceShape':a['sourceShape'],'origin':a['origin'],'step':a['step']}
 if k=='main':q['position']=newH['position']
 np.savez_compressed(D/fn,**q)
print(m,'initial .828125 actual-owner diagnostic')
