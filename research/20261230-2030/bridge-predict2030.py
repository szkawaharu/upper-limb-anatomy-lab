"""Measured actual owner bridge; interpolate only free residual coordinates."""
from pathlib import Path
import numpy as np,sys,json
D=Path('work2030advance');a=float(sys.argv[1]);b=float(sys.argv[2]);x=float(sys.argv[3]);m=sys.argv[4];t=(x-a)/(b-a);assert 0<t<1
def endpoint(z,k):
 A=Path('work1930advance') if z==.9375 else Path('work2000advance');tag='bonefix' if m=='slide'and z in [.9375,1.0625] else 'minslack'
 return A/(f'{tag}-field-{m}-{z:.9g}-{k}.npz'if k!='fine'else f'{tag}-fine-{m}-{z:.9g}.npz')
def harm(z):
 A=D if z==x else Path('work1930advance')if z==.9375 else Path('work2000advance')
 return np.load(A/f'harmonic-{m}-{z:.9g}.npz')
newH=harm(x);h0=harm(a)['mapped'];h1=harm(b)['mapped']
for k,key in zip(['main','local','fine'],['mapped','mapped','displacement']):
 p=np.load(endpoint(a,k));q=np.load(endpoint(b,k));assert np.array_equal(p['origin'],q['origin']) and np.array_equal(p['sourceShape'],q['sourceShape'])and p['step']==q['step']
 v=(1-t)*p[key]+t*q[key]if k!='main'else newH['mapped']+(1-t)*(p[key]-h0)+t*(q[key]-h1)
 o={key:v,'sourceShape':p['sourceShape'],'origin':p['origin'],'step':p['step']}
 if k=='main':o['position']=newH['position']
 f=f'bridge-field-{m}-{x:.9g}-{k}.npz'if k!='fine'else f'bridge-fine-{m}-{x:.9g}.npz'
 np.savez_compressed(D/f,**o)
print(m,x,'actual-owner bridge base')
