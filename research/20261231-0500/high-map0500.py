"""Replay the exact 04:30 high common analytic source field for arbitrary
source points; only original exact owner vertices get verified existing
Float32 owner bytes in native meshes. No new owner metadata."""
from pathlib import Path
import json,numpy as np
src=Path('work0430/high-shared0430.py').read_text();exec(compile(src[:src.index('rows=[];selected=[]')],'high common map','exec'))
BASE=Path('work0430/results');q=next(q for q in json.load(open(BASE/'high-shared0430.json'))['final']if q['name']=='high-x-0-0.25-0.5');ax=np.array(q['axis']);PARAMS=(ax,q['gamma'],q['epsilon'],q['dynamicMix']);keys=klist
def realmap(world):
 y,_=flow(np.asarray(world,float)/S,*PARAMS,steps=32);return (y*S).astype('<f4')
def cmap(world,steps=48):
 y,_=flow(np.asarray(world,float)/S,*PARAMS,steps=steps);return y*S
if __name__=='__main__':
 for k,x,w,region in zip(keys,xs,ws,regions):
  y=realmap((x*S).astype('<f4'));q0=np.fromfile(BASE/f'{k}-high-x-0-0.25-0.5-135.f32','<f4').reshape(-1,3);c=(w==0)|(w==1);before=N(y[c].astype(float)-q0[c].astype(float))/S;assert before.max(initial=0)<.001;y[c]=q0[c];assert np.array_equal(y,q0);print(k,'exact all F32 replay',len(y),flush=True)
