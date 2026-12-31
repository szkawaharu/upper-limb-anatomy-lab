"""Test coherent hard separation of a small, shallow existing posterior/
LAT source parent batch in the largest occupied source cell. Fixed owner,
neighbor separation, dense/adaptive bone and all tetra material gates.
No clinical claim; exact independent full endpoint contact test required.
"""
from pathlib import Path
import os
s=Path('research/20261231-1930/deltpost-adaptive1930.py').read_text().replace("tag=seed+'-adaptive1930'","tag=seed+'-local-lat-h6-cut2030'")
addon=Path('research/20261231-1900/target-patch-addon1900.py').read_text().replace('middle-source-mm.bin','deltpost-source-mm.bin').replace('middle-faces.bin','deltpost-faces.bin').replace('middle-parents.bin','deltpost-parents.bin').replace('v59TrapMiddle--','v60DeltPost--').replace('(src-lo)/8','(src-lo)/h')
s=s.replace("def extra(YY,trust,inequality,off):","exec(compile("+repr(addon)+",'posterior-target-patch','exec'))\ntargetPatch=TargetPatch('v59Lat',(9,19,15));targetPatch.select(min(16,len(targetPatch.candidates)))\ndef extra(YY,trust,inequality,off):")
s=s.replace("'adaptiveWitnessRows':adaptive.constraints(YY[0],trust,inequality)","'adaptiveWitnessRows':adaptive.constraints(YY[0],trust,inequality),'targetSeparationRows':targetPatch.rows(YY[0],inequality)")
s=s.replace("pick=candidates[np.argsort(-norm[candidates],kind='stable')[:80]]","pick=np.unique(np.r_[targetPatch.nodes,candidates[np.argsort(-norm[candidates],kind='stable')[:40]]])")
s=s.replace("if d is None:hist.append({'iteration':it,'alpha':0,'LP':lp,**q});trust*=.5;continue","if d is None:\n  hist.append({'iteration':it,'alpha':0,'LP':lp,**q});print('target hard LP infeasible',it,len(targetPatch.chosen),flush=True);targetPatch.select(max(1,len(targetPatch.chosen)//2));continue")
s=s.replace("and v['adaptive']['loss']<q['adaptive']['loss']-1e-10", "and v['adaptive']['loss']<=initial['adaptive']['loss']+1.e-8 and targetPatch.predicted(U)>0")
s=s.replace("if (ok and v['adaptive']['nearTarget']==0)or trust<.010", "if (ok and targetPatch.predicted(Y)>0)or trust<.010")
s=s.replace("out={'scope':__doc__,'initial'","out={'scope':__doc__,'targetPredictedSeparatedParents':targetPatch.predicted(Y),'targetChosen':len(targetPatch.chosen),'initial'")
exec(compile(s,'posterior-local-target','exec'))
