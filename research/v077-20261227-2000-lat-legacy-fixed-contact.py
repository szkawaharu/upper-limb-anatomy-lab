"""Actual fixed legacy lat points under moving scapula at p90.
No anatomical ownership reassignment. Source-relative signed sample distances,
including exact fixed target vertices and fully fixed triangle centroids.
This detects infeasible contact under existing fixed coordinates."""
from pathlib import Path as P
import json,numpy as np
from scipy.sparse import coo_matrix
src=P('recovery1227-1730/work/lat_visible_contact_LP1730.py').read_text()
exec(compile(src[:src.index('def lp(')],'verified source metrics','exec'))
O=P('recovery1227-2000/work');audit=json.load(open('recovery1227-1930/work/lat-runtime.audit.json'))
fixed_ids=np.flatnonzero(fixed);full_faces=np.flatnonzero(fixed[F].all(1));target_fixed=seeds[fixed[seeds]];assert set(target_fixed)=={2177,20611,20629};target_details={r['i']:r for r in audit['targetVertices']}
sample_src=np.r_[X[fixed_ids],X[F[full_faces]].mean(1)];assert np.array_equal(Q[fixed_ids],X[fixed_ids]);assert np.array_equal(Q[F[full_faces]],X[F[full_faces]])
rows=[];source={k:np.maximum(-query(b,sample_src),0)for k,b in bones.items()}
for e in [0,45,70,80.5,81,81.25,81.5,81.75,82,82.5,85,90]:
 r0,p,a0,_=poses(round(e*32),True);row={'angle':e,'bones':{}}
 for key,b in bones.items():
  z=r0[key].inv().apply(sample_src-p[key])+a0[key];signed=query(b,z);dep=np.maximum(-signed,0);add=dep-source[key];bad=add>.1;
  tg=np.searchsorted(fixed_ids,target_fixed);out=dict(fixedVertices=len(fixed_ids),fullFixedFaces=len(full_faces),vertexAdditionalOverPoint1=int(bad[:len(fixed_ids)].sum()),fullFixedCentroidAdditionalOverPoint1=int(bad[len(fixed_ids):].sum()),sourceDepthMax=float(source[key].max()),addedDepthMax=float(add.max()),worstFixedVertex=int(fixed_ids[np.argmax(add[:len(fixed_ids)])]),target=[dict(vertex=int(i),sourceDepth=float(source[key][t]),nowDepth=float(dep[t]),addedDepth=float(add[t]),sourceProvenance=target_details[int(i)])for i,t in zip(target_fixed,tg)])
  row['bones'][key]=out
 rows.append(row);print(e,{k:(v['vertexAdditionalOverPoint1'],v['fullFixedCentroidAdditionalOverPoint1'],round(v['addedDepthMax'],3),[(x['vertex'],round(x['addedDepth'],3))for x in v['target']])for k,v in row['bones'].items()},flush=True)
 (O/'2000-lat-legacy-fixed-contact-result.json').write_text(json.dumps(dict(scope=__doc__,originalSourceAudit='research/v077-20261227-1900-lat-runtime-source-audit.cjs',fixedCount=len(fixed_ids),fullFixedFaceCount=len(full_faces),targetFixedVertices=target_fixed.tolist(),rows=rows,releaseReady=False),indent=2))
print('COMPLETE',flush=True)
