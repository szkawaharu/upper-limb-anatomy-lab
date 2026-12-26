"""Research-only exact free Float32 bits: compare separable spatial/temporal
predictors and gzip levels on actual native chart shards. No production codec
change until exact JS decode and actual WebKit loading are validated."""
import numpy as np,gzip,hashlib,time,json,sys
from pathlib import Path as P
try:
    from research.native_free_frame import _pack,_zigzag,_unzigzag,free_components
except ModuleNotFoundError:
    from native_free_frame import _pack,_zigzag,_unzigzag,free_components
def temporal_spatial(q,order=1):
    d=q.copy()
    ge=d.reshape(len(d),-1,3)
    # First difference along source vertex order, exactly modulo 2**32.
    ge[:,1:]=ge[:,1:]-ge[:,:-1]
    if order==1:d[1:]=d[1:]-d[:-1]
    elif order==2:
        z=d.copy();d[1]=z[1]-z[0];d[2:]=z[2:]-np.uint32(2)*z[1:-1]+z[:-2]
    else:raise ValueError(order)
    d[:]=_zigzag(d)
    return d
def invert(d,order=1):
    d=_unzigzag(d)
    if order==1:np.cumsum(d,axis=0,dtype='<u4',out=d)
    else:
        d[1]+=d[0]
        for k in range(2,len(d)):d[k]=d[k]+np.uint32(2)*d[k-1]-d[k-2]
    np.cumsum(d.reshape(len(d),-1,3),axis=1,dtype='<u4',out=d.reshape(len(d),-1,3))
    return d
def packed(q,order,level):
    x=temporal_spatial(q,order)
    z=gzip.compress(x.view('u1').reshape(-1,4).T.copy().tobytes(),compresslevel=level,mtime=0)
    d=np.frombuffer(gzip.decompress(z),'u1').reshape(4,-1).T.copy().view('<u4').reshape(q.shape)
    assert np.array_equal(invert(d,order),q)
    return len(z)
def run(p):
    z=np.load(p);a=z['anglesDeg'];C=z['classes'];Q=z['nodesWorldFloat32'];ids=free_components(C);q=np.ascontiguousarray(Q.reshape(len(a),-1).view('<u4')[:,ids])
    rows=[]
    # Actual source chart shards at 4-frame boundaries. Sample low, middle,
    # high and dense high ranges to avoid cherry-picking.
    for start in sorted(set([0,len(q)//4//4*4,len(q)//2//4*4,len(q)*3//4//4*4,max(0,(len(q)-4)//4*4)]+list(range(0,len(q),max(4,(len(q)//20//4)*4))))):
        v=q[start:start+4]
        if len(v)<2:continue
        t=time.perf_counter();b=min(len(_pack(v,'xor-shuffle-gzip')),len(_pack(v,'delta-spatial-shuffle-gzip')));baselineMs=(time.perf_counter()-t)*1000
        modes={}
        for order in [1,2]:
            for level in [4,6]:
                t=time.perf_counter();n=packed(v,order,level);modes[f'spatial-temporal{order}-gzip{level}']={'bytes':n,'ms':(time.perf_counter()-t)*1000}
        row={'start':start,'count':len(v),'angles':a[start:start+len(v)].tolist(),'rawBytes':v.nbytes,'baselineBytes':b,'baselineMs':baselineMs,'modes':modes};rows.append(row);print(row,flush=True)
    result={'scope':__doc__,'sourceSHA':hashlib.sha256(P(p).read_bytes()).hexdigest(),'rows':rows,'totals':{k:sum(r['modes'][k]['bytes']for r in rows)for k in rows[0]['modes']},'baselineTotal':sum(r['baselineBytes']for r in rows)}
    return result
if __name__=='__main__':
    r=run(sys.argv[1]);P(sys.argv[2]).write_text(json.dumps(r,indent=2));print(r['baselineTotal'],r['totals'],flush=True)

