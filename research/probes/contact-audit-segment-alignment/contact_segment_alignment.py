"""Use one absolute frame index for the pose, shape and proof receipt of an audit interval."""
from hashlib import sha256
import operator
import numpy as np

def aligned_segment(nodes, angles, rig_rows, start, end):
    nodes, angles = np.asarray(nodes), np.asarray(angles)
    start, end = operator.index(start), operator.index(end)
    if nodes.ndim != 3 or nodes.shape[2] != 3 or angles.shape != (len(nodes),):
        raise ValueError("pose/shape sequence length or dimensions disagree")
    if not np.all(np.isfinite(angles)) or np.any(np.diff(angles) <= 0):
        raise ValueError("angles must be finite and strictly increasing")
    if not (0 <= start < end < len(nodes)) or len(rig_rows) != end-start:
        raise ValueError("segment extent does not match rig rows")
    for j, row in zip(range(start,end), rig_rows):
        lo,hi=float(angles[j]),float(angles[j+1])
        if (lo,hi)!=(row['lo'],row['hi']):
            raise ValueError(f"rig/mesh angle mismatch for absolute interval {j}")
        pair=np.array(nodes[j:j+2],dtype='<f8',order='C',copy=True)
        if not np.all(np.isfinite(pair)):
            raise ValueError(f"non-finite mesh at interval {j}")
        receipt={'sourceNodePair':[j,j+1], 'sourceNodePairSha256':sha256(pair.tobytes()).hexdigest()}
        pair.flags.writeable=False
        yield row,pair,receipt
