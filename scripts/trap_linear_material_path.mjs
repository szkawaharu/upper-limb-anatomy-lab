// Research-only exact-knot / interpolated model path; no renderer activation.
// Consumers must independently verify the material path, attachment chord and
// calibrated rig; this helper does not constitute a release or geometric proof.
export function createLinearMaterialPath(angles, vectors, coordinateCount) {
  if (!Array.isArray(angles) || !Array.isArray(vectors) || angles.length < 2 ||
      angles.length !== vectors.length || !Number.isSafeInteger(coordinateCount) ||
      coordinateCount <= 0 || coordinateCount % 3 !== 0) throw new TypeError('invalid material path shape');
  const x = Float64Array.from(angles);
  const points = vectors.map(v => {
    if (!(v instanceof Float64Array) || v.length !== coordinateCount) throw new TypeError('invalid material coordinate buffer');
    const copy = v.slice();
    for (const e of copy) if (!Number.isFinite(e)) throw new TypeError('nonfinite material coordinate');
    return copy;
  });
  for (let i=0;i<x.length;i++) {
    if (!Number.isFinite(x[i]) || (i>0 && !(x[i]>x[i-1]))) throw new RangeError('material knots must be finite and strictly ordered');
  }
  const lo=x[0], hi=x[x.length-1];
  function sample(elevation, opts) {
    // Research material path certified only for default plane, axial and neck.
    // Never silently substitute this path for a different shoulder pose.
    if (!opts || opts.plane !== 0 || opts.axial !== 0 || opts.neck !== 0 || opts.sync !== true ||
        !Number.isFinite(elevation) || elevation < lo || elevation > hi) return null;
    let l=0,r=x.length-1;
    while (l<=r) {
      const m=(l+r)>>>1;
      if (elevation===x[m]) return {vertices:points[m].slice(),exactKnot:true,lo:x[m],hi:x[m],fraction:0};
      if (elevation<x[m]) r=m-1; else l=m+1;
    }
    if (r<0 || l>=x.length) return null;
    const t=(elevation-x[r])/(x[l]-x[r]);
    const a=points[r], b=points[l], out=new Float64Array(coordinateCount);
    for (let i=0;i<coordinateCount;i++) out[i]=(1-t)*a[i]+t*b[i];
    return {vertices:out,exactKnot:false,lo:x[r],hi:x[l],fraction:t};
  }
  return Object.freeze({lo,hi,coordinateCount,sample});
}
