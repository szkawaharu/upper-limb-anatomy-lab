// Unshipped host-side geometry packing. One workspace, reused across poses.
// Input is flat world-space Float64Array; triangle order is immutable.
export function makeReusableSplitMesh(topology, vertexCount, origin) {
  if (!Number.isSafeInteger(vertexCount) || vertexCount <= 0 || topology.length % 3 ||
      origin.length !== 3 || !Array.from(origin).every(Number.isFinite)) throw new TypeError("bad mesh dimensions");
  const count = vertexCount * 3;
  const high = new Float32Array(count), low = new Float32Array(count), normal = new Float32Array(count);
  const acc = new Float64Array(count), center = new Float64Array(origin);
  const indices = new (vertexCount > 65535 ? Uint32Array : Uint16Array)(topology.length);
  for (let i = 0; i < topology.length; i++) {
    const n = topology[i];
    if (!Number.isSafeInteger(n) || n < 0 || n >= vertexCount) throw new RangeError("bad triangle index");
    indices[i] = n;
  }
  const workspace = {high, low, normal, indices};
  function update(positions) {
    if (!(positions instanceof Float64Array) || positions.length !== count) throw new TypeError("bad pose buffer");
    acc.fill(0);
    for (let i = 0; i < count; i += 3) {
      for (let j = 0; j < 3; j++) {
        const x = positions[i+j] - center[j];
        if (!Number.isFinite(x)) throw new TypeError("non-finite pose");
        const a = Math.fround(x);
        if (!Number.isFinite(a)) throw new TypeError("unrepresentable pose");
        high[i+j] = a;
        low[i+j] = Math.fround(x - a);
      }
    }
    for (let t = 0; t < indices.length; t += 3) {
      const a = 3 * indices[t], b = 3 * indices[t+1], c = 3 * indices[t+2];
      const ux = positions[b] - positions[a], uy = positions[b+1] - positions[a+1], uz = positions[b+2] - positions[a+2];
      const vx = positions[c] - positions[a], vy = positions[c+1] - positions[a+1], vz = positions[c+2] - positions[a+2];
      const nx = uy * vz - uz * vy, ny = uz * vx - ux * vz, nz = ux * vy - uy * vx;
      acc[a] += nx; acc[a+1] += ny; acc[a+2] += nz;
      acc[b] += nx; acc[b+1] += ny; acc[b+2] += nz;
      acc[c] += nx; acc[c+1] += ny; acc[c+2] += nz;
    }
    for (let i = 0; i < count; i += 3) {
      const x = acc[i], y = acc[i+1], z = acc[i+2];
      const n = 1/(Math.hypot(x,y,z) || 1);
      normal[i] = x*n; normal[i+1] = y*n; normal[i+2] = z*n;
    }
    return workspace;
  }
  return {update, buffers: workspace, allocatedBytes: acc.byteLength + center.byteLength +
                                    high.byteLength + low.byteLength + normal.byteLength + indices.byteLength};
}
