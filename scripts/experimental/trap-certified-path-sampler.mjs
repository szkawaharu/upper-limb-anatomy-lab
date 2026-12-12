// Pure angle sampler for a single canonical, independently checked path.
// Runtime integration is deliberately separate; never substitute or hide a
// muscle outside the exact coverage of the supplied bundle.
export function createMaterialPathSampler(angles, frames) {
  if (!angles || !frames || angles.length < 2 || frames.length !== angles.length) {
    throw new TypeError('Expected aligned angles and frames');
  }
  const grid = Array.from(angles);
  const size = frames[0]?.length;
  if (!Number.isSafeInteger(size) || size <= 0 || size % 3 !== 0) {
    throw new TypeError('Each frame must contain XYZ triplets');
  }
  const poses = frames.map((frame, i) => {
    if (!Number.isFinite(grid[i]) || (i > 0 && grid[i] <= grid[i-1])) {
      throw new RangeError('Angle knots must be finite and strictly increasing');
    }
    if (frame?.length !== size) throw new TypeError('Mismatched vertex topology');
    // Match the rounded endpoint coordinates used by swept-triangle QA.
    const data = Float32Array.from(frame);
    if (!data.every(Number.isFinite)) throw new TypeError('Non-finite coordinates');
    return data;
  });
  const lower = grid[0], upper = grid.at(-1);
  return Object.freeze({
    lower, upper, vertices: size / 3,
    sample(angle, out) {
      if (!Number.isFinite(angle) || angle < lower || angle > upper) {
        throw new RangeError('Angle outside tested path coverage');
      }
      if (!(out instanceof Float64Array) || out.length !== size) {
        throw new TypeError('Expected matching Float64Array output');
      }
      let l=0, h=grid.length-1;
      while(h-l>1) {
        const m=(l+h)>>>1;
        if (grid[m] <= angle) l=m; else h=m;
      }
      if (angle===grid[l] || angle===grid[h]) {
        out.set(poses[angle===grid[l] ? l : h]);
        return out;
      }
      const t=(angle-grid[l])/(grid[h]-grid[l]);
      const a=poses[l], b=poses[h];
      for (let i=0;i<size;i++) out[i]=(1-t)*a[i]+t*b[i];
      return out;
    }
  });
}
