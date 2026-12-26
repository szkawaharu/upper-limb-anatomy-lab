# Research: time-coherent relative contact constraints

Purpose: protect previously separated triangle pairs during a shared time-dependent
blend of a proposed anatomical correction. In particular, the 44–45° chest
correction had an independently accepted **static** end pose but added 1,231
native interval/pair unresolved results in the naive continuous transport. A
good endpoint by itself is not a continuous certificate. This helper does not
solve the anatomical problem; it supplies conservative sparse linear rows
before the existing shape, contact, self, and native swept checks.

## Contract

For each native interval, a source triangle has stored endpoint positions
`start` / `end` (three xyz triples in mm). Its desired correction at the
same two endpoints is `deltaStart` / `deltaEnd`. `ids` identifies each
vertex's global scalar blend variable; use the same identifier for that vertex
across all adjacent intervals and muscle pairs. Each weight is in [0, 1].
Use `null` for an immutable or unmodified vertex (the correction must be zero).
Analytic attachments are not modified by this tool.

The caller **must** provide a non-negative `deviationMm` for each side, an
independently derived upper bound on the Euclidean deviation of the real
candidate trajectory from its endpoint-linear proxy. Zero is valid only for an
exact affine trajectory. Include any residual nonlinear deformation and
rounding not already covered by the explicit numeric reserve. Do not use a
sampled point distance or an assumed zero bound for curved attachment paths.

At a fixed vector of weights, each pair's projected vertex difference is an
affine function of time. A separating unit direction verified on the parent
at both endpoints supplies the 18 linear inequalities (all nine vertex pairs
at each endpoint), retaining the separation guard and both deviations.
Certificate subdivision permits a different conservative direction in each
subinterval. A parent span without a proven direction remains
`unresolved`, never a pass. The broad phase is also conservative: both the
original and fully corrected endpoints bound every coordinate under all
weights, because extrema of a bilinear coordinate occur at the corners of
the time/weight rectangle, with each side's deviation expansion.

## Example JSON request for a joint LP

```json
{"id":"native43.125-43.15625","pairs":[{"id":"stern:7004/neighbor:715","a":{"start":[[0,0,0],[0,1,0],[0,0,1]],"end":[[0,0,0],[0,1,0],[0,0,1]],"ids":[4,5,null],"deltaStart":[[0.2,0,0],[0.1,0,0],[0,0,0]],"deltaEnd":[[0.4,0,0],[0.2,0,0],[0,0,0]],"deviationMm":0},"b":{"start":[[1,0,0],[1,1,0],[1,0,1]],"end":[[1,0,0],[1,1,0],[1,0,1]],"deviationMm":0}}],"options":{"maxDepth":8,"epsilonMm":0.000001,"numericReserveMm":0.0001,"extraMarginMm":0.002}}
```

Send one JSON request per line to `node research/swept-blend-constraints-cli.cjs`.
Check the exit status, each result's `ok`, each pair's provenance and
`complete`, and the exact source chart identity. A nonzero process exit
means at least one request failed. No incomplete parent pair may be counted
as separated. The result holds `system.rows` in sparse form:
`{terms:[{id,coefficient},...],rhs,pairId,t,vertices}`.
Each row means sum(coefficient * weight) <= rhs, in mm. Build the corresponding
SciPy sparse matrix, retain the original shape/edge/volume/attachment/bone
constraints, and use the existing LP objective. A single global scalar
fallback reports its limiting row, but a per-vertex joint solution can permit
more useful correction.

### Applying this to the current native charts

1. For a candidate temporal blend, expand the swept AABB of every relevant face
   to enclose its original and fully corrected endpoints (with the analytic
   trajectory reserve). Query the existing neighbor BVH against other
   changed and unchanged faces, including both directions of one-sided motion.
   Do not use only endpoint collision witnesses; this can omit a new
   intermediate contact.
2. Generate hard linear rows for **previously certified separated pairs**.
   Existing source-intersecting or otherwise unresolved pairs must be kept in
   a separate ledger; they may be optimization targets, but are not
   automatically considered safe. Preserve all immutable source-owned
   vertices and exact chart joins.
3. Use one stable weight per free vertex across all native frames and muscle
   pairs. Existing LP rows constrain source area, edge, global volume and
   other required guards. Optimize the desired correction and smoothness,
   rather than permitting any threshold relaxation.
4. Verify solver row feasibility with zero extra tolerance, materialize
   exact Float32 output, then run the **independent** complete native
   shape/volume/self/named-bone and relative multi-muscle swept guards.
   A positive solver tolerance is diagnostic only. Reject any added
   unresolved pair relative to the required source/parent ledger.
5. Recheck in the actual ordinary renderer and required physical devices.
   This is a research tool, does not change the shipped UI or public site,
   and does not represent clinical accuracy.

## Tests

`node --test research/test_swept_blend_constraints.cjs research/test_swept_blend_constraints_cli.cjs`

The pure JavaScript assertion bodies were exercised in V8 on 2026-12-26:
14 geometry/constraint tests and 3 request handler tests passed. These include
a synthetic case with separated endpoints but a genuine intervening overlap,
a changing separating direction, coplanarity, nonfinite input and conservative
deviation checks, shared weights, and sampled feasible affine half-space
checks. The existing cloud computer was unavailable; Node's process I/O,
real native data, SciPy solve, and CI remain untested in this run.
