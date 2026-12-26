# v0.77 – intended integration of the two 08:00 research helpers

**Status:** synthetic selection and acceptance-gate tests only. No change to the shipped viewer or qualified geometry. The high84 display fixture from 07:30 is ready for actual rendering; it takes priority when the development workspace is available.

## Exact cached intermediate display during a live swipe

At the root of the existing diagnostic branch, the native gate delays the entire body until the requested exact frame bracket is cached. The 07:30 matched WebKit trials reached 44° but took 15–18 seconds; some requested intermediate frames were not visible. A lower motion framebuffer alone did not establish adequate responsiveness.

Prototype only: `exact-display-pose-policy-v077.mjs` selects the furthest **already complete exact** pose strictly between the displayed pose and the current requested angle, while a live gesture is active, without substituting a guessed/interpolated/stock pose. A ready final target is always prioritized; after release there is no new intermediate commit. Revalidate the generation, scene and requested angle immediately before applying a plan.

When wiring to the research fixture:
- Keep intended/requested slider value and displayed-body angle separate. Do not change the gesture's target to the chosen intermediate; show the actual displayed angle and the final requested angle distinctly while waiting.
- Form the scene identity from the exact geometry context (side/sync, plane, axial and cervical settings, candidate chart set and source hashes). Never reuse a cached angle from a different scene or outside the intersection of the active charts' qualified ranges.
- Consult the existing exact-frame availability gate for **all active required charts**. Preserve the final request, its in-flight fetch/decode jobs, and its cache pins when showing any intermediate. Do not clear the pending final target or cancel its fetches. If integrating a separate body commit, maintain coherent bone and all muscle poses in that one render.
- Recheck generation, requested angle and scene immediately before intermediate/final commit, and discard a preview after release/cancel. Respect the existing camera/framing policy. The helper does not own geometry, frame cache, or canvas drawing.
- Compare matched actual ordinary WebKit cold and warm operations, including reverse swipe and direction change. Check final requested angle, exact free positions and fixed pins, no stale commits, displayed-angle sequence, full idle image, CPU/GPU errors and total/settle times. Additional preview draws can make the result **slower**; reject if repeat comparisons do not show useful responsiveness without regression. Physical iPhone/iPad tests remain separate.

## Strict real triangle-pair audit for local mutual repair

The 45° levator LP reduced the sampled penetration deficit but increased real triangle intersections. Do not use that sampled objective as acceptance.

Prototype only: `mutual-pair-regression-gate-v077.mjs` compares independently audited **triangle IDs on identical source meshes**. It is intentionally conservative: reject any newly introduced pose intersection, even an originally-overlapping pair that was absent immediately before the edit. A targeted reduction in source-relative intersections must exist; all affected neighbors must be audited. Fail closed on missing, duplicate or unresolved sets and on source/rig/pose/opponent/proof mismatches.

For the actual Python/VTK research pipeline:
1. Use a same-topology, same-pose before/after candidate (not stock-vs-refined different tessellation) and hold all non-target meshes fixed. Include each neutral/rest faces/position/class hash, each pose coordinate hash, the rig identity, pose parameters and the independent audit digests.
2. Enumerate every pair touching a changed muscle. From the existing broad phase and exact direct intersection checks emit canonical face-ID pairs, sorted by muscle ID and with unresolved counts. Do not treat unresolved as empty.
3. Use local separating-axis constraints against source-relative new cross pairs, existing near separated pairs and immutable pins. Recompute shape, total volume, whole-triangle bone contact and individual self checks independently for the candidate pose. Pass those evidence hashes to the gate; it only checks metadata and declared independent results, not the evidence files or geometry itself.
4. If the strict gate stalls, preserve the previous verified geometry. Investigate a smaller cluster or a different free-point adjustment; do not loosen the criteria. Every candidate that passes this static gate still needs continuous mutual, local material and actual display/device verification.

Priority: use the prepared high84 actual display first; direct contact reduction with the mid/anterior deltoid, posterior/middle/lower trapezius and levator/upper trapezius are the next geometry targets. The public main must remain unchanged until all required release gates pass.
