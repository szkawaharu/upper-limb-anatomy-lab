# Upper-trapezius E24 return-edge recovery (development validation only)

One reported case: from shoulder elevation 23°, elevation plane 66°, return via 24° / 66°. See the [actual touch paths and matched stationary visual reproduction](../../../docs/validation/v077/trap-native-mixed-nearby-visible-recurrence-2026-12-17.json). This is not a correction for 25° / 64°, 24° / 64°, or the full range. No production site code is changed by these scripts.

Use the existing anatomy-validation workbench. Scripts require its pinned calibration, material cage, geometry helpers, bone model and last certified E23/P66 baseline as documented in the corresponding tests. Do not substitute an unverified mesh.

1. `node e24-recovery-motion-rig-bounds.mjs` : pin the calibrated rigid-pose envelopes.
2. `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.:contact-deps:../../local-geometry-deps python e24-recovery-closed-shape.py` : exact-anchor input continuation. Certified knots are saved atomically; unfinished or rejected vertices do not become starting points.
3. In the same environment, `python audit-e24-recovery-closed-shape.py --volume-only` for the independent polynomial extrema check, or without the last flag to check every bone and surface interval as well.
4. Repeat the stationary browser comparison and the actual operation after those checks pass. The product also needs broad-range, continuous-display, and physical iPhone/iPad acceptance separately.

The previous computer stopped before its candidate had a complete receipt. Do not infer an earlier pass. These scripts restart from the survived pinned baseline and were placed here so the method is not lost in a later recovery.

## Adjacent plane 64 input recovery

Recover the immutable raw fixture directory `research/fixtures/e23-integer-slider` from commit `57e8cad176c425ea5037680c619b88eba7b3dfc9`. The loader checks every chunk and the reconstructed material state. P64 material array SHA-256: `ac286c60ff569d6a62ad7dcce9ccfc5f1a670f0df4750fb3a583704d01163621`; recovered P65/P66 equal their pinned strip endpoints byte for byte. Stage manifests/parts under `e23-integer-slider-ci-parts`; bundle `directions`, the arrays in direction order (`vertices`), and `sourceFaces` into `e23-integer-slider-pose-arrays.npz`. `node e25-plane64-rig-preparation.mjs` regenerates the 23°–25° bone envelope from pinned inputs. `python e24-plane64-closed-shape.py --source-only` confirms the exact calibrated starting anchors. The candidate and independent audit scripts then cover 23°–24° at plane 64; no new shape is claimed until the continuation and audits actually pass.
