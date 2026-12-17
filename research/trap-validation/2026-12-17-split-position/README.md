# Split-coordinate diagnostic, December 17, 2026

This workbench prototype is **not** included in the public runtime. It is for the closed upper-trapezius material candidate, in the already-checked small two-axis neighborhood. The tested split path does not reduce the muscle, hide other layers, change attachments or substitute a fake display. The ordinary model stays the control.

The baseline rounded each world-coordinate component to one Float32 before the shader. Here, subtract the shared cage origin in host binary64, store a Float32 high part and a separate Float32 residual, and apply the projection matrix to the two local attributes separately. Compute the origin projection in host binary64 and split its two terms as well. Add the residual only in projected coordinates. Texture-position interpolation remains a rendering detail and is not the input to the material volume check.

- `precision-harness.js` is injected only by a test harness using the checked ordinary app page. The harness supplies the pinned cage origin and pose payload. It binds both active attributes, uses the existing fragment treatment, and restores the previous program.
- `gpu-feedback-audit.js` runs the same vertex projection math in an independent Chromium WebGL2 diagnostic and reads all inputs/projection results via transform feedback. Its error metrics are for projected coordinates, not a physical volume computed in clip space.
- `storage-bound-check.py` consumes the pinned material mesh and continuous geometry receipts. Its conservative storage allowance is checked separately from actual frame quality and shader arithmetic.

See the linked [verification receipt](../../../docs/validation/v077/trap-split-coordinate-real-render-and-storage-2026-12-17.json). No whole-range, physical-device, biomechanical/medical or release acceptance. Do not enable this narrow overlay as a hard production cutoff.
