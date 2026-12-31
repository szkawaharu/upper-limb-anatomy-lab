// Conservative near-pair bound for one moving triangle mesh. Distinct
// from exact collision classifier: emits all pairs whose present
// separation is not certified beyond the allowed displacement margin.
// Adapt immutable BVH scaffold in strict-triangle-mixed1600.cpp by build
// script; this file intentionally documents the changed guard contract.
// Axis-independent bound uses |axis|_1 times per-coordinate max movement.
// Newly discovered potential pairs still require exact classification.
