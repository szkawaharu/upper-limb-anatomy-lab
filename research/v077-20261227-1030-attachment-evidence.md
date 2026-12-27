# Shoulder attachment evidence checkpoint (2026-12-27 10:30 JST)

Research only. These anatomical studies support region-level screening and an explicit model uncertainty, not arbitrary changes to the source or accepted fixed points.

## Anterior deltoid / acromioclavicular region

The existing P90 precise chart is individually qualified only through 4.53125°; at 4.65625° the source-relative scapula contact proof leaves triangles 19945 and 19947 unresolved. The latter triangle has all three original vertices assigned to clavicle (class 1). A 5,151-point barycentric sample of the immutable triangle under the actual rig first exceeded 0.1 mm of additional depth at 4.71875° (0.100985 mm, 49 sample points). This excludes fixing that sample via free-only muscle deformation. It does **not** certify a different owner or demonstrate an anatomic pathology.

- [Kumar et al., 1997, PMID 9250765](https://pubmed.ncbi.nlm.nih.gov/9250765/): examination of 18 cadaver shoulders described anterior deltoid attachments spanning the distal clavicle and anterior acromion, including inferior-facing surfaces.
- [LeVasseur et al., 2022, PMID 34311007](https://pubmed.ncbi.nlm.nih.gov/34311007/): 14 shoulders from 9 donors. Digitized origins included inferior lateral clavicular attachment (mean extension 4.0 ± 1.6 mm) and broad anterior attachment on the AC ligament complex (90.9 ± 7.3% coverage). These are study-specific measurements, not a universal tolerance or direct mapping of our STL points.

**Implication:** the region has mixed attachment structures. A nearest-bone or all-clavicle assignment may be inadequate in a simplified rig, but proximity alone does not demonstrate membership or clinical correctness. No fixed point class, original weight, triangle, bone transform, or tolerance is changed in this research checkpoint.

Required next model audit:
1. Show all three exact vertices of face 19947 and its incident neighborhood in the original neutral clavicle/acromion surfaces and local AC coordinates, plus independently matched 4.53125°, 4.65625°, 4.71875°.
2. Report owner distribution and source-relative bone signed depth using all relevant triangle interiors; distinguish nearest surface distance, neutral overlap and extra pose overlap.
3. Verify rig-relative clavicle/scapula displacement at the actual AC pivot, and whether conflict is confined to existing rigid owner assignments. Do not infer an owner from the minimum collision cost.
4. If source segmentation/registration cannot identify the actual structure, mark it uncertain and retain current pin assignments. An independently justified capsule-specific transition would require a separate, source-bound candidate, fixed region invariance, actual continuous tests, and new visual/whole-body comparison.

## Latissimus dorsi / inferior scapular angle

The actual raw-source 84.0625° candidate reduced the additional humeral vertex penetration count (over 0.1 mm) from 152 to 0, but still has 21 scapular residual vertices (all fixed origins, max 2.367 mm), area violations and worse adjacent muscle intrusion. No candidate adopted.

- [Pouliart & Gagey, 2005, PMID 16092134](https://pubmed.ncbi.nlm.nih.gov/16092134/): examination of 100 cadavers reported muscular connection at the scapular inferior angle in 43% and a fibrous/bursal relationship in 57%; the humeral tendon position relative to the head cartilage varied (12.6–31.6 mm). The study concerns specimens, not proof of which variant the app's source mesh depicts.
- The already recorded STL inspection shows no fully fixed humeral insertion and a mismatch of about 15 mm between the marker and the actual source outline. The existing 93,849 fixed-origin vertices should not be reclassified from these statistics.

**Implication:** distinguish the source model's actual scapular connection (if any) from trunk-owned tissue that sweeps over the scapula. Identify the 21 residual source locations in the original neutral geometry, their connected component and adjacency to the inferior angle, their inherited owner, and the pose's signed depth. A scapular variant or sliding interface is a hypothesis, not a confirmed anatomical connection. Keep source intact; do not select a variant simply to improve visual or numerical scores.

Evidence links: [previous source contact and fixed-face diagnostics](v077-20261227-1000-mid86.5625-post87.5-lev48-lat-result.json), [current individual limit](v077-20261227-1000-post90-mid86.875-result.json).

Release gate unchanged: no actual iPhone/iPad, no full mutual continuous or clinical validation, original production branch untouched.