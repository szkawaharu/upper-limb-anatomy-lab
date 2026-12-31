# 08:00 JST high-elevation LAT research handoff
Public main v0.76 unchanged. No new actual 135° complete LAT or device qualification. Both user-approved fixed and sliding models remain separate. Numerical optimizer fractions are **artificial stages, not angles or accepted actual poses**. Research code only, no new production deployment.

## Restore inputs
Use 0700/0730 RESTORE.md for original exact source/pins, immutable 156 Atlas files and measured stock rig, native-depth shared library, strict Float64 triangle contact program. On fresh cloud, sparse checkout 0800 plus prior source/solver folders. Use:
```
python research/20270101-0700/restore-lat-pin-pack0700.py
mkdir -p ../grid0700
gzip -dc research/20270101-0700/lat135-joined78-reference0700.json.gz > ../grid0700/lat135-joined78-reference0700.json
gzip -dc research/20270101-0700/g7-original-forward-guard-witness0700.json.gz > ../grid0700/g7-original-forward-guard-witness0700.json
gzip -dc research/20270101-0700/g8-forward-guard-witness0700.json.gz > ../grid0700/g8-forward-guard-witness0700.json
gzip -dc research/20270101-0730/joined-slide-forward-guard0730.json.gz > ../grid0700/joined-slide-forward-guard0730.json
python research/20270101-0800/reciprocal-guide-recovery0800.py restore
```
Guide raw SHA bd46cf06a782bec0947ae26a07c9ea4221d676914751235c291b3a88867e7adb; 6572 original-source related reciprocal witnesses, local halfspace proxy actual limit original signed reserve +.085. LP feasible with same true owner equation, NOT material/contact feasibility. Forward guide 5732. Selected reciprocal proxy does not replace actual full signed depth.

Freeze exact H6 accepted seeds for H3 reconstruction:
- Restore R0730 `component135-refcut0730-g0-fixed-h6-p111-r0.5-m0.01` (artificial .9140625); copy its exact scaffold NPZ+JSON under ../grid0700/g0-refcut-seed0800.npz/.json. H3 common chart covers original groups0..6, including 31 source vertices/38 minor original faces, no source point reassignment.
- Restore R0730 `lat135-coupled-fixed0730` exact .875 with the custom coupled recovery script, copy exact scaffold NPZ+JSON to ../grid0700/coupled-h6-seed0800.npz/.json.
- Restore R0800 standard `joined78-135-densebone0730-slide-h6-p110-r0.5-m0.01` .64 via `lat135-scaffold-recovery0800.py restore TAG`; copy exact scaffold NPZ+JSON to ../grid0700/joined-dense-h6-seed0800.npz/.json.
- Restore R0800 active `h3-forward-seed0800` .72, copy resulting -scaffold.npz/.json to ../grid0700/h3-forward-seed0800.npz/.json. This is the frozen forward-only accepted artificial activation source for the new reciprocal proxy. Actual135 guide limit unchanged; interpolation of proxy activation is artificial only.

## H3 source preparation and exact QA (no expensive Python full partition required)
The new exact GMP C++ partition independently conserves exact oriented area and original boundary schedule on EVERY parent; global child edge incidence2. Independent exact Python verification of 200 parents/1466 children, identity & nontrivial affine mapper fixture 1669 independent samples each bit exact. Full common group0..6 source partition 139860 original parents→1581432 children, 790724 vertices, all edges incidence2. Do not use partial Python worker output; old process explicitly interrupted and replaced.
```
R=research/20270101-0800
g++ -O3 -std=c++17 "$R/exact-source-cut0800.cpp" -lgmpxx -lgmp -o ../grid0700/exact-source-cut0800
g++ -O3 -std=c++17 -fno-fast-math "$R/exact-source-map0800.cpp" -lgmpxx -lgmp -o ../grid0700/exact-source-map0800
g++ -O3 -std=c++17 -fno-fast-math "$R/retained-tetra-injectivity-mask0800.cpp" -lgmpxx -lgmp -o ../grid0700/retained-tetra-injectivity-mask0800
python "$R/prepare-h3-source-lattice0800.py" lat135-g0-nested-active0800
python "$R/prepare-explicit-source-pack0800.py" ../grid0700/lat135-g0-h3-source-lattice0800.npz
D=../grid0700/component-source-g0-1-2-3-4-5-6-h3.0-5f8500109f96
mkdir -p ../grid0700/g0-h3-cpp-part0800
../grid0700/exact-source-cut0800 "$D/original/sourceFloat32.bin" "$D/original/faces.bin" 69938 139860 -27 -153 -3 3 69 139 33 ../grid0700/g0-h3-cpp-part0800/cut >../grid0700/g0-h3-cpp-part0800/cut.log
python "$R/assemble-cpp-source-partition0800.py" "$D" ../grid0700/g0-h3-cpp-part0800/cut ../grid0700/g0-h3-cpp-part0800/cut.log
```
Check partition proof hashes with g0-h3-source-partition-proof0800.json. The exact C++ map verifies every child vertex assigned source tetra (4,744,296 checks). Preserve original true pin Float32 targets and all coincident source seams. H3 uses material/local direction optimization only; **no ambient convex-box proof**. Exact independent injectivity across ALL retained material tetra pairs combines convex covered rectangular cell subsets proved local monotone with outward interval and exact dyadic tetra SAT, exact shared-simplex intersection fallback. If some cells fail sufficient local monotone, mark only certified cells; all other mapped AABB pairs use exact pair proof. This does not relax material/global injectivity QA. Mask program fixture all exact no-monotone proof pass/reject tests.
On any actual endpoint (requires exact true owners, full unchanged material gate):
```
T=lat135-g0-nested-active0800 # or priority/mask actual filename
python research/20261231-1000/exact-grid-occupied1000.py "../grid0700/$T.npz"
python "$R/exact-local-monotone0800.py" "../grid0700/$T.npz"
python "$R/retained-tetra-driver-mask0800.py" "../grid0700/$T.npz"
python "$R/map-source-proof0800.py" "../grid0700/$T.npz" ../grid0700/g0-h3-cpp-part0800/cut
python research/20270101-0730/lat135-self-audit0730.py "../grid0700/$T.npz" 0
```
Never accept an actual candidate with any material/global/local-encoded shape/contact failure. Mask certificate can prove global retained-domain injectivity even if a sufficient local-monotonicity test fails; only if every such uncovered tetra pair is independently exact allowed. Separate actual rounded contact, existing source contacts/mixed bodies/82 bones/full nonlinear motion/actual iPhone/iPad still mandatory.
On artificial .989 scaffold only, exact retained domain 100812 tetra, 4133733 AABB pairs: 3933018 convex local proofs, 53195 strict interval separated,147520 exact allowed; 0 new/uncertain. Exact full cut & mapped geometry 1581432 child faces, 601 original owner targets, all source seam coordinates, zero edge/area/degenerate. Exact encoded self 99218 broad candidates, 88945 source-existing child contacts, **0 newly separated parents/children or uncertain**. No actual pose. Artificial proof field recreated by using earlier exact .989 accepted scaffold (commit fabac3d5287aa9791e79fbb24733b7a83e8a331e, if latest moved) and `lat135-g0-active-scaffold-to-field0800.py lat135-g0-nested-active0800 lat135-g0-h3-artificial-proof0800`. All corresponding receipts saved, no need persist enormous binary source payload.

## Continue optimization
```
python research/20270101-0800/active-scaffold-recovery0800.py restore TAG
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 QA_TIME_CAP=900 QA_ITERS=1200
```
- Common H3 group0 active: `QA_NESTED_RESUME=1 QA_STEP=.01 python "$R/lat135-g0-nested-active0800.py"`. Use newest accepted .995... checkpoint; alternative priority/mask: copy accepted exact -scaffold NPZ+JSON to that script tag, independently revalidate, run QA_NESTED_RESUME=1. Priority weights actual-threshold proximity more strongly with same material limits. Mask actual numerical material-only proposal requires exact retained-domain mask proof, not adoption on material alone. Corrected duplicate capped endpoint retry: failed increment now halves actual attempted increment `min(step,nxt-t)/2`. Large tangent LP timed out; small local restricted LP infeasible, not material impossibility. No failed geometry saved as seed.
- Fixed H3 coupled: `QA_H3_COUPLED_RESUME=1 python "$R/lat135-h3-coupled-fixed0800.py"` uses frozen .875 H6 and selected 1653 source-separated original parent pairs; exact new H3 source polygon vertices (823/770 unique parents,22070/26320 pair vertices), source area preserved. Latest .925 passing artificial; .95 failed one material element, no actual fixed contact/shape pass. New exact stage still requires pair injectivity and full actual cross QA.
- Joined sliding H3 forward: `QA_NESTED_RESUME=1 QA_STEP=.02 python "$R/lat135-h3-joined-slide0800.py"` uses immutable H6 .64 seed. Latest accepted .72 artificial. Selected source-forward guards 5732; exact original 20/40 patch reserve gates. 
- Joined H3 bidirectional activation: `QA_NESTED_RESUME=1 QA_STEP=.02 python "$R/lat135-h3-joined-bidirectional0800.py"`. Frozen accepted forward H3 .72, independent all existing material/slide/forward guards retained, artificial added reciprocal proxy starts from observed accepted-stage projection and monotonically activates to unchanged actual limit. Source actual rejected shape used only to choose original source samples and directions. Full reciprocal check required; H6 fresh .025 separate alternative is low priority. 
- Actual full LAT diagnostic only if actual group0..6 and actual joined78 slide fields are independently shape certified: `prepare-full-lat135-diagnostic0800.py GROUP0_PART JOINED78_PART OUTPUT` verifies all original vertex/parent IDs and distinct charts; actual same-body visual separately. Earlier actual joined slide still failed 88979 bone points and never release. User-selected fixed/sliding both remain, no extra source attachments, no clinical claims. No new production code.

Closing actual common group0..6 proof: lat135-g0-nested-mask0800 actual measured135, exact material100812 retained tetra, exact global retained-domain pair proof4133205 mapped AABB pairs all pass (one non-local-certified cell handled exactly), original 601 pins and source seams exact, 1581432 mapped faces edge/area/degenerate0. Actual encoded self/cross, bones, full-body display pending. Restore active-scaffold-recovery0800.py restore lat135-g0-nested-mask0800 and frozen H6 seed, then lat135-g0-active-scaffold-to-field0800.py lat135-g0-nested-mask0800 lat135-g0-nested-mask0800 checks exact file SHA 501d287a5fb2f2aa6bb7fb47e2385566052ed7beb626df5405eeed35c84febf9 against saved actual retained certificate. Rebuild C++ source partition/map if needed (actual mapper permits same-field exact retained-domain pass when sufficient local derivative is not all passed), actual self and exact cross FIRST. No actual release. Fixed H3 .925, dense slide and reciprocal H3 .72 artificial. Public main remains v0.76.
