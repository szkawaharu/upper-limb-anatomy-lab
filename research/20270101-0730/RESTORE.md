# 2027-01-01 07:30 JST LAT research checkpoint
This is research only. Main/public v0.76 unchanged. Both fixed and sliding hypotheses remain separate; no new anatomical owner/attachment. Actual measured 135° exists for joined 7+8 **sliding only**, with exact material, monotone, cut-triangle and new-source-separated contact checks. It fails full bone-point checks, and group0+9 plus 1..6, other 16 muscles, actual full-body display, continuous nonlinear motion and physical devices still need validation. Numerical continuation fractions are optimizer scaffolding, not measured angular coverage or accepted body meshes.

## Inputs and exact restoration
Use the previous 0700 RESTORE.md for the immutable raw original source/pin pack, full atlas156 SHA comparison, exact measured stock rig, native signed-depth C++ library, strict Float64 triangle broad phase and original exact classifier. Sparse checkout also needs research/20270101-0730, research/20270101-0700 and previous source/tool paths. Restore the five source/pin arrays with the previous script (no full unrelated runtime arrays required).
```
python research/20270101-0700/restore-lat-pin-pack0700.py
# restore the exact source-linked guides (raw bytes matter):
mkdir -p ../grid0700
gzip -dc research/20270101-0700/lat135-joined78-reference0700.json.gz > ../grid0700/lat135-joined78-reference0700.json
gzip -dc research/20270101-0700/g7-original-forward-guard-witness0700.json.gz > ../grid0700/g7-original-forward-guard-witness0700.json
gzip -dc research/20270101-0700/g8-forward-guard-witness0700.json.gz > ../grid0700/g8-forward-guard-witness0700.json
gzip -dc research/20270101-0730/joined-slide-forward-guard0730.json.gz > ../grid0700/joined-slide-forward-guard0730.json
```
Dense joined source guide raw SHA c257e824e15388a172029f816016d61e2c2f5a2e0e8677db0a6603cf41e769ca, 9 records/8 nonempty bones, 5732 source samples in .75 mm bins, based only on previously rejected measured135 joined sliding diagnostic. Source reserve retained; no failed coordinate used as a solver seed. T11 zero selected, skip empty row.

Actual joined sliding exact 135 field:
```
T=joined78-135-checkpoint-slide-h6-p110-r0.5-m0.01
python research/20270101-0730/compact-lat135-field0730.py restore "$T"
cp research/20270101-0730/"$T".json research/20270101-0730/"$T"-exact-{material,monotone}.json ../grid0700/
QA_PARTITION_WORKERS=5 python research/20270101-0730/lat135-partition0730.py 7 "../grid0700/$T.npz"
python research/20270101-0730/lat135-evaluate0730.py 7 "../grid0700/$T.npz"
python research/20270101-0730/lat135-self-audit0730.py "../grid0700/$T.npz" 7
```
Exact full NPZ SHA 8b5314c024474e62a5a7cf1811d676fed34a2481338b860cc33374e0cf5bcc2c; 566690 exact children from 88118 original parents, owner238 preserved, zero edge/area violations, 1642 source-existing exact child contacts and **0** new separated contacts/uncertain (earlier separate-chart sliding had2023 newly separated parents). Full82 bone matched forward+reciprocal 5213755 samples, 88979 adverse (58125 forward, 30854 reciprocal), max4.044mm, zero uncertain: REJECT. 98 actual stock source-linked humeral-gap witness median6.459mm vs isolated component unsigned median .295mm, NOT actual rendered coverage or whole-body success. All evidence in 0730 receipts. Source-group1..6 audit: all31 unpinned original vertices/38 parents lie within group0 chart; exact occupancy and boundary masks unchanged. Source group5 has two coincident opposite faces (zero signed volume), preserve source topology rather than claim positive volume. Once **actual** group0 endpoint is independently material and monotone certified, derive expanded group0..6 using `lat135-g0-include-islands0730.py original.npz derived.npz`, recertify exact material/monotone and partition/evaluate all source. SourceGroups [0..6] and [7,8] cover all original LAT; still need exact cross, all82 bones, same 17 visible muscles, actual WebKit/Chromium, full continuous motion and real devices.

## Resume accepted artificial stages, not failed actual shapes
Standard recovery:
```
python research/20270101-0730/lat135-scaffold-recovery0730.py restore TAG
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OPT_MARGIN=.01 QA_RESUME=1 QA_TIME_CAP=900
```
- `component135-checkpoint-g0-fixed-h6-p111-r0.5-m0.01`: unchanged original solver, group0 common for both. `python research/20270101-0700/lat135-component-checkpoint0700.py fixed 6 111 1400 .01 .5 0`.
- `component135-refcut0730-g0-fixed-h6-p111-r0.5-m0.01`: separately screened reference, exact accepted artificial checkpoint. `python research/20270101-0730/lat135-component-refcut0730.py fixed 6 111 1400 .01 .5 0`. Use QA_RESUME, NOT QA_REF_SEED (old original checkpoint may have advanced). Reference cut is a dense numerical sufficient-mapping screen, not actual feasibility proof.
- `boneguard135-reweight100-g7-fixed-h6-p110-r0.5-m0.01`: `QA_BONE_GROUP=7 python research/20270101-0700/lat135-boneguard-reweight100-0700.py fixed 6 110 1400 .006 .5 7`. Original group7 sliding separate scaffold and weight40 alternative also retained, never use a failed target.
- `joined78-135-checkpoint-fixed-h6-p110-r0.5-m0.01`: `python research/20270101-0700/lat135-joined78-checkpoint0700.py fixed 6 110 1400 .01 .5 7`. Only a numerical continuation fraction below1; no new actual fixed candidate.
- Dense joined sliding fresh solver `lat135-joined-slide-densebone0730.py slide 6 110 1000 .1 .5 7`. Guide SHA is verified on resume. Fresh starts neutral, not from rejected joined135 endpoint. Preserve both 20/40 mm original separate sliding patch gates and full selected source-forward guards.
- Fixed coupled alternative `lat135-coupled-fixed0730.py`: exact rational source separator ledger has all1653 fixed and2023 sliding old source-separated parent contacts, no missing separator. Original global and half-humeral transported axes LP infeasible; local source-nearest-bone orientation LP feasible for fixed, no material/bone claim. Coupled optimizer starts from neutral, maintains separate charts, true owners, original material/mono, selected bone guides and all1653 source-derived cut-vertex separating proxy constraints. To resume, restore prior original exact group7+8 fixed H6 fields/parts from R0700 (only immutable source partition arrays consumed), then `python research/20270101-0730/lat135-coupled-scaffold-recovery0730.py restore`; `QA_RESUME=1 QA_TIME_CAP=900 QA_COUPLED_ITERS=1000 python research/20270101-0730/lat135-coupled-fixed0730.py`. Restore checks exact file, field hashes, source and ledger, all proxy gates. At actual endpoint independently exact material/monotone and cut topology/contact/full bone tests; no new owner, no accepted cross proxy as exact collision proof.

Always preserve both user-selected variants, no public deployment. Never treat artificial solver fraction as angle progression, numerical certificates as actual screen, emulated WebKit as physical iPhone/iPad, or source proximity as anatomical proof.

Closing additions: fixed coupled accepted .875 and joined slide dense guide accepted .6 are saved exact artificial scaffolds; group7 fixed .961, group0 original .912109375, refcut .9140625 and original group7 slide .99 stay available. No angles inferred from fractions. Reweighted separate group7 actual slide endpoint is a rejected diagnostic: `T=boneguard135-slideweight40-0730-g7-slide-h6-p110-r0.5-m0.01` restore compact and q/material/mono/partition as above; 483868 faces shape/self0 but original vertex worst depth4.716mm and exact new cross2178 parents with previous g8 guard. Partial dense g7 audit 25 bones through R3; if needed restore g7-slideweight40-full-bone-partial0730.json as ../grid0700/g7-slideweight40-full-bone0730/partial0730.json and rerun single-bone-audit script, identity verifies. No new production code, npm test 45 PASS. Mac offline, save notes when next reachable.
