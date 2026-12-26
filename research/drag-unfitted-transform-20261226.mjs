// Research only: candidate-point calculation already uses fit:false. This exact
// prototype omits unused diagnostics; NEVER use it for the fitted render path.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
const shas={
  "engine/math.js": "8dd86481f0da3e7c233de12fc0a29ea3a8c26c17",
  "anatomy/shoulder-rig-data.js": "3fd87d6ce4ae3664271064000bf494a70713b358",
  "engine/joint-frames.js": "2641b737042170eae47bd81301ea0ebb81576b35",
  "engine/pose-field.js": "83de143b7b106ab1c42375cc07f7258b63bdb48d",
  "anatomy/shoulder-pose-field-v076.js": "22f9b050a06b9810facad83f26fab588290859dd",
  "anatomy/thorax-contact-data-v076.js": "214b49adf7c07c9c8027d9cdc513b9a06b6c62c8",
  "engine/convex-contact.js": "ef5ce65eec916131278d6f3bbdbb60442b52fbd8",
  "engine/shoulder-kinematics.js": "3e00b42971e6b44aaff9252bc503496cfc53ada9",
  "tests/fixtures/shoulder-v076-atlas.json": "892f304523d44b590e8a321cdb732955a0de4605"
};
const paths=Object.keys(shas),read=p=>{const b=readFileSync(p),sha=createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');assert.equal(sha,shas[p],p+' changed');return b.toString('utf8')};
const source=paths.filter(p=>p.endsWith('.js')).map(read).join('\n');new Function(source)();
const M=globalThis.AnatomyMath,F=globalThis.JointFrames,K=globalThis.ShoulderKinematics,D=globalThis.ShoulderRigData;
const scale=.00555,map=p=>[-(p[0]+14)*scale,1.7+(p[2]-1341)*scale,(p[1]+72)*scale+.08],L=Object.fromEntries(Object.entries(D.landmarks).map(([k,p])=>[k,map(p)]));
const fixture=JSON.parse(read('tests/fixtures/shoulder-v076-atlas.json')),original=JSON.stringify(fixture),gaps=fixture.points.map(p=>K.clearance(p,fixture.surface)/scale).sort((a,b)=>a-b),mid=gaps[Math.floor(gaps.length/2)],dev=gaps.map(x=>Math.abs(x-mid)).sort((a,b)=>a-b),contact={...fixture,uncertaintyMm:1.4826*dev[Math.floor(dev.length/2)]};
function fast(rig,{elev=0,plane=0,axial=0,sync=true}={}){
 if(![elev,plane,axial].every(Number.isFinite))throw Error('Non-finite joint input');const {add,sub,norm,qrot,qmul,qaxis}=M,rad=x=>x*Math.PI/180;
 const a=sync?K.prior(elev,plane):[0,0,0,0,0,0],p=rig.forward(a),L=rig.landmarks,shaft=norm(sub(L.EL,L.GH)),axis=qrot(rig.thoraxFrame,[-Math.cos(rad(plane)),0,Math.sin(rad(plane))]),qH=qmul(qaxis(axis,rad(elev)),qmul(rig.neutralH,qaxis(shaft,rad(axial)))),qGH=qmul(F.conjugate(p.qS),qH);
 const clavicle={q:p.qC,p:L.SC,rest:L.SC},scapula=F.attach(clavicle,L.AC,qmul(F.conjugate(p.qC),p.qS)),humerus=F.attach(scapula,L.GH,qGH);
 if(![...p.AC,...p.GH,...qH,...p.qS].every(Number.isFinite))throw Error('Non-finite shoulder pose');
 return {qH:humerus.q,GH:p.GH};
}
const eq=(a,b)=>{assert.equal(a.length,b.length);for(let i=0;i<a.length;i++)assert(Object.is(a[i],b[i]),'non-exact coordinate '+i)};
const baseRig=new K.ShoulderModel({landmarks:L,scale,contact}),fastRig=new K.ShoulderModel({landmarks:L,scale,contact});
const values=[];for(const elev of Array.from({length:181},(_,i)=>i))for(const plane of [0,3,15,30,45,60,75,90])for(const axial of [-90,-25,0,37,90])for(const sync of [true,false])values.push({elev,plane,axial,sync,fit:false,backend:(elev%2?'reference':'auto')});
for(const elev of [0.03125,5.5,23.25,45.125,89.96875,120.25,179.96875])for(const plane of [0.125,19.25,41.75,78.9])for(const axial of [-137.25,0,82.125])for(const sync of [true,false])values.push({elev,plane,axial,sync,fit:false,backend:'auto'});
let t=performance.now();const ref=values.map(q=>{const p=baseRig.pose(q);return[...p.qH,...p.GH]});const baseMs=performance.now()-t;t=performance.now();for(let i=0;i<values.length;i++){const p=fast(fastRig,values[i]);eq([...p.qH,...p.GH],ref[i])}const fastMs=performance.now()-t;
assert.equal(values.length,14648);assert.equal(fastRig.cache.size,0);assert.equal(fastRig.girdleCache.size,0);
let fitChecks=0;for(const elev of [0,15,45,90,135,180])for(const plane of [0,45,90]){const q={elev,plane,axial:12,sync:true,fit:true};assert.deepEqual(baseRig.pose(q),fastRig.pose(q));fitChecks++}
assert.equal(fitChecks,18);assert.equal(JSON.stringify(fixture),original);assert.throws(()=>fast(fastRig,{elev:NaN}),/Non-finite/);
console.log(JSON.stringify({scope:'Unfitted candidate only, exact seven scalar comparisons; not actual render',cases:values.length,coordinateScalars:values.length*7,fitChecks,baselinePureMs:baseMs,fastPureMs:fastMs,samples:fixture.points.length,fieldReason:baseRig.fieldReason},null,2));
// Repeated candidate sequence: independent small cache vs full diagnostic cache.
// Do not share with fitted rig state. A future actual app comparison must
// verify exact coordinates/angles and keep cache bounds and source rig identity.
const aRig=new K.ShoulderModel({landmarks:L,scale,contact}),bRig=new K.ShoulderModel({landmarks:L,scale,contact});
const repeated=[];for(let g=0;g<12;g++){for(const e of [12,168])for(let p=0;p<=90;p++)repeated.push({elev:e,plane:p,axial:12,sync:true,fit:false});for(let i=0;i<=90;i++)repeated.push({elev:2*i,plane:(g%3)*30,axial:12,sync:true,fit:false})}
t=performance.now();const expected=repeated.map(q=>{const p=aRig.pose(q);return [...p.qH,...p.GH]});const repeatedBaselineMs=performance.now()-t;const tests=[];
for(const limit of [0,256,512,1024]){const map=new Map();let hits=0,misses=0,maxSize=0;t=performance.now();for(let i=0;i<repeated.length;i++){const q=repeated[i],key=JSON.stringify([q.elev,q.plane,q.axial,q.sync]);let p;if(limit&&map.has(key)){hits++;p=map.get(key)}else{misses++;p=fast(bRig,q);if(limit){if(map.size>=limit)map.delete(map.keys().next().value);map.set(key,p);maxSize=Math.max(maxSize,map.size)}}eq([...p.qH,...p.GH],expected[i])}tests.push({limit,ms:performance.now()-t,hits,misses,maxSize})}
assert.equal(bRig.cache.size,0);assert.equal(bRig.girdleCache.size,0);assert.equal(repeated.length,3276);assert.equal(tests[2].hits,2827);
console.log(JSON.stringify({scope:'Repeated diagnostic candidate sequence, timing for this fixture only',cases:repeated.length,repeatedBaselineMs,tests},null,2));
