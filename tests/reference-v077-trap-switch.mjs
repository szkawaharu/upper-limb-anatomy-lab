import assert from 'node:assert/strict';
import {readFile,writeFile,unlink} from 'node:fs/promises';
import {chromium,devices} from 'playwright';

const dir='test-results/trap-same-model';
const diagnostic='_site/trap-switch-test.html';
const html=await readFile('_site/index.html','utf8');
const anchor='v76InitDiagnostics();initMuscleHighlight();';
assert.equal(html.split(anchor).length,2);
const probe=`
window.__trapBoundaryProbe=()=>{
 if(!realReady||!v73Enabled()||SOFTWARE||v56Side!=='right'||!v77TrapRef)return null;
 const spec=V60_ALL.find(s=>s.id==='v59TrapUpper'),m=v58Meshes.get(spec.id);
 const pose=m?.common&&v73MuscleState(spec,m,'right');
 if(!pose)return null;
 const angle=settings.elev,legacy=Array.from(MuscleDeformation.deform(pose));
 return {angle,legacy,scale:atlasScale,
   rendered:v77TrapRendered,cacheAngle:v77TrapCache?.angle??null,
   verified:angle<=9?v77TrapRef.geometry(angle).vertices.flat():null};
};
`;
await writeFile(diagnostic,html.replace(anchor,probe+anchor),{flag:'wx'});

function tree(points, indices, depth=0){
 if(!indices.length)return null;
 const axis=depth%3;
 indices.sort((a,b)=>points[3*a+axis]-points[3*b+axis]||a-b);
 const half=indices.length>>1;
 return {i:indices[half],axis,left:tree(points,indices.slice(0,half),depth+1),right:tree(points,indices.slice(half+1),depth+1)};
}
function distances(from,to,scale){
 const t=tree(to,Array.from({length:to.length/3},(_,i)=>i));
 const d=[];
 for(let i=0;i<from.length;i+=3){
  let least=Infinity;
  const visit=n=>{
   if(!n)return;
   const k=3*n.i,dx=from[i]-to[k],dy=from[i+1]-to[k+1],dz=from[i+2]-to[k+2];
   least=Math.min(least,dx*dx+dy*dy+dz*dz);
   const offset=from[i+n.axis]-to[k+n.axis];
   visit(offset<0?n.left:n.right);
   if(offset*offset<least)visit(offset<0?n.right:n.left);
  };
  visit(t);d.push(Math.sqrt(least)/scale);
 }
 d.sort((a,b)=>a-b);
 const q=p=>d[Math.floor(p*(d.length-1))];
 return {count:d.length,medianMm:q(.5),p95Mm:q(.95),p99Mm:q(.99),maxMm:q(1)};
}
let b;
try {
 b=await chromium.launch({args:['--enable-unsafe-swiftshader','--use-angle=swiftshader']});
 const p=await b.newPage(devices['iPhone 13']);
 await p.goto('http://127.0.0.1:8730/trap-switch-test.html',{waitUntil:'domcontentloaded'});
 await p.waitForFunction(()=>typeof window.__trapBoundaryProbe==='function');
 const change=(id,value)=>p.locator('#'+id).evaluate((x,v)=>{
  if(typeof v==='boolean')x.checked=v;else x.value=String(v);
  x.dispatchEvent(new Event('input',{bubbles:true}));
  x.dispatchEvent(new Event('change',{bubbles:true}));
 },value);
 await change('normalTrapEnable',true);
 await p.waitForFunction(()=>window.__labNormalTrapReference().rendered,{},{timeout:90000});
 // The legacy comparison uses the exact CPU deformation implementation,
 // independent of the display by default using the GPU.
 const snapshots=[];
 for(const angle of [0,8,9,10,9]){
  await change('elev',angle);
  await p.waitForFunction(a=>{
   const s=window.__labNormalTrapReference();
   return a<=9?(s.rendered&&s.angle===a):!s.rendered&&s.angle===null;
  },angle,{timeout:20000});
  const sample=await p.evaluate(()=>window.__trapBoundaryProbe());
  assert.equal(sample?.angle,angle);
  assert.equal(sample.scale,.00555);
  assert.ok(sample.legacy.length>0&&sample.legacy.length%3===0&&sample.legacy.every(Number.isFinite));
  if(angle<=9)assert.ok(sample.verified.length===23187*3&&sample.verified.every(Number.isFinite));
  snapshots.push(sample);
 }
 const [z,e,n,t,back]=snapshots;
 assert.deepEqual(back.verified,n.verified);
 assert.deepEqual(back.legacy,n.legacy);
 const measure=(label,a,bb)=>({label,forward:distances(a,bb,n.scale),reverse:distances(bb,a,n.scale)});
 const report={schema:'v077/trap-switch-nearest-vertex/1',diagnosticOnly:true,
   methodology:'bidirectional nearest surface-vertex distances in model mm; not continuous surface distance, collision certification or actual device result',
   comparisons:[
    measure('neutral: verified vs legacy',z.verified,z.legacy),
    measure('9°: verified vs legacy, exact same angle',n.verified,n.legacy),
    measure('verified motion: 8° to 9°',e.verified,n.verified),
    measure('legacy motion: 9° to 10°',n.legacy,t.legacy),
    measure('mixed display: verified 9° to legacy 10°',n.verified,t.legacy),
   ]};
 await writeFile(dir+'/boundary-report.json',JSON.stringify(report,null,2)+'\n');
 console.log('V077_TRAP_SWITCH_DIAGNOSTIC',JSON.stringify(report));
} finally {
 await b?.close();
 await unlink(diagnostic);
}
