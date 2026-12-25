/* Mathematical regression of versioned viewport stroke engine; no device claim. */
const assert=require('node:assert/strict'),path=require('node:path');const fs=require('node:fs'),vm=require('node:vm'),crypto=require('node:crypto'),root=process.argv[2]||'.';const read=f=>fs.readFileSync(path.resolve(root,f));assert.equal(crypto.createHash('sha256').update(read('joint-drag-v071.js')).digest('hex'),'0c22e57b3d99185c0952cea625472267d32c8504aa0b96ebb9481cb3ff4501ef');assert.equal(crypto.createHash('sha256').update(read('joint-drag-v072.js')).digest('hex'),'3e9188c83aebf23f88df90400c6391e4cb90eb8064a2d2234a9b057d8590ad15');const index=read('index.html').toString();assert.match(index,/joint-drag-v073\.js\?v=0730/);require(path.resolve(root,'joint-drag-v073.js'));const e=globalThis.JointDragEngineV071;assert.equal(e.version,'0.73.0-viewport-stroke');
const ranges={elev:[0,180],plane:[0,90],elbow:[0,150]},point=p=>p;const proj=yaw=>p=>{const a=p.elev*Math.PI/180,b=p.plane*Math.PI/180;return[150*Math.sin(a)*Math.cos(b-yaw),150*Math.cos(a)]};
let tests=0;
for(const yaw of [0,Math.PI/4])for(const sign of [-1,1])for(const pixels of [80,100,120,240]){
 const anchor={elev:sign<0?0:180,plane:60,elbow:41,axial:12,pronation:27};const project=proj(yaw),opts={anchor,field:'elev',side:'right',point,project,ranges,strokePixels:pixels,minStrokePixels:Math.min(120,pixels)};
 function run(steps){let cur={...anchor},lock=null,trace=[];for(const y of steps){if(!lock)lock=e.lockDirection({...opts,dx:0,dy:y});if(!lock)continue;cur=e.solve({lock,current:cur,dx:0,dy:y,point,project,ranges});trace.push(cur.elev);for(const k of ['elbow','axial','pronation'])assert.equal(cur[k],anchor[k])}return {cur,lock,trace}}
 const a=run(Array.from({length:8},(_,i)=>sign*(i+1)*pixels/8)),b=run([sign*pixels]);assert.equal(a.cur.elev,sign<0?180:0);assert.deepEqual(a.cur,b.cur);assert.ok(a.trace.every((v,i,q)=>!i||(sign<0?v>=q[i-1]:v<=q[i-1])));assert.deepEqual(e.solve({lock:a.lock,current:a.cur,dx:0,dy:0,point,project,ranges}),anchor);tests++;
}
console.log(tests,'slow/fast full stroke + deadzone and unchanged other joints pass');

const start=index.indexOf('function v73ViewportStroke('),end=index.indexOf('function v622Drag(',start);assert.ok(start>=0&&end>start);
const ctx={canvas:{clientWidth:390,clientHeight:844,getBoundingClientRect:()=>({left:0,right:390,top:0,bottom:844})},innerWidth:390,innerHeight:844,Math};vm.createContext(ctx);vm.runInContext(index.slice(start,end),ctx);
const normal=ctx.v73ViewportStroke({origin:[195,420]},0,-20),edge=ctx.v73ViewportStroke({origin:[195,105]},0,-20),bottom=ctx.v73ViewportStroke({origin:[195,730]},0,20);
assert.equal(normal.stroke,.65*390);assert.equal(edge.stroke,93);assert.equal(bottom.stroke,102);assert.equal(edge.min,93);assert.equal(bottom.min,102);
console.log('viewport stroke matches actual visible canvas travel');
