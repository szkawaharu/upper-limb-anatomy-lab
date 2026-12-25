/* UI mathematical regression only; actual model, native rendering and
 * physical phone acceptance remain independent. */
const assert=require('node:assert/strict');
const fs=require('node:fs'),crypto=require('node:crypto');
const root=process.argv[2]||'.',path=require('node:path');
const read=f=>fs.readFileSync(path.resolve(root,f));
const h=b=>crypto.createHash('sha256').update(b).digest('hex');
assert.equal(h(read('joint-drag-v071.js')),'0c22e57b3d99185c0952cea625472267d32c8504aa0b96ebb9481cb3ff4501ef','Legacy pinned fixture must remain byte-identical');
assert.match(read('index.html').toString(),/joint-drag-v07(?:2\.js\?v=0722|3\.js\?v=0730)/);
require(path.resolve(root,'joint-drag-v072.js'));
const engine=globalThis.JointDragEngineV071;
assert.equal(engine.version,'0.72.2-deadzone-continuity-trial');
const ranges={elev:[0,180],plane:[0,90],elbow:[0,150]},point=p=>p;
const proj=yaw=>p=>{const a=p.elev*Math.PI/180,b=p.plane*Math.PI/180;return[150*Math.sin(a)*Math.cos(b-yaw),150*Math.cos(a)]};
for(const yaw of [0,Math.PI/4])for(const sign of [-1,1]){
 const anchor={elev:sign<0?0:180,plane:60,elbow:41,axial:12,pronation:27};
 const project=proj(yaw),opts={anchor,field:'elev',side:'right',point,project,ranges,strokePixels:240};
 function run(steps){
  let cur={...anchor},lock=null,path=[];
  for(const y of steps){
   if(!lock)lock=engine.lockDirection({...opts,dx:0,dy:y});
   if(!lock)continue;
   cur=engine.solve({lock,current:cur,dx:0,dy:y,point,project,ranges});path.push(cur.elev);
   for(const k of ['elbow','axial','pronation'])assert.equal(cur[k],anchor[k]);
  }
  assert.ok(lock);return {cur,lock,path};
 }
 const slow=run(Array.from({length:8},(_,i)=>sign*(i+1)*30)),fast=run([sign*240]);
 assert.equal(slow.cur.elev,sign<0?180:0);
 assert.deepEqual(slow.cur,fast.cur);
 assert.ok(slow.path.every((v,i,a)=>!i||(sign<0?v>=a[i-1]:v<=a[i-1])));
 const back=engine.solve({lock:slow.lock,current:slow.cur,dx:0,dy:0,point,project,ranges});
 assert.deepEqual(back,anchor,'return to deadzone must exactly recover starting pose');
}
console.log('8 full stroke comparisons and deadzone/unchanged joint checks pass');
