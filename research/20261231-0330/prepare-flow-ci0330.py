from pathlib import Path
import subprocess
D=Path('work0330');R=D/'repo';O=D/'stage/research/20261231-0330';s=(R/'research/20261231-0230/trap-compare-hook0230.js').read_text()
s=s.replace("qaTUploads=[],qaTDraws=[]","qaTUploads=[],qaTDraws=[],qaFMeshes=new Map()")
s=s.replace("qaTUploads.push({angle:row.angle","qaTUploads.push({mode:'candidate',angle:row.angle")
s=s.replace(" return qaTUploads;",""" const fm=await(await fetch('/payload/flow-manifest0330.json')).json();if(fm.facesSHA!==m.facesSHA)throw Error('flow topology mismatch');
 for(const row of fm.rows){
  const vb=await(await fetch('/payload/'+row.file)).arrayBuffer();if(await sha1730(vb)!==row.positionSHA)throw Error('flow vertex SHA');
  const p=new Float32Array(vb);if(p.length!==fm.vertices*3)throw Error('flow shape length');const v=Array.from({length:p.length/3},(_,i)=>[p[i*3],p[i*3+1],p[i*3+2]]),f=Array.from(faces),mm=mesh(v,f),n=new Float32Array(mm.normals.flat()),sent=[],old=gl.bufferData;
  gl.bufferData=function(target,data,...args){if(ArrayBuffer.isView(data))sent.push(new Uint8Array(data.buffer,data.byteOffset,data.byteLength).slice());return old.call(this,target,data,...args)};
  let g;try{g=gpu(mm)}finally{gl.bufferData=old}
  if(sent.length!==3||await sha1730(sent[0])!==row.positionSHA||await sha1730(sent[1])!==await sha1730(n))throw Error('flow upload identity');
  const idx=g.indexType===gl.UNSIGNED_INT?new Uint32Array(sent[2].buffer):new Uint16Array(sent[2].buffer);if(idx.length!==faces.length||idx.some((x,i)=>x!==faces[i]))throw Error('flow index transfer identity');
  qaFMeshes.set(row.mode+':'+row.angle,g);qaTUploads.push({mode:row.mode,angle:row.angle,positionSHA:await sha1730(sent[0]),normalSHA:await sha1730(sent[1]),indexSHA:await sha1730(fb),indexExact:true,vertices:p.length/3,faces:faces.length/3,indexType:g.indexType});
 }
 return qaTUploads;""")
s=s.replace("!qaTMeshes.has(a)","!(qaTMeshes.has(a)||qaFMeshes.has('dynamic:'+a))")
s=s.replace("""if(qaTMode==='candidate'&&spec.id==='v59TrapUpper'&&qaTGuard()){
  const a=v56ReadPose().elev,g=qaTMeshes.get(a);""","""if(qaTMode!=='stock'&&spec.id==='v59TrapUpper'&&qaTGuard()){
  const a=v56ReadPose().elev,g=qaTMode==='candidate'?qaTMeshes.get(a):qaFMeshes.get(qaTMode+':'+a);if(!g)return qaTOriDraw(spec,m);""")
assert 'qaFMeshes.get(qaTMode' in s;(O/'flow-hook0330.js').write_text(s)
s=(R/'research/20261231-0230/trap-compare0230.mjs').read_text().replace('v077-trap-compare-0230','v077-flow-0330').replace("research/20261231-0230/trap-compare-hook0230.js","research/20261231-0330/flow-hook0330.js").replace("original stock and recovered exact historical upper trapezius only at 30 and 60 degrees","stock, exact historical and volume-preserving alternative upper trapezius at 30,60,90 measured poses, research only")
s=s.replace("""const cases=[];for(const a of [30,60])for(const y of [315,270])for(const mode of ['stock','candidate'])cases.push({a,y,mode});
 cases.push({a:30,y:315,mode:'candidate'},{a:30,y:315,mode:'stock'},{a:45,y:315,mode:'candidate'},{a:45,y:315,mode:'stock'});""","""const cases=[];for(const a of [30,60])for(const y of [315,270])for(const mode of (y===315?['stock','candidate','slab','dynamic']:['stock','slab','dynamic']))cases.push({a,y,mode});for(const mode of ['stock','dynamic'])cases.push({a:90,y:315,mode});cases.push({a:30,y:315,mode:'slab'},{a:30,y:315,mode:'dynamic'},{a:45,y:315,mode:'dynamic'},{a:45,y:315,mode:'stock'});""")
s=s.replace("const applicable=[30,60].includes(a);assert.equal(r.guard,applicable);if(mode==='candidate'&&applicable)assert(r.draws.length&&r.draws.every(x=>x.angle===a&&x.kind==='v59TrapUpper'));else assert(!r.draws.length);","const applicable=[30,60,90].includes(a);assert.equal(r.guard,applicable);if(mode!=='stock'&&applicable)assert(r.draws.length&&r.draws.every(x=>x.angle===a&&x.kind==='v59TrapUpper'));else assert(!r.draws.length);")
s=s.replace("assert.equal(report.frames[0].capture.sha,report.frames[9].capture.sha);assert.equal(report.frames[1].capture.sha,report.frames[8].capture.sha);assert.equal(report.frames[10].capture.sha,report.frames[11].capture.sha);report.complete=report.frames.length===12","assert.equal(report.frames[2].capture.sha,report.frames[16].capture.sha);assert.equal(report.frames[3].capture.sha,report.frames[17].capture.sha);assert.equal(report.frames[18].capture.sha,report.frames[19].capture.sha);report.complete=report.frames.length===20")
assert 'frames.length===20' in s;(O/'flow0330.mjs').write_text(s)
s=subprocess.check_output(['git','-C',str(R),'show','HEAD:.github/workflows/v077-trap-compare-0230.yml'],text=True)
s=s.replace('actual corrected upper trapezius 30 and 60 comparison','actual volume-preserving upper trap alternative research').replace('research/20261231-0230/trap-compare0230.mjs','research/20261231-0330/flow0330.mjs').replace('v077-trap-compare-0230','v077-flow-0330').replace('name: trap-compare-0230','name: flow-0330').replace('      - run: npm ci', '''      - run: python research/20261231-0330/restore-flow0330.py research/20261231-0330 /tmp/trap-compare0230
      - run: npm ci''')
(D/'stage/.github/workflows/v077-flow-0330.yml').write_text(s)
