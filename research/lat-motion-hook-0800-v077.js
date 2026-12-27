// Research-only closed latissimus chart in the same ordinary WebKit body.
// Sparse bit-delta reconstruction from actual original CPU source, same stock
// CPU geometry route in baseline and candidate. No production changes.
let qa80Stock=null,qa80Cand=null,qa80Meta=null;
window.__qa80load=async function(){
 const fixture=await(await fetch('/research/v077-20261228-0800-lat-motion-portable.json')).json();qa80Meta=fixture;
 const id='v59Lat',angles=fixture.angles;qa63Manifest={bones:{},source:{}};qa63Mode='stock';qa63Data.clear();let d;
 const t=performance.now(),arrays=[];
 for(const e of angles){
  qa63SetPose(e);const spec=V60_ALL.find(x=>x.id===id),m=v58Meshes.get(id),f=v73MuscleState(spec,m,'left');if(!f)throw Error('missing source');
  const p=MuscleDeformation.deform(f),idx=m.common.faces,bones={};for(const k of ['clavicle','scapula','humerus'])bones[k]=v58Anchor(k);
  qa63Manifest.bones[String(e)]=JSON.parse(JSON.stringify(bones));const exp=fixture.rows.find(x=>x.angle===e);let err=0;for(const k of Object.keys(bones))for(const q of ['p','q','rest'])for(let j=0;j<bones[k][q].length;j++)err=Math.max(err,Math.abs(bones[k][q][j]-exp.bones[k][q][j]));if(err>1e-9)throw Error('bone mismatch '+e+' '+err);
  if(!d){const n=p.length/3;d={id,angles,vertices:n,triangles:idx.length/3,positions:new Float32Array(angles.length*p.length),faces:new Uint16Array(idx),xyz:new Float64Array(p.length),acc:new Float64Array(p.length),vf:new Float32Array(p.length),nf:new Float32Array(p.length),g:null,lastA:null,lastMode:null};if(n>65535||idx.some(i=>i>=n))throw Error('index')}
  if(p.length!==d.xyz.length)throw Error('topology');arrays.push({e,p,exp,err});
 }
 qa80Stock=new Float32Array(d.positions.length);qa80Cand=new Float32Array(d.positions.length);
 const rec=await Promise.all(arrays.map(async ({e,p,exp,err},i)=>{
  const bytes=new Uint8Array(p.buffer,p.byteOffset,p.byteLength);if(await qa63Hash(bytes)!==exp.stockSHA)throw Error('actual source SHA mismatch '+e);
  const b=Uint8Array.from(atob(exp.data),x=>x.charCodeAt(0));const decoded=new Uint8Array(await new Response(new Blob([b]).stream().pipeThrough(new DecompressionStream('deflate'))).arrayBuffer());if(decoded.byteLength%16)throw Error('delta length');const w=new Uint32Array(decoded.buffer),y=new Float32Array(p),out=new Uint32Array(y.buffer);
  for(let k=0;k<w.length;k+=4){const v=w[k];if(v>=d.vertices)throw Error('vertex');out[v*3]=w[k+1];out[v*3+1]=w[k+2];out[v*3+2]=w[k+3]}
  if(await qa63Hash(new Uint8Array(y.buffer))!==exp.candidateSHA)throw Error('candidate SHA mismatch '+e);
  qa80Stock.set(p,i*p.length);qa80Cand.set(y,i*p.length);return {e,stockSHA:exp.stockSHA,candidateSHA:exp.candidateSHA,changed:exp.changed,boneMax:err}
 }));
 d.positions=qa80Stock;qa63Data.set(id,d);qa63SetPose(83);return {elapsed:performance.now()-t,knots:rec.length,rec,bytes:qa80Stock.byteLength+qa80Cand.byteLength}
};
window.__qa80set=function(mode){const d=qa63Data.get('v59Lat');d.positions=mode==='candidate'?qa80Cand:qa80Stock;qa63Reset('fast')};
window.__qa80expected=async function(mode,e){
 const d=qa63Data.get('v59Lat'),a=d.angles,p=mode==='candidate'?qa80Cand:qa80Stock,n=d.xyz.length;let h=a.findIndex(x=>x>=e);if(h<0)throw Error('outside range');let l=a[h]===e?h:h-1;const t=l===h?0:(e-a[l])/(a[h]-a[l]);const x=new Float32Array(n);for(let j=0;j<n;j++)x[j]=p[l*n+j]+(p[h*n+j]-p[l*n+j])*t;return qa63Hash(new Uint8Array(x.buffer))
};
