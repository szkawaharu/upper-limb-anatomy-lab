/* Research-only rendered source topology comparison, never imported by normal page. */
const qaCuffOrigDraw=drawPart;
let qaCuffMode='stock',qaCuffTint=false,qaCuffCollect=false,qaCuffDraws=[],qaCuffMeshes=new Map();
const qaCuffNames=['supraspinatus','infraspinatus','teresMinor','teresMajor'];
const qaCuffColors={supraspinatus:[.04,1,.18],infraspinatus:[1,.25,.88],teresMinor:[.04,.94,1],teresMajor:[1,.88,.05]};
const qaCuffDecode=(b,ctor)=>new ctor(Uint8Array.from(atob(b),c=>c.charCodeAt(0)).buffer);
const qaCuffSHA=async a=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',a)),x=>x.toString(16).padStart(2,'0')).join('');
drawPart=function(g,q,p,color,alpha,kind,skin=null){
 if(v56DrawMirror||v56Side!=='right'||!g)return qaCuffOrigDraw(g,q,p,color,alpha,kind,skin);
 let n=null,ist=false;
 for(const name of qaCuffNames){
  if(g===geomDynamic[name]){n=name;break}
  if(g===geomDynamic['tendon'+name[0].toUpperCase()+name.slice(1)]){n=name;ist=true;break}
 }
 if(!n)return qaCuffOrigDraw(g,q,p,color,alpha,kind,skin);
 if(qaCuffTint)color=qaCuffColors[n];
 const active=qaCuffMode==='all'||(qaCuffMode==='minor'&&n==='teresMinor')||(qaCuffMode==='infra'&&n==='infraspinatus');
 if(active){
  if(qaCuffCollect)qaCuffDraws.push({name:n,tendon:ist,action:ist?'skip-old-tendon':'replace-source',q:[...q],p:[...p],skin:!!skin});
  if(ist)return;
  if(skin||q.some((v,i)=>Math.abs(v-ID[i])>1e-8)||p.some(v=>Math.abs(v)>1e-8))throw Error('non-world cuff draw '+n);
  const mesh=qaCuffMeshes.get(n);if(!mesh)throw Error('missing source cuff '+n);
  return qaCuffOrigDraw(mesh,q,p,color,alpha,kind,null);
 }
 if(qaCuffCollect)qaCuffDraws.push({name:n,tendon:ist,action:'stock',q:[...q],p:[...p],skin:!!skin});
 return qaCuffOrigDraw(g,q,p,color,alpha,kind,skin)
};
window.__qaCuffSource={
 async prepare(rows){
  for(const g of qaCuffMeshes.values()){gl.deleteBuffer(g.vbo);gl.deleteBuffer(g.nbo);gl.deleteBuffer(g.ibo)}
  qaCuffMeshes.clear();const receipt=[];
  for(const row of rows){
   const V=qaCuffDecode(row.v,Float32Array),F=qaCuffDecode(row.f,Uint32Array);
   if(await qaCuffSHA(V)!==row.vSHA||await qaCuffSHA(F)!==row.fSHA||F.some(i=>i>=V.length/3))throw Error('candidate source payload mismatched '+row.name);
   const v=[];for(let i=0;i<V.length;i+=3)v.push([V[i],V[i+1],V[i+2]]);
   const geom=mesh(v,Array.from(F)),orig=gl.bufferData,up=[];
   gl.bufferData=function(target,a,...rest){if(ArrayBuffer.isView(a))up.push({target,bytes:new Uint8Array(a.buffer,a.byteOffset,a.byteLength).slice(),type:a.constructor.name});return orig.call(this,target,a,...rest)};
   let g;try{g=gpu(geom)}finally{gl.bufferData=orig}
   if(up.length!==3||up[0].target!==gl.ARRAY_BUFFER||up[2].target!==gl.ELEMENT_ARRAY_BUFFER)throw Error('unexpected GPU upload '+row.name);
   const actualV=new Float32Array(up[0].bytes.buffer),actualF=up[2].type==='Uint16Array'?Uint32Array.from(new Uint16Array(up[2].bytes.buffer)):new Uint32Array(up[2].bytes.buffer);
   if(await qaCuffSHA(actualV)!==row.vSHA||await qaCuffSHA(actualF)!==row.fSHA||g.count!==F.length)throw Error('source cuff GPU upload changed');
   qaCuffMeshes.set(row.name,g);receipt.push({name:row.name,vertices:V.length/3,faces:F.length/3,vSHA:await qaCuffSHA(actualV),fSHA:await qaCuffSHA(actualF),exactUpload:true});
  }
  return receipt
 },
 async capture(mode,tint){
  qaCuffMode=mode;qaCuffTint=tint;qaCuffDraws=[];qaCuffCollect=true;
  const x=await __qaP53.capture('none');qaCuffCollect=false;gl.finish();
  if(gl.getError())throw Error('error in ordinary GPU capture');
  const draws=qaCuffDraws;
  if(draws.length!==8||new Set(draws.map(y=>y.name+'/'+y.tendon)).size!==8)throw Error('unexpected cuff draw count '+JSON.stringify(draws));
  qaCuffMode='stock';qaCuffTint=false;
  return {result:x,draws}
 }
}
