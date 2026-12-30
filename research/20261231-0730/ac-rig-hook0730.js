// Research-only actual runtime rig comparison; the standard body, original
// muscle definitions/renderer and source attachment coordinates are untouched.
let qaACMode='stock',qaACRows=[],qaACGuardHits=0;
const qaACOriginalShoulder=shoulderPoseFor;
function qaACMax(a,b){let m=0;for(const k of Object.keys(b))for(const n of ['q','p','rest'])for(let i=0;i<b[k][n].length;i++)m=Math.max(m,Math.abs(a[k][n][i]-b[k][n][i]));return m}
shoulderPoseFor=function(elev,plane,axial,sync,skipGuide=false){
 const p=qaACOriginalShoulder(elev,plane,axial,sync,skipGuide);
 if(qaACMode==='stock'||v56Side!=='right'||!sync||skipGuide||Math.abs(axial)>1e-12||!p.bones)return p;
 const row=qaACRows.find(r=>r.angle===elev&&r.plane===plane),r=row?.variants.find(v=>String(v.mode)===qaACMode);
 if(!r||qaACMax(p.bones,row.baseBones)>1e-12)return p;
 const C=r.bones.clavicle,S=r.bones.scapula,H=r.bones.humerus;
 const clavicle={q:C.q,p:C.p,rest:C.rest},scapula=JointFrames.attach(clavicle,S.rest,qm(qc(C.q),S.q)),humerus=JointFrames.attach(scapula,H.rest,qm(qc(scapula.q),p.qH));
 if(qaACMax({clavicle,scapula,humerus},r.bones)>1e-12)throw Error('Candidate hierarchy mismatch');
 qaACGuardHits++;
 return {...p,qC:clavicle.q,SC:clavicle.p,qS:scapula.q,AC:scapula.p,qH:humerus.q,GH:humerus.p,qGH:qm(qc(scapula.q),humerus.q),bones:{clavicle,scapula,humerus},model:'Research-only coupled original anchor chain'};
};
window.__qaAC0730={
 load(rows){qaACRows=rows;return rows.length},
 async frame(angle,plane,mode,yaw,hashes){
  qaACMode=mode;qaACGuardHits=0;v56Other.key=null;__qa2330.setup(angle,'oblique');
  $('plane').value=String(plane);update();state.yaw=yaw*Math.PI/180;render();gl.finish();
  const r=await __qa2330.capture();r.guardHits=qaACGuardHits;r.mode=mode;
  r.connections=shoulderPoseMetrics(angle,plane,0,true);
  r.muscles=[];
  if(hashes)for(const s of V60_ALL){const m=v58Meshes.get(s.id),f=v73MuscleState(s,m,'right'),b=m.common,now=MuscleDeformation.deform(f);const hash=x=>sha1730(new Uint8Array(x.buffer,x.byteOffset,x.byteLength));r.muscles.push({id:s.id,positionsSHA:await hash(now),restSHA:await hash(b.rest),facesSHA:await hash(b.faces),weightsSHA:await hash(b.weights),vertices:now.length/3,faces:b.faces.length/3});}
  return r;
 }
};
