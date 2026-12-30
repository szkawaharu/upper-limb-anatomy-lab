// Research-only alternate source AC calibration. Original muscle rest
// ownership, source meshes, UI and all three rotations are unchanged.
// The old AC marker is deliberately NOT claimed to remain connected.
// A candidate fixed source articular point is shared by both bones.
let qaAPMode='stock',qaAPRows=[],qaAPOffset=[],qaAPHits=0;
const qaAPOriginalShoulder=shoulderPoseFor;
function qaAPMax(a,b){let m=0;for(const k of Object.keys(b))for(const n of ['q','p','rest'])for(let i=0;i<b[k][n].length;i++)m=Math.max(m,Math.abs(a[k][n][i]-b[k][n][i]));return m}
shoulderPoseFor=function(elev,plane,axial,sync,skipGuide=false){
 const p=qaAPOriginalShoulder(elev,plane,axial,sync,skipGuide);
 if(qaAPMode==='stock'||v56Side!=='right'||!sync||skipGuide||Math.abs(axial)>1e-12||!p.bones)return p;
 const row=qaAPRows.find(r=>r.angle===elev&&r.plane===plane);
 if(!row||qaAPMax(p.bones,row.baseBones)>1e-12)return p;
 const offset=mul(qaAPOffset,atlasScale),d=sub(qr(p.qC,offset),qr(p.qS,offset));
 const clavicle=p.bones.clavicle,scapula={...p.bones.scapula,p:add(p.bones.scapula.p,d)},humerus={...p.bones.humerus,p:add(p.bones.humerus.p,d)};
 if(qaAPMax({clavicle,scapula,humerus},row.bones)>1e-12)throw Error('source pivot candidate mismatch');
 qaAPHits++;
 return {...p,AC:scapula.p,GH:humerus.p,bones:{clavicle,scapula,humerus},model:'Research-only alternate AC articular point; original rotations and meshes'};
};
window.__qaAP0730={
 load(x){qaAPRows=x.rows;qaAPOffset=x.pivotOffsetMm;return qaAPRows.length},
 async frame(angle,plane,mode,yaw,hashes){
  qaAPMode=mode;qaAPHits=0;v56Other.key=null;__qa2330.setup(angle,'oblique');$('plane').value=String(plane);update();state.yaw=yaw*Math.PI/180;render();gl.finish();
  const r=await __qa2330.capture();r.guardHits=qaAPHits;r.mode=mode;r.connections=shoulderPoseMetrics(angle,plane,0,true);
  const pivot=add(realAnchors.AC,mul(qaAPOffset,atlasScale));
  r.newACGapMm=len(sub(v58Transform(r.bones.clavicle,pivot),v58Transform(r.bones.scapula,pivot)))/atlasScale;
  r.muscles=[];
  if(hashes)for(const s of V60_ALL){const m=v58Meshes.get(s.id),f=v73MuscleState(s,m,'right'),b=m.common,now=MuscleDeformation.deform(f);const hash=x=>sha1730(new Uint8Array(x.buffer,x.byteOffset,x.byteLength));r.muscles.push({id:s.id,positionsSHA:await hash(now),restSHA:await hash(b.rest),facesSHA:await hash(b.faces),weightsSHA:await hash(b.weights),vertices:now.length/3,faces:b.faces.length/3});}
  return r;
 }
};
