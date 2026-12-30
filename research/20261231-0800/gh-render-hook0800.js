// Research-only normal body comparison; no product mutation.
let qaGHMode='stock',qaGHData=null,qaGHHits=0,qaGHModel=null;
const qaGHOrigShoulder=shoulderPoseFor;
function qaGHNear(a,b){let m=0;for(const k of Object.keys(b))for(const n of ['q','p','rest'])for(let i=0;i<b[k][n].length;i++)m=Math.max(m,Math.abs(a[k][n][i]-b[k][n][i]));return m}
shoulderPoseFor=function(elev,plane,axial,sync,skipGuide=false){
 const p=qaGHOrigShoulder(elev,plane,axial,sync,skipGuide);
 if(qaGHMode!=='transportNeutral'||v56Side!=='right'||!sync||skipGuide||!p.bones||!qaGHData)return p;
 const row=qaGHData.rows.find(r=>r.angle===elev&&r.plane===plane&&r.axial===axial);
 if(!row||qaGHNear(p.bones,row.baseBones)>1e-12)return p;
 if(!qaGHModel){const neutral=qaGHOrigShoulder(0,0,0,true,false);qaGHModel=GHTransport0800.make(v76ShoulderModel().landmarks,neutral,qaGHData.source);}
 const z=qaGHModel.apply(p,elev,plane,axial),humerus={...p.bones.humerus,q:z.qH},bones={...p.bones,humerus};
 if(qaGHNear(bones,row.bones)>1e-12)throw Error('GH orientation candidate mismatch');
 qaGHHits++;
 return {...p,qH:z.qH,qGH:qm(qc(p.qS),z.qH),bones,model:'Research-only transported source-neutral GH orientation'};
};
window.__qaGH0800={
 load(rows,source){qaGHData={rows,source};return rows.length},
 setup(elev,plane,axial,mode,yaw){
  qaGHMode=mode;qaGHHits=0;v56Other.key=null;
  if(v56Side!=='right')v56ChooseSide('right');setEdgeWorkspace(false);if(document.body.classList.contains('full-3d'))setImmersive(false);
  for(const m of V60_ALL)$(m.id).checked=true;for(const k of ['v56Back','deltoid','scapularMuscles','muscles','v56Both','rib'])$(k).checked=true;
  $('cuffOnly').checked=false;$('normalLevatorEnable').checked=false;$('v62Mode').value='common';medicalFocus=null;$('v572Quality').value='auto';$('cameraAuto').checked=false;$('v572Fit').checked=false;$('sync').checked=true;
  for(const [k,v]of Object.entries(v56ReadPose())){const el=$(k);if(!el)continue;if(typeof v==='boolean')el.checked=false;else{el.step='any';el.value='0'}}
  $('elev').value=String(elev);$('plane').value=String(plane);$('axial').value=String(axial);v572Moving=false;v572Pending=false;
  console.log('GH_STAGE before update',elev,plane,axial,mode);update();
  console.log('GH_STAGE after update');state.yaw=yaw*Math.PI/180;state.pitch=.075;state.target=[.67,1.48,.10];state.zoom=2.20;render();gl.finish();console.log('GH_STAGE after render');
  return {bones:qa2230Bones(),pose:v56ReadPose(),hits:qaGHHits};
 },
 async capture(hashes){
  console.log('GH_STAGE before capture');const r=await __qa2330.capture();console.log('GH_STAGE after capture');r.guardHits=qaGHHits;r.connections=shoulderPoseMetrics(settings.elev,settings.plane,settings.axial,true);r.muscles=[];
  if(hashes)for(const s of V60_ALL){const m=v58Meshes.get(s.id),f=v73MuscleState(s,m,'right'),b=m.common,now=MuscleDeformation.deform(f),hash=x=>sha1730(new Uint8Array(x.buffer,x.byteOffset,x.byteLength));r.muscles.push({id:s.id,positionsSHA:await hash(now),restSHA:await hash(b.rest),facesSHA:await hash(b.faces),weightsSHA:await hash(b.weights),vertices:now.length/3,faces:b.faces.length/3});}
  console.log('GH_STAGE after source hashes');return r;
 }
};
