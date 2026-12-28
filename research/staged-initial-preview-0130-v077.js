/* Use existing progressive high viewport preparation for initial staged
   completion; keep exact low preview, suppress only redundant same-key
   high draw while stage owns native framebuffer. Real state/input changes
   remain unsuppressed and original exact cancellation remains in force. */
let qa0130PreviewActive=null,qa0130Coalesce=[];
const qa0130RenderBefore=render;
render=function(){
 const z=qa0130PreviewActive;
 if(z&&!qa2100Pending&&!pointers.size&&qaStageReady()&&canvas.width===z.w&&canvas.height===z.h&&qa1930Key()===z.key){qa0130Coalesce.push({kind:'same-key-redraw',at:performance.now()});return}
 if(z)qa0130Coalesce.push({kind:'different-or-ineligible-redraw',at:performance.now(),moving:v572Moving,requested:+$('elev').value,width:canvas.width,height:canvas.height});
 return qa0130RenderBefore();
};
window.__qa0130.low=async function(){
 qa0130Camera();__qa91.mode('cache');__qa91.moving(true);render();gl.finish();const w=canvas.width,h=canvas.height,raw=new Uint8Array(w*h*4);gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,raw);const err=gl.getError(),png=canvas.toDataURL('image/png');assertPreview(w,h,err);qa2100Remember(raw,w,h);__qa91.moving(false);const sha=await qa0100Digest(raw);return {sha,err,png,w,h,pose:settings.elev}
};
function assertPreview(w,h,err){if(!w||!h||err)throw Error('initial low capture '+err)}
const qa0130PriorStart=window.__qa0130.start.bind(window.__qa0130);
window.__qa0130.start=function(kind){
 if(kind!=='staged')return qa0130PriorStart(kind);
 qa0130Result=null;qa0130InitialKind=kind;qa0130StartTime=performance.now();qa0130Coalesce=[];const lowDims=[canvas.width,canvas.height];
 if(!qa2100Tex)throw Error('exact initial low preview unavailable');
 setTimeout(async ()=>{
  const start=performance.now();
  try{
   // Same established viewport setup as normal progressive pointer release.
   v572Moving=false;qa2100PreviewFlag=true;try{render()}finally{qa2100PreviewFlag=false}
   const z={w:canvas.width,h:canvas.height,key:qa1930Key()};const highKey=qa2130HighKey(),prepareMs=performance.now()-start;qa0130PreviewActive=z;
   const f=await qaFineRun({pauseMs:0});qa0130PreviewActive=null;let seeded=false;
   if(f.presented&&!f.aborted&&qa0100Eligible()&&qa2130HighKey()===highKey)seeded=qa0100Detach(qa2030Target,highKey);
   delete f.png;const sameScene=qa1930Key()===z.key;
   qa0130Result={kind,started:start,ended:performance.now(),frame:f,presented:!!f.presented,aborted:!!f.aborted,seeded,prepareMs,lowDims,highDims:[z.w,z.h],sameScene,coalesced:qa0130Coalesce.slice()};
  }catch(e){qa0130Result={kind,error:String(e),ended:performance.now(),coalesced:qa0130Coalesce.slice()}}finally{qa0130PreviewActive=null;if(!qa2100Pending)qa2100Dispose()}
 },0);
 return {kind,scheduled:qa0130StartTime,pose:v56ReadPose(),lowDims}
};