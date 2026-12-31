// Research-only identifier pass: same pose, mesh buffers, depth,
// render order and shader geometry; flat unique colors instead of lighting.
// No normal render or release change. Right/left bone identity preserved.
let qa0130On=false;
const qa0130Colors=new Map(),qa0130Lookup={};
function qa0130ID(name){
 if(!qa0130Colors.has(name)){
  const n=qa0130Colors.size+1;if(n>=512)throw Error('id palette exhausted');
  const rgb=[16+32*(n%8),16+32*(Math.floor(n/8)%8),16+32*(Math.floor(n/64)%8)];
  qa0130Lookup[name]=rgb;qa0130Colors.set(name,rgb.map(x=>x/255))
 }
 return qa0130Colors.get(name)
}
const qa0130Highlight=highlightColor;highlightColor=function(id,base,side=v56DrawMirror?'left':'right'){return qa0130On?qa0130ID('muscle:'+side+':'+id):qa0130Highlight(id,base,side)};
let qa0130GeomIDs=new Map();
function qa0130RefreshIDs(){
 qa0130GeomIDs=new Map;
 for(const [id,g] of Object.entries(realMesh))if(g)qa0130GeomIDs.set(g,'arm:'+id);
 for(const p of v57State.parts)if(p.g)qa0130GeomIDs.set(p.g,'torso:'+p.id);
 for(const [id,p] of v73HeadParts)if(p.g)qa0130GeomIDs.set(p.g,'head:'+id);
 for(const [id,p] of v73NeckMuscles)if(p.g)qa0130GeomIDs.set(p.g,'neck:'+id);
}
const qa0130Draw=drawPart;
drawPart=function(g,q,p,color,alpha,kind,skin=null){
 if(qa0130On){
  const id=qa0130GeomIDs.get(g);
  if(kind<.5&&id?.startsWith('arm:'))color=qa0130ID('bone:'+(v56DrawMirror?'left':'right')+':'+id.slice(4));
  else if(kind<.5&&id?.startsWith('torso:'))color=qa0130ID('bone:'+id);
  else if(kind<.5&&id?.startsWith('head:'))color=qa0130ID('bone:head');
  else if(kind<.5)color=qa0130ID('bone:other');
  else if(kind>=2.5)color=qa0130ID('cartilage');
  else if(kind<1.5&&id?.startsWith('neck:'))color=qa0130ID('muscle:neck:'+id.slice(5));
 }
 return qa0130Draw(g,q,p,color,alpha,kind,skin);
};
function qa0130Set(on){
 qa0130On=on;
 if(on)qa0130RefreshIDs();
 const prev=gl.getParameter(gl.CURRENT_PROGRAM);
 for(const p of [program,v73Renderer?.program])if(p){gl.useProgram(p);const u=gl.getUniformLocation(p,'qa0130IdPass');if(u===null)throw Error('id pass uniform missing');gl.uniform1f(u,on?1:0)}
 gl.useProgram(prev||program);
}
window.__qa0130={set:qa0130Set,legend:()=>({...qa0130Lookup})};
