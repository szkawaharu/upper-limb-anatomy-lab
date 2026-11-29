import {loadLevatorSurface} from './levator-stored-playback.mjs';
const canvas=document.querySelector('canvas'),angle=document.querySelector('#angle'),value=document.querySelector('#value'),status=document.querySelector('#status'),play=document.querySelector('#play'),reset=document.querySelector('#reset');
let running=false,timer=null,yaw=.6,pitch=.18,drag=null,asset,manifest,gl,program,vbo,ibo,loc,center,scale,world,centered;
function stop(){running=false;clearInterval(timer);timer=null;play.textContent='再生';}
function fail(e){stop();angle.disabled=play.disabled=reset.disabled=true;status.textContent='再生できません：'+String(e.message||e);}
function shader(kind,src){const s=gl.createShader(kind);gl.shaderSource(s,src);gl.compileShader(s);if(!gl.getShaderParameter(s,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(s));return s;}
function draw(){
  const e=Number(angle.value),p=asset.sample(e,e,centered);
  if(!p)throw Error('検証済み範囲外');
  asset.world(p,world);
  const pr=Math.min(devicePixelRatio||1,2),w=Math.max(1,Math.round(canvas.clientWidth*pr)),h=Math.max(1,Math.round(canvas.clientHeight*pr));
  if(canvas.width!==w||canvas.height!==h){canvas.width=w;canvas.height=h;}
  gl.viewport(0,0,w,h);gl.clearColor(.082,.12,.133,1);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
  gl.useProgram(program);gl.uniform3fv(loc.center,center);gl.uniform1f(loc.scale,scale);gl.uniform2f(loc.rotation,yaw,pitch);gl.uniform2f(loc.aspect,Math.min(1,h/w),Math.min(1,w/h));
  gl.bindBuffer(gl.ARRAY_BUFFER,vbo);gl.bufferData(gl.ARRAY_BUFFER,world,gl.DYNAMIC_DRAW);gl.vertexAttribPointer(loc.position,3,gl.FLOAT,false,0,0);
  gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,ibo);gl.drawElements(gl.TRIANGLES,asset.triangles.length,gl.UNSIGNED_INT,0);
  if(gl.getError()!==gl.NO_ERROR)throw Error('WebGL描画エラー');
  value.textContent=e.toFixed(3)+'°';
  status.textContent=e>40?'研究用骨格計算の姿勢（40°超）':'検証済み参照経路の保存姿勢';
}
function safeDraw(){try{draw();}catch(e){fail(e);}}
try{
  const url=new URL('../research-assets/levator/manifest.json',import.meta.url);
  const response=await fetch(url);if(!response.ok)throw Error('研究用データが見つかりません');
  manifest=await response.json();
  asset=await loadLevatorSurface(url.href);
  if(asset.first!==33||asset.last!==48||manifest.frameIndices.length!==41)throw Error('再生範囲が一致しません');
  gl=canvas.getContext('webgl2',{antialias:true});if(!gl)throw Error('WebGL2が利用できません');
  program=gl.createProgram();
  gl.attachShader(program,shader(gl.VERTEX_SHADER,`#version 300 es
in vec3 position;uniform vec3 center;uniform float scale;uniform vec2 rotation,aspect;out vec3 pos;
void main(){vec3 p=(position-center)*scale;float c=cos(rotation.x),s=sin(rotation.x);p=vec3(c*p.x+s*p.z,p.y,-s*p.x+c*p.z);c=cos(rotation.y);s=sin(rotation.y);p=vec3(p.x,c*p.y-s*p.z,s*p.y+c*p.z);pos=p;gl_Position=vec4(p.xy*aspect,p.z*.5,1.0);}`));
  gl.attachShader(program,shader(gl.FRAGMENT_SHADER,`#version 300 es
precision highp float;in vec3 pos;out vec4 color;
void main(){vec3 n=normalize(cross(dFdx(pos),dFdy(pos)));float l=.32+.68*abs(dot(n,normalize(vec3(.4,.7,1.))));color=vec4(vec3(.76,.29,.32)*l,1.);}`));
  gl.linkProgram(program);if(!gl.getProgramParameter(program,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(program));
  loc={position:gl.getAttribLocation(program,'position'),...Object.fromEntries(['center','scale','rotation','aspect'].map(x=>[x,gl.getUniformLocation(program,x)]))};
  vbo=gl.createBuffer();ibo=gl.createBuffer();gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,ibo);gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,asset.triangles,gl.STATIC_DRAW);gl.enableVertexAttribArray(loc.position);gl.enable(gl.DEPTH_TEST);
  centered=new Float64Array(asset.vertexCount*3);world=new Float32Array(centered.length);
  const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
  for(const c of manifest.frameControls){asset.world(asset.sample(c.elev,c.neck,centered),world);for(let i=0;i<world.length;i++){const k=i%3;lo[k]=Math.min(lo[k],world[i]);hi[k]=Math.max(hi[k],world[i]);}}
  center=lo.map((x,k)=>(x+hi[k])/2);scale=1.75/Math.hypot(...hi.map((x,k)=>x-lo[k]));
  angle.disabled=play.disabled=reset.disabled=false;
  angle.addEventListener('input',()=>{stop();safeDraw();});
  reset.addEventListener('click',()=>{yaw=.6;pitch=.18;safeDraw();});
  play.addEventListener('click',()=>{if(running){stop();return;}running=true;play.textContent='停止';timer=setInterval(()=>{let x=Number(angle.value)+.375;angle.value=x>48?33:x;safeDraw();},85);});
  canvas.addEventListener('pointerdown',e=>{drag={x:e.clientX,y:e.clientY,id:e.pointerId};canvas.setPointerCapture(e.pointerId);});
  canvas.addEventListener('pointermove',e=>{if(!drag||drag.id!==e.pointerId)return;yaw+=(e.clientX-drag.x)*.01;pitch=Math.max(-1.5,Math.min(1.5,pitch+(e.clientY-drag.y)*.01));drag.x=e.clientX;drag.y=e.clientY;safeDraw();});
  for(const name of ['pointerup','pointercancel','lostpointercapture'])canvas.addEventListener(name,()=>{drag=null;});
  new ResizeObserver(()=>safeDraw()).observe(canvas);safeDraw();
}catch(e){fail(e);}
