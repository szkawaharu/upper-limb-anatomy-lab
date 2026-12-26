/* Native-chart GPU interpolation and oriented vertex-normal prototype for
 * WebGL1 highp float vertex textures. Research only, CPU fallback mandatory. */
(function(root){
 'use strict';
 function makeAdjacency(faces,count){
  if(!(faces instanceof Uint16Array)||!Number.isInteger(count)||count<1||faces.length%3)throw Error('adjacency input');
  const deg=new Uint32Array(count);for(const v of faces){if(v>=count)throw Error('index out of range');deg[v]++}
  const starts=new Float32Array(count*2);let total=0,max=0;
  for(let i=0;i<count;i++){starts[2*i]=total;starts[2*i+1]=deg[i];total+=deg[i];max=Math.max(max,deg[i])}
  if(total>=16777216||count>=16777216)throw Error('inexact float index');
  const cursor=new Uint32Array(count);for(let i=0;i<count;i++)cursor[i]=starts[2*i];
  const neighbors=new Float32Array(total*4);
  for(let j=0;j<faces.length;j+=3){const a=faces[j],b=faces[j+1],c=faces[j+2];
   for(const [x,y,z] of [[a,b,c],[b,c,a],[c,a,b]]){const i=cursor[x]++*4;neighbors[i]=y;neighbors[i+1]=z}
  }
  return {starts,neighbors,max,total};
 }
 function layout(n,maxTex){
  if(!Number.isInteger(n)||n<1||!Number.isInteger(maxTex)||maxTex<1)throw Error('texture layout');
  const width=Math.min(maxTex,1024,n),height=Math.ceil(n/width);
  if(height>maxTex||width*height>=16777216)throw Error('texture capacity');return {width,height};
 }
 function packFrame(frame,rest,classes,shape,out){
  if(!(frame instanceof Float32Array)||frame.length!==rest.length||frame.length!==classes.length*3||out.length!==shape.width*shape.height*4)throw Error('frame shape');
  for(let j=0;j<classes.length;j++){const c=classes[j],p=c?rest:frame,k=3*j,i=4*j;out[i]=p[k];out[i+1]=p[k+1];out[i+2]=p[k+2];out[i+3]=c}
  return out;
 }
 const field=`attribute float aIndex;attribute vec2 aRange;
 uniform highp sampler2D uF0,uF1,uAdj;uniform vec2 uFSize,uAdjSize;uniform float uBlend;
 uniform mat4 uOwner1,uOwner2,uOwner3;uniform vec3 uShift;
 vec2 uv(float i,vec2 sz){float y=floor(i/sz.x);return (vec2(i-y*sz.x,y)+.5)/sz;}
 vec3 pointAt(float i){vec4 a=texture2D(uF0,uv(i,uFSize));
  if(a.w>.5){
   vec4 q=vec4(a.xyz,1.);
   if(a.w<1.5)return (uOwner1*q).xyz;
   if(a.w<2.5)return (uOwner2*q).xyz;
   return (uOwner3*q).xyz;
  }
  vec3 b=texture2D(uF1,uv(i,uFSize)).xyz;
  return (1.-uBlend)*a.xyz+uBlend*b+uShift;
 }
 vec3 normalAt(vec3 p){vec3 n=vec3(0.);
  for(int j=0;j<20;j++){if(float(j)>=aRange.y)break;
   vec2 other=texture2D(uAdj,uv(aRange.x+float(j),uAdjSize)).xy;
   n+=cross(pointAt(other.x)-p,pointAt(other.y)-p);
  }
  float l=length(n);return l>0.0?n/l:vec3(0.);
 }`;
 const renderVS='precision highp float;'+field+`uniform mat4 mvp,model;varying vec3 N;varying vec3 W;
 void main(){vec3 p=pointAt(aIndex),n=normalAt(p);W=(model*vec4(p,1.)).xyz;N=normalize(mat3(model)*n);gl_Position=mvp*vec4(p,1.);}`;
 const readVS='precision highp float;'+field+`uniform vec2 uSize;uniform int uAxis,uReadNormal;varying highp float vVal;
 void main(){vec3 p=pointAt(aIndex);if(uReadNormal!=0)p=normalAt(p);vVal=uAxis==0?p.x:(uAxis==1?p.y:p.z);float y=floor(aIndex/uSize.x),x=aIndex-y*uSize.x;gl_Position=vec4(2.*(x+.5)/uSize.x-1.,2.*(y+.5)/uSize.y-1.,0.,1.);gl_PointSize=1.;}`;
 const readFS=`precision highp float;varying highp float vVal;
 vec4 packF(float v){if(v==0.)return vec4(0.);float a=abs(v),e=floor(log2(a));float p=exp2(e);if(a<p){e-=1.;p*=.5;}if(a>=2.*p){e+=1.;p*=2.;}float m=floor((a/p-1.)*8388608.);float E=e+127.;if(m>=8388608.){m=0.;E+=1.;}return vec4(mod(m,256.),mod(floor(m/256.),256.),mod(floor(m/65536.),128.)+mod(E,2.)*128.,floor(E/2.)+(v<0.?128.:0.))/255.;}
 void main(){gl_FragColor=packF(vVal);}`;
 const api={makeAdjacency,layout,packFrame,renderVS,readVS,readFS};
 if(typeof module!=='undefined'&&module.exports)module.exports=api;else root.NativeGPUAdjacency0930=api;
})(typeof globalThis!=='undefined'?globalThis:this);
