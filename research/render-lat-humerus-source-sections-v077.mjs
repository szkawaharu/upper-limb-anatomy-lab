/**
 * Research-only exact planar source mesh section rendering. Public raw
 * source geometry (not patient data), no displacement or attachment edits.
 * Three panels in order: zmax-65, zmax-80, zmax-95 mm. Black humerus
 * surface section, blue lat section; red marker for old segment if it
 * intersects the plane. Raw atlas coordinate axes x horizontal, y vertical.
 */
import {deflateSync} from "node:zlib";
import {createHash} from "node:crypto";
import assert from "node:assert/strict";
const root="https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/";
async function get(name,sha){let e;for(let i=0;i<3;i++){try{const r=await fetch(root+name,{signal:AbortSignal.timeout(45000)});if(!r.ok)throw Error("HTTP "+r.status);const b=Buffer.from(await r.arrayBuffer());assert.equal(createHash("sha256").update(b).digest("hex"),sha);return b}catch(x){e=x;if(i<2)await new Promise(r=>setTimeout(r,1000*(i+1)))}}throw e}
function read(buf){const n=buf.readUInt32LE(80);assert.equal(buf.length,84+50*n);const T=[];let zmax=-Infinity;for(let i=0;i<n;i++){const t=[];for(let j=0;j<3;j++){const k=96+50*i+12*j,p=[buf.readFloatLE(k),buf.readFloatLE(k+4),buf.readFloatLE(k+8)];zmax=Math.max(zmax,p[2]);t.push(p)}T.push(t)}return {T,zmax}}
const lat=read(await get("FMA13358.stl","46fbeb728109587f3bd0b99a3140c3e572e1ab28a2324f911d2ee4e4a07197d5")),bone=read(await get("FMA23130.stl","6e26ad2b9794b136000abe2cc0b54cade989b943214e2149732cc2db2e337dce"));
function cuts(T,z){const rows=[];for(const t of T){if(t.every(p=>p[2]>z)||t.every(p=>p[2]<z))continue;const r=[];for(const [a,b] of [[t[0],t[1]],[t[1],t[2]],[t[2],t[0]]]){const da=a[2]-z,db=b[2]-z;if(da===0)r.push([a[0],a[1]]);if(da*db<0){const q=-da/(db-da);r.push([a[0]+q*(b[0]-a[0]),a[1]+q*(b[1]-a[1])])}}const u=[...new Map(r.map(p=>[p.join(","),p])).values()];if(u.length===2)rows.push(u);else if(u.length>=3)for(let i=0;i<u.length;i++)rows.push([u[i],u[(i+1)%u.length]])}return rows}
const depth=[65,80,95],sections=depth.map(d=>({depthMm:d,z:bone.zmax-d,bone:cuts(bone.T,bone.zmax-d),lat:cuts(lat.T,bone.zmax-d)}));
const P=320,W=P*3,H=P,im=new Uint8Array(W*H*3).fill(255);
function pix(x,y,c){if(x>=0&&x<W&&y>=0&&y<H){const i=(y*W+x)*3;im[i]=c[0];im[i+1]=c[1];im[i+2]=c[2]}}
function line(x0,y0,x1,y1,c,panel){x0=Math.round(x0);y0=Math.round(y0);x1=Math.round(x1);y1=Math.round(y1);if(Math.max(Math.abs(x1-x0),Math.abs(y1-y0))>4000)return;const dx=Math.abs(x1-x0),dy=-Math.abs(y1-y0),sx=x0<x1?1:-1,sy=y0<y1?1:-1;let e=dx+dy;for(;;){if(x0>=panel*P&&x0<(panel+1)*P)pix(x0,y0,c);if(x0===x1&&y0===y1)break;const z=2*e;if(z>=dy){e+=dy;x0+=sx}if(z<=dx){e+=dx;y0+=sy}}}
const all=sections.flatMap(s=>s.bone.flat()),lo=[0,1].map(k=>Math.min(...all.map(p=>p[k]))-12),hi=[0,1].map(k=>Math.max(...all.map(p=>p[k]))+12),scale=(P-22)/Math.max(hi[0]-lo[0],hi[1]-lo[1]),center=lo.map((v,i)=>(v+hi[i])/2),proxy=[[-174,-93,1300],[-185,-92,1280]];
for(let n=0;n<sections.length;n++){
 const s=sections[n],X=p=>[n*P+P/2+(p[0]-center[0])*scale,P/2-(p[1]-center[1])*scale];
 // 10 mm grid, identical axes and scale in all panels.
 for(let x=Math.ceil(lo[0]/10)*10;x<hi[0];x+=10){const a=X([x,lo[1]]),b=X([x,hi[1]]);line(...a,...b,[230,230,230],n)}
 for(let y=Math.ceil(lo[1]/10)*10;y<hi[1];y+=10){const a=X([lo[0],y]),b=X([hi[0],y]);line(...a,...b,[230,230,230],n)}
 for(const a of s.bone)line(...X(a[0]),...X(a[1]),[25,25,25],n);
 for(const a of s.lat)if(a.some(p=>p[0]>=lo[0]&&p[0]<=hi[0]&&p[1]>=lo[1]&&p[1]<=hi[1]))line(...X(a[0]),...X(a[1]),[18,93,210],n);
 const z=s.z;if(z<=proxy[0][2]&&z>=proxy[1][2]){const t=(z-proxy[0][2])/(proxy[1][2]-proxy[0][2]),p=X([proxy[0][0]+t*(proxy[1][0]-proxy[0][0]),proxy[0][1]+t*(proxy[1][1]-proxy[0][1])]);line(p[0]-5,p[1],p[0]+5,p[1],[230,30,25],n);line(p[0],p[1]-5,p[0],p[1]+5,[230,30,25],n)}
 for(let y=0;y<H;y++)pix(n*P,y,[170,170,170])
}
function crc32(buf){let c=0xffffffff;for(const x of buf){c^=x;for(let j=0;j<8;j++)c=(c>>>1)^((c&1)?0xedb88320:0)}return (c^0xffffffff)>>>0}
function chunk(t,d){const a=Buffer.from(t),h=Buffer.alloc(4),crc=Buffer.alloc(4);h.writeUInt32BE(d.length);crc.writeUInt32BE(crc32(Buffer.concat([a,d])));return Buffer.concat([h,a,d,crc])}
const ih=Buffer.alloc(13);ih.writeUInt32BE(W,0);ih.writeUInt32BE(H,4);ih[8]=8;ih[9]=2;
const scan=Buffer.alloc(H*(W*3+1));for(let y=0;y<H;y++)Buffer.from(im.subarray(y*W*3,(y+1)*W*3)).copy(scan,y*(W*3+1)+1);
const png=Buffer.concat([Buffer.from([137,80,78,71,13,10,26,10]),chunk("IHDR",ih),chunk("IDAT",deflateSync(scan)),chunk("IEND",Buffer.alloc(0))]);
console.log("V077_LAT_SECTION_REPORT "+JSON.stringify({scope:"Exact raw atlas source plane intersections, same axes and scale, no anatomical classification or deformation.",panelOrder:depth,boneSegmentCounts:sections.map(s=>s.bone.length),latSegmentCounts:sections.map(s=>s.lat.length),pixelsPerMm:scale,pngSHA:createHash("sha256").update(png).digest("hex"),pngBytes:png.length,releaseReady:false}));
console.log("V077_LAT_SECTION_PNG "+png.toString("base64"));
