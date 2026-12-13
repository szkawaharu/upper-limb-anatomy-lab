
import {webkit,devices} from 'playwright';
import {readFileSync,writeFileSync} from 'node:fs';
import assert from 'node:assert/strict';
import {createMaterialPathSampler} from './trap-certified-path-sampler.mjs';
const json=p=>JSON.parse(readFileSync(p,'utf8'));
const url='http://127.0.0.1:8730/';
const out='test-results/edge-frames/';
const pin=json('test-results/isolation/frames.json');
const bundle=json('test-results/canonical-material.json');
const reference=json('test-results/canonical-reference.json');
const probeIds=[0,1,2659,2670,11345,23186];
const summary=[];
const browser=await webkit.launch();
try {
  const page=await browser.newPage(devices['iPhone 13']);
  page.on('pageerror',e=>console.log('CANONICAL_PAGE_ERROR',e.message));
  await page.route(url,async route=>{
    const response=await route.fetch(), html=await response.text();
    const needle='window.__labMuscleEngineV073=';
    const anchor=" const gpuOn=$('v73Backend').value!=='cpu'&&v73Renderer.draw(f,m.g,matrices,color);";
    assert.equal(html.split(needle).length,2);assert.equal(html.split(anchor).length,2);
    const helper=`
       window.__canonicalSetup=(asset)=>{
         const sample=(${createMaterialPathSampler.toString()})(asset.angles,asset.frames);
         window.__canonical={sample,asset,buffer:new Float64Array(sample.vertices*3),seen:null,enabled:true,cache:new Map()};
       };
       window.__canonicalCamera=c=>{state.zoom=c.zoom;state.target=c.target;state.yaw=c.yaw;state.pitch=c.pitch;autoFit=false;request();};
    `;
    const hook=`if(spec.id==='v59TrapUpper'&&!v56DrawMirror&&window.__canonical){
       const p=window.__canonical,angle=settings.elev;
       const cameraRig={a:f.a,b:f.b,scapula:v58Anchor('scapula'),scale:atlasScale};
       if(p.enabled&&angle>=p.sample.lower&&angle<=p.sample.upper){
         let entry=p.cache.get(angle);
         if(!entry){
           const d=p.sample.sample(angle,p.buffer), g=p.asset, pts=[];
           for(let j=0;j<d.length;j+=3){
             const v=[d[j]*g.scale+g.center[0],d[j+1]*g.scale+g.center[1],d[j+2]*g.scale+g.center[2]];
             pts.push(g.matrix.map((row,k)=>row[0]*v[0]+row[1]*v[1]+row[2]*v[2]+g.offset[k]));
           }
           entry={geometry:gpu(mesh(pts,g.faces)),points:[0,1,2659,2670,11345,23186].map(i=>pts[i])};
           p.cache.set(angle,entry);
         }
         gl.useProgram(program);drawPart(entry.geometry,ID,OR,color,1,1);
         p.seen={angle,mode:'canonical',points:entry.points,cameraRig,cacheSize:p.cache.size};
         return true;
       }
       p.seen={angle,mode:'ordinary-fallback',cameraRig,cacheSize:p.cache.size};
    }`;
    await route.fulfill({response,body:html.replace(needle,()=>helper+'\n'+needle).replace(anchor,()=>hook+'\n'+anchor)});
  });
  const change=(id,v)=>page.locator('#'+id).evaluate((x,v)=>{
    if(typeof v==='boolean')x.checked=v;else x.value=String(v);
    x.dispatchEvent(new Event('input',{bubbles:true}));
    x.dispatchEvent(new Event('change',{bubbles:true}));
  },v);
  await page.goto(url,{waitUntil:'domcontentloaded'});
  await page.waitForFunction(()=>typeof window.__labNormalTrapReference==='function');
  await change('normalTrapEnable',true);
  await page.waitForFunction(()=>window.__labNormalTrapReference()?.rendered,undefined,{timeout:90000});
  await page.waitForFunction(()=>{
    const s=document.querySelector('#v58Status')?.textContent??'';
    return s.includes('取得済み')&&!s.includes('取得中');
  },undefined,{timeout:180000});
  await change('normalTrapEnable',false);
  await page.locator('#elev').evaluate(x=>{x.step='any';});
  await page.evaluate(asset=>window.__canonicalSetup(asset),bundle);
  for(const view of ['back','oblique']){
    const target=view==='back'?'back-off-trap-04-15.png':'initial-off-trap-04-15.png';
    const fixed=pin.find(x=>x.name===target).camera;
    const pixels=new Map();
    for(const [dir,angles] of [['out',[...reference.map(r=>r.angle),50.625]],
                              ['back',[50.625,...reference.map(r=>r.angle).reverse()]]]){
      for(const angle of angles){
        await change('elev',angle);
        await page.evaluate(c=>{window.__canonical.seen=null;window.__canonicalCamera(c)},fixed);
        const expected=reference.find(r=>r.angle===angle);
        const mode=expected?'canonical':'ordinary-fallback';
        await page.waitForFunction(({angle,mode})=>window.__canonical.seen?.angle===angle&&window.__canonical.seen.mode===mode,{angle,mode});
        const s=await page.evaluate(()=>({seen:window.__canonical.seen,diag:window.__labNormalTrapReference(),camera:window.__labCamera()}));
        assert.equal(s.diag.enabled,false);assert.equal(s.diag.suppressed,false);
        assert.equal(s.seen.cameraRig.scale,.00555);
        assert.deepEqual(s.camera.canvas,fixed.canvas);
        for(const k of ['zoom','pitch','yaw']) assert.ok(Math.abs(s.camera[k]-fixed[k])<1e-8,k);
        assert.ok(s.camera.target.every((x,i)=>Math.abs(x-fixed.target[i])<1e-8));
        if(expected){
          assert.equal(s.seen.points.length,probeIds.length);
          s.seen.points.forEach((row,i)=>row.forEach((v,k)=>assert.ok(Math.abs(v-expected.points[i][k])<1e-12,`expected ${view}/${dir}/${angle} vertex ${probeIds[i]} coordinate ${k}: ${v} vs ${expected.points[i][k]}`)));
        }
        if([0,30.125,44.875,45,45.125,46.125,47.5,48.5,48.625,49.125,50.375,50.5,50.625].includes(angle)){
          const image=await page.locator('#viewer').screenshot({path:out+`${view}-${dir}-${angle}.png`});
          if(pixels.has(angle)) assert.ok(pixels.get(angle).equals(image),`direction raster changed ${view} ${angle}`);
          pixels.set(angle,image);
        }
        summary.push({view,dir,angle,mode,cache:s.seen.cacheSize});
        console.log('CONNECTED_SAMPLE',view,dir,angle,mode);
        writeFileSync(out+'canonical-validation-progress.json',JSON.stringify(summary,null,2)+'\n');
      }
    }
    await page.evaluate(()=>{window.__canonical.enabled=false});
    for(const angle of [44.875,45,45.125,46.125,48.5,48.625,49.125,50.375,50.5,50.625]){
      await change('elev',angle);
      await page.evaluate(c=>{window.__canonical.seen=null;window.__canonicalCamera(c)},fixed);
      await page.waitForFunction(angle=>window.__canonical.seen?.angle===angle&&window.__canonical.seen?.mode==='ordinary-fallback',angle);
      const original=await page.locator('#viewer').screenshot({path:out+`${view}-original-${angle}.png`});
      if(angle===50.625)assert.ok(pixels.get(angle).equals(original),`Fallback changed: ${view}`);
    }
    await page.evaluate(()=>{window.__canonical.enabled=true});
  }
  console.log('CANONICAL_BROWSER_PATH '+JSON.stringify({samples:summary.length,paths:2,checkedVerticesPerFrame:probeIds.length,cacheEntries:summary.at(-1).cache}));
  writeFileSync(out+'canonical-validation.json',JSON.stringify(summary,null,2)+'\n');
} finally {await browser.close();}
