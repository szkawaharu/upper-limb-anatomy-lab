import {webkit,devices} from 'playwright';
import {writeFileSync} from 'node:fs';
import assert from 'node:assert/strict';
const url='http://127.0.0.1:8730/';
const b=await webkit.launch();
try{
  const page=await b.newPage(devices['iPhone 13']);
  await page.route(url,async route=>{
    const res=await route.fetch(), html=await res.text();
    const anchor=" const gpuOn=$('v73Backend').value!=='cpu'&&v73Renderer.draw(f,m.g,matrices,color);";
    assert.equal(html.split(anchor).length,2);
    const probe=" if(spec.id==='v59TrapUpper'&&!v56DrawMirror)window.__nativeTrapRig={angle:settings.elev,a:f.a,b:f.b,scapula:v58Anchor('scapula'),scale:atlasScale};";
    await route.fulfill({response:res,body:html.replace(anchor,()=>probe+'\n'+anchor)});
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
  const poses=[];
  for(const angle of [0,16,30,45,60,90,0]){
    await change('elev',angle);
    await page.waitForFunction(angle=>window.__nativeTrapRig?.angle===angle,angle,{timeout:45000});
    const row=await page.evaluate(()=>({...window.__nativeTrapRig,active:window.__labNormalTrapReference()?.enabled}));
    assert.equal(row.active,false);
    assert.equal(row.scale,.00555);
    poses.push(row);
  }
  assert.deepEqual(poses.at(-1),poses[0]);
  writeFileSync('test-results/high-angle-rig.json',JSON.stringify(poses));
} finally {await b.close();}
