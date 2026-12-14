// Exercise the offline viewer without inspecting any panel content.
const { chromium } = require("playwright");
const { pathToFileURL } = require("url");
const path = require("path");
const fs = require("fs");
const assert = require("assert/strict");
const target = pathToFileURL(path.join(__dirname, "results/audit_route/comparison/index.html")).href;
(async () => {
  const browser = await chromium.launch({headless: true, executablePath: process.env.CHROMIUM_PATH || undefined});
  try {
    const page = await browser.newPage({viewport:{width:1350,height:1000}, acceptDownloads:true});
    const issue = [];
    page.setDefaultTimeout(4000);
    page.on("pageerror", e => issue.push(e.message));
    page.on("request", r => { if (/^https?:/.test(r.url())) issue.push(r.url()); });
    await page.goto(target + "#blind&panel=750");
    const txt = s=>page.locator(s).textContent();
    assert.equal(await txt("#panel"), "Panel 750");
    assert.equal(await page.isVisible("#numbers"),false);
    assert.equal(await page.isVisible("#left"),false);
    await page.keyboard.press("p");
    await page.fill("#notes","Independent review test ✓");
    await page.reload();
    assert.equal(await page.inputValue("#notes"),"Independent review test ✓");
    assert.equal(await page.getAttribute('[data-code=P]:is(button)',"aria-pressed"),"true");
    const dl=page.waitForEvent("download");
    await page.click("#export");
    const download=await dl, file=await download.path();
    const saved=JSON.parse(fs.readFileSync(file,"utf8"));
    assert.equal(saved.ratings["750"].code,"P");
    assert.equal(Object.keys(saved.ratings).length,1);
    await page.evaluate(()=>localStorage.clear());
    await page.reload();
    assert.equal(await page.inputValue("#notes"),"");
    await page.setInputFiles("#file",file);
    await page.waitForFunction(()=>document.getElementById("notes").value.includes("✓"));
    await page.click("#blind");
    await page.locator("button[data-mode=priority]").click();
    assert.equal(await txt("#position"),"1 of 90 in view");
    await page.click("#originBtn");
    assert.match(await txt("#origin"),/Switch only|Context only/);
    await page.click("#reset");
    await page.selectOption("#subset","last");
    assert.equal(await txt("#position"),"1 of 259 in view");
    await page.click("#reset");
    await page.locator("#tables summary").click();
    await page.click('button[data-votes="CP"]');
    assert.equal(await txt("#position"),"1 of 239 in view");
    await page.click("#reset");
    await page.selectOption("#group","june_b2_short");
    await page.selectOption("#side","new");
    assert.equal(await txt("#position"),"1 of 48 in view");
    await page.click("#blind");
    await page.setViewportSize({width:390,height:844});
    // Crop geometry from the saved five-by-five GridSpec. Validate the
    // selected axes are visible and the adjacent axes are outside the crop.
    for(const n of [0,514,1008]){
      await page.fill("#recordID",String(n));
      await page.locator("#goto button").click();
      assert.equal(await txt("#panel"),"Panel "+n);
      await page.locator("#im").evaluate(im=>im.decode());
      const pos=await page.evaluate(()=>{
        const im=document.querySelector("#im");
        const a=im.getBoundingClientRect(),b=im.parentElement.getBoundingClientRect();
        return [(b.left-a.left)/a.width,(b.top-a.top)/a.height,
              (b.right-a.left)/a.width,(b.bottom-a.top)/a.height,
              document.documentElement.scrollWidth<=innerWidth+1];
      });
      const [l,t,r,b,ok]=pos;
      const w=.966/5.68, h=.97/6, x=.027+(n%5)*1.17*w, y=.02+Math.floor(n%25/5)*1.25*h;
      assert(ok && l<=x && t<=y && r>=x+w && b>=y+h, JSON.stringify({pos,n,x,y,w,h}));
      assert(r<x+w*1.17 && b<y+h*1.25);
    }
    await page.click("#prev");
    assert.equal(await txt("#panel"),"Panel 1007");
    await page.keyboard.press("ArrowRight");
    assert.equal(await txt("#panel"),"Panel 1008");
    assert.deepEqual(issue,[]);
    console.log("PASS · offline desktop and mobile · controls, filters, alignment, notes, import and export");
  } finally {
    await browser.close();
  }
})().catch(err=>{ console.error(err); process.exitCode=1; });
