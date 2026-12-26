// DOM-only test. No image or audio requests and no user browser state.
const assert = require('node:assert/strict');
const path = require('node:path');
const fs = require('node:fs');
const { pathToFileURL, fileURLToPath } = require('node:url');
const { chromium } = require('playwright');

(async () => {
  const browser = await chromium.launch({executablePath: process.env.CHROMIUM_PATH || undefined});
  try {
    const page = await browser.newPage({viewport:{width:1280,height:820}});
    const errors = [], requests = [];
    page.on('pageerror', e => errors.push(e.message));
    page.on('request', r => requests.push(r.url()));
    const location = pathToFileURL(path.resolve(__dirname,'results/index.html')).href;
    await page.goto(location);
    const words = sel => page.locator(sel).innerText();
    assert.match(await words('#count'), /of 90 displays/);
    assert.equal(await page.locator('#list tr').count(), 20);
    assert.match(await words('#queues .selected'), /752 \/ 834/);
    assert.match(await words('#queues .selected'), /72.7%/);
    await page.selectOption('#metric','joint');
    assert.match(await words('#queues .selected'), /173 \/ 240/);
    await page.selectOption('#pool','april_b');
    assert.match(await words('#queues .selected'), /176 \/ 240/);
    await page.selectOption('#vote','CP');
    assert.match(await words('#queues .selected'), /79.7%/);
    await page.click('#next');
    assert.match(await words('#count'), /Showing 21/);
    await page.click('#prev');
    for (const [choice,n] of Object.entries({sample:'787',extra:'212',trill:'87',miss:'190',
                        conflict:'2',clicks:'9',marked:'98',scrambled:'124',all:'1,009'})) {
      await page.selectOption('#subset',choice);
      assert.ok((await words('#count')).includes('of '+n+' displays'),choice+' '+await words('#count'));
    }
    await page.selectOption('#code','C');
    assert.match(await words('#count'), /of 600 displays/);
    await page.click('#reset');
    await page.fill('#query','69');
    assert.match(await words('#count'), /of 1 displays/);
    const link = new URL(await page.locator('#list a').getAttribute('href'),location);
    assert.equal(link.hash, '#panel=69');
    assert.ok(fs.existsSync(fileURLToPath(link)));
    await page.fill('#query','1009');
    assert.match(await words('#count'), /No matching/);
    await page.click('#reset');
    for (const width of [375,768,1240]) {
      await page.setViewportSize({width,height:800});
      assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth), true);
    }
    assert.deepEqual(errors,[]);
    assert.deepEqual(requests,[location]);
    assert.equal(await page.evaluate(()=>localStorage.length),0);
    console.log('OK · dashboard controls, subset counts, deep link, offline and responsive layout');
  } finally { await browser.close(); }
})().catch(e=>{ console.error(e); process.exitCode=1; });
