const { chromium } = require('playwright');
(async () => {
  const [htmlPath, outPng, w, h] = process.argv.slice(2);
  const width = parseInt(w || '1440'), height = parseInt(h || '720');
  const browser = await chromium.launch({ args: ['--use-gl=swiftshader', '--enable-webgl', '--ignore-gpu-blocklist'] });
  const page = await browser.newPage({ viewport: { width, height }, deviceScaleFactor: 2 });
  const errs = [];
  page.on('console', m => { if (m.type() === 'error') errs.push(m.text()); });
  page.on('pageerror', e => errs.push('PAGEERROR ' + e.message));
  await page.goto('file://' + htmlPath, { waitUntil: 'load' });
  try { await page.waitForFunction('window.__ready === true', { timeout: 20000 }); }
  catch (e) { console.log('WARN: __ready not set in time'); }
  await page.waitForTimeout(1500); // let WebGL settle
  const el = await page.$('.wrap');
  if (el) await el.screenshot({ path: outPng });
  else await page.screenshot({ path: outPng });
  console.log('shot saved:', outPng);
  if (errs.length) console.log('CONSOLE ERRORS:\n' + errs.slice(0, 15).join('\n'));
  else console.log('no console errors');
  await browser.close();
})();
