#!/usr/bin/env node
/* Render the promo film frame-by-frame from index.html + scene.js and mux the score. */
const path = require('path');
const fs = require('fs');
let chromium;
try { ({ chromium } = require('playwright')); }
catch (e) {
  if (process.env.PLAYWRIGHT_PATH) ({ chromium } = require(process.env.PLAYWRIGHT_PATH));
  else throw new Error('Playwright not found. Run `npm i playwright` or set PLAYWRIGHT_PATH to the playwright package directory.');
}
const { spawn } = require('child_process');

function parseArgs() {
  const a = process.argv.slice(2); const o = { lang: 'zh', out: '', audio: '', start: 0, end: 84, fps: 30, crf: 15, noAudio: false, speed: false };
  for (let i = 0; i < a.length; i++) {
    const k = a[i];
    if (k === '--lang') o.lang = a[++i];
    else if (k === '--out') o.out = a[++i];
    else if (k === '--audio') o.audio = a[++i];
    else if (k === '--start') o.start = parseFloat(a[++i]);
    else if (k === '--end') o.end = parseFloat(a[++i]);
    else if (k === '--fps') o.fps = parseInt(a[++i], 10);
    else if (k === '--crf') o.crf = parseInt(a[++i], 10);
    else if (k === '--no-audio') o.noAudio = true;
    else if (k === '--speed') o.speed = true;
  }
  if (!o.out) o.out = path.join(__dirname, 'out', 'preview_' + o.lang + '.mp4');
  if (!o.audio) o.audio = path.join(__dirname, 'audio', 'score_master.wav');
  return o;
}

(async () => {
  const o = parseArgs();
  const fps = o.fps;
  const f0 = Math.round(o.start * fps), f1 = Math.round(o.end * fps), n = f1 - f0;
  const dur = n / fps;
  fs.mkdirSync(path.dirname(path.resolve(o.out)), { recursive: true });
  const hasAudio = !o.noAudio && fs.existsSync(o.audio);
  const ffArgs = ['-y', '-hide_banner', '-loglevel', 'error', '-f', 'image2pipe', '-framerate', String(fps), '-vcodec', 'mjpeg', '-i', 'pipe:0'];
  if (hasAudio) {
    if (o.start > 0) ffArgs.push('-ss', String(o.start));
    ffArgs.push('-t', String(dur), '-i', o.audio);
  }
  ffArgs.push('-map', '0:v:0');
  if (hasAudio) ffArgs.push('-map', '1:a:0');
  ffArgs.push('-vf', 'scale=in_range=full:in_color_matrix=bt709:out_range=tv:out_color_matrix=bt709,format=yuv420p');
  ffArgs.push('-c:v', 'libx264', '-preset', 'slow', '-crf', String(o.crf), '-profile:v', 'high', '-level', '4.2', '-pix_fmt', 'yuv420p',
    '-x264-params', 'aq-mode=3:deblock=1,1:keyint=60:min-keyint=30:scenecut=0',
    '-color_primaries', 'bt709', '-color_trc', 'bt709', '-colorspace', 'bt709', '-color_range', 'tv');
  if (hasAudio) ffArgs.push('-c:a', 'aac', '-b:a', '320k', '-ar', '48000');
  ffArgs.push('-t', String(dur), '-movflags', '+faststart', o.out);
  const ff = spawn('ffmpeg', ffArgs, { stdio: ['pipe', 'ignore', 'pipe'] });
  let fferr = '';
  ff.stderr.on('data', d => { fferr += d.toString(); });
  ff.stdin.on('error', e => { if (e.code !== 'EPIPE') console.error('ffmpeg stdin error', e.message); });
  const ffDone = new Promise((res, rej) => ff.on('close', code => code === 0 ? res() : rej(new Error('ffmpeg exited ' + code + ': ' + fferr.slice(-800)))));

  const browser = await chromium.launch({ headless: true, channel: 'chrome', args: ['--hide-scrollbars', '--force-color-profile=srgb', '--allow-file-access-from-files', '--disable-background-timer-throttling', '--disable-renderer-backgrounding', '--disable-backgrounding-occluded-windows'] });
  const page = await browser.newPage({ viewport: { width: 1920, height: 1080 }, deviceScaleFactor: 1 });
  page.on('pageerror', e => console.error('PAGEERROR:', e.message));
  await page.goto('file://' + path.join(__dirname, 'index.html') + '?lang=' + o.lang, { waitUntil: 'load' });
  await page.evaluate(async () => {
    await document.fonts.ready;
    await Promise.all(Array.from(document.images).map(im => im.decode ? im.decode().catch(() => {}) : Promise.resolve()));
  });
  await page.waitForTimeout(250);
  const cdp = await page.context().newCDPSession(page);
  const t0 = Date.now();
  for (let f = f0; f < f1; f++) {
    const t = f / fps;
    await page.evaluate(tt => window.renderAt(tt), t);
    const shot = await cdp.send('Page.captureScreenshot', { format: 'jpeg', quality: 96, captureBeyondViewport: false });
    const buf = Buffer.from(shot.data, 'base64');
    if (!ff.stdin.write(buf)) await new Promise(r => ff.stdin.once('drain', r));
    const done = f - f0 + 1;
    if (done % 60 === 0 || done === n) {
      const el = (Date.now() - t0) / 1000;
      console.log(`  [${o.lang}] ${done}/${n}  ${(done / el).toFixed(1)} fps  eta ${((n - done) / (done / el)).toFixed(0)}s`);
    }
  }
  ff.stdin.end();
  await ffDone;
  await browser.close();
  console.log(`done [${o.lang}] -> ${o.out}  (${dur.toFixed(2)}s, ${((Date.now() - t0) / 1000).toFixed(1)}s render)`);
})().catch(e => { console.error(e); process.exit(1); });
