/* Frontier Life Science 1.0 — promo film timeline.
   Every frame is a pure function of t (seconds). No CSS animations, no timers. */
(() => {
'use strict';
const LANG = new URLSearchParams(location.search).get('lang') === 'en' ? 'en' : 'zh';
document.documentElement.lang = LANG === 'zh' ? 'zh-CN' : 'en';
const TKEY = LANG === 'zh' ? 'zh' : 'en';
const q = s => document.querySelector(s);
const qa = s => Array.from(document.querySelectorAll(s));
qa('[data-en]').forEach(el => { const v = el.dataset[TKEY]; el.textContent = (v === undefined || v === null) ? '' : v; });

/* ---------- math ---------- */
const clamp = (x, a = 0, b = 1) => x < a ? a : (x > b ? b : x);
const lerp = (a, b, t) => a + (b - a) * t;
const tw = (t, s, d) => clamp((t - s) / d);
const outExpo = x => { x = clamp(x); return x >= 1 ? 1 : 1 - Math.pow(2, -10 * x); };
const outCubic = x => 1 - Math.pow(1 - clamp(x), 3);
const outQuint = x => 1 - Math.pow(1 - clamp(x), 5);
const inOut = x => { x = clamp(x); return x < .5 ? 4 * x * x * x : 1 - Math.pow(-2 * x + 2, 3) / 2; };
const inCubic = x => Math.pow(clamp(x), 3);
const smooth = (a, b, x) => { const t = clamp((x - a) / (b - a)); return t * t * (3 - 2 * t); };
const sm = x => { x = clamp(x); return x * x * (3 - 2 * x); };
const bell = (t, c, w) => Math.exp(-Math.pow((t - c) / w, 2));
const mod1 = x => ((x % 1) + 1) % 1;

/* ---------- motion helpers ---------- */
function maskLine(el, t, start, opt = {}) {
  const dur = opt.dur ?? .95, exit = opt.exit ?? null, exitDur = opt.exitDur ?? .38, dist = opt.dist ?? 112;
  if (!el) return;
  const pin = outExpo(tw(t, start, dur));
  const pout = exit === null ? 0 : inOut(tw(t, exit, exitDur));
  const y = (1 - pin) * dist - pout * dist;
  el.style.transform = 'translate3d(0,' + y.toFixed(2) + '%,0)';
}
function rise(el, t, start, opt = {}) {
  if (!el) return;
  const dur = opt.dur ?? .82, y0 = opt.y ?? 30, exit = opt.exit ?? null, exitDur = opt.exitDur ?? .36, dy = opt.dy ?? 18;
  const p = outExpo(tw(t, start, dur));
  const qx = exit === null ? 0 : inOut(tw(t, exit, exitDur));
  el.style.opacity = (clamp(tw(t, start, dur * .45)) * (1 - qx)).toFixed(3);
  el.style.transform = 'translate3d(0,' + ((1 - p) * y0 - qx * dy).toFixed(2) + 'px,0)';
}
function fadeIO(el, t, start, end, fi = .6, fo = .4, y0 = 0) {
  if (!el) return;
  const pin = smooth(start, start + fi, t), pout = smooth(end - fo, end, t);
  el.style.opacity = (pin * (1 - pout)).toFixed(3);
  if (y0) el.style.transform = 'translate3d(0,' + ((1 - pin) * y0 - pout * 10).toFixed(2) + 'px,0)';
}
function setBg(sel, t, a, b, o = {}) {
  const el = typeof sel === 'string' ? q(sel) : sel; if (!el) return;
  const p = clamp((t - a) / (b - a));
  const s = lerp(o.s0 ?? 1.06, o.s1 ?? 1.12, p);
  const tx = lerp(o.tx0 ?? 0, o.tx1 ?? 0, p), ty = lerp(o.ty0 ?? 0, o.ty1 ?? 0, p);
  el.style.transform = 'scale(' + s.toFixed(4) + ') translate3d(' + tx.toFixed(3) + '%,' + ty.toFixed(3) + '%,0)';
  if (o.op !== undefined) el.style.opacity = o.op;
}
function moveOrb(sel, t, opt = {}) {
  const el = typeof sel === 'string' ? q(sel) : sel; if (!el) return;
  const ax = opt.ax ?? 36, ay = opt.ay ?? 26, sx = opt.sx ?? .23, sy = opt.sy ?? .19, ph = opt.ph ?? 0, base = opt.base ?? 1;
  const sc = base * (1 + (opt.pulse ?? .06) * Math.sin(t * .42 + ph));
  el.style.transform = 'translate3d(' + (Math.sin(t * sx + ph) * ax).toFixed(2) + 'px,' + (Math.cos(t * sy + ph) * ay).toFixed(2) + 'px,0) scale(' + sc.toFixed(4) + ')';
  if (opt.opacity !== undefined) el.style.opacity = opt.opacity;
}

/* ---------- static content build ---------- */
// 33 tiles
const grid = q('#s3-grid');
const tiles = [];
for (let i = 0; i < 33; i++) {
  const d = document.createElement('div');
  d.className = 'tile';
  d.textContent = String(i + 1).padStart(2, '0');
  grid.appendChild(d); tiles.push(d);
}

// leaderboard rows
const LB = [
  { n: 'gpt-6.2-sol', v: 9, m: .788, c: '#6c5cc4' },
  { n: 'doubao-seed-evolving', v: 8, m: .727, c: '#2f7ea6' },
  { n: 'MiniMax-M4', v: 5, m: .819, c: '#3e9b7a', bestMean: true },
  { n: 'gpt-6.3-astra-xhigh', v: 3, m: .778, c: '#a25b88' },
  { n: 'DeepSeek-V4.1-Flash-1214', v: 3, m: .726, c: '#cd7a3f' },
  { n: 'DeepSeek-V4.1-Flash-1214-high', v: 3, m: .645, c: '#99623a' },
  { n: 'GPT-6-Luna-medium', v: 2, m: .648, c: '#bfa13f' },
  { n: 'Grok-4.7-high', v: 1, m: .761, c: '#5d8a59' },
  { n: 'Kimi-K3.1-Pro', v: 1, m: .675, c: '#406ba3' },
  { n: 'GLM-5.4', v: 1, m: .547, c: '#7d838d' }
];
const plot = q('#s8-plot');
const lbRows = [];
LB.forEach((d, i) => {
  const row = document.createElement('div'); row.className = 'lb-row';
  row.innerHTML = '<span class="lb-rank mono">' + String(i + 1).padStart(2, '0') + '</span>' +
    '<span class="lb-name">' + d.n + '</span>' +
    '<span class="lb-track"><span class="lb-fill" style="background:linear-gradient(90deg,' + d.c + ',' + d.c + 'cc)"></span></span>' +
    '<span class="lb-val"></span><span class="lb-mean mono' + (d.bestMean ? ' best' : '') + '"></span>';
  row.style.top = (i * 56) + 'px';
  plot.appendChild(row);
  lbRows.push({ row, fill: row.querySelector('.lb-fill'), val: row.querySelector('.lb-val'), mean: row.querySelector('.lb-mean'), d });
});
const axisTicks = [0, 2, 4, 6, 8, 10];
const lbGrids = [], lbTicks = [];
axisTicks.forEach(v => {
  const x = 600 + 820 * v / 10;
  const g = document.createElement('div'); g.className = 'lb-grid'; g.style.left = x + 'px'; plot.insertBefore(g, plot.firstChild); lbGrids.push(g);
  const tk = document.createElement('div'); tk.className = 'lb-tick mono'; tk.style.left = x + 'px'; tk.textContent = String(v); q('.lb-wrap').appendChild(tk); lbTicks.push(tk);
});

// grain
(function grain() {
  const c = document.createElement('canvas'); c.width = c.height = 220;
  const ctx = c.getContext('2d'); const img = ctx.createImageData(220, 220); let s = 0x9e3779b9;
  for (let i = 0; i < img.data.length; i += 4) {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    const v = s >>> 24; img.data[i] = img.data[i + 1] = img.data[i + 2] = v; img.data[i + 3] = 255;
  }
  ctx.putImageData(img, 0, 0);
  const el = q('#grain'); el.style.backgroundImage = 'url(' + c.toDataURL('image/png') + ')'; el.style.backgroundSize = '220px 220px';
})();

/* ---------- element cache ---------- */
const byId = id => document.getElementById(id);
const linesOf = sel => qa(sel + ' .in');
const rvOf = el => Array.from(el.querySelectorAll('.rv'));

// cache all masks by explicit selectors in anim functions (fine, DOM is small)
const S = {
  s0: { l1: linesOf('#s0-l1'), l2: linesOf('#s0-l2') },
  s1: { lines: linesOf('#s1-title'), nodes: [byId('s1-n1'), byId('s1-n2'), byId('s1-n3')], conns: [byId('s1-c1'), byId('s1-c2')] },
  s2: { lines: linesOf('#s2-title'), cards: [byId('s2-card1'), byId('s2-card2')] },
  s3: { desc: linesOf('#s3-desc'), rules: linesOf('#s3-rules') },
  s4: { lines: linesOf('#s4-title'), grad: byId('s4-grad'), title: byId('s4-title') },
  s5: { lines: linesOf('#s5-title'), rows: [byId('s5-row1'), byId('s5-row2'), byId('s5-row3')], chips: Array.from(byId('s5-data').children) },
  s6: { lines: linesOf('#s6-title'), b: [byId('s6-b1'), byId('s6-b2')], co: linesOf('#s6-callout'), card: byId('s6-card'), codeLines: Array.from(byId('s6-pane-code').children), repLines: Array.from(byId('s6-pane-report').children) },
  s7: { lines: linesOf('#s7-title'), rings: [byId('s7-r1'), byId('s7-r2'), byId('s7-r3'), byId('s7-r4')], gates: byId('s7-gates'), grows: [byId('s7-g1'), byId('s7-g2'), byId('s7-g3'), byId('s7-g4')], formula: byId('s7-formula'), cap: byId('s7-cap') },
  s8: { lines: linesOf('#s8-title'), insight: byId('s8-insight'), insCount: byId('s8-ins-count') },
  s9: { lines: linesOf('#s9-title'), metrics: [byId('s9-m1'), byId('s9-m2'), byId('s9-m3'), byId('s9-m4')], giant: byId('s9-giant'), big: byId('s9-big'), pfill: byId('s9-pfill'), bottom: byId('s9-bottom') },
  s10: { lines: linesOf('#s10-title'), sub: byId('s10-sub') },
  s11: { lines: linesOf('#s11-h'), title: byId('s11-title'), end: byId('s11-end'), e: [byId('e-1'), byId('e-2'), byId('e-3'), byId('e-4'), byId('e-5'), byId('e-6')] }
};
S.s7.ringCircles = S.s7.rings.map(r => r.querySelector('.ring-fill'));
S.s7.ringNums = S.s7.rings.map(r => r.querySelector('.ring-num'));
S.s9.fillBars = S.s9.metrics.map(m => m.querySelector('.mfill'));
S.s9.nums = S.s9.metrics.map(m => m.querySelector('.metric-num b'));

/* ---------- S0 ---------- */
function animS0(t) {
  setBg('#s0-bg', t, 0, 6, { s0: 1.02, s1: 1.12, tx0: 0, tx1: -1.6, ty0: 0, ty1: -1.0, op: .74 });
  moveOrb('#s0-orb', t, { ax: 30, ay: 22, sx: .21, sy: .17, opacity: (.55 + .2 * bell(t, 3.1, 1.2)).toFixed(3) });
  fadeIO(byId('s0-eyebrow'), t, .32, 5.52, .8, .4, 12);
  maskLine(S.s0.l1[0], t, .5, { dur: 1.0, exit: 2.66, exitDur: .36 });
  maskLine(S.s0.l1[1], t, .63, { dur: 1.0, exit: 2.66, exitDur: .36 });
  maskLine(S.s0.l2[0], t, 3.0, { dur: 1.08, exit: 5.58, exitDur: .34 });
  maskLine(S.s0.l2[1], t, 3.14, { dur: 1.08, exit: 5.58, exitDur: .34 });
  if (S.s0.l2[1]) { S.s0.l2[1].style.backgroundSize = '240% 100%'; S.s0.l2[1].style.backgroundPosition = lerp(82, 12, outExpo(tw(t, 3.1, 2.8))) + '% 0'; }
  rise(byId('s0-cap'), t, 3.5, { dur: .85, y: 14, exit: 5.52, exitDur: .3 });
  // second line fades out slightly earlier in opacity for smooth S1 handoff (mask handles)
}

/* ---------- S1 ---------- */
function animS1(t) {
  setBg('#s1-bg', t, 6, 12, { s0: 1.1, s1: 1.2, tx0: 1.0, tx1: -1.2, ty0: .5, ty1: -.5, op: .84 });
  moveOrb('#s1-orb1', t, { ax: 42, ay: 30, sx: .24, sy: .19, ph: 1.2, opacity: .8 });
  moveOrb('#s1-orb2', t, { ax: 46, ay: 34, sx: .19, sy: .23, ph: 3.1, opacity: .8 });
  rise(byId('s1-eyebrow'), t, 6.08, { dur: .7, y: 12, exit: 11.74, exitDur: .3 });
  maskLine(S.s1.lines[0], t, 6.14, { dur: .95, exit: 11.72, exitDur: .36 });
  maskLine(S.s1.lines[1], t, 6.27, { dur: .95, exit: 11.72, exitDur: .36 });
  const starts = [6.52, 7.12, 7.72];
  S.s1.nodes.forEach((el, i) => {
    const st = starts[i], p = outExpo(tw(t, st, .95)), qx = inOut(tw(t, 11.72, .36));
    const float = Math.sin((t - 6) * 1.05 + i * 1.7) * 3.5;
    el.style.opacity = (clamp(tw(t, st, .35)) * (1 - qx)).toFixed(3);
    el.style.transform = 'perspective(1400px) translate3d(0,' + ((1 - p) * 66 - qx * 24 + float).toFixed(2) + 'px,0) rotateX(' + ((1 - p) * 17).toFixed(2) + 'deg) scale(' + (.94 + .06 * p).toFixed(4) + ')';
  });
  const cstarts = [7.95, 8.2];
  S.s1.conns.forEach((conn, i) => {
    const st = cstarts[i], p = outExpo(tw(t, st, .62)), qx = inOut(tw(t, 11.72, .36));
    conn.style.opacity = (1 - qx).toFixed(3);
    const line = conn.querySelector('.conn-line'); line.style.transform = 'scaleX(' + p.toFixed(4) + ')';
    const flow = conn.querySelector('.conn-flow'); flow.style.opacity = (smooth(st + .45, st + .8, t) * (1 - qx)).toFixed(3);
    flow.style.left = (3 + mod1((t - st - .5) * .55 + i * .35) * 90).toFixed(2) + '%';
    rise(conn.querySelector('.conn-label'), t, st + .28, { dur: .6, y: 8, exit: 11.72, exitDur: .3, dy: 8 });
  });
  rise(byId('s1-bottom'), t, 9.5, { dur: .85, y: 24, exit: 11.68, exitDur: .34 });
}

/* ---------- S2 ---------- */
function animS2(t) {
  moveOrb('#s2-orb1', t, { ax: 46, ay: 32, sx: .22, sy: .18, ph: .6, opacity: .9 });
  moveOrb('#s2-orb2', t, { ax: 50, ay: 36, sx: .18, sy: .22, ph: 2.4, opacity: .9 });
  rise(byId('s2-eyebrow'), t, 12.04, { dur: .7, y: 10, exit: 16.4, exitDur: .3 });
  maskLine(S.s2.lines[0], t, 12.05, { dur: .9, exit: 16.38, exitDur: .35 });
  maskLine(S.s2.lines[1], t, 12.17, { dur: .9, exit: 16.38, exitDur: .35 });
  const starts = [12.28, 12.55];
  S.s2.cards.forEach((card, i) => {
    const st = starts[i], p = outExpo(tw(t, st, .95)), qx = inOut(tw(t, 16.34, .36));
    const sign = i === 0 ? -1 : 1;
    card.style.opacity = (clamp(tw(t, st, .35)) * (1 - qx)).toFixed(3);
    card.style.transform = 'perspective(1700px) translate3d(0,' + ((1 - p) * 72 - qx * 22).toFixed(2) + 'px,0) rotateY(' + (sign * (1 - p) * 9).toFixed(2) + 'deg) rotateX(' + ((1 - p) * 3).toFixed(2) + 'deg) scale(' + (.94 + .06 * p).toFixed(4) + ')';
    const rv = rvOf(card);
    // title, copy, 3 tags
    rise(rv[0], t, st + .3, { dur: .75, y: 24, exit: 16.34, exitDur: .3, dy: 12 });
    rise(rv[1], t, st + .48, { dur: .78, y: 22, exit: 16.34, exitDur: .3, dy: 12 });
    for (let k = 2; k < rv.length; k++) rise(rv[k], t, st + .68 + (k - 2) * .08, { dur: .65, y: 14, exit: 16.34, exitDur: .28, dy: 8 });
    const sweep = card.querySelector('.sweep'); sweep.style.left = (mod1(t * .2 + i * .5) * 112 - 6).toFixed(2) + '%';
  });
  rise(byId('s2-bottom'), t, 14.5, { dur: .8, y: 20, exit: 16.34, exitDur: .32 });
}

/* ---------- S3 ---------- */
function animS3(t) {
  moveOrb('#s3-orb1', t, { ax: 44, ay: 30, sx: .2, sy: .17, ph: .8 });
  moveOrb('#s3-orb2', t, { ax: 48, ay: 34, sx: .17, sy: .21, ph: 2.7 });
  rise(byId('s3-eyebrow'), t, 16.94, { dur: .7, y: 10, exit: 21.16, exitDur: .3 });
  const numEl = byId('s3-num');
  const cnt = outExpo(tw(t, 16.92, 1.15));
  const n = Math.min(33, Math.floor(33 * cnt + 0.00001));
  numEl.textContent = String(n);
  const pn = outExpo(tw(t, 16.9, 1.05)), qn = inOut(tw(t, 21.12, .36));
  numEl.style.opacity = (clamp(tw(t, 16.9, .35)) * (1 - qn)).toFixed(3);
  numEl.style.transform = 'translate3d(0,' + ((1 - pn) * 34 - qn * 24).toFixed(2) + 'px,0) scale(' + (.94 + .06 * pn).toFixed(4) + ')';
  maskLine(S.s3.desc[0], t, 17.1, { dur: .95, exit: 21.12, exitDur: .34 });
  maskLine(S.s3.desc[1], t, 17.23, { dur: .95, exit: 21.12, exitDur: .34 });
  for (let i = 0; i < tiles.length; i++) {
    const el = tiles[i], ls = 16.96 + i * 0.026;
    const p = outExpo(tw(t, ls, .62)), gl = bell(t, ls + .4, .24), qx = inOut(tw(t, 21.08, .32));
    const on = gl > .28;
    el.style.opacity = (clamp(tw(t, ls, .3)) * (1 - qx)).toFixed(3);
    el.style.transform = 'perspective(900px) translate3d(0,' + ((1 - p) * 30 - qx * 18).toFixed(2) + 'px,0) rotateX(' + ((1 - p) * 36).toFixed(2) + 'deg) scale(' + (.82 + .18 * p + gl * .06).toFixed(4) + ')';
    el.style.color = on ? '#ffffff' : 'rgba(11,13,18,.66)';
    el.style.background = on ? 'linear-gradient(135deg,#0b0d12,#12403b)' : 'rgba(255,255,255,.82)';
    el.style.borderColor = on ? 'rgba(124,245,208,.55)' : 'rgba(11,13,18,.065)';
    el.style.boxShadow = on ? '0 14px 30px rgba(8,40,36,' + (.16 + .24 * gl).toFixed(3) + '),0 0 0 rgba(0,0,0,0)' : '0 8px 22px rgba(15,23,42,.06),inset 0 1px 0 rgba(255,255,255,.9)';
  }
  maskLine(S.s3.rules[0], t, 17.95, { dur: .9, exit: 21.12, exitDur: .34 });
  maskLine(S.s3.rules[1], t, 18.08, { dur: .9, exit: 21.12, exitDur: .34 });
  rise(byId('s3-cap'), t, 18.42, { dur: .75, y: 14, exit: 21.1, exitDur: .3, dy: 10 });
  rise(byId('s3-note'), t, 18.68, { dur: .8, y: 20, exit: 21.1, exitDur: .3 });
}

/* ---------- S4 title ---------- */
function animS4(t) {
  setBg('#s4-bg', t, 21.6, 28.8, { s0: 1.06, s1: 1.14, tx0: .8, tx1: -.4, ty0: 0, ty1: 0, op: .97 });
  const pulse = 1 + .07 * bell(t, 22.3, 1.1);
  moveOrb('#s4-orb', t, { ax: 28, ay: 20, sx: .2, sy: .16, ph: .4, base: pulse, opacity: (.42 + .22 * bell(t, 22.0, 1.4)).toFixed(3) });
  rise(byId('s4-eyebrow'), t, 21.66, { dur: .8, y: 14 });
  maskLine(S.s4.lines[0], t, 21.8, { dur: 1.15 });
  maskLine(S.s4.lines[1], t, 21.96, { dur: 1.15 });
  if (S.s4.grad) { S.s4.grad.style.backgroundSize = '240% 100%'; S.s4.grad.style.backgroundPosition = lerp(86, 14, outExpo(tw(t, 22.1, 2.4))) + '% 0'; }
  S.s4.title.style.transform = 'translate3d(0,' + (Math.sin((t - 22) * .6) * 2.5).toFixed(2) + 'px,0)';
  rise(byId('s4-meta'), t, 22.4, { dur: .85, y: 24 });
  rise(byId('s4-tagline'), t, 22.72, { dur: .9, y: 28 });
  rise(byId('s4-sub'), t, 23.02, { dur: .85, y: 18 });
}

/* ---------- S5 task anatomy ---------- */
function animS5(t) {
  setBg('#s5-bg', t, 28.8, 36, { s0: 1.09, s1: 1.03, tx0: 1.4, tx1: 0, ty0: 0, ty1: 0, op: 1 });
  moveOrb('#s5-orb', t, { ax: 36, ay: 24, sx: .2, sy: .17, ph: 1.1 });
  rise(byId('s5-eyebrow'), t, 28.94, { dur: .75, y: 10, exit: 35.82, exitDur: .3 });
  maskLine(S.s5.lines[0], t, 28.98, { dur: .95, exit: 35.8, exitDur: .36 });
  maskLine(S.s5.lines[1], t, 29.1, { dur: .95, exit: 35.8, exitDur: .36 });
  rise(byId('s5-sub'), t, 29.42, { dur: .85, y: 24, exit: 35.8, exitDur: .34 });
  const starts = [29.78, 30.05, 30.32];
  S.s5.rows.forEach((row, i) => {
    const st = starts[i], p = outExpo(tw(t, st, .85)), qx = inOut(tw(t, 35.78, .34));
    row.style.opacity = (clamp(tw(t, st, .35)) * (1 - qx)).toFixed(3);
    row.style.transform = 'translate3d(' + ((1 - p) * -48 - qx * 20).toFixed(2) + 'px,' + ((1 - p) * 12).toFixed(2) + 'px,0) scale(' + (.97 + .03 * p).toFixed(4) + ')';
  });
  const badge = byId('s5-badge');
  { const st = 30.55, p = outExpo(tw(t, st, .85)), qx = inOut(tw(t, 35.78, .34));
    badge.style.opacity = (clamp(tw(t, st, .35)) * (1 - qx)).toFixed(3);
    badge.style.transform = 'translate3d(0,' + ((1 - p) * -18 - qx * 14 + Math.sin((t - 30) * .9) * 2.5).toFixed(2) + 'px,0) scale(' + (.9 + .1 * p).toFixed(4) + ')'; }
  S.s5.chips.forEach((chip, i) => {
    const st = (i === 0) ? 31.72 : 31.86 + (i - 1) * 0.07;
    rise(chip, t, st, { dur: .7, y: 18, exit: 35.8, exitDur: .3, dy: 10 });
  });
}

/* ---------- S6 code ---------- */
function animS6(t) {
  moveOrb('#s6-orb1', t, { ax: 40, ay: 28, sx: .2, sy: .17, ph: .3 });
  moveOrb('#s6-orb2', t, { ax: 34, ay: 24, sx: .18, sy: .21, ph: 2.2 });
  rise(byId('s6-eyebrow'), t, 36.04, { dur: .7, y: 10, exit: 42.78, exitDur: .3 });
  maskLine(S.s6.lines[0], t, 36.07, { dur: .92, exit: 42.76, exitDur: .36 });
  maskLine(S.s6.lines[1], t, 36.19, { dur: .92, exit: 42.76, exitDur: .36 });
  rise(byId('s6-sub'), t, 36.58, { dur: .85, y: 22, exit: 42.76, exitDur: .34 });
  rise(S.s6.b[0], t, 36.9, { dur: .8, y: 18, exit: 42.76, exitDur: .32, dy: 12 });
  rise(S.s6.b[1], t, 37.12, { dur: .8, y: 18, exit: 42.76, exitDur: .34, dy: 12 });
  // callout
  const coBar = q('#s6-callout .co-bar');
  coBar.style.transform = 'scaleY(' + outExpo(tw(t, 40.0, .7)).toFixed(4) + ')';
  coBar.style.opacity = (clamp(tw(t, 40.0, .25)) * (1 - inOut(tw(t, 42.76, .3)))).toFixed(3);
  maskLine(S.s6.co[0], t, 40.05, { dur: .9, exit: 42.76, exitDur: .34 });
  maskLine(S.s6.co[1], t, 40.17, { dur: .9, exit: 42.76, exitDur: .34 });
  rise(q('#s6-callout .co-src'), t, 40.42, { dur: .75, y: 12, exit: 42.72, exitDur: .28, dy: 8 });
  // card
  const st = 36.22, p = outExpo(tw(t, st, .98)), qx = inOut(tw(t, 42.72, .38));
  const float = Math.sin((t - 36) * .8) * 5;
  S.s6.card.style.opacity = (clamp(tw(t, st, .35)) * (1 - qx)).toFixed(3);
  S.s6.card.style.transform = 'perspective(1800px) translate3d(0,' + ((1 - p) * 86 - qx * 26 + float).toFixed(2) + 'px,0) rotateY(' + (-7 + 7 * p - 1.4).toFixed(2) + 'deg) rotateX(' + (2.2 * (1 - p) + .4).toFixed(2) + 'deg) scale(' + (.9 + .1 * p).toFixed(4) + ')';
  const glow = byId('s6-glow');
  glow.style.opacity = (.78 * p * (1 - qx)).toFixed(3);
  glow.style.transform = 'translate3d(' + (Math.sin((t - 36) * .7) * 16).toFixed(2) + 'px,' + (Math.cos((t - 36) * .5) * 12).toFixed(2) + 'px,0) scale(' + (.95 + .05 * Math.sin((t - 36) * .6)).toFixed(4) + ')';
  // terminal lines
  S.s6.codeLines.forEach((el, i) => {
    const ls = 36.72 + i * 0.285, pp = outExpo(tw(t, ls, .3));
    el.style.opacity = Math.min(1, tw(t, ls, .18)).toFixed(3);
    el.style.transform = 'translate3d(0,' + ((1 - pp) * 10).toFixed(2) + 'px,0)';
  });
  const sw = 39.62;
  const cFade = 1 - smooth(sw - .1, sw + .16, t), rFade = smooth(sw + .06, sw + .32, t);
  const paneC = byId('s6-pane-code'), paneR = byId('s6-pane-report');
  paneC.style.opacity = cFade.toFixed(3); paneC.style.transform = 'translate3d(0,' + (-12 * (1 - cFade)).toFixed(2) + 'px,0)';
  paneR.style.opacity = rFade.toFixed(3); paneR.style.transform = 'translate3d(0,' + (14 * (1 - rFade)).toFixed(2) + 'px,0)';
  byId('s6-tab-code').classList.toggle('active', t < sw);
  byId('s6-tab-report').classList.toggle('active', t >= sw);
  S.s6.repLines.forEach((el, i) => {
    const isFoot = el.classList.contains('rl-foot');
    const ls = isFoot ? 40.42 : 39.84 + i * 0.078;
    const pp = outExpo(tw(t, ls, .45));
    el.style.opacity = (clamp(tw(t, ls, .22)) * rFade).toFixed(3);
    el.style.transform = 'translate3d(0,' + ((1 - pp) * 12).toFixed(2) + 'px,0)';
  });
}

/* ---------- S7 reward ---------- */
const RING_C = 2 * Math.PI * 64;
function animS7(t) {
  setBg('#s7-bg', t, 43.2, 50.4, { s0: 1.16, s1: 1.26, tx0: .6, tx1: -.6, ty0: 0, ty1: 0, op: .5 });
  moveOrb('#s7-orb1', t, { ax: 44, ay: 30, sx: .2, sy: .17, ph: .5, opacity: .85 });
  moveOrb('#s7-orb2', t, { ax: 38, ay: 28, sx: .18, sy: .22, ph: 2.1, opacity: .8 });
  rise(byId('s7-eyebrow'), t, 43.28, { dur: .7, y: 10, exit: 50.16, exitDur: .3 });
  maskLine(S.s7.lines[0], t, 43.34, { dur: .95, exit: 50.14, exitDur: .36 });
  maskLine(S.s7.lines[1], t, 43.46, { dur: .95, exit: 50.14, exitDur: .36 });
  rise(byId('s7-side'), t, 43.64, { dur: .9, y: 26, exit: 50.14, exitDur: .34 });
  const weights = [.40, .35, .15, .10], starts = [44.22, 44.52, 44.82, 45.12];
  S.s7.rings.forEach((item, i) => {
    const st = starts[i], p = outExpo(tw(t, st, .85)), qx = inOut(tw(t, 50.12, .32));
    item.style.opacity = (clamp(tw(t, st, .3)) * (1 - qx)).toFixed(3);
    item.style.transform = 'translate3d(0,' + ((1 - p) * 28 - qx * 14).toFixed(2) + 'px,0) scale(' + (.94 + .06 * p).toFixed(4) + ')';
    const fill = outExpo(tw(t, st + .28, 1.05));
    S.s7.ringCircles[i].style.strokeDashoffset = (RING_C * (1 - weights[i] * fill)).toFixed(2);
    S.s7.ringNums[i].textContent = Math.round(weights[i] * 100 * fill) + '%';
  });
  rise(S.s7.formula, t, 45.52, { dur: .85, y: 18, exit: 50.12, exitDur: .3, dy: 10 });
  rise(S.s7.cap, t, 45.82, { dur: .8, y: 14, exit: 50.12, exitDur: .3, dy: 10 });
  { const st = 46.08, p = outExpo(tw(t, st, .88)), qx = inOut(tw(t, 50.12, .32));
    S.s7.gates.style.opacity = (clamp(tw(t, st, .35)) * (1 - qx)).toFixed(3);
    S.s7.gates.style.transform = 'translate3d(0,' + ((1 - p) * 42 - qx * 16).toFixed(2) + 'px,0) scale(' + (.94 + .06 * p).toFixed(4) + ')'; }
  [46.3, 46.45, 46.6, 46.85].forEach((st, i) => rise(S.s7.grows[i], t, st, { dur: .72, y: 14, exit: 50.1, exitDur: .28, dy: 8 }));
}

/* ---------- S8 leaderboard ---------- */
function animS8(t) {
  moveOrb('#s8-orb1', t, { ax: 40, ay: 28, sx: .2, sy: .17, ph: 1.4 });
  moveOrb('#s8-orb2', t, { ax: 36, ay: 26, sx: .18, sy: .21, ph: 3.0 });
  rise(byId('s8-eyebrow'), t, 50.46, { dur: .7, y: 8, exit: 58.2, exitDur: .3 });
  maskLine(S.s8.lines[0], t, 50.5, { dur: .9, exit: 58.18, exitDur: .36 });
  maskLine(S.s8.lines[1], t, 50.62, { dur: .9, exit: 58.18, exitDur: .36 });
  const qExit = inOut(tw(t, 58.16, .34));
  // insight card
  { const st = 54.85, p = outExpo(tw(t, st, .92));
    S.s8.insight.style.opacity = (clamp(tw(t, st, .35)) * (1 - qExit)).toFixed(3);
    S.s8.insight.style.transform = 'translate3d(0,' + ((1 - p) * 28 - qExit * 16 + Math.sin((t - 55) * .8) * 2.2).toFixed(2) + 'px,0) scale(' + (.92 + .08 * p).toFixed(4) + ')';
    S.s8.insCount.textContent = String(Math.round(36 * outExpo(tw(t, st + .12, .95)))); }
  // header / axis / note
  const fadeChrome = sm(tw(t, 50.68, .55)) * (1 - qExit);
  q('.lb-head').style.opacity = fadeChrome.toFixed(3);
  q('.s8-note').style.opacity = fadeChrome.toFixed(3);
  lbTicks.forEach(el => { el.style.opacity = fadeChrome.toFixed(3); });
  lbGrids.forEach(el => { el.style.opacity = (fadeChrome * .8).toFixed(3); });
  // rows
  lbRows.forEach((r, i) => {
    const st = 50.82 + i * 0.235;
    const p = outExpo(tw(t, st, .6)), pb = outExpo(tw(t, st + .08, 1.0));
    r.row.style.opacity = (clamp(tw(t, st, .32)) * (1 - qExit)).toFixed(3);
    r.row.style.transform = 'translate3d(0,' + ((1 - p) * 16 - qExit * 12).toFixed(2) + 'px,0)';
    const frac = r.d.v / 10 * pb;
    r.fill.style.transform = 'scaleX(' + frac.toFixed(5) + ')';
    r.val.textContent = Math.round(r.d.v * pb) + '/33';
    r.val.style.left = (600 + 820 * frac + 14).toFixed(2) + 'px';
    r.val.style.opacity = sm(tw(t, st + .22, .35)).toFixed(3);
    r.mean.textContent = (r.d.m * pb).toFixed(3);
    r.mean.style.opacity = sm(tw(t, st + .42, .4)).toFixed(3);
    r.mean.style.transform = 'translate3d(' + ((1 - outExpo(tw(t, st + .42, .6))) * 8).toFixed(2) + 'px,0,0)';
  });
}

/* ---------- S9 the gap ---------- */
function animS9(t) {
  setBg('#s9-bg', t, 58.8, 66, { s0: 1.07, s1: 1.14, tx0: 1.0, tx1: 0, ty0: 0, ty1: 0, op: .86 });
  moveOrb('#s9-orb1', t, { ax: 34, ay: 24, sx: .22, sy: .18, ph: .9, opacity: (.7 + .25 * bell(t, 61.6, 1.2)).toFixed(3) });
  rise(byId('s9-eyebrow'), t, 58.88, { dur: .7, y: 10, exit: 65.38, exitDur: .3 });
  maskLine(S.s9.lines[0], t, 58.92, { dur: .95, exit: 65.36, exitDur: .36 });
  maskLine(S.s9.lines[1], t, 59.04, { dur: .95, exit: 65.36, exitDur: .36 });
  const targets = [3.92, 4.90, 3.35, 3.44], starts = [59.16, 59.3, 59.46, 59.6];
  S.s9.metrics.forEach((cell, i) => {
    const st = starts[i], p = outExpo(tw(t, st, .95)), qx = inOut(tw(t, 65.34, .34));
    cell.style.opacity = (clamp(tw(t, st, .32)) * (1 - qx)).toFixed(3);
    cell.style.transform = 'translate3d(0,' + ((1 - p) * 24 - qx * 14).toFixed(2) + 'px,0)';
    S.s9.nums[i].textContent = (targets[i] * p).toFixed(2);
    S.s9.fillBars[i].style.transform = 'scaleX(' + (targets[i] / 5 * p).toFixed(5) + ')';
  });
  { const st = 61.15, p = outExpo(tw(t, st, .98)), qx = inOut(tw(t, 65.34, .34));
    S.s9.giant.style.opacity = (clamp(tw(t, st, .35)) * (1 - qx)).toFixed(3);
    S.s9.giant.style.transform = 'translate3d(0,' + ((1 - p) * 44 - qx * 18).toFixed(2) + 'px,0) scale(' + (.95 + .05 * p).toFixed(4) + ')';
    S.s9.big.textContent = String(Math.round(36 * outExpo(tw(t, st + .08, 1.0))));
    S.s9.pfill.style.transform = 'scaleX(' + (.1090909 * outExpo(tw(t, st + .18, 1.05))).toFixed(5) + ')'; }
  rise(S.s9.bottom, t, 63.95, { dur: .9, y: 26, exit: 65.36, exitDur: .34 });
}

/* ---------- S10 the standard ---------- */
function animS10(t) {
  setBg('#s10-bg', t, 66, 70.8, { s0: 1.09, s1: 1.2, tx0: 1.4, tx1: -.8, ty0: 0, ty1: 0, op: 1 });
  const glow = .32 + .2 * (bell(t, 66.5, .7) + bell(t, 67.3, .7) + bell(t, 68.1, .8));
  moveOrb('#s10-orb', t, { ax: 30, ay: 22, sx: .2, sy: .16, ph: .2, opacity: glow.toFixed(3) });
  maskLine(S.s10.lines[0], t, 66.14, { dur: 1.0 });
  maskLine(S.s10.lines[1], t, 66.94, { dur: 1.0 });
  maskLine(S.s10.lines[2], t, 67.74, { dur: 1.0 });
  rise(S.s10.sub, t, 68.74, { dur: .9, y: 22 });
}

/* ---------- S11 finale ---------- */
function animS11(t) {
  setBg('#s11-bg', t, 70.8, 84, { s0: 1.04, s1: 1.16, tx0: .6, tx1: -1.1, ty0: 0, ty1: 0, op: 1 });
  moveOrb('#s11-orb1', t, { ax: 30, ay: 22, sx: .2, sy: .16, ph: .5, opacity: (.45 + .18 * bell(t, 71.2, 1.2)).toFixed(3) });
  moveOrb('#s11-orb2', t, { ax: 26, ay: 20, sx: .18, sy: .2, ph: 2.0, opacity: (.18 + .12 * sm(tw(t, 77.4, 2.0))).toFixed(3) });
  // title phase
  const qTitle = inOut(tw(t, 77.05, .5));
  S.s11.title.style.opacity = (1 - qTitle).toFixed(3);
  S.s11.title.style.transform = 'translate3d(0,' + (-qTitle * 46).toFixed(2) + 'px,0) scale(' + (1 - .02 * qTitle).toFixed(4) + ')';
  rise(byId('s11-eyebrow'), t, 70.96, { dur: .8, y: 14 });
  maskLine(S.s11.lines[0], t, 71.02, { dur: 1.08 });
  maskLine(S.s11.lines[1], t, 71.16, { dur: 1.08 });
  if (S.s11.lines[1]) { S.s11.lines[1].style.backgroundSize = '240% 100%'; S.s11.lines[1].style.backgroundPosition = lerp(86, 14, outExpo(tw(t, 71.35, 2.4))) + '% 0'; }
  byId('s11-h').style.transform = 'translate3d(0,' + (Math.sin((t - 71) * .6) * 2.4).toFixed(2) + 'px,0)';
  rise(byId('s11-meta'), t, 71.6, { dur: .85, y: 24 });
  rise(byId('s11-tag'), t, 71.9, { dur: .9, y: 28 });
  rise(byId('s11-sub'), t, 72.18, { dur: .85, y: 18 });
  // end card phase
  const eStart = 77.4;
  const qveil = sm(tw(t, 77.22, .85));
  const veilEl = byId('s11-endveil'); if (veilEl) veilEl.style.opacity = (qveil * .94).toFixed(3);
  S.s11.end.style.opacity = sm(tw(t, eStart, .5)).toFixed(3);
  const starts = [77.52, 77.62, 77.92, 78.18, 78.55, 78.8];
  const opts = [{ dur: .8, y: 14 }, { dur: 1.05, y: 38 }, { dur: .85, y: 20 }, { dur: .95, y: 30 }, { dur: .8, y: 16 }, { dur: .8, y: 14 }];
  S.s11.e.forEach((el, i) => rise(el, t, starts[i], opts[i]));
  const urlInner = S.s11.e[3].querySelector('.end-url');
  if (urlInner) {
    const pulse = 1 + .012 * Math.sin((t - 78.6) * 1.5) * sm(tw(t, 78.5, .8));
    urlInner.style.transform = 'scale(' + pulse.toFixed(4) + ')';
    urlInner.style.boxShadow = '0 34px 90px rgba(0,0,0,.42),inset 0 1px 0 rgba(255,255,255,.18),0 0 ' + (70 + 22 * Math.sin((t - 78.4) * 1.1)).toFixed(1) + 'px rgba(124,245,208,.14)';
  }
}

/* ---------- scene table ---------- */
const SCENES = [
  { id: 's0', a: 0, b: 6, fn: animS0, theme: 'dark' },
  { id: 's1', a: 6, b: 12, fn: animS1, theme: 'dark' },
  { id: 's2', a: 12, b: 16.8, fn: animS2, theme: 'dark' },
  { id: 's3', a: 16.8, b: 21.6, fn: animS3, theme: 'light' },
  { id: 's4', a: 21.6, b: 28.8, fn: animS4, theme: 'dark' },
  { id: 's5', a: 28.8, b: 36, fn: animS5, theme: 'light' },
  { id: 's6', a: 36, b: 43.2, fn: animS6, theme: 'light' },
  { id: 's7', a: 43.2, b: 50.4, fn: animS7, theme: 'dark' },
  { id: 's8', a: 50.4, b: 58.8, fn: animS8, theme: 'light' },
  { id: 's9', a: 58.8, b: 66, fn: animS9, theme: 'dark' },
  { id: 's10', a: 66, b: 70.8, fn: animS10, theme: 'dark' },
  { id: 's11', a: 70.8, b: 84, fn: animS11, theme: 'dark' }
];
SCENES.forEach((sc, i) => { sc.el = byId(sc.id); sc.first = i === 0; sc.last = i === SCENES.length - 1; });
const TOTAL = 84.0;

function isDark(t) {
  for (const sc of SCENES) if (t >= sc.a && t < sc.b) return sc.theme === 'dark';
  return true;
}

/* ---------- dust & overlays ---------- */
const dustEl = byId('dust'), dctx = dustEl.getContext('2d');
const DP = []; let sd = 0x51ed270b;
const rnd = () => { sd = (Math.imul(sd, 1664525) + 1013904223) >>> 0; return sd / 4294967296; };
for (let i = 0; i < 88; i++) DP.push({ x: rnd() * 1920, y: rnd() * 1080, r: .7 + rnd() * rnd() * 3.1, a: .07 + rnd() * .32, vx: (rnd() - .5) * 13, vy: 4 + rnd() * 20, w: .25 + rnd() * .8, ph: rnd() * 6.283, amp: 5 + rnd() * 24, tw: .35 + rnd() * .75, k: i % 4 });
function drawDust(t) {
  dctx.clearRect(0, 0, 1920, 1080);
  if (!isDark(t)) return;
  for (const p of DP) {
    const x = mod1((p.x + p.vx * t + Math.sin(t * p.w + p.ph) * p.amp) / 1920) * 1920;
    const y = mod1((p.y - p.vy * t) / 1080) * 1080;
    const a = p.a * (.55 + .45 * Math.sin(t * p.tw + p.ph));
    if (a <= .006) continue;
    dctx.globalAlpha = a;
    dctx.fillStyle = p.k === 0 ? '#ffe2b8' : (p.k === 1 ? '#bff7ff' : '#c9fff0');
    dctx.beginPath(); dctx.arc(x, y, p.r, 0, 6.2832); dctx.fill();
    if (p.r > 2.2) { dctx.globalAlpha = a * .22; dctx.beginPath(); dctx.arc(x, y, p.r * 3.4, 0, 6.2832); dctx.fill(); }
  }
  dctx.globalAlpha = 1;
}
const FLASHES = [[16.8, .34], [21.6, .28], [28.8, .30], [43.2, .16], [50.4, .32], [58.8, .18], [70.8, .20], [77.2, .10]];
function updateOverlays(t) {
  const dark = isDark(t);
  dustEl.style.opacity = dark ? '.85' : '0';
  byId('vignette').style.opacity = dark ? '.56' : '.16';
  let fl = 0;
  for (const [p, amp] of FLASHES) { const v = amp * Math.exp(-Math.pow((t - p) / .16, 2)); if (v > fl) fl = v; }
  byId('flash').style.opacity = fl.toFixed(3);
  byId('fade').style.opacity = Math.max(1 - smooth(.0, 1.15, t), smooth(82.55, 83.9, t)).toFixed(3);
}

/* ---------- main render ---------- */
function renderAt(t) {
  t = Math.max(0, Math.min(TOTAL, t));
  for (const sc of SCENES) {
    const vis = t >= sc.a - 0.95 && t <= sc.b + 0.95;
    if (!vis) { sc.el.style.visibility = 'hidden'; continue; }
    sc.el.style.visibility = 'visible';
    let alpha = 1, scale = 1, blur = 0;
    if (!sc.first && t < sc.a + .36) {
      const p = outExpo(tw(t, sc.a - .18, .5));
      alpha *= p; scale = lerp(.972, 1, p); blur = (1 - p) * 10;
    }
    if (!sc.last && t > sc.b - .26) {
      const qx = inOut(tw(t, sc.b - .22, .5));
      alpha *= (1 - qx); scale = 1 + qx * .028; blur = qx * 9;
    }
    sc.el.style.opacity = alpha.toFixed(3);
    sc.el.style.transform = 'scale(' + scale.toFixed(5) + ')';
    sc.el.style.filter = blur > .06 ? 'blur(' + blur.toFixed(2) + 'px)' : 'none';
    sc.fn(t);
  }
  drawDust(t);
  updateOverlays(t);
}
window.renderAt = renderAt;
window.TOTAL = TOTAL;
window.LANG = LANG;
renderAt(0);
})();
