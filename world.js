/* World: terrain, buildings, trees, wires. Pure data + geometry queries, no drawing.
   Frame: ENU metres. x east, y north, z up. Origin = home pad. */
(function (root) {
'use strict';
const SIZE = 2400, N = 480, CELL = SIZE / N, HALF = SIZE / 2;

function rng(seed) { let a = seed >>> 0; return () => { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
const clamp = (v, a, b) => v < a ? a : v > b ? b : v;
const sstep = (a, b, x) => { const t = clamp((x - a) / (b - a), 0, 1); return t * t * (3 - 2 * t); };
const lerp = (a, b, t) => a + (b - a) * t;

function makeNoise(seed) {
  const r = rng(seed), p = new Uint8Array(512), v = new Float32Array(256);
  for (let i = 0; i < 256; i++) { p[i] = i; v[i] = r() * 2 - 1; }
  for (let i = 255; i > 0; i--) { const j = r() * (i + 1) | 0, t = p[i]; p[i] = p[j]; p[j] = t; }
  for (let i = 0; i < 256; i++) p[i + 256] = p[i];
  const n2 = (x, y) => {
    const xi = Math.floor(x), yi = Math.floor(y), fx = x - xi, fy = y - yi, X = xi & 255, Y = yi & 255;
    const u = fx * fx * fx * (fx * (fx * 6 - 15) + 10), w = fy * fy * fy * (fy * (fy * 6 - 15) + 10);
    const a = v[p[p[X] + Y]], b = v[p[p[X + 1 & 255] + Y]], c = v[p[p[X] + (Y + 1 & 255)]], d = v[p[p[X + 1 & 255] + (Y + 1 & 255)]];
    return lerp(lerp(a, b, u), lerp(c, d, u), w);
  };
  return (x, y, o = 4) => { let s = 0, a = 1, f = 1, m = 0; for (let i = 0; i < o; i++) { s += a * n2(x * f + i * 17.3, y * f - i * 9.1); m += a; a *= .5; f *= 2.03; } return s / m; };
}

/* race course around the pad: x, y, heading in degrees, height of the opening's centre above ground */
const COURSE = [[2, 32, 75, 3], [30, 56, 12, 3.4], [72, 44, -55, 4.6], [92, -4, -95, 3], [78, -52, -130, 6.5], [38, -82, 178, 3], [-4, -76, 150, 3], [-36, -44, 108, 5], [-34, -2, 62, 3]];
const riverX = y => 300 + 110 * Math.sin(y / 310 + .6) + 38 * Math.sin(y / 127);
const RIVER_BED = -62, WATER_Z = -60.2;

function create(seed = 7) {
  const fbm = makeNoise(seed), R = rng(seed * 101 + 3);
  // --- terrain -------------------------------------------------------------
  function raw(x, y) {
    const r = Math.hypot(x, y);
    let h = 9 * fbm(x / 420, y / 420, 5) + 1.2 * fbm(x / 45, y / 45, 3);
    h += 185 * sstep(480, 1180, -x) * (.62 + .38 * fbm(x / 260 + 9, y / 260, 5));
    h += 120 * sstep(640, 1180, y) * (.6 + .5 * fbm(x / 230, y / 230 + 5, 5)) * sstep(-260, 40, Math.abs(x - riverX(y)) - 120);
    h += 34 * sstep(520, 1150, x) * (.7 + .6 * fbm(x / 300 - 4, y / 300, 4));
    // calm ground for town, orchard, solar farm, village
    const town = sstep(420, 260, Math.hypot((x + 150) / 1.15, y - 380)), vill = sstep(230, 130, Math.hypot(x - 660, y - 30));
    h = lerp(h, 5 + 2.5 * fbm(x / 300, y / 300, 2), town * .9);
    h = lerp(h, 8, vill * .85);
    h = lerp(h, 0, sstep(130, 38, r));
    // gorge
    const d = Math.abs(x - riverX(y)) + 10 * fbm(x / 60, y / 60, 3);
    const g = 1 - sstep(26, 128, d);
    h = lerp(h, RIVER_BED + 3.2 * sstep(9, 22, d) + 1.2 * fbm(x / 20, y / 20, 2) * sstep(12, 24, d), Math.pow(g, .8));
    return h;
  }
  const H = new Float32Array((N + 1) * (N + 1));
  for (let j = 0; j <= N; j++) for (let i = 0; i <= N; i++) H[j * (N + 1) + i] = raw(i * CELL - HALF, j * CELL - HALF);

  function height(x, y) {
    let fx = clamp((x + HALF) / CELL, 0, N - 1e-6), fy = clamp((y + HALF) / CELL, 0, N - 1e-6);
    const i = fx | 0, j = fy | 0; fx -= i; fy -= j;
    const k = j * (N + 1) + i, a = H[k], b = H[k + 1], c = H[k + N + 1], d = H[k + N + 2];
    return fx + fy < 1 ? a + (b - a) * fx + (c - a) * fy : d + (c - d) * (1 - fx) + (b - d) * (1 - fy); // same split as the drawn mesh
  }
  function normal(x, y, o) {
    const e = 1.5, dx = (height(x + e, y) - height(x - e, y)) / (2 * e), dy = (height(x, y + e) - height(x, y - e)) / (2 * e), l = Math.hypot(dx, dy, 1);
    o[0] = -dx / l; o[1] = -dy / l; o[2] = 1 / l; return o;
  }

  // --- solids --------------------------------------------------------------
  const boxes = [], cyls = [], trees = [], wires = [], pylons = [], buildings = [], panels = [], roads = [];
  const addBox = (x, y, z0, z1, hw, hd, rot, kind) => { const b = { t: 'box', x, y, z0, z1, hw, hd, c: Math.cos(rot), s: Math.sin(rot), rot, kind, r: Math.hypot(hw, hd) }; boxes.push(b); return b; };
  const addCyl = (x, y, z0, z1, r, kind) => { const c = { t: 'cyl', x, y, z0, z1, r, kind }; cyls.push(c); return c; };
  const groundMin = (x, y, w, d, rot) => { let m = 1e9; const c = Math.cos(rot), s = Math.sin(rot); for (const [a, b] of [[-w, -d], [w, -d], [-w, d], [w, d], [0, 0]]) m = Math.min(m, height(x + a * c - b * s, y + a * s + b * c)); return m; };

  // town: street grid, turned 11 degrees
  const TR = .19, tc = Math.cos(TR), ts = Math.sin(TR), TX = -150, TY = 385;
  const toTown = (u, v) => [TX + u * tc - v * ts, TY + u * ts + v * tc];
  const tuff = ['#c98f7a', '#b9775f', '#d8a892', '#a9634f', '#c9b09a', '#8f8580', '#d6c3ae'];
  const roofs = ['#8a3b2c', '#6e4a3c', '#5d5f63', '#7b2f26', '#4d5a58'];
  for (let a = -4; a <= 4; a++) for (let b = -3; b <= 3; b++) {
    const cu = a * 66, cv = b * 62; if (Math.hypot(cu / 290, cv / 215) > 1.05) continue;
    if (a === 0 && b === 0) continue; // town square
    const big = R() < .42 && Math.hypot(a, b) < 4;
    if (big) {
      const along = R() < .5, w = 21, d = 7, fl = 4 + (R() * 6 | 0), off = along ? 0 : 1;
      for (const sgn of [-1, 1]) {
        if (R() < .2) continue;
        const [x, y] = off ? toTown(cu + sgn * 15, cv) : toTown(cu, cv + sgn * 14); const rot = TR + (off ? Math.PI / 2 : 0);
        if (Math.hypot(x, y) < 110 || Math.abs(x - riverX(y)) < 150) continue;
        const z0 = groundMin(x, y, w, d, rot) - .5, g = height(x, y), h = fl * 3 + 1; buildings.push({ x, y, hw: w, hd: d, z0, z1: g + h, g, rot, type: 'block', floors: fl, col: tuff[R() * tuff.length | 0], roof: '#55514e' }); addBox(x, y, z0, g + h, w, d, rot, 'building');
      }
    } else for (let k = 0; k < 4; k++) {
      if (R() < .12) continue;
      const [x, y] = toTown(cu + (k & 1 ? 13 : -13) + (R() - .5) * 3, cv + (k & 2 ? 12 : -12) + (R() - .5) * 3);
      if (Math.hypot(x, y) < 100 || Math.abs(x - riverX(y)) < 145) continue;
      house(x, y, TR + (R() < .5 ? 0 : Math.PI / 2), 4.6 + R() * 2.4, 3.8 + R() * 1.4, R() < .45 ? 2 : 1);
    }
  }
  function house(x, y, rot, hw, hd, fl) {
    const z0 = groundMin(x, y, hw, hd, rot) - .4, g = height(x, y), h = fl * 2.9 + .5;
    buildings.push({ x, y, hw, hd, z0, z1: g + h, g, rot, type: 'house', floors: fl, rh: 2, col: tuff[R() * tuff.length | 0], roof: roofs[R() * roofs.length | 0] });
    addBox(x, y, z0, g + h, hw, hd, rot, 'building'); addBox(x, y, g + h, g + h + 1.1, hw * .95, hd * .55, rot, 'roof');
  }
  // village on the far side
  for (let k = 0; k < 26; k++) { const a = k * 2.4, r = 34 + 12.5 * Math.sqrt(k) * 1.75, x = 665 + r * Math.cos(a), y = 30 + r * .85 * Math.sin(a); if (Math.abs(x - riverX(y)) > 165 && Math.hypot(x - 640, y - 40) > 24 && Math.abs(y - 65) > 14) house(x, y, a + R() * .5, 4.4 + R() * 2, 3.6 + R(), R() < .35 ? 2 : 1); }
  const dropZone = { x: 640, y: 40, z: height(640, 40), name: 'Village clinic' };

  // hilltop church above the gorge
  const ch = { x: 128, y: -232 }; ch.g = height(ch.x, ch.y); ch.rot = .35;
  addBox(ch.x, ch.y, ch.g - 2, ch.g + 9.5, 9, 5.2, ch.rot, 'building'); addBox(ch.x, ch.y, ch.g - 2, ch.g + 9.5, 5.2, 8, ch.rot, 'building'); addCyl(ch.x, ch.y, ch.g + 9, ch.g + 16.5, 3.4, 'building'); addCyl(ch.x, ch.y, ch.g + 16.5, ch.g + 20, 2.2, 'building'); addCyl(ch.x, ch.y, ch.g + 20, ch.g + 24.4, .9, 'building');

  // road bridge over the gorge
  const by = 60, bx = riverX(by), bz = 1.5 + Math.max(height(bx - 150, by), height(bx + 150, by));
  const bridge = { x: bx, y: by, z: bz, half: 152, w: 6, piers: [] };
  addBox(bx, by, bz - 1.6, bz, 152, 6, 0, 'bridge'); addBox(bx, by - 5.8, bz, bz + 1.1, 152, .15, 0, 'bridge'); addBox(bx, by + 5.8, bz, bz + 1.1, 152, .15, 0, 'bridge');
  for (const k of [-96, -32, 32, 96]) { const g = height(bx + k, by); if (bz - g > 4) { bridge.piers.push({ x: bx + k, y: by, z0: g - 2, z1: bz - 1.6 }); addBox(bx + k, by, g - 2, bz - 1.6, 1.8, 4.2, 0, 'bridge'); } }

  // solar farm
  for (let r = 0; r < 7; r++) for (let c = 0; c < 9; c++) { const x = -330 + c * 13.2, y = -330 + r * 9, g = height(x, y); panels.push({ x, y, g }); addBox(x, y, g, g + 2.1, 6, 1.5, 0, 'solar'); }

  // wind turbine
  const tb = { x: -560, y: -120, r: 17, hub: 42 }; tb.g = height(tb.x, tb.y); tb.z = tb.g + tb.hub; addCyl(tb.x, tb.y, tb.g - 1, tb.z, 1.1, 'tower');

  // power line with sagging conductors
  { const n = 8; for (let i = 0; i < n; i++) { const x = -800 + i * 200, y = -420 + 60 * Math.sin(i * .7); let gx = x; if (Math.abs(x - riverX(y)) < 110) gx = x + (x > riverX(y) ? 70 : -70); pylons.push({ x: gx, y, g: height(gx, y), h: 27 }); addBox(gx, y, height(gx, y) - 1, height(gx, y) + 27, .9, .9, 0, 'pylon'); addBox(gx, y, height(gx, y) + 20.6, height(gx, y) + 21.4, .25, 5.2, 0, 'pylon'); }
    for (let i = 0; i + 1 < n; i++) for (const o of [-5, 0, 5]) { const a = pylons[i], b = pylons[i + 1], up = o === 0 ? 27 : 20.6; const L = Math.hypot(b.x - a.x, b.y - a.y); wires.push({ ax: a.x, ay: a.y + o, az: a.g + up, bx: b.x, by: b.y + o, bz: b.g + up, sag: L * L * .00016, L }); } }

  // trees
  const nearCourse = (x, y) => COURSE.some((a, i) => { const b = COURSE[(i + 1) % COURSE.length], dx = b[0] - a[0], dy = b[1] - a[1], t = clamp(((x - a[0]) * dx + (y - a[1]) * dy) / (dx * dx + dy * dy), 0, 1); return Math.hypot(x - a[0] - dx * t, y - a[1] - dy * t) < 13; });
  const free = (x, y, m) => { if (nearCourse(x, y)) return false; if (Math.hypot(x, y) < 48 || Math.hypot(x - 640, y - 40) < 16) return false; if (Math.abs(y - by) < 12 && x < 900 && x > -80) return false; for (const b of boxes) { const dx = x - b.x, dy = y - b.y; if (dx * dx + dy * dy < (b.r + m) * (b.r + m) && b.r < 60) return false; } return Math.abs(x) < HALF - 20 && Math.abs(y) < HALF - 20; };
  const tree = (x, y, kind, s = 1) => { if (!free(x, y, 3)) return; const g = height(x, y); if (g < WATER_Z + .8) return; const h = (kind === 'poplar' ? 13 + R() * 6 : kind === 'fruit' ? 3.6 + R() * 1.1 : kind === 'pine' ? 9 + R() * 5 : 7 + R() * 4) * s; const r = kind === 'poplar' ? h * .11 : kind === 'fruit' ? h * .42 : kind === 'pine' ? h * .24 : h * .36; trees.push({ t: 'tree', x, y, g, h, r, kind, rot: R() * 6.28, tint: R() }); };
  for (let i = 0; i < 12; i++) for (let j = 0; j < 9; j++) tree(-150 + i * 9 + (R() - .5), -190 + j * 9 + (R() - .5), 'fruit');
  for (let i = 0; i < 46; i++) { const u = (i - 23) * 14; const p = toTown(u, -205); tree(p[0], p[1], 'poplar'); }
  for (let i = 0; i < 260; i++) { const y = (R() - .5) * 2200, s = R() < .5 ? -1 : 1; tree(riverX(y) + s * (14 + R() * 30), y, R() < .5 ? 'poplar' : 'round', .85); }
  for (let i = 0; i < 520; i++) { const x = (R() - .5) * 2300, y = (R() - .5) * 2300; const dens = fbm(x / 170 + 3, y / 170 - 8, 3); if (dens > .04) tree(x, y, x < -500 || y > 650 ? 'pine' : 'round'); }
  for (let i = 0; i < 900; i++) { const x = -1150 + R() * 620, y = (R() - .5) * 2300; if (fbm(x / 140 + 3, y / 140, 3) > .02) tree(x, y, 'pine'); }
  for (let i = 0; i < 130; i++) { const p = toTown((R() - .5) * 560, (R() - .5) * 420); tree(p[0], p[1], 'round', .75); }
  for (let i = 0; i < 40; i++) { const a = R() * 6.28, r = 40 + R() * 120; tree(665 + r * Math.cos(a), 30 + r * Math.sin(a), R() < .5 ? 'round' : 'fruit'); }

  roads.push({ w: 8, p: [[-1200, 90], [-700, 70], [-420, 66], [-120, 62], [-40, by], [bx - 150, by], [bx + 150, by], [760, 70], [1200, 130]] });
  roads.push({ w: 4, p: [[0, 14], [0, 58]] });
  for (let a = -4; a <= 4; a++) roads.push({ w: 5, p: [toTown(a * 66 + 33, -205), toTown(a * 66 + 33, 205)] });
  for (let b = -3; b <= 3; b++) roads.push({ w: 5, p: [toTown(-290, b * 62 + 31), toTown(290, b * 62 + 31)] });
  roads.push({ w: 3.2, p: [[0, 60], [60, -60], [90, -160], [118, -215]] });

  // --- spatial hash --------------------------------------------------------
  const GC = 32, GN = Math.ceil(SIZE / GC), grid = Array.from({ length: GN * GN }, () => []);
  const gi = v => clamp(Math.floor((v + HALF) / GC), 0, GN - 1);
  const put = (o, x0, y0, x1, y1) => { for (let j = gi(y0); j <= gi(y1); j++) for (let i = gi(x0); i <= gi(x1); i++) grid[j * GN + i].push(o); };
  for (const b of boxes) { const ex = Math.abs(b.hw * b.c) + Math.abs(b.hd * b.s), ey = Math.abs(b.hw * b.s) + Math.abs(b.hd * b.c); put(b, b.x - ex - 1, b.y - ey - 1, b.x + ex + 1, b.y + ey + 1); }
  for (const c of cyls) put(c, c.x - c.r - 1, c.y - c.r - 1, c.x + c.r + 1, c.y + c.r + 1);
  for (const t of trees) put(t, t.x - t.r - .5, t.y - t.r - .5, t.x + t.r + .5, t.y + t.r + .5);
  wires.forEach(w => { w.t = 'wire'; const n = Math.ceil(w.L / 12), seen = new Set(); for (let k = 0; k <= n; k++) { const u = k / n, x = lerp(w.ax, w.bx, u), y = lerp(w.ay, w.by, u); for (const [dx, dy] of [[-1, -1], [1, 1], [-1, 1], [1, -1]]) { const id = gi(y + dy) * GN + gi(x + dx); if (!seen.has(id)) { seen.add(id); grid[id].push(w); } } } });
  /* race gates can be put up and taken down */
  const gates = COURSE.map(([x, y, yaw, h]) => { const a = yaw * Math.PI / 180, g = height(x, y); return { x, y, z: g + h, g, yaw: a, c: Math.cos(a), s: Math.sin(a), w: 1.5, h: 1.25 }; }); let gateBoxes = [];
  function setGates(on) { if (on === !!gateBoxes.length) return; if (!on) { const S = new Set(gateBoxes); for (const c of grid) for (let i = c.length - 1; i >= 0; i--) if (S.has(c[i])) c.splice(i, 1); gateBoxes = []; return; } for (const q of gates) { const b = (v, z0, z1, hd) => { const x = q.x - q.s * v, y = q.y + q.c * v, o = { t: 'box', x, y, z0, z1, hw: .09, hd, c: q.c, s: q.s, rot: q.yaw, kind: 'race gate', r: hd + .1 }; gateBoxes.push(o); put(o, x - hd - .2, y - hd - .2, x + hd + .2, y + hd + .2); }; b(q.w + .09, q.g, q.z + q.h + .18, .09); b(-q.w - .09, q.g, q.z + q.h + .18, .09); b(0, q.z + q.h, q.z + q.h + .18, q.w + .18); b(0, q.z - q.h - .18, q.z - q.h, q.w + .18); } }
  const cellAt = (x, y) => grid[gi(y) * GN + gi(x)];
  const wireZ = (w, u) => lerp(w.az, w.bz, u) - 4 * w.sag * u * (1 - u);

  let rotorAngle = 0; // wind turbine, set by the simulator
  const setTurbine = a => { rotorAngle = a; };

  /* contact(p, out): is this point inside something? out = {nx,ny,nz,d,kind} */
  function contact(x, y, z, o) {
    const g = height(x, y);
    if (z < g) { const n = normal(x, y, [0, 0, 0]); o.nx = n[0]; o.ny = n[1]; o.nz = n[2]; o.d = (g - z) * n[2]; o.kind = g < WATER_Z ? 'water' : 'ground'; return true; }
    if (z < WATER_Z && g < WATER_Z) { o.nx = 0; o.ny = 0; o.nz = 1; o.d = WATER_Z - z; o.kind = 'water'; return true; }
    const c = cellAt(x, y);
    for (let k = 0; k < c.length; k++) {
      const b = c[k];
      if (b.t === 'box') {
        if (z < b.z0 || z > b.z1) continue;
        const dx = x - b.x, dy = y - b.y, u = dx * b.c + dy * b.s, v = -dx * b.s + dy * b.c, pu = b.hw - Math.abs(u), pv = b.hd - Math.abs(v);
        if (pu < 0 || pv < 0) continue;
        const pz = b.z1 - z, pb = b.z0 > g + .5 ? z - b.z0 : 1e9, m = Math.min(pu, pv, pz, pb); o.d = m; o.kind = b.kind;
        if (m === pz) { o.nx = 0; o.ny = 0; o.nz = 1; } else if (m === pb) { o.nx = 0; o.ny = 0; o.nz = -1; } else if (m === pu) { const s = Math.sign(u) || 1; o.nx = s * b.c; o.ny = s * b.s; o.nz = 0; } else { const s = Math.sign(v) || 1; o.nx = -s * b.s; o.ny = s * b.c; o.nz = 0; }
        return true;
      } else if (b.t === 'cyl') {
        if (z < b.z0 || z > b.z1) continue; const dx = x - b.x, dy = y - b.y, r = Math.hypot(dx, dy); if (r > b.r) continue;
        if (b.z1 - z < b.r - r) { o.nx = o.ny = 0; o.nz = 1; o.d = b.z1 - z; } else { o.nx = dx / (r || 1); o.ny = dy / (r || 1); o.nz = 0; o.d = b.r - r; } o.kind = b.kind; return true;
      } else if (b.t === 'tree') {
        const dx = x - b.x, dy = y - b.y, r2 = dx * dx + dy * dy; if (z > b.g + b.h) continue;
        const zc = b.g + b.h * .6, hz = b.h * .42, q = r2 / (b.r * b.r) + (z - zc) * (z - zc) / (hz * hz); if (q < 1 || (z < zc && r2 < .04)) { const r = Math.sqrt(r2) || 1; o.nx = dx / r; o.ny = dy / r; o.nz = 0; o.d = .02; o.kind = 'tree'; return true; }
      } else {
        const ex = b.bx - b.ax, ey = b.by - b.ay, u = ((x - b.ax) * ex + (y - b.ay) * ey) / (b.L * b.L); if (u < 0 || u > 1) continue;
        const lx = x - (b.ax + ex * u), ly = y - (b.ay + ey * u), lz = z - wireZ(b, u), q = Math.hypot(lx, ly, lz); if (q < .09) { o.nx = lx / (q || 1); o.ny = ly / (q || 1); o.nz = lz / (q || 1); o.d = .09 - q; o.kind = 'power line'; return true; }
      }
    }
    // turbine blades
    if (Math.abs(x - tb.x - 2.2) < .5 && Math.abs(z - tb.z) < tb.r && Math.abs(y - tb.y) < tb.r) for (let k = 0; k < 3; k++) { const a = rotorAngle + k * 2.0944, by_ = Math.cos(a), bz_ = Math.sin(a), ry = y - tb.y, rz = z - tb.z, al = ry * by_ + rz * bz_; if (al > 0 && al < tb.r && Math.abs(-ry * bz_ + rz * by_) < .7) { o.nx = Math.sign(x - tb.x - 2.2) || 1; o.ny = -bz_; o.nz = by_; const l = Math.hypot(o.nx, o.ny, o.nz); o.nx /= l; o.ny /= l; o.nz /= l; o.d = .05; o.kind = 'turbine blade'; return true; } }
    return false;
  }
  /* top surface under a point: ground, water, roof, deck */
  function below(x, y, z) {
    let s = height(x, y); if (s < WATER_Z) s = WATER_Z; const c = cellAt(x, y);
    for (let k = 0; k < c.length; k++) { const b = c[k]; if (b.t === 'box') { if (b.z1 > z + .3 || b.z1 < s) continue; const dx = x - b.x, dy = y - b.y; if (Math.abs(dx * b.c + dy * b.s) < b.hw && Math.abs(-dx * b.s + dy * b.c) < b.hd) s = b.z1; } else if (b.t === 'cyl') { if (b.z1 > z + .3 || b.z1 < s) continue; if (Math.hypot(x - b.x, y - b.y) < b.r) s = b.z1; } else if (b.t === 'tree') { const top = b.g + b.h * .95; if (top > z || top < s) continue; if (Math.hypot(x - b.x, y - b.y) < b.r * .6) s = top; } }
    return s;
  }
  const tmpC = {};
  /* sphere-traced by fixed steps; good enough for a lidar or line of sight */
  function ray(x, y, z, dx, dy, dz, max, step = .5) { for (let t = step; t < max; t += step) if (contact(x + dx * t, y + dy * t, z + dz * t, tmpC)) return t; return Infinity; }
  /* how much a point is sheltered by buildings upwind: 0 open, 1 dead air */
  function shelter(x, y, z, wx, wy) {
    let s = 0; for (let d = 6; d <= 90; d += 12) { const px = x - wx * d, py = y - wy * d, top = below(px, py, 1e4), c = cellAt(px, py); if (!c.length) continue; const g = height(px, py), hb = top - g; if (hb > 3 && z < top + .35 * hb) s = Math.max(s, .75 * Math.exp(-d / (5 * hb)) * clamp((top + .35 * hb - z) / (.35 * hb), 0, 1)); } return s;
  }
  return { SIZE, N, CELL, HALF, H, height, normal, contact, below, ray, shelter, boxes, cyls, trees, wires, pylons, buildings, panels, roads, church: ch, bridge, turbine: tb, dropZone, riverX, WATER_Z, wireZ, setTurbine, gates, setGates, get rotorAngle() { return rotorAngle; }, fbm, toTown, seed };
}
root.World = { create, rng, clamp, sstep, lerp };
})(typeof globalThis !== 'undefined' ? globalThis : this);
