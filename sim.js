/* Multirotor flight simulator core. No drawing, no DOM: runs the same in Node and in the browser.
   World frame ENU (x east, y north, z up). Body frame FLU (x forward, y left, z up). SI units.
   Physics 1000 Hz, controller 500 Hz, EKF 250 Hz. */
(function (root) {
'use strict';
const { rng, clamp, lerp } = root.World;
const G = 9.80665, D2R = Math.PI / 180, R2D = 180 / Math.PI, TAU = Math.PI * 2;
const DT = 0.001;

/* ---------- small maths ---------- */
const qmul = (a, b, o) => { const [w, x, y, z] = a, [W, X, Y, Z] = b; o[0] = w * W - x * X - y * Y - z * Z; o[1] = w * X + x * W + y * Z - z * Y; o[2] = w * Y - x * Z + y * W + z * X; o[3] = w * Z + x * Y - y * X + z * W; return o; };
const qnorm = q => { const l = Math.hypot(q[0], q[1], q[2], q[3]) || 1; q[0] /= l; q[1] /= l; q[2] /= l; q[3] /= l; return q; };
const qmat = (q, m) => { const [w, x, y, z] = q; m[0] = 1 - 2 * (y * y + z * z); m[1] = 2 * (x * y - w * z); m[2] = 2 * (x * z + w * y); m[3] = 2 * (x * y + w * z); m[4] = 1 - 2 * (x * x + z * z); m[5] = 2 * (y * z - w * x); m[6] = 2 * (x * z - w * y); m[7] = 2 * (y * z + w * x); m[8] = 1 - 2 * (x * x + y * y); return m; };
const qrotStep = (q, wx, wy, wz, dt) => { const a = Math.hypot(wx, wy, wz) * dt, s = a > 1e-9 ? Math.sin(a / 2) / (a / dt) : dt / 2; const t = qmul(q, [Math.cos(a / 2), wx * s, wy * s, wz * s], [0, 0, 0, 0]); q[0] = t[0]; q[1] = t[1]; q[2] = t[2]; q[3] = t[3]; return qnorm(q); };
const euler = (q) => { const [w, x, y, z] = q; return [Math.atan2(2 * (w * x + y * z), 1 - 2 * (x * x + y * y)), Math.asin(clamp(2 * (w * y - z * x), -1, 1)), Math.atan2(2 * (w * z + x * y), 1 - 2 * (y * y + z * z))]; };
const qFromYaw = y => [Math.cos(y / 2), 0, 0, Math.sin(y / 2)];
const wrap = a => { while (a > Math.PI) a -= TAU; while (a < -Math.PI) a += TAU; return a; };
/* quaternion from desired body-z axis and yaw */
function qFromZYaw(zx, zy, zz, yaw) { const cx = Math.cos(yaw), cy = Math.sin(yaw); let yx = zy * 0 - zz * cy, yy = zz * cx - zx * 0, yz = zx * cy - zy * cx; let l = Math.hypot(yx, yy, yz) || 1; yx /= l; yy /= l; yz /= l; const xx = yy * zz - yz * zy, xy = yz * zx - yx * zz, xz = yx * zy - yy * zx; return matq(xx, yx, zx, xy, yy, zy, xz, yz, zz); }
function matq(a, b, c, d, e, f, g, h, i) { const t = a + e + i; let q; if (t > 0) { const s = Math.sqrt(t + 1) * 2; q = [s / 4, (h - f) / s, (c - g) / s, (d - b) / s]; } else if (a > e && a > i) { const s = Math.sqrt(1 + a - e - i) * 2; q = [(h - f) / s, s / 4, (b + d) / s, (c + g) / s]; } else if (e > i) { const s = Math.sqrt(1 + e - a - i) * 2; q = [(c - g) / s, (b + d) / s, s / 4, (f + h) / s]; } else { const s = Math.sqrt(1 + i - a - e) * 2; q = [(d - b) / s, (c + g) / s, (f + h) / s, s / 4]; } return qnorm(q); }

/* ---------- rotor: blade element + momentum, coefficients fitted to wind-tunnel data ----------
   CT = a - b*lambda,  CP = CT*lambda + c0 + c2*CT^2,  lambda = (climb + induced)/(n D)
   'apc10x47' is fitted to the UIUC Propeller Data Site runs for the APC Slow Flyer 10x4.7
   (static kt0835 and wind-on rd0839); fit error is under 1 % of static CT and under 3 % of static CP.
   The other two use the same law with estimated constants. */
const RE_TAB = [[0, .80], [2377, .827], [3234, .8625], [4029, .9047], [4880, .9555], [5417, .978], [6023, 1], [6528, 1.0148], [8000, 1.03]];
const PROPS = {
  apc10x47: { a: .219823, b: .321476, c0: .00748, c2: .40323, re: true },
  tri5: { a: .238, b: .207, c0: .012, c2: .60 },
  big15: { a: .198, b: .360, c0: .0065, c2: .40 }
};
const reFac = rpm => { for (let i = 1; i < RE_TAB.length; i++) if (rpm < RE_TAB[i][0]) { const a = RE_TAB[i - 1], b = RE_TAB[i]; return a[1] + (b[1] - a[1]) * (rpm - a[0]) / (b[0] - a[0]); } return 1.03; };

const X4 = (a) => { const k = a * Math.SQRT1_2; return [{ x: k, y: -k, s: 1 }, { x: -k, y: k, s: 1 }, { x: k, y: k, s: -1 }, { x: -k, y: -k, s: -1 }]; };
const H6 = (a) => [0, 1, 2, 3, 4, 5].map(i => { const t = (30 + 60 * i) * D2R; return { x: a * Math.cos(t), y: a * Math.sin(t), s: i % 2 ? 1 : -1 }; });

const AIRFRAMES = {
  x450: { id: 'x450', name: 'Survey quad', blurb: '450 mm frame, 10×4.7 props, 4S 5000 mAh', m: 1.43, I: [.0128, .0131, .0235], arm: .225, rotors: X4(.225), D: .254, prop: 'apc10x47', kv: 500, Rm: .11, I0: .5, Jr: 6.8e-5, Imax: 30, cells: 4, mah: 5000, Rc: .0042, battM: .50, cda: [.022, .024, .040], kh: 1.15e-4, leg: .17, foot: .13, hz: .05, payMax: .5, rate: [20, 18, 4.5], rateI: [22, 22, 4], rateD: [.28, .28, 0], att: [7, 7, 2.6], tilt: 35, vmax: 15, vz: [5, 3], avi: 7 },
  hexa: { id: 'hexa', name: 'Delivery hexa', blurb: '840 mm hexacopter, 15×5.2 props, 6S 16 Ah, winch', m: 4.85, I: [.118, .122, .215], arm: .42, rotors: H6(.42), D: .381, prop: 'big15', kv: 320, Rm: .06, I0: .9, Jr: 3.6e-4, Imax: 45, cells: 6, mah: 16000, Rc: .0016, battM: 1.95, cda: [.055, .058, .10], kh: 3.6e-4, leg: .30, foot: .20, hz: .08, payMax: 2.5, rate: [15, 15, 3.2], rateI: [14, 14, 2.5], rateD: [.28, .28, 0], att: [5.5, 5.5, 2.0], tilt: 32, vmax: 14, vz: [4, 3], avi: 14 },
  fpv5: { id: 'fpv5', name: 'FPV racer', blurb: '5-inch freestyle quad, 6S 1300 mAh', m: .69, I: [.0032, .0038, .0060], arm: .11, rotors: X4(.11), D: .127, prop: 'tri5', kv: 1850, Rm: .06, I0: 1.2, Jr: 7.5e-6, Imax: 42, cells: 6, mah: 1300, Rc: .0034, battM: .21, cda: [.0085, .010, .016], kh: 1.5e-5, leg: .035, foot: .06, hz: .02, payMax: 0, rate: [34, 32, 8], rateI: [40, 40, 10], rateD: [.16, .16, 0], att: [10, 10, 3.5], tilt: 50, vmax: 24, vz: [9, 5], avi: 6 }
};

const SITES = {
  yerevan: { name: 'Yerevan plateau', elev: 1000 }, sevan: { name: 'Lake Sevan shore', elev: 1900 }, aragats: { name: 'Aragats high slope', elev: 3200 }, sea: { name: 'Sea level', elev: 0 }
};
const WEATHER = {
  calm: { name: 'Calm autumn', wind: 1.5, dir: 250, turb: .4, temp: 14, rain: 0, snow: 0, fog: 0, ice: 0, cloud: .25, sun: 24 },
  breeze: { name: 'Fresh breeze', wind: 6, dir: 300, turb: 1, temp: 9, rain: 0, snow: 0, fog: 0, ice: 0, cloud: .45, sun: 30 },
  storm: { name: 'Gusty front', wind: 9.5, dir: 285, turb: 1.25, temp: 6, rain: .7, snow: 0, fog: .25, ice: 0, cloud: .95, sun: 26 },
  snow: { name: 'Winter snow', wind: 4, dir: 20, turb: .8, temp: -8, rain: 0, snow: .8, fog: .45, ice: .15, cloud: .9, sun: 18 },
  icing: { name: 'Freezing fog', wind: 2.5, dir: 60, turb: .5, temp: -4, rain: 0, snow: 0, fog: .85, ice: 1, cloud: 1, sun: 14 },
  evening: { name: 'Clear evening', wind: 3, dir: 200, turb: .6, temp: 4, rain: 0, snow: 0, fog: .05, ice: 0, cloud: .3, sun: 3.5 }
};

/* ---------- LiPo: open-circuit voltage per cell against state of charge ---------- */
const OCV = [[0, 3.27], [.05, 3.55], [.10, 3.65], [.2, 3.73], [.3, 3.77], [.4, 3.80], [.5, 3.85], [.6, 3.92], [.7, 4.00], [.8, 4.08], [.9, 4.13], [1, 4.20]];
const ocv = s => { if (s <= 0) return 3.27 + s * 12; for (let i = 1; i < OCV.length; i++) if (s <= OCV[i][0]) { const a = OCV[i - 1], b = OCV[i]; return a[1] + (b[1] - a[1]) * (s - a[0]) / (b[0] - a[0]); } return 4.2; };

/* ---------- 16-state error-state Kalman filter ----------
   position, velocity, attitude error (body), gyro bias, accel bias, baro bias */
class EKF {
  constructor() { this.n = 16; this.P = new Float64Array(256); this.A = new Float64Array(256); this.T = new Float64Array(256); this.K = new Float64Array(16); this.reset([0, 0, 0], 0); }
  reset(p, yaw) { this.p = p.slice(); this.v = [0, 0, 0]; this.q = qFromYaw(yaw); this.bg = [0, 0, 0]; this.ba = [0, 0, 0]; this.bb = 0; this.R = qmat(this.q, []); this.P.fill(0); const d = [1, 1, 1, .1, .1, .1, .01, .01, .05, 2e-5, 2e-5, 2e-5, .01, .01, .01, 1]; for (let i = 0; i < 16; i++) this.P[i * 17] = d[i]; this.hist = []; this.rej = 0; this.inn = 0; }
  predict(g, a, dt) {
    const { p, v, q, bg, ba } = this, wx = g[0] - bg[0], wy = g[1] - bg[1], wz = g[2] - bg[2], ax = a[0] - ba[0], ay = a[1] - ba[1], az = a[2] - ba[2];
    qrotStep(q, wx, wy, wz, dt); const R = qmat(q, this.R);
    const ex = R[0] * ax + R[1] * ay + R[2] * az, ey = R[3] * ax + R[4] * ay + R[5] * az, ez = R[6] * ax + R[7] * ay + R[8] * az - G;
    p[0] += v[0] * dt + .5 * ex * dt * dt; p[1] += v[1] * dt + .5 * ey * dt * dt; p[2] += v[2] * dt + .5 * ez * dt * dt; v[0] += ex * dt; v[1] += ey * dt; v[2] += ez * dt;
    const A = this.A; A.fill(0); for (let i = 0; i < 16; i++) A[i * 17] = 1;
    for (let i = 0; i < 3; i++) { A[i * 16 + 3 + i] = dt; const r0 = R[i * 3], r1 = R[i * 3 + 1], r2 = R[i * 3 + 2], o = (3 + i) * 16; A[o + 6] = -(r1 * az - r2 * ay) * dt; A[o + 7] = -(r2 * ax - r0 * az) * dt; A[o + 8] = -(r0 * ay - r1 * ax) * dt; A[o + 12] = -r0 * dt; A[o + 13] = -r1 * dt; A[o + 14] = -r2 * dt; A[(6 + i) * 16 + 9 + i] = -dt; }
    A[6 * 16 + 7] = wz * dt; A[6 * 16 + 8] = -wy * dt; A[7 * 16 + 6] = -wz * dt; A[7 * 16 + 8] = wx * dt; A[8 * 16 + 6] = wy * dt; A[8 * 16 + 7] = -wx * dt;
    const P = this.P, T = this.T;
    for (let i = 0; i < 16; i++) for (let j = 0; j < 16; j++) { let s = 0; if (i < 9) { for (let k = 0; k < 15; k++) { const f = A[i * 16 + k]; if (f !== 0) s += f * P[k * 16 + j]; } } else s = P[i * 16 + j]; T[i * 16 + j] = s; }
    for (let i = 0; i < 16; i++) for (let j = i; j < 16; j++) { let s = 0; if (j < 9) { for (let k = 0; k < 15; k++) { const f = A[j * 16 + k]; if (f !== 0) s += T[i * 16 + k] * f; } } else s = T[i * 16 + j]; P[i * 16 + j] = P[j * 16 + i] = s; }
    const qa = this.qa || .35, qv = qa * qa * dt, qt = 4e-6 * dt * 25; for (let i = 0; i < 3; i++) { P[(3 + i) * 17] += qv; P[(6 + i) * 17] += qt; P[(9 + i) * 17] += 1e-9 * dt * 10; P[(12 + i) * 17] += 2e-6 * dt * 10; } P[255] += 2e-3 * dt;
  }
  /* one scalar measurement: idx/val = sparse row of H, r = innovation, R = variance */
  upd(idx, val, r, Rv, gate = 0) {
    const P = this.P, K = this.K; let S = Rv; for (let a = 0; a < idx.length; a++) for (let b = 0; b < idx.length; b++) S += val[a] * val[b] * P[idx[a] * 16 + idx[b]];
    if (gate && r * r > gate * gate * S) return false;
    for (let i = 0; i < 16; i++) { let s = 0; for (let a = 0; a < idx.length; a++) s += P[i * 16 + idx[a]] * val[a]; K[i] = s; }
    for (let i = 0; i < 16; i++) for (let j = i; j < 16; j++) { const t = P[i * 16 + j] - K[i] * K[j] / S; P[i * 16 + j] = P[j * 16 + i] = t; }
    const k = r / S; for (let i = 0; i < 3; i++) { this.p[i] += K[i] * k; this.v[i] += K[3 + i] * k; this.bg[i] += K[9 + i] * k; this.ba[i] = clamp(this.ba[i] + K[12 + i] * k, -.6, .6); } this.bb += K[15] * k;
    for (const h of this.hist) for (let i = 0; i < 3; i++) { h[1 + i] += K[i] * k; h[4 + i] += K[3 + i] * k; } // delayed states move with the correction
    const tx = K[6] * k, ty = K[7] * k, tz = K[8] * k, t = qmul(this.q, [1, tx / 2, ty / 2, tz / 2], [0, 0, 0, 0]); this.q = qnorm(t); qmat(this.q, this.R); return true;
  }
  push(t) { this.hist.push([t, this.p[0], this.p[1], this.p[2], this.v[0], this.v[1], this.v[2]]); if (this.hist.length > 40) this.hist.shift(); }
  at(t) { const h = this.hist; for (let i = h.length - 1; i >= 0; i--) if (h[i][0] <= t) return h[i]; return h[0] || [t, ...this.p, ...this.v]; }
}

class LPF2 { constructor(fc, fs) { const k = Math.tan(Math.PI * fc / fs), n = 1 / (1 + Math.SQRT2 * k + k * k); this.b0 = k * k * n; this.b1 = 2 * this.b0; this.a1 = 2 * (k * k - 1) * n; this.a2 = (1 - Math.SQRT2 * k + k * k) * n; this.z1 = this.z2 = 0; } f(x) { const y = this.b0 * x + this.z1; this.z1 = this.b1 * x - this.a1 * y + this.z2; this.z2 = this.b0 * x - this.a2 * y; return y; } }

/* ============================ SIMULATOR ============================ */
class Sim {
  constructor(world, opt = {}) {
    this.world = world; this.opt = Object.assign({ airframe: 'x450', site: 'yerevan', weather: 'breeze', seed: 1, gps: 'standard', flow: false, avoid: true, parachute: false, precland: true, payload: 0 }, opt);
    this.env = Object.assign({}, WEATHER[this.opt.weather]); this.listeners = []; this.reset();
  }
  on(f) { this.listeners.push(f); }
  say(msg, lvl = 'info') { const e = { t: this.t, msg, lvl }; this.events.push(e); if (this.events.length > 200) this.events.shift(); for (const f of this.listeners) f(e); }
  setWeather(id) { Object.assign(this.env, WEATHER[id]); this.opt.weather = id; this.updateAir(); }
  updateAir() { const e = this.env, h = SITES[this.opt.site].elev; this.elev = h; const p = 101325 * Math.pow(1 - 2.25577e-5 * h, 5.25588), T = e.temp + 273.15; this.press = p; this.rho0 = p / (287.05 * T); }
  reset(opt) {
    Object.assign(this.opt, opt || {}); const o = this.opt, af = this.af = JSON.parse(JSON.stringify(AIRFRAMES[o.airframe])); this.prop = PROPS[af.prop];
    const r = this.r = rng(o.seed * 7919 + 13); let sp = null; this.gauss = () => { if (sp !== null) { const t = sp; sp = null; return t; } let u, v, s; do { u = r() * 2 - 1; v = r() * 2 - 1; s = u * u + v * v; } while (s >= 1 || s === 0); s = Math.sqrt(-2 * Math.log(s) / s); sp = v * s; return u * s; };
    this.t = 0; this.k = 0; this.events = []; this.updateAir(); this.rho = this.rho0;
    const gz = this.world.height(0, 0), yaw0 = Math.PI / 2; this.pad = [0, 0, gz];
    this.p = [0, 0, gz + af.leg + .002]; this.v = [0, 0, 0]; this.q = qFromYaw(yaw0); this.w = [0, 0, 0]; this.R = qmat(this.q, []);
    this.acc = [0, 0, 0]; this.sf = [0, 0, G]; // specific force in body frame, what an accelerometer feels
    this.rot = af.rotors.map(x => ({ ...x, w: 0, vi: 0, I: 0, T: 0, Q: 0, P: 0, duty: 0, eff: 1, ice: 0, broken: false, dead: false, ang: r() * 6, vrs: 0 }));
    const C = af.mah * 3.6; this.bat = { soc: 1, cap: C, v: af.cells * 4.2, v1: 0, I: 0, T: Math.max(this.env.temp, 18), used: 0, wh: 0, rs: 1 };
    this.contactN = 0; this.grounded = true; this.crashed = null; this.lost = false; this.chute = { state: 'stowed', t: 0, k: 0 };
    this.pay = { m: clamp(o.payload, 0, af.payMax), state: o.payload > 0 && af.payMax ? 'attached' : 'none', p: [0, 0, 0], v: [0, 0, 0], L: 0, Ls: 0, T: 0, landed: null };
    this.wind = { u: 0, v1: 0, v2: 0, w1: 0, w2: 0, x: 0, y: 0, z: 0, shelter: 0, oro: 0, gust: null, nextGust: 8 + r() * 20, mean: 0 };
    this.fail = { gps: 'ok', rc: false, mag: 0, baro: false };
    this.stick = { roll: 0, pitch: 0, yaw: 0, thr: 0 };
    this.sens = { g: [0, 0, 0], a: [0, 0, G], gb: [r() - .5, r() - .5, r() - .5].map(v => v * .012), ab: [r() - .5, r() - .5, r() - .5].map(v => v * .12), gpsE: [0, 0, 0], gpsOK: true, gpsQ: [], rng: 0, baroD: 0, sats: 17, mag: 0, gpsP: [0, 0, 0], jam: [0, 0, 0] };
    this.lidar = new Float32Array(36).fill(99); this.log = []; this.stats = { dist: 0, maxAlt: 0, maxV: 0, tArmed: 0, posErr: 0, posErrN: 0, xtMax: 0 };
    this.ekf = new EKF(); this.ekf.reset([0, 0, gz + af.leg], yaw0 + .02 * this.gauss());
    this.accG = [0, 0, 0]; this.accA = [0, 0, 0]; this.accN = 0;
    this.fc = new Flight(this); this.tip = []; const f = af.foot; this.pts = [[f, f, -af.leg], [f, -f, -af.leg], [-f, f, -af.leg], [-f, -f, -af.leg]].map(p => ({ p, foot: true }));
    af.rotors.forEach((x, i) => { const l = Math.hypot(x.x, x.y), ux = x.x / l, uy = x.y / l, R = af.D / 2; for (const a of [0, 1.15, -1.15]) { const c = Math.cos(a), s = Math.sin(a); this.pts.push({ p: [x.x + (ux * c - uy * s) * R, x.y + (ux * s + uy * c) * R, af.hz], rotor: i }); } this.pts.push({ p: [x.x, x.y, af.hz - .04], arm: true }); });
    this.pts.push({ p: [0, 0, af.hz + .07], top: true }); this.pts.push({ p: [0, 0, -.05], belly: true });
    this.massProps(); return this;
  }
  massProps() { const a = this.af, mp = this.pay.state === 'attached' ? this.pay.m : 0, z = -.11 * (a.arm / .225); this.m = a.m + mp; const cg = this.cg = mp * z / this.m, mu = a.m * mp / this.m * z * z; this.J = [a.I[0] + mu + mp * .0017, a.I[1] + mu + mp * .0017, a.I[2] + mp * .0017]; this.payZ = z; return cg; }

  /* ---------- air ---------- */
  stepWind(dt) {
    const e = this.env, w = this.wind, p = this.p, wd = this.world, agl = Math.max(.3, p[2] - wd.height(p[0], p[1])); const dir = (270 - e.dir) * D2R, cx = Math.cos(dir), cy = Math.sin(dir); // wind blows FROM e.dir
    if (this.k % 200 === 0) { w.sh = wd.shelter(p[0], p[1], p[2], cx, cy); const ee = 12, gx = (wd.height(p[0] + ee, p[1]) - wd.height(p[0] - ee, p[1])) / (2 * ee), gy = (wd.height(p[0], p[1] + ee) - wd.height(p[0], p[1] - ee)) / (2 * ee); w.slope = clamp(gx * cx + gy * cy, -1.2, 1.2); w.depth = Math.max(0, wd.height(p[0] - cx * 110, p[1] - cy * 110) - p[2]); }
    w.shelter += (w.sh - w.shelter) * dt * 2; w.oro += (w.slope - w.oro) * dt * 1.5; w.cover = lerp(w.cover || 0, w.depth, dt);
    const z0 = .1, prof = Math.log((Math.min(agl, 300) + z0) / z0) / Math.log((10 + z0) / z0); const valley = 1 / (1 + w.cover / 25); const U = w.mean = e.wind * prof * (1 - w.shelter) * lerp(.35, 1, valley);
    // Dryden turbulence, low-altitude MIL-F-8785C scales
    const hf = clamp(agl, 3, 300) * 3.281, sw = .1 * e.wind * e.turb * (1 + 1.2 * w.shelter), den = .177 + .000823 * hf, su = sw / Math.pow(den, .4), Lu = hf / Math.pow(den, 1.2) / 3.281, Lw = hf / 3.281, V = Math.max(1.5, Math.hypot(this.v[0] - U * cx, this.v[1] - U * cy, this.v[2]));
    const tu = Lu / V, tw = Math.max(Lw / V, .05), n = this.gauss, sq = 1 / Math.sqrt(dt);
    w.u += dt * (-w.u + n() * sq) / tu; w.v1 += dt * (-w.v1 + n() * sq) / tu; w.v2 += dt * (-w.v2 + w.v1) / tu; w.w1 += dt * (-w.w1 + n() * sq) / tw; w.w2 += dt * (-w.w2 + w.w1) / tw;
    const tuU = su * Math.sqrt(2 * tu) * w.u, tv = su * Math.sqrt(tu) * (1.7320508 * w.v1 - .7320508 * w.v2), tz = sw * Math.sqrt(tw) * (1.7320508 * w.w1 - .7320508 * w.w2);
    let gu = 0; if (w.gust) { const g = w.gust; g.t += dt; gu = g.a * .5 * (1 - Math.cos(TAU * Math.min(g.t / g.T, 1))); if (g.t > g.T) w.gust = null; } else if (e.turb > .9 && this.t > w.nextGust) { w.gust = { t: 0, T: 2.5 + 3 * this.r(), a: e.wind * (.2 + .3 * this.r()) * Math.min(e.turb, 1.5) }; w.nextGust = this.t + 12 + 25 * this.r(); }
    const u = U + tuU + gu; w.x = u * cx - tv * cy; w.y = u * cy + tv * cx; w.z = tz + U * w.oro * Math.exp(-agl / 45) * .8; w.speed = Math.hypot(w.x, w.y);
  }
  gust(a = 8) { this.wind.gust = { t: 0, T: 3, a }; this.say(`Gust of +${a} m/s injected`, 'warn'); }

  /* ---------- one 1 ms physics step ---------- */
  /* start already flying, settled in a hover */
  spawnAir(x, y, z, yaw = Math.PI / 2) { const n = Math.sqrt(this.m * G / this.rot.length / (.115 * this.rho0 * this.af.D ** 4)) * TAU; this.p = [x, y, z]; this.v = [0, 0, 0]; this.q = qFromYaw(yaw); qmat(this.q, this.R); this.ekf.reset([x, y, z], yaw); const f = this.fc; f.arm(); f.air = true; f.spool = 9; f.home = [0, 0, this.pad[2]]; f.yawSp = yaw; f.posSp = [x, y, z]; f.thr = this.m * G; for (const o of this.rot) { o.w = n; o.T = this.m * G / this.rot.length; o.vi = 5; } this.surf = this.world.below(x, y, z); this.agl = z - this.surf; return this; }
  step() {
    const dt = DT, af = this.af, R = this.R, p = this.p, v = this.v, w = this.w, world = this.world, rot = this.rot, pr = this.prop, wi = this.wind, bat = this.bat, RAD = af.D / 2, A = Math.PI * RAD * RAD;
    if (this.k % 5 === 0) this.stepWind(.005);
    if (this.k % 100 === 0) { this.rho = this.rho0 * Math.exp(-Math.max(p[2], -100) / 8800); const g = this.surf = world.below(p[0], p[1], p[2] - .3 * af.leg); this.agl = p[2] - af.leg - g; }
    const rho = this.rho; const ax = v[0] - wi.x, ay = v[1] - wi.y, az = v[2] - wi.z; // velocity through the air
    const ub = R[0] * ax + R[3] * ay + R[6] * az, vb = R[1] * ax + R[4] * ay + R[7] * az, wb = R[2] * ax + R[5] * ay + R[8] * az;
    let Fx = 0, Fy = 0, Fz = 0, Mx = 0, My = 0, Mz = 0, Hz = 0, Ib = af.avi / bat.v, vib = 0;
    // ground effect after Sanchez-Cuevas et al. 2017 (four-rotor potential flow)
    const zr = Math.max(p[2] + af.hz * R[8] - this.surf, RAD * .5); let ge = 1; if (zr < 6 * RAD && R[8] > .5) { const d = af.arm * 1.414, b = af.arm * 2, r2 = RAD * RAD, c = r2 / (16 * zr * zr) + r2 * zr / Math.pow(d * d + 4 * zr * zr, 1.5) + r2 / 2 * zr / Math.pow(2 * d * d + 4 * zr * zr, 1.5) + 4 * r2 * zr / Math.pow(b * b + 4 * zr * zr, 1.5); const vt = Math.hypot(ub, vb), vh = rot[0].vi || 4; ge = 1 + (1 / (1 - Math.min(c, .35)) - 1) / (1 + (vt / vh) * (vt / vh)); } this.ge = ge;
    const cgz = this.cg;
    for (let i = 0; i < rot.length; i++) {
      const o = rot[i], rz = af.hz - cgz, uu = ub + w[1] * rz - w[2] * o.y, vv = vb + w[2] * o.x - w[0] * rz, Vc = wb + w[0] * o.y - w[1] * o.x, Vt = Math.hypot(uu, vv), om = o.w, n = om / TAU, nD = n * af.D; let T = 0, Q = 0;
      if (nD > .6) {
        const vh = Math.sqrt(Math.max(o.T, 0) / (2 * rho * A)); let vt; const x = vh > .3 ? Vc / vh : 0;
        const gl = vh * vh / Math.max(Math.hypot(Vt, Vc + o.vi), .25);
        if (x < 0 && vh > .3) { // descending into own wake: empirical vortex-ring inflow (Leishman), then windmill branch
          const e = x > -2 ? vh * (1 + x * (-1.125 + x * (-1.372 + x * (-1.718 - .655 * x)))) : vh * (-x / 2 - Math.sqrt(x * x / 4 - 1)); const k = Math.exp(-(Vt * Vt) / (vh * vh)); vt = e * k + gl * (1 - k); o.vrs = k * clamp(1 - Math.abs(x + 1) / .7, 0, 1);
        } else { vt = gl; o.vrs = 0; }
        o.vi += (clamp(vt, 0, 3 * vh + 2) - o.vi) * dt / .02;
        const la = (Vc + o.vi) / nD, mu = Vt / (om * RAD), f = (pr.re ? reFac(n * 60) : 1) * o.eff, ic = 1 - .32 * o.ice; let ct = (pr.a * (1 + 1.5 * mu * mu) - pr.b * la); ct = clamp(ct, -.06, .34) * ic; const cp = Math.max(ct * la + (pr.c0 * (1 + 3 * mu * mu) + pr.c2 * ct * ct) * (1 + 1.6 * o.ice), -.02);
        const q = rho * n * n * af.D ** 4; T = ct * q * f * ge; Q = cp * q * af.D * (pr.re ? f : o.eff) / TAU; if (o.vrs > 0) T *= 1 + o.vrs * .16 * this.vn(i); if (o.broken) { T *= .12; Q *= .5; }
        const h = af.kh * (rho / 1.225) * om * (o.broken ? .2 : 1); const hx = -h * uu, hy = -h * vv; Fx += hx; Fy += hy; Mx += -rz * hy; My += rz * hx; // H-force, acting at the hub
        My -= .16 * RAD * h * uu; Mx += .16 * RAD * h * vv; // flapping stiffness: tips the nose up, away from the airflow
      } else o.vi *= .99;
      Fz += T; Mx += o.y * T; My += -o.x * T; o.T = T; o.Q = Q; Hz += o.s * af.Jr * om;
      // brushless motor + ESC, electrical time constant neglected
      const Ke = 60 / (TAU * af.kv); let I = 0; if (o.dead || !this.fc.armed) { I = 0; } else { I = clamp((o.duty * bat.v - Ke * om) / af.Rm, -af.Imax * .6, af.Imax); Ib += o.duty * I / .95; }
      const Qm = Ke * (I - (om > 2 ? af.I0 : 0)); let dw = (Qm - Q) / af.Jr; if (om <= 0 && dw < 0) dw = 0; o.w = Math.max(0, om + dw * dt); o.I = I; Mz += -o.s * Qm; o.ang += o.s * o.w * dt; if (o.broken || o.eff < 1) vib += (o.w / 500) ** 2 * (o.broken ? 1 : .4);
    }
    // gyroscopic moment of the spinning rotors
    Mx += -w[1] * Hz; My += w[0] * Hz;
    // airframe drag
    const Va = Math.hypot(ub, vb, wb), qd = .5 * rho * Va; Fx -= qd * af.cda[0] * ub; Fy -= qd * af.cda[1] * vb; Fz -= qd * af.cda[2] * wb; const rd = .5 * rho * af.arm ** 4 * .9; Mx -= rd * w[0] * Math.abs(w[0]); My -= rd * w[1] * Math.abs(w[1]); Mz -= rd * w[2] * Math.abs(w[2]);
    // world forces
    let wx = R[0] * Fx + R[1] * Fy + R[2] * Fz, wy = R[3] * Fx + R[4] * Fy + R[5] * Fz, wz = R[6] * Fx + R[7] * Fy + R[8] * Fz;
    if (this.chute.state === 'open') { const c = this.chute; c.t += dt; c.k = clamp((c.t - .25) / .9, 0, 1); const S = this.m * G / (.5 * 1.05 * 4 * 4), f = .5 * rho * S * c.k * c.k * Va, fx = -f * ax, fy = -f * ay, fz = -f * az; wx += fx; wy += fy; wz += fz; const bx = R[0] * fx + R[3] * fy + R[6] * fz, byy = R[1] * fx + R[4] * fy + R[7] * fz, l = af.hz + .22; Mx += -l * byy; My += l * bx; Mx -= w[0] * .05 * c.k * af.m; My -= w[1] * .05 * c.k * af.m; Mz -= w[2] * .03 * c.k; }
    // payload
    const pay = this.pay; if (pay.state === 'slung' || pay.state === 'free') this.stepPayload(dt, f => { wx += f[0]; wy += f[1]; wz += f[2]; const bx = R[0] * f[0] + R[3] * f[1] + R[6] * f[2], byy = R[1] * f[0] + R[4] * f[1] + R[7] * f[2]; Mx += .06 * byy; My += -.06 * bx; });
    // contact
    this.contactN = 0; if (zr < 1.2 || this.k % 2 === 0 || this.touch) { const c = this.contacts(dt); wx += c[0]; wy += c[1]; wz += c[2]; Mx += c[3]; My += c[4]; Mz += c[5]; this.cf = c; }
    // integrate
    const m = this.m, J = this.J; this.sf[0] = (R[0] * wx + R[3] * wy + R[6] * wz) / m; this.sf[1] = (R[1] * wx + R[4] * wy + R[7] * wz) / m; this.sf[2] = (R[2] * wx + R[5] * wy + R[8] * wz) / m;
    this.acc[0] = wx / m; this.acc[1] = wy / m; this.acc[2] = wz / m - G; v[0] += this.acc[0] * dt; v[1] += this.acc[1] * dt; v[2] += this.acc[2] * dt; p[0] += v[0] * dt; p[1] += v[1] * dt; p[2] += v[2] * dt;
    w[0] += (Mx - (J[2] - J[1]) * w[1] * w[2]) / J[0] * dt; w[1] += (My - (J[0] - J[2]) * w[2] * w[0]) / J[1] * dt; w[2] += (Mz - (J[1] - J[0]) * w[0] * w[1]) / J[2] * dt;
    qrotStep(this.q, w[0], w[1], w[2], dt); qmat(this.q, R); this.vib = vib;
    // battery: Thevenin model, one RC pair, cold raises resistance
    const Tk = bat.T, rt = Math.exp(clamp((25 - Tk) * .028, -.5, 1.6)), low = bat.soc < .15 ? 1 + (.15 - bat.soc) * 6 : 1, R0 = af.Rc * af.cells * rt * low * .62, R1 = af.Rc * af.cells * rt * low * .38; bat.rs = rt; bat.I = Ib; bat.v1 += (Ib * R1 - bat.v1) * dt / 18; const capT = 1 - clamp((15 - Tk) * .006, 0, .25); bat.soc -= Ib * dt / (bat.cap * capT); const vt = ocv(bat.soc) * af.cells - Ib * R0 - bat.v1; bat.v += (Math.max(vt, af.cells * 2.2) - bat.v) * .25; bat.used += Ib * dt / 3.6; bat.wh += Ib * bat.v * dt / 3600; bat.T += ((Ib * Ib * (R0 + R1)) - (Tk - this.env.temp) * .28 * (af.battM / .5) * (1 + Va * .12)) / (af.battM * 1050) * dt;
    // sensors
    this.sense(dt); if (this.k % 2 === 0) this.fc.update(.002);
    if (this.k % 50 === 0) this.slow(.05);
    this.k++; this.t += dt;
  }
  vn(i) { const a = this.t * 1000 / 90 + i * 37.7, k = Math.floor(a), f = a - k, h = n => { const s = Math.sin(n * 127.1 + i * 311.7 + this.opt.seed) * 43758.5453; return (s - Math.floor(s)) * 2 - 1; }; return lerp(h(k), h(k + 1), f * f * (3 - 2 * f)); }

  stepPayload(dt, apply) {
    const P = this.pay, p = this.p, R = this.R, v = this.v, wi = this.wind, hk = [p[0] - R[2] * .06, p[1] - R[5] * .06, p[2] - R[8] * .06], half = .09; let fx = 0, fy = 0, fz = -P.m * G; const ax = P.v[0] - wi.x, ay = P.v[1] - wi.y, az = P.v[2] - wi.z, d = .5 * this.rho * .035 * Math.hypot(ax, ay, az); fx -= d * ax; fy -= d * ay; fz -= d * az;
    if (P.state === 'slung') { P.L += clamp(P.Ls - P.L, -1.2 * dt, 1.2 * dt); const dx = hk[0] - P.p[0], dy = hk[1] - P.p[1], dz = hk[2] - P.p[2], l = Math.hypot(dx, dy, dz) || 1e-6, L = Math.max(P.L, .12); P.T = 0; if (l > L) { const rv = ((v[0] - P.v[0]) * dx + (v[1] - P.v[1]) * dy + (v[2] - P.v[2]) * dz) / l, kS = P.m * 2200, cS = P.m * 50; const T = P.T = Math.max(0, kS * (l - L) + cS * rv), ux = dx / l, uy = dy / l, uz = dz / l; fx += T * ux; fy += T * uy; fz += T * uz; apply([-T * ux, -T * uy, -T * uz]); } }
    const g = this.world.below(P.p[0], P.p[1], P.p[2] + .3) + half, pen = g - P.p[2]; P.touch = pen > 0; if (pen > 0) { const N = Math.max(0, P.m * (1500 * pen - 60 * P.v[2])); if (P.v[2] < -2.5 && !P.hit) { P.hit = -P.v[2]; } fz += N; const sp = Math.hypot(P.v[0], P.v[1]), fr = Math.min(.7 * N, P.m * sp / dt * .5); if (sp > 1e-4) { fx -= fr * P.v[0] / sp; fy -= fr * P.v[1] / sp; } }
    for (let i = 0; i < 3; i++) P.v[i] += [fx, fy, fz][i] / P.m * dt; for (let i = 0; i < 3; i++) P.p[i] += P.v[i] * dt;
    if (P.state === 'free' && P.touch && Math.hypot(...P.v) < .05 && !P.landed) { P.landed = P.p.slice(); const dz = this.world.dropZone, e = Math.hypot(P.p[0] - dz.x, P.p[1] - dz.y); this.say(e < 60 ? `Package down, ${e.toFixed(1)} m from the drop point${P.hit ? `, hit at ${P.hit.toFixed(1)} m/s` : ', soft touchdown'}` : `Package on the ground${P.hit ? `, hit at ${P.hit.toFixed(1)} m/s` : ''}`, P.hit > 6 ? 'bad' : 'good'); P.state = 'down'; P.v = [0, 0, 0]; }
  }
  sling() { const P = this.pay; if (P.state !== 'attached') return false; const R = this.R, z = this.payZ; P.p = [this.p[0] + R[2] * z, this.p[1] + R[5] * z, this.p[2] + R[8] * z]; P.v = this.v.slice(); P.state = 'slung'; P.L = P.Ls = Math.abs(z) - .06; this.massProps(); return true; }
  release() { const P = this.pay; if (P.state === 'attached') this.sling(); if (P.state !== 'slung') return false; P.state = 'free'; P.hit = 0; P.T = 0; this.say('Package released', 'good'); return true; }

  contacts(dt) {
    const R = this.R, p = this.p, v = this.v, w = this.w, world = this.world, af = this.af, out = [0, 0, 0, 0, 0, 0], c = this._c || (this._c = {}); let any = false; const kN = this.m * 900, cN = this.m * 26, cgz = this.cg;
    const near = p[2] - this.surf < af.arm + af.D + 1 + Math.abs(v[2]) * .1; if (!near && this.k % 4) return this.touch ? this.cf : out;
    for (let i = 0; i < this.pts.length; i++) {
      const pt = this.pts[i], b0 = pt.p[0], b1 = pt.p[1], b2 = pt.p[2], rx = R[0] * b0 + R[1] * b1 + R[2] * b2, ry = R[3] * b0 + R[4] * b1 + R[5] * b2, rz = R[6] * b0 + R[7] * b1 + R[8] * b2; if (!world.contact(p[0] + rx, p[1] + ry, p[2] + rz, c)) continue; any = true;
      const z2 = b2 - cgz, lx = w[1] * z2 - w[2] * b1, ly = w[2] * b0 - w[0] * z2, lz = w[0] * b1 - w[1] * b0, vx = v[0] + R[0] * lx + R[1] * ly + R[2] * lz, vy = v[1] + R[3] * lx + R[4] * ly + R[5] * lz, vz = v[2] + R[6] * lx + R[7] * ly + R[8] * lz; const vn = vx * c.nx + vy * c.ny + vz * c.nz;
      if (c.kind === 'water') { if (!this.lost) { this.lost = true; this.crash('Ditched in the river', Math.hypot(...v)); } this.fc.disarm(); v[0] *= .97; v[1] *= .97; v[2] = v[2] * .9 + .3 * dt; out[2] += this.m * G * .15; continue; }
      if (pt.rotor !== undefined) { const o = this.rot[pt.rotor]; if (o.w > 120 && !o.broken) { o.broken = true; this.say(`Propeller ${pt.rotor + 1} hit ${art(c.kind)}`, 'bad'); } if (c.kind === 'tree') continue; }
      if (c.kind === 'tree') { out[0] -= this.m * 1.6 * vx / this.pts.length; out[1] -= this.m * 1.6 * vy / this.pts.length; out[2] -= this.m * 1.6 * vz / this.pts.length; this.inTree = this.t; continue; }
      const lim = this.chute.state === 'open' ? 6.5 : pt.foot ? 3.6 : 2.4; if (-vn > lim && !this.crashed) this.crash(`Hit ${art(c.kind)} at ${(-vn).toFixed(1)} m/s`, -vn);
      const N = clamp(kN * Math.min(c.d, .12) / 4 * 4 - cN * vn, 0, this.m * 900); let tx = vx - vn * c.nx, ty = vy - vn * c.ny, tz = vz - vn * c.nz; const ts = Math.hypot(tx, ty, tz), fr = ts > 1e-5 ? Math.min(.75 * N, this.m * 90 * ts) / ts : 0; const fx = N * c.nx - fr * tx, fy = N * c.ny - fr * ty, fz = N * c.nz - fr * tz; out[0] += fx; out[1] += fy; out[2] += fz; this.contactN += N;
      const bx = R[0] * fx + R[3] * fy + R[6] * fz, by = R[1] * fx + R[4] * fy + R[7] * fz, bz = R[2] * fx + R[5] * fy + R[8] * fz; out[3] += b1 * bz - z2 * by; out[4] += z2 * bx - b0 * bz; out[5] += b0 * by - b1 * bx;
    }
    this.touch = any; return out;
  }
  crash(why, sp) { if (this.crashed) return; const e = this.fc; this.crashed = { why, sp, t: this.t, mode: e.mode, p: this.p.slice(), bat: this.bat.soc, wind: this.wind.speed, rec: this.log.slice(-200) }; this.say(`Crash: ${why}`, 'bad'); this.rot.forEach((o) => { if (this.r() < .6) o.broken = true; }); e.disarm(); }
  deployChute() { if (this.chute.state !== 'stowed') return; if (this.agl < 3) return; this.chute.state = 'open'; this.chute.t = 0; this.fc.disarm(true); this.say('Parachute deployed, motors stopped', 'warn'); }

  /* ---------- sensors ---------- */
  sense(dt) {
    const s = this.sens, n = this.gauss, w = this.w, E = this.ekf; const rpm = this.rot.reduce((a, o) => a + o.w, 0) / this.rot.length, vb = .10 + .35 * (rpm / 700) ** 2 + 2.5 * this.vib;
    for (let i = 0; i < 3; i++) { s.g[i] = w[i] + s.gb[i] + n() * (.004 + .02 * this.vib); s.a[i] = this.sf[i] + s.ab[i] + n() * vb; this.accG[i] += s.g[i]; this.accA[i] += s.a[i]; s.gb[i] += n() * 1.2e-6; } this.accN++;
    if (this.accN === 4) { const a = this.accG.map(x => x / 4), b = this.accA.map(x => x / 4); E.predict(a, b, .004); this.accG.fill(0); this.accA.fill(0); this.accN = 0; this.lastA = b; if (this.k % 12 === 3) E.push(this.t); }
    const k = this.k;
    if (k % 40 === 0 && !this.fail.baro) { s.baroD += n() * .004 - s.baroD * 2e-5; const pw = -.25 * (this.ge - 1) * 4 * (this.fc.armed ? 1 : 0); const z = this.p[2] + s.baroD + pw + n() * .12 + .004 * this.wind.speed ** 2 * this.vn(9); E.upd([2, 15], [1, 1], z - E.p[2] - E.bb, .25, 6); this.baro = z; }
    if (k % 100 === 10) { const tilt = this.ekf.R[8]; s.mag = euler(this.q)[2] + this.fail.mag + n() * .025 + .012 * Math.sin(this.t * .05); if (tilt > .5) { const y = euler(E.q)[2], R = E.R; E.upd([6, 7, 8], [R[6], R[7], R[8]], wrap(s.mag - y), .006, this.fail.mag ? 0 : 5); } }
    // GNSS: 10 Hz, 120 ms late, slowly wandering error
    if (k % 100 === 50) {
      const q = this.fail.gps === 'lost' ? 'lost' : this.opt.gps, rtk = q === 'rtk', sg = rtk ? .012 : .75, tau = rtk ? 20 : 90, a = Math.exp(-.1 / tau), b = sg * Math.sqrt(1 - a * a); for (let i = 0; i < 3; i++) s.gpsE[i] = s.gpsE[i] * a + n() * b * (i === 2 ? 1.8 : 1);
      if (this.fail.gps === 'spoof') { s.jam[0] += .12; s.jam[1] += .05; } const ok = this.fail.gps !== 'lost'; s.sats = ok ? (rtk ? 24 : 17) + Math.round(Math.sin(this.t * .07) * 2) : 0; s.gpsOK = ok;
      if (ok) { const wn = rtk ? .006 : .12; s.gpsP = [0, 1, 2].map(i => this.p[i] + s.gpsE[i] + s.jam[i] + n() * wn * (i === 2 ? 1.6 : 1)); s.gpsQ.push({ t: this.t, p: s.gpsP, v: this.v.map(x => x + n() * .06), rtk }); }
      const m = s.gpsQ[0]; if (m && this.t - m.t > .11) { s.gpsQ.shift(); const h = E.at(m.t), rp = m.rtk ? .0016 : .35, rv = .012; let good = 0; for (let i = 0; i < 3; i++) { if (E.upd([i], [1], m.p[i] - h[1 + i], rp * (i === 2 ? 3.2 : 1), 6)) good++; E.upd([3 + i], [1], m.v[i] - h[4 + i], rv * (i === 2 ? 2 : 1), 8); } E.inn = Math.hypot(m.p[0] - h[1], m.p[1] - h[2]); if (good < 2) { if (++E.rej > 25) { for (let i = 0; i < 3; i++) { E.p[i] = m.p[i]; E.v[i] = m.v[i]; for (let j = 0; j < 16; j++) E.P[i * 16 + j] = E.P[j * 16 + i] = 0; E.P[i * 17] = 2; } E.rej = 0; if (this.fc.armed) this.say('Estimator reset to GNSS position', 'warn'); } } else E.rej = 0; this.lastGps = this.t; }
    }
    // leveling from gravity while GNSS is away
    if (k % 100 === 70 && this.t - (this.lastGps || 0) > 1) { const a = this.lastA, l = Math.hypot(...a); if (Math.abs(l - G) < 1.2) { const R = E.R; E.upd([7], [R[8]], -(a[0] / l - R[6]) * 1, .02); E.upd([6], [R[8]], (a[1] / l - R[7]), .02); } }
    if (k % 50 === 20) { const R = this.R, z = this.p[2] - .03, d = R[8] > .5 ? (z - this.world.below(this.p[0], this.p[1], z - af_leg(this))) / R[8] : 99; s.rng = d < 40 ? Math.max(0, d * (1 + n() * .004) + n() * .015) : Infinity; s.agl = s.rng < 40 ? Math.max(0, s.rng * E.R[8] - this.af.leg + .03) : null;
      if (this.opt.flow && s.agl !== null && s.agl < 25) { const sd = .06 + .012 * s.agl; E.upd([3], [1], this.v[0] + n() * sd - E.v[0], sd * sd * 2, 6); E.upd([4], [1], this.v[1] + n() * sd - E.v[1], sd * sd * 2, 6); this.lastFlow = this.t; } }
    if (k % 100 === 90 && this.opt.avoid) { const p = this.p, y = euler(this.q)[2]; for (let i = 0; i < 36; i++) { const a = y + i * TAU / 36, d = this.world.ray(p[0], p[1], p[2], Math.cos(a), Math.sin(a), 0, 22, .6); this.lidar[i] = d; } }
  }

  slow(dt) { // 20 Hz housekeeping
    const e = this.env, f = this.fc, s = this.stats, vh = Math.hypot(this.v[0], this.v[1]); if (f.armed) { s.tArmed += dt; s.dist += Math.hypot(...this.v) * dt; s.maxAlt = Math.max(s.maxAlt, this.p[2] - this.pad[2]); s.maxV = Math.max(s.maxV, Math.hypot(...this.v)); const er = Math.hypot(this.p[0] - this.ekf.p[0], this.p[1] - this.ekf.p[1]); s.posErr += er * er; s.posErrN++; }
    if (e.ice > 0 && e.temp < 0 && e.temp > -15) for (const o of this.rot) if (o.w > 100) o.ice = Math.min(1, o.ice + dt * e.ice * .0052); if (e.temp > 1) for (const o of this.rot) o.ice = Math.max(0, o.ice - dt * .05);
    this.world.setTurbine(this.world.rotorAngle + dt * clamp(this.env.wind, 0, 12) * .14);
    // tipped over on the ground or stuck: give up
    if (f.armed && this.touch && this.R[8] < .4) { this.flip = (this.flip || 0) + dt; if (this.flip > .6) this.crash('Tipped over on the ground', 0); } else this.flip = 0;
    if (f.armed && this.inTree && this.t - this.inTree < .2 && this.rot.filter(o => o.broken).length >= 1 && !this.crashed) this.crash('Flew into a tree', vh);
    const l = this.log, E = this.ekf, eu = euler(this.q), es = f.attSpE; l.push({ t: +this.t.toFixed(2), p: this.p.slice(), v: this.v.slice(), e: eu.map(x => x * R2D), sp: es ? es.map(x => x * R2D) : [0, 0, 0], est: E.p.slice(), psp: f.posSp ? f.posSp.slice() : null, w: this.w.map(x => x * R2D), wsp: f.rateSp.map(x => x * R2D), rpm: this.rot.map(o => Math.round(o.w * 9.5493)), V: this.bat.v, I: this.bat.I, soc: this.bat.soc, wind: [this.wind.x, this.wind.y, this.wind.z], mode: f.mode, agl: this.agl }); if (l.length > 12000) l.splice(0, 2000);
  }
  run(sec) { const n = Math.round(sec / DT); for (let i = 0; i < n; i++) this.step(); return this; }
  failRotor(i, kind = 'dead') { const o = this.rot[i]; if (!o) return; if (kind === 'dead') { o.dead = true; this.say(`Motor ${i + 1} stopped`, 'bad'); } else { o.eff = .72; this.say(`Propeller ${i + 1} chipped, 28 % thrust lost`, 'warn'); } }
  power() { return this.bat.I * this.bat.v; }
}
const art = k => k === 'ground' ? 'the ground' : k === 'solar' ? 'a solar panel' : k === 'roof' ? 'a roof' : k === 'bridge' ? 'the bridge' : 'a ' + k;
const af_leg = s => s.af.leg * .6;

/* ============================ FLIGHT CONTROLLER ============================
   Cascade: position P -> velocity PID -> attitude (tilt first) -> rate PID -> allocation.
   It sees only estimated state and sensor data, never the truth. */
class Flight {
  constructor(sim) {
    this.s = sim; const a = this.af = sim.af; this.armed = false; this.mode = 'position'; this.t = 0;
    this.g = { rate: a.rate.slice(), rateI: a.rateI.slice(), rateD: a.rateD.slice(), att: a.att.slice(), pos: .95, posZ: 1.1, vel: 2.4, velI: .7, velD: .12, velZ: 4.2, velZI: 1.6 };
    this.lp = [0, 1, 2].map(() => new LPF2(a.id === 'fpv5' ? 120 : 70, 500)); this.ld = [0, 1].map(() => new LPF2(a.id === 'fpv5' ? 70 : 40, 500)); this.wf = [0, 0, 0]; this.wl = [0, 0, 0]; this.iR = [0, 0, 0]; this.iV = [0, 0, 0]; this.rateSp = [0, 0, 0]; this.attSpE = [0, 0, 0]; this.velSp = [0, 0, 0]; this.vT = [0, 0, 0]; this.posSp = null; this.yawSp = null; this.thr = 0; this.home = null; this.lost = new Set(); this.land = 0; this.low = 0; this.wp = []; this.wi = 0; this.sat = false; this.spin = { f: 0, fi: 0, a: 1.4, r: .3, l: .038, c: 0 }; this.status = 'Disarmed';
  }
  get est() { return this.s.ekf; }
  hoverThrust() { return this.s.m * G; }
  arm() { const s = this.s; if (this.armed) return true; if (s.crashed || s.chute.state !== 'stowed') { s.say('Cannot arm: reset first', 'warn'); return false; } if (!s.sens.gpsOK && this.mode !== 'acro' && this.mode !== 'angle' && this.mode !== 'althold') { s.say('Cannot arm in this mode without GNSS', 'warn'); return false; } this.armed = true; this.home = this.est.p.slice(); this.home[2] -= this.af.leg; this.yawSp = euler(this.est.q)[2]; this.iR.fill(0); this.iV.fill(0); this.air = false; this.spool = 0; this.land = 0; this.padRef = s.pad.slice(); s.say('Armed'); this.trig = {}; return true; }
  disarm(q) { if (!this.armed) return; this.armed = false; this.status = 'Disarmed'; for (const o of this.s.rot) o.duty = 0; if (!q) this.s.say('Disarmed'); }
  setMode(m, why) { if (this.mode === m && m !== 'mission') return; this.mode = m; this.sub = null; this.posSp = null; this.brake = true; this.vT = this.est.v.slice(); this.hop = 0; const N = { acro: 'Acro', angle: 'Angle', althold: 'Altitude hold', position: 'Position hold', mission: 'Mission', rtl: 'Return home', land: 'Land' }; this.s.say(`${N[m] || m}${why ? ': ' + why : ''}`, why ? 'warn' : 'info'); }
  takeoff(alt = 12) { if (!this.armed && !this.arm()) return false; this.setMode('position'); this.sub = 'takeoff'; this.toAlt = this.home[2] + alt; return true; }
  startMission(wp) { if (wp) this.wp = wp.map(w => ({ ...w })); if (!this.wp.length) return false; if (!this.armed && !this.arm()) return false; this.setMode('mission'); this.wi = 0; this.leg = null; this.done = false; this.act = null; if (!this.air) { this.sub = 'takeoff'; this.toAlt = this.home[2] + Math.max(8, Math.min(this.wp[0].z, 30)); } return true; }

  update(dt) {
    const s = this.s, E = this.est, af = this.af, g = this.g; this.t += dt;
    const gy = s.sens.g; for (let i = 0; i < 3; i++) { const x = this.lp[i].f(gy[i] - E.bg[i]); this.wl[i] = this.wf[i]; this.wf[i] = x; }
    if (!this.armed) { this.eu = euler(E.q); return; }
    if (s.k % 10 === 0) this.failsafe(.01);
    if (!this.armed) return;
    if (s.k % 4 === 0) this.outer(.004);
    // attitude -> rate
    if (this.mode !== 'acro') { const q = E.q, d = this.qSp; if (d) { const e = qmul([q[0], -q[1], -q[2], -q[3]], d, [0, 0, 0, 0]); const n = Math.hypot(e[0], e[3]) || 1e-6, sg = e[0] < 0 ? -1 : 1; // split tilt and yaw so tilt always wins
        const tx = (e[0] * e[1] - e[2] * e[3]) / n, ty = (e[0] * e[2] + e[1] * e[3]) / n, yz = e[3] / n * sg; const mr = af.id === 'fpv5' ? 11 : 4.2; this.rateSp[0] = clamp(2 * g.att[0] * tx * 1, -mr, mr); this.rateSp[1] = clamp(2 * g.att[1] * ty, -mr, mr); this.rateSp[2] = clamp(2 * g.att[2] * yz * (this.lost.size ? 0 : 1) + (this.yawFF || 0), -2.2, 2.2); } }
    const spin = this.lost.size === 1 && s.rot.length === 4 ? this.spin : null; // one rotor gone on a quad: keep thrust up so the body spins, steer only the thrust axis
    if (spin && this.mode !== 'acro') { const R = E.R, up = R[8]; this.thr = Math.max(this.thr, this.hoverThrust() * (up > 0 ? spin.f : spin.fi)); this.rateSp[0] *= spin.a; this.rateSp[1] *= spin.a; }
    // rate PID -> angular acceleration
    const al = [0, 0, 0]; for (let i = 0; i < 3; i++) { const er = this.rateSp[i] - this.wf[i]; if (this.air && !this.sat && !(i === 2 && this.lost.size)) this.iR[i] = clamp(this.iR[i] + g.rateI[i] * er * dt, -40, 40); if (spin && i < 2) this.iR[i] = 0; al[i] = g.rate[i] * (spin ? spin.r : 1) * er + this.iR[i]; if (i < 2) al[i] -= g.rateD[i] * this.ld[i].f((this.wf[i] - this.wl[i]) / dt); }
    if (!this.air && this.thr < this.hoverThrust() * .6) { this.iR.fill(0); al[0] *= .3; al[1] *= .3; al[2] *= .2; }
    if (spin) { const wz = this.wf[2], a = clamp(wz * spin.l, -1.4, 1.4), J = s.J, x = al[0] + (J[2] - J[1]) / J[0] * this.wf[1] * wz * spin.c, y = al[1] + (J[0] - J[2]) / J[1] * this.wf[0] * wz * spin.c; al[0] = x * Math.cos(a) + y * Math.sin(a); al[1] = -x * Math.sin(a) + y * Math.cos(a); } // lead for motor lag, cancel gyroscopic coupling
    this.mix(this.thr, al[0] * s.J[0], al[1] * s.J[1], al[2] * s.J[2]);
  }

  /* pseudo-inverse allocation over the healthy rotors, roll/pitch first, then thrust, then yaw */
  alloc() {
    const r = this.s.rot, h = r.map((o, i) => i).filter(i => !this.lost.has(i)), ky = .016 * (this.af.D / .254), quad = r.length === 4; this.ky = ky; const yaw = this.lost.size === 0, rows = yaw ? 4 : 3, B = []; for (let a = 0; a < rows; a++) B.push(h.map(i => a === 0 ? 1 : a === 1 ? r[i].y : a === 2 ? -r[i].x : -r[i].s * ky));
    const M = B.map(a => B.map(b => a.reduce((t, x, k) => t + x * b[k], 0))), Inv = inv(M); this.Bi = r.map(() => [0, 0, 0, 0]); if (!Inv) return; h.forEach((i, k) => { for (let c = 0; c < rows; c++) { let t = 0; for (let a = 0; a < rows; a++) t += B[a][k] * Inv[a][c]; this.Bi[i][c] = t; } }); void quad;
  }
  mix(T, mx, my, mz) {
    const s = this.s, r = s.rot, n = r.length; if (!this.Bi) this.alloc(); const Bi = this.Bi, vb = s.bat.v, af = this.af, pr = s.prop, Ke = 60 / (TAU * af.kv), D = af.D, rho = s.rho0;
    // static prop model the controller believes in
    const l0 = this.l0 || (this.l0 = (() => { let l = .25; for (let i = 0; i < 60; i++) l = .5 * l + .5 * Math.sqrt(2 * Math.max(pr.a - pr.b * l, 0) / Math.PI); return l; })()), ct = pr.a - pr.b * l0, cp = ct * l0 + pr.c0 + pr.c2 * ct * ct;
    if (!this.Tmax || s.k % 500 === 0) { let w = 300; for (let i = 0; i < 30; i++) { const nn = w / TAU, f = pr.re ? reFac(nn * 60) : 1, Q = cp * f * rho * nn * nn * D ** 5 / TAU, I = Q / Ke + af.I0; w = .6 * w + .4 * Math.max(50, (vb - I * af.Rm) / Ke); } const nn = w / TAU; this.Tmax = ct * (pr.re ? reFac(nn * 60) : 1) * rho * nn * nn * D ** 4; }
    const Tx = this.Tmax, Tn = this.air ? Tx * .035 : Tx * .02, rp = [], y = []; let lo = 1e9, hi = -1e9; for (let i = 0; i < n; i++) { if (this.lost.has(i)) { rp.push(0); y.push(0); continue; } const b = Bi[i]; rp.push(b[1] * mx + b[2] * my); y.push(b[3] * mz); const base = b[0] * T + rp[i]; lo = Math.min(lo, base); hi = Math.max(hi, base); }
    let k = 1, sh = 0; const span = Tx - Tn; if (hi - lo > span) { k = span / (hi - lo); } // scale roll/pitch if impossible
    lo = 1e9; hi = -1e9; for (let i = 0; i < n; i++) if (!this.lost.has(i)) { const b = Bi[i][0] * T + rp[i] * k; lo = Math.min(lo, b); hi = Math.max(hi, b); } if (hi > Tx) sh = Tx - hi; if (lo + sh < Tn) sh = Math.min(Tn - lo, sh < 0 ? sh : 1e9); if (n === 4 && this.lost.size) sh = Math.min(sh, 0); let ys = 1; for (let i = 0; i < n; i++) if (!this.lost.has(i)) { const b = Bi[i][0] * T + rp[i] * k + sh, a = y[i]; if (a > 0) ys = Math.min(ys, Math.max(0, (Tx - b) / a)); if (a < 0) ys = Math.min(ys, Math.max(0, (Tn - b) / a)); }
    if (ys < .25 && Math.abs(mz) > 1e-4) ys = Math.max(ys, .25); this.sat = k < .98 || sh < -.02 * Tx;
    for (let i = 0; i < n; i++) { const o = r[i]; if (this.lost.has(i)) { o.duty = 0; o.cmd = 0; continue; } const t = clamp(Bi[i][0] * T + rp[i] * k + sh + y[i] * ys, Tn, Tx); o.cmd = t / Tx; let nn = Math.sqrt(t / (ct * rho * D ** 4)); if (pr.re) nn = Math.sqrt(t / (ct * reFac(nn * 60) * rho * D ** 4)); const w = nn * TAU, Q = t * cp / ct * D / TAU; o.wsp = (o.wsp || w) + (w - (o.wsp || w)) * .02; o.duty = clamp((Ke * w + af.Rm * (Q / Ke + af.I0) + (w - o.w) * Ke * .55) / vb, 0, 1); }
  }

  /* position / velocity / flight modes at 250 Hz */
  outer(dt) {
    const s = this.s, E = this.est, st = s.fail.rc ? { roll: 0, pitch: 0, yaw: 0, thr: 0 } : s.stick, af = this.af, p = E.p, v = E.v, eu = this.eu = euler(E.q), m = this.mode, g = this.g, agl = s.sens.agl; const tiltMax = af.tilt * D2R;
    if (this.yawSp === null) this.yawSp = eu[2];
    if (!this.air) { this.spool += dt; const base = this.hoverThrust(); if (m === 'acro' || m === 'angle') { } else if (this.spool < .9) { this.thr = base * .12; this.qSp = qFromYaw(this.yawSp); this.posSp = [p[0], p[1], p[2]]; this.vT = [0, 0, 0]; if (this.sub !== 'takeoff' && st.thr < .25) { this.spool = Math.min(this.spool, .89); this.status = 'Armed, on the ground'; return; } return; } if (this.thr > base * .75 && (p[2] - this.home[2] - af.leg > .12 || (s.sens.rng < 40 && agl > .15))) { this.air = true; this.iV[2] = clamp(this.iV[2], -2, 3); s.say('Airborne'); } }
    if (m === 'acro') { const rr = af.id === 'fpv5' ? 11 : 5, ex = x => x * (.35 + .65 * x * x); this.rateSp = [ex(st.roll) * rr, ex(st.pitch) * rr, -ex(st.yaw) * (af.id === 'fpv5' ? 7 : 3)]; this.manualThr(st); this.yawSp = eu[2]; this.status = 'Acro'; this.attSpE = eu; return; }
    const yawRate = -st.yaw * (af.id === 'fpv5' ? 3 : 1.6); const auto = m === 'mission' || m === 'rtl' || m === 'land'; this.yawFF = 0; if (Math.abs(st.yaw) > .03 && !this.lost.size) { this.yawSp = wrap(eu[2] + wrap(this.yawSp + yawRate * dt - eu[2])); if (Math.abs(wrap(this.yawSp - eu[2])) > .6) this.yawSp = wrap(eu[2] + .6 * Math.sign(wrap(this.yawSp - eu[2]))); this.yawFF = yawRate * .7; }
    if (this.lost.size) this.yawSp = eu[2];
    if (m === 'angle') { const ta = af.id === 'fpv5' ? 50 * D2R : tiltMax; this.setAtt(st.roll * ta, st.pitch * ta, this.yawSp); this.manualThr(st); this.status = 'Angle'; return; }
    const hOK = this.posOK = this.navOK(); let vx = 0, vy = 0, vz = null, hold = true;
    const cy = Math.cos(eu[2]), sy = Math.sin(eu[2]);
    if (m === 'althold' || (m === 'position' && !hOK)) { this.setAtt(st.roll * tiltMax * .8, st.pitch * tiltMax * .8, this.yawSp); vz = this.climb(st, dt); this.zLoop(vz, dt, Math.max(.6, E.R[8])); this.posSp = [p[0], p[1], this.posSp ? this.posSp[2] : p[2]]; this.status = hOK ? 'Altitude hold' : 'No position: altitude hold, drifting with the wind'; return; }
    if (!hOK) { // automatic flight without a position: come down level
      this.setAtt(0, 0, this.yawSp); this.blind = (this.blind || 0) + dt; vz = this.blind < 6 ? 0 : agl !== null && agl < 4 ? -.6 : -1.5; this.zLoop(vz, dt, 1); this.status = this.blind < 6 ? 'No position: holding level' : 'No position: landing where it is'; if (agl !== null && agl < .25) this.touchdown(dt); return;
    } this.blind = 0;
    let cruise = af.vmax, tgt = null, zt = null, vzmax = af.vz;
    if (this.sub === 'takeoff') { this.status = 'Taking off'; if (!this.posSp) this.posSp = p.slice(); tgt = [this.posSp[0], this.posSp[1]]; zt = this.toAlt; cruise = 2; vzmax = [Math.min(2.2, .6 + Math.max(0, p[2] - this.home[2] - af.leg) * .8), 2]; if (p[2] > this.toAlt - .4) { this.sub = null; this.posSp = [tgt[0], tgt[1], this.toAlt]; s.say(`Takeoff complete at ${Math.round(this.toAlt - this.home[2])} m`, 'good'); if (m === 'mission') this.leg = null; } }
    else if (m === 'position') {
      this.status = 'Holding still'; const c = Math.abs(st.roll) + Math.abs(st.pitch) > .03; if (c) { const f = st.pitch * af.vmax, l = -st.roll * af.vmax; vx = f * cy - l * sy; vy = f * sy + l * cy; const l0 = Math.hypot(vx, vy); if (l0 > af.vmax) { vx *= af.vmax / l0; vy *= af.vmax / l0; } hold = false; this.brake = true; this.status = 'Flying by stick'; }
      vz = this.climb(st, dt);
    } else if (m === 'mission') { const r = this.missionStep(dt); if (!r) return; tgt = r.t; zt = r.z; cruise = r.v; if (r.yaw !== undefined) this.slewYaw(r.yaw, dt); if (r.vz) vzmax = r.vz; if (r.ff) { vx = r.ff[0]; vy = r.ff[1]; } }
    else if (m === 'rtl') { const h = this.home, d = Math.hypot(h[0] - p[0], h[1] - p[1]), ra = h[2] + (this.rtlAlt || 30); if (!this.sub) { this.sub = d < 3 ? 'down' : 'climb'; this.rz = Math.max(ra, p[2]); this.posSp = p.slice(); } if (this.sub === 'climb') { this.status = 'Returning: climbing to a safe height'; tgt = [this.posSp[0], this.posSp[1]]; zt = this.rz; if (p[2] > this.rz - 1) this.sub = 'home'; } else if (this.sub === 'home') { this.status = `Returning: ${Math.round(d)} m to home`; tgt = [h[0], h[1]]; zt = this.rz; if (d > 5) this.slewYaw(Math.atan2(h[1] - p[1], h[0] - p[0]), dt); if (d < 1.2 && Math.hypot(v[0], v[1]) < 1) this.sub = 'down'; } if (this.sub === 'down') { const r = this.descend(h, dt); if (!r) return; tgt = r.t; vz = r.vz; cruise = 3; } }
    else if (m === 'land') { if (!this.landAt) this.landAt = null; if (!this.sub) { this.sub = 'down'; const sp = Math.hypot(v[0], v[1]), b = sp * .6; this.landP = [p[0] + (sp ? v[0] / sp * b : 0), p[1] + (sp ? v[1] / sp * b : 0)]; } const r = this.descend(this.landP, dt); if (!r) return; tgt = r.t; vz = r.vz; cruise = 4; }
    // position -> velocity
    if (tgt) { const ex = tgt[0] - p[0], ey = tgt[1] - p[1], d = Math.hypot(ex, ey); const k = g.pos, aB = af.id === 'fpv5' ? 5 : 2.6, sp = Math.min(cruise, d < aB / (k * k) ? k * d : Math.sqrt(Math.max(0, aB * (2 * d - aB / (k * k))))); vx += d > 1e-3 ? ex / d * sp : 0; vy += d > 1e-3 ? ey / d * sp : 0; const l = Math.hypot(vx, vy); if (l > cruise) { vx *= cruise / l; vy *= cruise / l; } if (!this.posSp) this.posSp = p.slice(); this.posSp[0] = tgt[0]; this.posSp[1] = tgt[1]; }
    else if (hold) { const sp = Math.hypot(v[0], v[1]); if (this.brake || !this.posSp) { if (sp < .5) { this.brake = false; this.posSp = [p[0], p[1], this.posSp ? this.posSp[2] : p[2]]; } } if (!this.brake) { vx = clamp(g.pos * (this.posSp[0] - p[0]), -3, 3); vy = clamp(g.pos * (this.posSp[1] - p[1]), -3, 3); } }
    if (zt !== null) { const ez = zt - p[2]; vz = clamp(g.posZ * ez, -vzmax[1], vzmax[0]); if (this.posSp) this.posSp[2] = zt; }
    // obstacle braking from the ring lidar
    this.blocked = false; if (s.opt.avoid && m !== 'land' && this.air && !(m === 'rtl' && this.sub === 'down')) { const sp = Math.hypot(vx, vy); if (sp > .2) { for (let i = 0; i < 36; i++) { const d = s.lidar[i]; if (d > 22) continue; const a = eu[2] + i * TAU / 36, ux = Math.cos(a), uy = Math.sin(a), c = vx * ux + vy * uy; if (c <= 0) continue; const mg = 2.2 + af.arm, lim = d < mg ? 0 : Math.sqrt(2 * 2.4 * (d - mg)); if (c > lim) { vx -= (c - lim) * ux; vy -= (c - lim) * uy; if (d < 14 && c > .9 * sp * .8) this.blocked = true; } } }
      if (auto && this.blocked && Math.hypot(v[0], v[1]) < 4) this.hop = 1.2; if (this.hop > 0 && auto) { this.hop -= dt; vz = Math.max(vz || 0, 2); this.status = 'Obstacle ahead: climbing over it'; } if (this.blocked && !auto) this.status = 'Obstacle: braking'; }
    // velocity -> acceleration, slew-limited
    const aM = af.id === 'fpv5' ? 12 : 5.5, dv = aM * dt, dx = vx - this.vT[0], dy = vy - this.vT[1], dl = Math.hypot(dx, dy), q = dl > dv ? dv / dl : 1; const ox = this.vT[0], oy = this.vT[1]; this.vT[0] += dx * q; this.vT[1] += dy * q; const fx = (this.vT[0] - ox) / dt * .55, fy = (this.vT[1] - oy) / dt * .55;
    const ex = this.vT[0] - v[0], ey = this.vT[1] - v[1]; const aL = G * Math.tan(tiltMax); let ax = g.vel * ex + this.iV[0] + fx, ay = g.vel * ey + this.iV[1] + fy; const al = Math.hypot(ax, ay); if (al > aL) { ax *= aL / al; ay *= aL / al; } else if (this.air) { this.iV[0] = clamp(this.iV[0] + g.velI * ex * dt, -6, 6); this.iV[1] = clamp(this.iV[1] + g.velI * ey * dt, -6, 6); }
    this.zLoop(vz === null ? 0 : vz, dt, 0, ax, ay); this.velSp = [this.vT[0], this.vT[1], vz]; this.accSp = [ax, ay];
  }
  slewYaw(y, dt) { const d = wrap(y - this.yawSp); this.yawSp = wrap(this.yawSp + clamp(d, -1.1 * dt, 1.1 * dt)); }
  climb(st, dt) { const p = this.est.p, g = this.g, s = this.s; if (!this.posSp) this.posSp = p.slice(); if (Math.abs(st.thr) > .06) { const u = st.thr > 0 ? st.thr * this.af.vz[0] : st.thr * this.af.vz[1], a = s.sens.agl; { const v = this.est.v[2]; this.posSp[2] = p[2] + v * .12 + v * Math.abs(v) / 8.5; } /* where it will have stopped */ let vz = u; if (vz < 0 && a !== null && a < 4 && s.sens.rng < 40) vz = Math.max(vz, -Math.max(.5, a * .7)); if (this.air && a !== null && a < .2 && st.thr < -.5) this.touchdown(dt); else this.low = 0; return vz; } if (!this.air) return 0; return clamp(g.posZ * (this.posSp[2] - p[2]), -2, 2); }
  zLoop(vz, dt, cosT, ax = 0, ay = 0) {
    const E = this.est, g = this.g, af = this.af, m = this.s.m; const sl = 5 * dt; this.vT[2] += clamp(vz - this.vT[2], -sl, sl); const e = this.vT[2] - E.v[2]; let az = g.velZ * e + this.iV[2]; const Tm = (this.Tmax || 5) * (this.s.rot.length - this.lost.size) * .92;
    az = clamp(az, -.75 * G, 12); if (cosT) { const T = m * (G + az) / cosT; if (T < Tm) this.iV[2] = clamp(this.iV[2] + g.velZI * e * dt, -6, 7); this.thr = clamp(T, 0, Tm); return; }
    // vertical first, then whatever tilt is left
    let fz = m * (G + az); if (fz > Tm) fz = Tm; else if (this.air || e > 0) this.iV[2] = clamp(this.iV[2] + g.velZI * e * dt, -6, 7); let fx = m * ax, fy = m * ay; const tl = Math.tan(af.tilt * D2R) * Math.max(fz, m * G * .5), h = Math.hypot(fx, fy), mx = Math.min(tl, Math.sqrt(Math.max(0, Tm * Tm - fz * fz)) + .12 * m * G); if (h > mx) { fx *= mx / h; fy *= mx / h; }
    const l = Math.hypot(fx, fy, fz) || 1; this.qSp = qFromZYaw(fx / l, fy / l, fz / l, this.yawSp); this.attSpE = euler(this.qSp); this.thr = clamp(fx * E.R[2] + fy * E.R[5] + fz * E.R[8], 0, Tm);
  }
  setAtt(roll, pitch, yaw) { const a = this.qSp = eul2q(roll, pitch, yaw); this.attSpE = [roll, pitch, yaw]; return a; }
  manualThr(st) { const x = (st.thr + 1) / 2, hov = this.hoverThrust(), mx = (this.Tmax || 5) * this.s.rot.length, h = hov / mx; const c = x < .5 ? x * 2 * h : h + (x - .5) * 2 * (1 - h) * (x - .5 < .2 ? .7 + (x - .5) * 1.5 : 1); this.thr = c * mx; if (!this.air && this.thr > .8 * hov && this.s.sens.agl > .1) { this.air = true; this.s.say('Airborne'); } if (this.air && x < .02 && this.s.sens.agl < .12) this.touchdown(.004); }
  descend(h, dt) { const s = this.s, p = this.est.p, a = s.sens.agl, d = Math.hypot(h[0] - p[0], h[1] - p[1]); let t = [h[0], h[1]]; this.status = 'Landing'; // marker on the pad, seen by the down camera
    const pr = s.pad, tr = Math.hypot(s.p[0] - pr[0], s.p[1] - pr[1]); if (s.opt.precland && a !== null && a < 14 && a > .25 && tr < .6 * a + 1 && Math.hypot(h[0] - pr[0], h[1] - pr[1]) < 5 && s.env.fog < .8) { if (!this.mk) { s.say('Landing marker in sight', 'good'); this.mo = null; } this.mk = true; const ox = pr[0] - s.p[0] + s.gauss() * .03, oy = pr[1] - s.p[1] + s.gauss() * .03, tx = p[0] + ox, ty = p[1] + oy; this.mo = this.mo ? [this.mo[0] + (tx - this.mo[0]) * .02, this.mo[1] + (ty - this.mo[1]) * .02] : [tx, ty]; t = this.mo.slice(); this.status = 'Landing on the marker'; } else if (this.mk && this.mo) { t = this.mo.slice(); if (a === null || a > 16) this.mk = false; }
    const e = Math.hypot(t[0] - p[0], t[1] - p[1]); const fast = this.af.vz[1] * .75; let vz = a === null ? -fast : -clamp(a * .42, .45, fast); if (a !== null && a < 5 && a > .4 && e > .3 + a * .15 && !this.lost.size) vz = e > 1 ? 0 : -.2; if (this.lost.size && s.rot.length === 4) t = [p[0], p[1]]; if (a !== null && a < .2) { this.touchdown(dt); if (!this.armed) return null; vz = -.6; } void d; return { t, vz }; }
  touchdown(dt) { const s = this.s, v = this.est.v; if (this.lost.size && s.rot.length === 4) this.low = 1; /* spinning: cut at once and drop the last 20 cm */ else if (Math.abs(v[2]) < .25 && s.sens.agl < .2) this.low += dt; else this.low = 0; this.iV[2] = Math.max(this.iV[2] - 5 * dt, -8); if (this.low > .5) { this.low = 0; const d = Math.hypot(s.p[0] - s.pad[0], s.p[1] - s.pad[1]); this.air = false; this.mk = false; this.disarm(true); s.say(d < 30 ? `Landed ${d < 1 ? Math.round(d * 100) + ' cm' : d.toFixed(1) + ' m'} from the pad centre` : 'Landed', 'good'); this.landedAt = s.t; } }

  missionStep(dt) {
    const s = this.s, p = this.est.p, v = this.est.v, w = this.wp[this.wi], h = this.home, vh = Math.hypot(v[0], v[1]); if (!w) { if (!this.done) { this.done = true; s.say('Mission complete', 'good'); this.setMode('rtl'); } return null; }
    const n = this.wp.length, Z = h[2] + w.z; if (!this.leg) { const a = this.wi ? this.wp[this.wi - 1] : null; this.leg = { a: a ? [a.x, a.y, h[2] + a.z] : p.slice() }; this.act = null; }
    const A = this.leg.a, lx = w.x - A[0], ly = w.y - A[1], L = Math.hypot(lx, ly), d = Math.hypot(w.x - p[0], w.y - p[1]), yaw = L > 2 ? Math.atan2(ly, lx) : this.yawSp, stop = w.act || w.hold || this.wi === n - 1, vs = Math.min(w.v || 8, this.af.vmax); this.status = `Waypoint ${this.wi + 1} of ${n}, ${Math.round(d)} m`;
    if (this.act) return this.doAct(w, Z, dt);
    if (d < (stop ? .9 : Math.max(2, vh * .7)) && Math.abs(p[2] - Z) < (stop ? .8 : 3) && (!stop || vh < .8)) { if (stop && (w.act || w.hold)) { this.act = { t: 0, k: w.act || 'hold' }; return this.doAct(w, Z, dt); } s.say(`Waypoint ${this.wi + 1} reached`); this.wi++; this.leg = null; return this.missionStep(dt); }
    // carrot on the leg: stays on the line in wind
    if (L < 2) return { t: [w.x, w.y], z: Z, v: vs, yaw };
    const ux = lx / L, uy = ly / L, al = clamp((p[0] - A[0]) * ux + (p[1] - A[1]) * uy, 0, L), xt = -(p[0] - A[0]) * uy + (p[1] - A[1]) * ux; this.xt = xt; if (al > 5 && al < L - 5) { s.stats.xtMax = Math.max(s.stats.xtMax, Math.abs(xt)); s.stats.xt2 = (s.stats.xt2 || 0) + xt * xt; s.stats.xtN = (s.stats.xtN || 0) + 1; } const rem = L - al; let sp = vs; if (stop) sp = Math.min(sp, Math.sqrt(2 * 1.9 * Math.max(rem - .4, 0)) + .25); else { const b = this.wp[this.wi + 1], t = Math.abs(wrap(Math.atan2(b.y - w.y, b.x - w.x) - Math.atan2(ly, lx))), vc = vs * clamp(1 - t / 2.2, .18, 1); sp = Math.min(sp, Math.sqrt(vc * vc + 2 * 1.9 * rem)); if (rem < 1) sp = 0; } // at the point, waiting for height: hold
    const ld = clamp(vs * .6, 2, 8), tz = lerp(A[2], Z, clamp((al + ld * .5) / L, 0, 1)); if (stop && rem < 4) return { t: [w.x, w.y], z: Z, v: vs, yaw }; return { t: [A[0] + ux * al, A[1] + uy * al], z: Math.abs(A[2] - Z) < 1 ? Z : tz, v: Math.max(sp * 1.15, 3), yaw, ff: [ux * sp, uy * sp] };
  }
  doAct(w, Z, dt) {
    const s = this.s, a = this.act, p = this.est.p; a.t += dt; const r = { t: [w.x, w.y], z: Z, v: 3, yaw: w.yaw !== undefined ? w.yaw : this.yawSp }, next = () => { this.wi++; this.leg = null; this.act = null; };
    if (a.k === 'photo') { this.status = 'Taking a photo'; if (a.t > 1.6 && !a.done) { a.done = true; s.photos = (s.photos || 0) + 1; s.say(`Photo ${s.photos} taken`, 'good'); if (s.onPhoto) s.onPhoto(s.photos); } if (a.t > 2.2) next(); }
    else if (a.k === 'orbit') { const R = w.r || 25, T = TAU * R / 5; a.cx = a.cx || [w.cx !== undefined ? w.cx : w.x, w.cy !== undefined ? w.cy : w.y]; a.a0 = a.a0 === undefined ? Math.atan2(p[1] - a.cx[1], p[0] - a.cx[0]) : a.a0; const th = a.a0 + TAU * a.t / T; this.status = `Orbit ${Math.round(a.t / T * 100)} %`; r.t = [a.cx[0] + R * Math.cos(th), a.cx[1] + R * Math.sin(th)]; r.ff = [-5 * Math.sin(th), 5 * Math.cos(th)]; r.v = 8; r.yaw = Math.atan2(a.cx[1] - p[1], a.cx[0] - p[0]); if (a.t > T) next(); }
    else if (a.k === 'deliver') {
      const P = s.pay, g = s.sens.agl; if (a.st === undefined) { a.st = 0; if (P.state === 'none' || P.state === 'down') { s.say('No package on board, skipping delivery', 'warn'); next(); return r; } if (P.state === 'attached') s.sling(); }
      if (a.st === 0) { this.status = `Lowering package, ${P.L.toFixed(1)} m of cable`; P.Ls = Math.min(25, P.L + .5); if (P.touch || P.T < .1 * P.m * G && P.L > 2) { a.sl = (a.sl || 0) + dt; if (a.sl > .5) { s.release(); a.st = 1; a.t = 0; } } else a.sl = 0; if (P.L >= 25) { s.say('Cable too short, releasing', 'warn'); s.release(); a.st = 1; a.t = 0; } void g; } else { this.status = 'Winding the cable in'; P.L = Math.max(0, P.L - 2.5 * dt); if (P.L <= 0) next(); }
    } else { this.status = `Holding ${a.t.toFixed(0)} s`; if (a.t > (w.hold || 3)) next(); }
    return r;
  }
  navOK() { const s = this.s; return s.t - (s.lastGps || 0) < 2.5 || (s.opt.flow && s.t - (s.lastFlow || -9) < .5); }

  failsafe(dt) {
    const s = this.s, b = s.bat, T = this.trig, p = this.est.p, once = (k, f) => { if (!T[k]) { T[k] = 1; f(); } }; const manual = this.mode === 'acro' || this.mode === 'angle';
    // motor-out detection from rpm telemetry
    for (let i = 0; i < s.rot.length; i++) { const o = s.rot[i]; if (this.lost.has(i) || !this.air) continue; if ((o.w < .62 * (o.wsp || 0) && o.I < .2 && o.duty > .1) || (o.broken && s.agl > .4)) { o.ft = (o.ft || 0) + dt; if (o.ft > .06) { this.lost.add(i); this.Bi = null; const r = s.rot.length === 6 && this.lost.size === 1; s.say(r ? `Motor ${i + 1} lost: flying on five, yaw given up` : s.rot.length === 4 && this.lost.size === 1 ? `Motor ${i + 1} lost: spinning to stay upright, coming down` : `Motor ${i + 1} lost: too few rotors left`, 'bad'); if (r && !manual) { this.af.vmax = 6; if (this.mode !== 'land') this.setMode('rtl', 'motor failure'); } else if (s.opt.parachute && s.agl > 6) this.chuteT = s.t + .1; else if (!manual) { this.af.vmax = 4; this.af.tilt = 20; if (this.mode !== 'land') this.setMode('land', 'motor failure'); } } } else o.ft = 0; }
    if (this.chuteT && s.t > this.chuteT) { this.chuteT = 0; s.deployChute(); return; }
    if (s.opt.parachute && this.air && s.R[8] < .1 && this.est.v[2] < -4 && this.mode !== 'acro') { s.deployChute(); return; }
    if (!this.air) return;
    const cell = b.v / this.af.cells, d = Math.hypot(p[0] - this.home[0], p[1] - this.home[1]); this.pavg = this.pavg ? this.pavg + (s.power() - this.pavg) * dt * .1 : s.power(); const Wh = this.af.mah / 1000 * this.af.cells * 3.75, tHome = d / Math.min(this.af.vmax * .75, 9) + 40; this.need = this.pavg * tHome / 3600 / Wh * 1.25 + .10; this.left = Math.max(0, (b.soc - .08) * Wh * 3600 / this.pavg);
    this.lowV = cell < 3.3 ? (this.lowV || 0) + dt : 0; if (b.soc < this.need + .08) once('w', () => s.say(`Battery ${Math.round(b.soc * 100)} %: head home soon`, 'warn'));
    if (!manual && s.opt.failsafe !== false) {
      if (b.soc < this.need && this.mode !== 'rtl' && this.mode !== 'land') once('rtl', () => this.setMode('rtl', 'battery only just covers the way home')); if ((b.soc < .05 || this.lowV > 4) && this.mode !== 'land') once('crit', () => this.setMode('land', this.lowV > 4 ? 'cell voltage collapsing' : 'battery critical'));
      if (s.fail.rc && this.mode !== 'rtl' && this.mode !== 'land' && this.mode !== 'mission') { this.rcT = (this.rcT || 0) + dt; if (this.rcT > 1) once('rc', () => this.setMode('rtl', 'radio link lost')); } if (!s.fail.rc) { this.rcT = 0; T.rc = 0; }
      if (d > 1120 && this.mode !== 'rtl' && this.mode !== 'land') this.setMode('rtl', 'geofence at 1.1 km');
      if (!this.navOK()) once('gps', () => s.say('GNSS lost: no position estimate', 'bad')); else T.gps = 0;
    }
  }
}
function eul2q(r, p, y) { const a = Math.cos(r / 2), b = Math.sin(r / 2), c = Math.cos(p / 2), d = Math.sin(p / 2), e = Math.cos(y / 2), f = Math.sin(y / 2); return [a * c * e + b * d * f, b * c * e - a * d * f, a * d * e + b * c * f, a * c * f - b * d * e]; }
function inv(m) { const n = m.length, a = m.map((r, i) => [...r, ...r.map((_, j) => i === j ? 1 : 0)]); for (let c = 0; c < n; c++) { let p = c; for (let r = c + 1; r < n; r++) if (Math.abs(a[r][c]) > Math.abs(a[p][c])) p = r; if (Math.abs(a[p][c]) < 1e-12) return null;[a[c], a[p]] = [a[p], a[c]]; const d = a[c][c]; for (let j = 0; j < 2 * n; j++) a[c][j] /= d; for (let r = 0; r < n; r++) if (r !== c) { const f = a[r][c]; for (let j = 0; j < 2 * n; j++) a[r][j] -= f * a[c][j]; } } return a.map(r => r.slice(n)); }

root.Sim = { Sim, AIRFRAMES, SITES, WEATHER, PROPS, DT, euler, qmat, eul2q, wrap, G, R2D, D2R, ocv };
})(typeof globalThis !== 'undefined' ? globalThis : this);
