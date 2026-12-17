/* Ready-made missions and the path checker. Heights are metres above the home pad. */
(function (root) {
'use strict';
function presets(W) {
  const c = W.church, b = W.bridge, t = W.turbine, d = W.dropZone, rx = W.riverX;
  const survey = []; for (let i = 0; i < 6; i++) { const y = -188 + i * 14.5, a = i % 2 ? -42 : -158, e = i % 2 ? -158 : -42; survey.push({ x: a, y, z: 26, v: 7, act: i ? undefined : undefined }, { x: (a + e) / 2, y, z: 26, v: 7, act: 'photo' }, { x: e, y, z: 26, v: 7 }); }
  return {
    tour: { name: 'Sightseeing loop', air: 'x450', note: 'Church, gorge, bridge and home. A good first look.', wp: [{ x: 40, y: -70, z: 22, v: 9 }, { x: c.x - 36, y: c.y + 8, z: 20, v: 9 }, { x: c.x - 34, y: c.y, z: 17, v: 5, act: 'orbit', cx: c.x, cy: c.y, r: 34 }, { x: 215, y: -175, z: 14, v: 9 }, { x: rx(-110), y: -110, z: -14, v: 8 }, { x: rx(-55), y: -50, z: -28, v: 7 }, { x: b.x, y: b.y - 42, z: -27, v: 6, act: 'photo' }, { x: b.x, y: b.y, z: -27, v: 6 }, { x: rx(125), y: 125, z: -24, v: 7 }, { x: rx(185), y: 190, z: 18, v: 6 }, { x: 150, y: 100, z: 38, v: 11 }, { x: 30, y: 40, z: 22, v: 9 }] },
    deliver: { name: 'Village delivery', air: 'hexa', payload: 1.5, note: 'Carry 1.5 kg across the gorge, lower it on the winch, fly back.', wp: [{ x: 60, y: 24, z: 45, v: 11 }, { x: d.x - 55, y: d.y, z: 45, v: 12 }, { x: d.x, y: d.y, z: d.z + 14, v: 6, act: 'deliver' }, { x: d.x - 8, y: d.y, z: 45, v: 4 }, { x: 60, y: 24, z: 45, v: 12 }] },
    survey: { name: 'Orchard survey', air: 'x450', note: 'Six parallel passes over the apricot orchard with photos.', wp: survey },
    turbine: { name: 'Turbine inspection', air: 'x450', note: 'Close look at the wind turbine, blades turning. Stay upwind.', wp: [{ x: -250, y: -60, z: 45, v: 13 }, { x: t.x + 42, y: t.y, z: t.z, v: 8, act: 'photo', yaw: Math.PI }, { x: t.x + 30, y: t.y + 30, z: t.z + 12, v: 5 }, { x: t.x, y: t.y + 40, z: t.z, v: 5, act: 'photo', yaw: -Math.PI / 2 }, { x: t.x - 40, y: t.y, z: t.z, v: 5, act: 'photo', yaw: 0 }, { x: t.x, y: t.y - 42, z: t.z + 10, v: 5 }, { x: -250, y: -70, z: 48, v: 13 }] },
    square: { name: 'Square test', air: null, note: 'A 60 m square at 15 m. Useful for tuning and wind tests.', wp: [{ x: 0, y: 60, z: 15, v: 7, hold: 2 }, { x: -60, y: 60, z: 15, v: 7, hold: 2 }, { x: -60, y: 0, z: 15, v: 7, hold: 2 }, { x: 0, y: 0, z: 15, v: 7, hold: 2 }] }
  };
}
/* walk the path: ground profile, smallest gap, and anything it would hit */
function check(W, wp, z0 = 0) {
  const P = [{ x: 0, y: 0, z: wp.length ? wp[0].z : 0 }, ...wp], prof = [], o = {}; let dist = 0, min = 1e9, hit = null, minAt = 0;
  for (let i = 1; i < P.length; i++) { const a = P[i - 1], b = P[i], L = Math.hypot(b.x - a.x, b.y - a.y, b.z - a.z), n = Math.max(1, Math.ceil(L / 4)); for (let k = i === 1 ? 0 : 1; k <= n; k++) { const f = k / n, x = a.x + (b.x - a.x) * f, y = a.y + (b.y - a.y) * f, z = z0 + a.z + (b.z - a.z) * f, g = W.below(x, y, z), gr = Math.max(W.height(x, y), W.WATER_Z); let bad = W.contact(x, y, z, o) ? o.kind : null; if (!bad) for (const [dx, dy] of [[2, 0], [-2, 0], [0, 2], [0, -2]]) if (W.contact(x + dx, y + dy, z, o)) { bad = o.kind; break; } const gap = z - g; if (gap < min) { min = gap; minAt = dist + L * f; } if (bad && !hit) hit = { kind: bad, leg: i, d: dist + L * f }; prof.push({ d: dist + L * f, g: gr, top: g, z, bad: !!bad, leg: i }); } dist += L; P[i].d = dist; }
  return { prof, dist, min, minAt, hit, marks: P.slice(1).map(p => p.d) };
}
root.Missions = { presets, check };
})(typeof globalThis !== 'undefined' ? globalThis : this);
