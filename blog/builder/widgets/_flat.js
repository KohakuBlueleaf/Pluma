/* Flat: a small Pluma in the plane, which the pieces that need real light compute with. A room (floor, red wall, ceiling, left wall), a lamp, a
   glass disc, a matte box and a mirror, each in its cell; the cells' operators are built from their answers to lines, the ray chains are eliminated and
   the field is solved. BOLT_W.flat = {Flat, Plain, Room}: Flat builds, solves and reads, Plain is a path tracer of the same room without cells, Room gives the
   scene. A piece asks for this file by a first line that says: needs: _flat.js */
(function () {
/* 平面版 Pluma：一間房間的剖面，真的照光照格、面格、場與線來算。
   面上的光以（位置 t，方向 s＝方向在面上的分量）記錄，通量測度 dν = dt ds。
   格子的響應分成兩份非負的部分：場（寫進面格）與線（一條一條帶走）。 */
const Flat = (() => {
  const EPS = 1e-9, N_GLASS = 1.5, clampi = (i, n) => i < 0 ? 0 : i >= n ? n - 1 : i;

  /* ---------- 世界 ---------- */
  function makeCell(d, K) {
    const c = { kind: d.kind, id: d.id, x: d.x, y: d.y, a: d.a || 0, hx: d.hx, hy: d.hy, R: d.R, m: d.m, bx: d.bx, by: d.by, film: d.film || 0, sigma: d.sigma || .1, refl: d.refl === undefined ? .95 : d.refl, rho: d.rho || [.7, .7, .7], K, own: null };
    c.ca = Math.cos(c.a); c.sa = Math.sin(c.a); return c;
  }
  // 面 0 下 1 右 2 上 3 左；t 逆時針，外法向朝外
  const FN = [[0, -1], [1, 0], [0, 1], [-1, 0]], FT = [[1, 0], [0, 1], [-1, 0], [0, -1]];
  const faceLen = (c, f) => 2 * (f % 2 ? c.hy : c.hx);
  const facePoint = (c, f, t) => { const h = f % 2 ? c.hy : c.hx, k = f % 2 ? c.hx : c.hy; return [FN[f][0] * k + FT[f][0] * (t - h), FN[f][1] * k + FT[f][1] * (t - h)]; };
  function make(spec, o = {}) {
    const W = { w: spec.w, h: spec.h, spec, K: o.K || 12, bin: o.bin || .25, cbin: o.cbin || .2, m: o.m || 3, mp: o.mp || 4, md: o.md || 24, lampA: o.lampA || 720, lampB: o.lampB || 3, cells: [], walls: [], patches: [], NI: 0, NO: 0 };
    // 四面牆：內容就躺在面上的光照格；一個位置格就是一片
    const wall = (id, x, y, tx, ty, len, rho) => { const n = Math.max(1, Math.round(len / W.bin)), w = { id, x, y, tx, ty, nx: -ty, ny: tx, len, n, rho, base: W.patches.length }; for (let i = 0; i < n; i++) W.patches.push({ wall: w, i, len: len / n, rho }); W.walls.push(w); };
    wall('floor', 0, 0, 1, 0, W.w, spec.rho.floor); wall('right', W.w, 0, 0, 1, W.h, spec.rho.right); wall('ceil', W.w, W.h, -1, 0, W.w, spec.rho.ceil); wall('left', 0, W.h, 0, -1, W.h, spec.rho.left);
    for (const d of spec.cells) addCell(W, d);
    W.lamp = { x: spec.lamp.x, y: spec.lamp.y, r: spec.lamp.r, e: spec.lamp.e, on: spec.lamp.on !== false };
    return W;
  }
  function addCell(W, d, own) {
    const c = makeCell(d, W.K); c.P = [0, 1, 2, 3].map(f => Math.max(1, Math.round(faceLen(c, f) / W.cbin))); c.fb = []; let n = 0; for (let f = 0; f < 4; f++) { c.fb.push(n); n += c.P[f] * c.K; } c.n = n; c.ib = W.NI; c.ob = W.NO; W.NI += n; W.NO += n;
    if (c.kind === 'matte') { c.pb = W.patches.length; c.side = [0, 1, 2, 3].map(f => { const L = 2 * (f % 2 ? c.by : c.bx), k = Math.max(1, Math.round(L / W.bin)), b = W.patches.length; for (let i = 0; i < k; i++) W.patches.push({ cell: c, f, i, len: L / k, rho: c.rho }); return { L, n: k, base: b }; }); }
    if (own) c.own = own; c.idx = W.cells.length; W.cells.push(c); return c;
  }
  const entry = (c, f, t, s) => { const L = faceLen(c, f), p = clampi(Math.floor(t / L * c.P[f]), c.P[f]), k = clampi(Math.floor((s + 1) / 2 * c.K), c.K); return c.fb[f] + p * c.K + k; };
  const entryNu = (c, f) => faceLen(c, f) / c.P[f] * 2 / c.K;
  const faceOf = (c, e) => { let f = 3; while (f > 0 && e < c.fb[f]) f--; const q = e - c.fb[f]; return { f, p: Math.floor(q / c.K), k: q % c.K }; };
  // 一格裡第 (i,j) 個代表點；io=-1 進、+1 出（局部座標）
  function inBin(c, e, u, v, io) { const { f, p, k } = faceOf(c, e), L = faceLen(c, f), t = (p + u) / c.P[f] * L, s = -1 + 2 * (k + v) / c.K, q = Math.sqrt(Math.max(0, 1 - s * s)), P = facePoint(c, f, t); return [P[0], P[1], FT[f][0] * s + io * FN[f][0] * q, FT[f][1] * s + io * FN[f][1] * q]; }

  /* ---------- 格子裡面 ---------- */
  function leave(c, x, y, dx, dy) { // 從格內沿直線走到面上
    let t = Infinity, f = 0; if (dx > EPS) { const u = (c.hx - x) / dx; if (u < t) { t = u; f = 1; } } else if (dx < -EPS) { const u = (-c.hx - x) / dx; if (u < t) { t = u; f = 3; } }
    if (dy > EPS) { const u = (c.hy - y) / dy; if (u < t) { t = u; f = 2; } } else if (dy < -EPS) { const u = (-c.hy - y) / dy; if (u < t) { t = u; f = 0; } }
    t = Math.max(0, t); const X = x + dx * t, Y = y + dy * t, h = f % 2 ? c.hy : c.hx; return { f, t: Math.max(0, Math.min(2 * h, X * FT[f][0] + Y * FT[f][1] + h)), x: X, y: Y, s: dx * FT[f][0] + dy * FT[f][1] };
  }
  const fresnel = (ci, eta) => { const s2 = (1 - ci * ci) / (eta * eta); if (s2 >= 1) return 1; const ct = Math.sqrt(1 - s2), a = (ci - eta * ct) / (ci + eta * ct), b = (eta * ci - ct) / (eta * ci + ct); return (a * a + b * b) / 2; };
  /* 一條線從 (x,y) 沿 (dx,dy) 進到格子裡。回答：
     ray   以線離開（turned：有沒有轉彎）
     patch 落在自己的漫射表面上（格子的私有未知量）
     field 寬的響應，寫進離開的面格 */
  function answer(c, x, y, dx, dy, w, cb, seg) {
    if (c.kind === 'glass') {
      const b = x * dx + y * dy, q = x * x + y * y - c.R * c.R, D = b * b - q; let t = D > 0 ? -b - Math.sqrt(D) : -1;
      if (t <= EPS) { cb.ray(x, y, dx, dy, w, false); return; }
      let px = x + dx * t, py = y + dy * t, nx = px / c.R, ny = py / c.R; if (seg) seg(x, y, px, py, w);
      if (c.film > 0) { cb.field(px, py, nx, ny, w * c.film, null); w *= 1 - c.film; }
      const ci = -(dx * nx + dy * ny), F = fresnel(ci, N_GLASS); cb.ray(px, py, dx + 2 * ci * nx, dy + 2 * ci * ny, w * F, true);
      const e = 1 / N_GLASS, ct = Math.sqrt(1 - e * e * (1 - ci * ci)); let ex = e * dx + (e * ci - ct) * nx, ey = e * dy + (e * ci - ct) * ny, v = w * (1 - F); // 圓裡每次碰壁的角度相同，反射率也相同
      for (let k = 0; k < 7; k++) { const L = -2 * (px * ex + py * ey), qx = px + ex * L, qy = py + ey * L; if (seg) seg(px, py, qx, qy, v); px = qx; py = qy; nx = px / c.R; ny = py / c.R; const co = ex * nx + ey * ny, last = k === 6, out = last ? v : v * (1 - F), cs = Math.sqrt(Math.max(0, 1 - N_GLASS * N_GLASS * (1 - co * co))); // 最後一支帶走剩下的全部，總量不變
        cb.ray(px, py, N_GLASS * ex + (cs - N_GLASS * co) * nx, N_GLASS * ey + (cs - N_GLASS * co) * ny, out, true); if (last) break; v *= F; if (v < 1e-5 * w) { cb.ray(px, py, N_GLASS * ex + (cs - N_GLASS * co) * nx, N_GLASS * ey + (cs - N_GLASS * co) * ny, v, true); break; } ex -= 2 * co * nx; ey -= 2 * co * ny; }
      return;
    }
    if (c.kind === 'mirror' || c.kind === 'rough') {
      const t = Math.abs(dy) > EPS ? -y / dy : -1, X = x + dx * t; if (t <= EPS || Math.abs(X) > c.m) { cb.ray(x, y, dx, dy, w, false); return; }
      if (seg) seg(x, y, X, 0, w); const ny = dy > 0 ? -1 : 1; if (c.kind === 'mirror') { cb.ray(X, 0, dx, -dy, w * c.refl, true); return; }
      const L = lobe(c, dx); cb.field(X, 0, 0, ny, w * c.refl * L.f, L); for (const r of L.rays) { const s = r[0], q = Math.sqrt(1 - s * s); cb.ray(X, 0, s, q * ny, w * c.refl * r[1], true); } return;
    }
    // 漫射的方塊
    let t0 = -Infinity, t1 = Infinity, f = -1; const ax = [[x, dx, c.bx, 3, 1], [y, dy, c.by, 0, 2]]; let miss = false;
    for (const [p, d, h, lo, hi] of ax) { if (Math.abs(d) < EPS) { if (Math.abs(p) > h) miss = true; continue; } let a = (-h - p) / d, b = (h - p) / d, fa = lo; if (a > b) { const q = a; a = b; b = q; fa = hi; } if (a > t0) { t0 = a; f = fa; } if (b < t1) t1 = b; }
    if (miss || t0 >= t1 || t0 <= EPS) { cb.ray(x, y, dx, dy, w, false); return; }
    const X = x + dx * t0, Y = y + dy * t0, sd = c.side[f], tt = X * FT[f][0] + Y * FT[f][1] + sd.L / 2, i = clampi(Math.floor(tt / sd.L * sd.n), sd.n); if (seg) seg(x, y, X, Y, w); cb.patch(sd.base + i, w, tt / sd.L * sd.n - i);
  }
  /* 粗糙面的波瓣：以反射方向為中心，寬 sigma。密度低於 kap 的部分交給場，高出的尖峰交給線，兩份都不為負 */
  const lobes = new Map();
  function lobe(c, s0) {
    const key = c.sigma.toFixed(4) + '|' + c.K + '|' + Math.round(s0 * 200); if (lobes.has(key)) return lobes.get(key); if (lobes.size > 4000) lobes.clear(); s0 = Math.round(s0 * 200) / 200;
    const n = 2400, g = new Float64Array(n), sg = Math.max(.0015, c.sigma); let tot = 0; for (let i = 0; i < n; i++) { const s = -1 + 2 * (i + .5) / n, z = (s - s0) / sg; g[i] = Math.exp(-z * z / 2); tot += g[i]; }
    const kap = c.K / 4; let f = 0; const lo = new Float64Array(n), hi = new Float64Array(n); for (let i = 0; i < n; i++) { const d = g[i] / tot * n / 2; lo[i] = Math.min(d, kap) * 2 / n; hi[i] = Math.max(0, d - kap) * 2 / n; f += lo[i]; }
    const strat = (a, sum, k) => { const o = []; if (sum < 1e-6) return o; let acc = 0, j = 0; for (let i = 0; i < n && j < k; i++) { acc += a[i]; while (j < k && acc >= sum * (j + .5) / k) { o.push([-1 + 2 * (i + .5) / n, sum / k]); j++; } } while (o.length < k) o.push([o[o.length - 1][0], sum / k]); return o; };
    const L = { f, field: strat(lo, f, 24), rays: strat(hi, 1 - f, 7), dens: { lo, hi, n } }; lobes.set(key, L); return L;
  }
  // 寬的響應落到哪些離開的面格
  const ND = 24;
  function spread(c, x, y, nx, ny, w, L, put) {
    const tx = -ny, ty = nx, n = L ? L.field.length : ND; for (let i = 0; i < n; i++) { let dx, dy, v; if (L) { const s = L.field[i][0], q = Math.sqrt(1 - s * s); dx = s; dy = q * ny; v = L.field[i][1] / L.f; } else { const s = -1 + 2 * (i + .5) / ND, q = Math.sqrt(1 - s * s); dx = tx * s + nx * q; dy = ty * s + ny * q; v = 1 / ND; }
      const o = leave(c, x, y, dx, dy); put(entry(c, o.f, o.t, o.s), w * v); }
  }
  const kept = new Map();       // 算過的響應留著：內容相同的格子，搬到哪裡都用同一份
  /* 格子自己的響應：每個進入面格送一批線進去，記下出來什麼。只跟格子的內容有關，搬動它不必重算 */
  function own(W, c) {
    if (c.own) return c.own; const m = W.m, key = [c.kind, c.hx, c.hy, c.R, c.m, c.bx, c.by, c.film, c.kind === 'rough' ? c.sigma : 0, c.refl, c.K, W.cbin, W.bin, m].join(); W.reused = (W.reused || 0) + (kept.has(key) ? 1 : 0); if (kept.has(key)) return c.own = kept.get(key); const A = new Array(c.n);
    for (let e = 0; e < c.n; e++) { const ev = []; for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) { const r = inBin(c, e, (i + .5) / m, (j + ((i * .618 + .5) % 1)) / m, -1);
      answer(c, r[0], r[1], r[2], r[3], 1 / (m * m), { ray: (x, y, dx, dy, w, t) => { if (w > 0) { const o = leave(c, x, y, dx, dy); ev.push([0, o.x, o.y, dx, dy, w, t, o.f, o.t, o.s]); } }, patch: (p, w) => ev.push([1, p - c.pb, w]), field: (x, y, nx, ny, w, L) => { if (w > 0) spread(c, x, y, nx, ny, w, L, (q, v) => ev.push([2, q, v])); } }); }
      A[e] = ev; }
    W.built = (W.built || 0) + 1; if (kept.size > 60) kept.clear(); kept.set(key, A); return c.own = A;
  }

  /* ---------- 格子之間 ---------- */
  function fly(W, x, y, dx, dy, skip) { // 第一個遇到的：牆、燈，或一個格子的邊界
    let t = Infinity, k = 0, id = -1; if (dx > EPS) { const u = (W.w - x) / dx; if (u < t) { t = u; id = 1; } } else if (dx < -EPS) { const u = -x / dx; if (u < t) { t = u; id = 3; } }
    if (dy > EPS) { const u = (W.h - y) / dy; if (u < t) { t = u; id = 2; } } else if (dy < -EPS) { const u = -y / dy; if (u < t) { t = u; id = 0; } }
    const l = W.lamp, ax = x - l.x, ay = y - l.y, b = ax * dx + ay * dy, D = b * b - (ax * ax + ay * ay - l.r * l.r); if (D > 0 && l.on) { const u = -b - Math.sqrt(D); if (u > EPS && u < t) { t = u; k = 1; } }
    for (let i = 0; i < W.cells.length; i++) { if (i === skip) continue; const c = W.cells[i], qx = x - c.x, qy = y - c.y, X = qx * c.ca + qy * c.sa, Y = -qx * c.sa + qy * c.ca, U = dx * c.ca + dy * c.sa, V = -dx * c.sa + dy * c.ca;
      let a = -Infinity, z = Infinity; if (Math.abs(U) < EPS) { if (Math.abs(X) > c.hx) continue; } else { let p = (-c.hx - X) / U, q = (c.hx - X) / U; if (p > q) { const r = p; p = q; q = r; } a = p; z = q; }
      if (Math.abs(V) < EPS) { if (Math.abs(Y) > c.hy) continue; } else { let p = (-c.hy - Y) / V, q = (c.hy - Y) / V; if (p > q) { const r = p; p = q; q = r; } if (p > a) a = p; if (q < z) z = q; }
      if (a < z && z > EPS && a < t && a > -1e-7) { t = Math.max(0, a); k = 2; id = i; } }
    return { t, k, id, x: x + dx * t, y: y + dy * t };
  }
  const wallPatch = (w, x, y) => { const t = (x - w.x) * w.tx + (y - w.y) * w.ty, u = t / w.len * w.n, i = clampi(Math.floor(u), w.n); return [w.base + i, u - i]; };
  const toLocal = (c, x, y, dx, dy) => { const qx = x - c.x, qy = y - c.y; return [qx * c.ca + qy * c.sa, -qx * c.sa + qy * c.ca, dx * c.ca + dy * c.sa, -dx * c.sa + dy * c.ca]; };
  const toWorld = (c, x, y, dx, dy) => [c.x + x * c.ca - y * c.sa, c.y + x * c.sa + y * c.ca, dx * c.ca - dy * c.sa, dx * c.sa + dy * c.ca];
  /* 沿線走，直到每一份光都落到某個表面、寫進某個面格，或小到不再追。lab：0 首飛、1 只轉過彎、2 散開過 */
  const CUT = 1e-5;
  function follow(W, x, y, dx, dy, w, lab, skip, sink, depth = 0) {
    if (w < CUT * (sink.unit || 1) || depth > 40) { sink.lost(w); return; }
    const h = fly(W, x, y, dx, dy, skip); if (sink.seg) sink.seg(x, y, h.x, h.y, w, lab);
    if (h.k === 0) { const q = wallPatch(W.walls[h.id], h.x, h.y); sink.patch(q[0], w, lab, q[1]); return; }
    if (h.k === 1) { sink.lamp(w, lab); return; }
    const c = W.cells[h.id], l = toLocal(c, h.x, h.y, dx, dy);
    answer(c, l[0], l[1], l[2], l[3], w, { ray: (px, py, ex, ey, v, turned) => { const o = leave(c, px, py, ex, ey), g = toWorld(c, o.x, o.y, ex, ey); if (sink.seg) { const p = toWorld(c, px, py, 0, 0); sink.seg(p[0], p[1], g[0], g[1], v, turned && lab < 2 ? 1 : lab); } follow(W, g[0], g[1], g[2], g[3], v, turned && lab === 0 ? 1 : lab, c.idx, sink, depth + 1); },
      patch: (p, v, u) => sink.patch(p, v, lab, u), field: (px, py, nx, ny, v, L) => { if (sink.broad) sink.broad(c, px, py, nx, ny, v, L); else if (v > 0) spread(c, px, py, nx, ny, v, L, (e, q) => sink.out(c.ob + e, q)); } },
      sink.seg ? (a, b, p, q, v) => { const s = toWorld(c, a, b, 0, 0), r = toWorld(c, p, q, 0, 0); sink.seg(s[0], s[1], r[0], r[1], v, lab === 0 && c.kind === 'glass' && Math.hypot(a, b) < c.R * 1.0001 ? 1 : lab); } : null);
  }
  /* 稀疏的欄：每個來源送出一單位光，落在哪些片、哪些進入面格、哪些離開面格 */
  class Cols { constructor(n) { this.n = n; this.at = new Int32Array(n + 1); this.k = []; this.i = []; this.w = []; this.lost = new Float64Array(n); } }
  const PATCH = 0, IN = 1, OUT = 2;
  function columns(n, fill) { const C = new Cols(n), acc = [new Map(), new Map(), new Map()], add = (k, i, w) => acc[k].set(i, (acc[k].get(i) || 0) + w); for (let q = 0; q < n; q++) { let lost = 0; for (const a of acc) a.clear(); fill(q, add, w => lost += w); for (let k = 0; k < 3; k++) for (const [i, w] of acc[k]) { C.k.push(k); C.i.push(i); C.w.push(w); } C.lost[q] = lost; C.at[q + 1] = C.k.length; } C.k = Uint8Array.from(C.k); C.i = Int32Array.from(C.i); C.w = Float64Array.from(C.w); return C; }
  function patchPoint(W, q, u) { const p = W.patches[q]; if (p.wall) { const w = p.wall, t = (p.i + u) * p.len; return { x: w.x + w.tx * t, y: w.y + w.ty * t, tx: w.tx, ty: w.ty, nx: w.nx, ny: w.ny, c: null }; }
    const c = p.cell, f = p.f, t = (p.i + u) * p.len - c.side[f].L / 2, k = f % 2 ? c.bx : c.by, g = toWorld(c, FN[f][0] * k + FT[f][0] * t, FN[f][1] * k + FT[f][1] * t, FT[f][0], FT[f][1]), n = toWorld(c, 0, 0, FN[f][0], FN[f][1]); return { x: g[0], y: g[1], tx: g[2], ty: g[3], nx: n[2], ny: n[3], c }; }
  // 空的空間：場的光沿直線走到下一個面。落在牆上就到了表面；落在格子的面上就平均進那個進入面格
  function hop(W, x, y, dx, dy, w, skip, add, lost) { const h = fly(W, x, y, dx, dy, skip); if (h.k === 0) add(PATCH, wallPatch(W.walls[h.id], h.x, h.y)[0], w); else if (h.k === 1) lost(w); else { const c = W.cells[h.id], l = toLocal(c, h.x, h.y, dx, dy); let f = 0, best = Infinity; for (let i = 0; i < 4; i++) { const d = Math.abs(l[0] * FN[i][0] + l[1] * FN[i][1] - (i % 2 ? c.hx : c.hy)); if (d < best && l[2] * FN[i][0] + l[3] * FN[i][1] < EPS) { best = d; f = i; } } const H = f % 2 ? c.hy : c.hx; add(IN, c.ib + entry(c, f, l[0] * FT[f][0] + l[1] * FT[f][1] + H, l[2] * FT[f][0] + l[3] * FT[f][1]), w); } }
  function fromPatches(W) { return columns(W.patches.length, (q, add, lost) => { const w = 1 / (W.mp * W.md); for (let i = 0; i < W.mp; i++) for (let j = 0; j < W.md; j++) { const p = patchPoint(W, q, (i + .5) / W.mp), s = -1 + 2 * (j + ((i * .618034 + .31) % 1)) / W.md, c = Math.sqrt(Math.max(0, 1 - s * s)); let x = p.x, y = p.y, dx = p.tx * s + p.nx * c, dy = p.ty * s + p.ny * c, skip = -1;
      if (p.c) { const l = toLocal(p.c, x, y, dx, dy), o = leave(p.c, l[0], l[1], l[2], l[3]), g = toWorld(p.c, o.x, o.y, 0, 0); x = g[0]; y = g[1]; skip = p.c.idx; } hop(W, x, y, dx, dy, w, skip, add, lost); } }); }
  function fromExits(W) { const cs = W.cells.filter(c => c.kind === 'rough' || c.film > 0), on = new Uint8Array(W.NO); for (const c of cs) on.fill(1, c.ob, c.ob + c.n); return columns(W.NO, (o, add, lost) => { if (!on[o]) return; const c = W.cells.find(c => o >= c.ob && o < c.ob + c.n), m = W.m; for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) { const r = inBin(c, o - c.ob, (i + .5) / m, (j + ((i * .618 + .5) % 1)) / m, 1), g = toWorld(c, r[0], r[1], r[2], r[3]); hop(W, g[0], g[1], g[2], g[3], 1 / (m * m), c.idx, add, lost); } }); }
  /* 線鏈消去：場的光進到一格，有一部分以線離開；沿線一路走到它寫回場或落到表面為止，記成一欄 */
  function relation(W) { const C = columns(W.NI, (e, add, lost) => { const c = W.cells.find(c => e >= c.ib && e < c.ib + c.n), sink = { patch: (p, w) => add(PATCH, p, w), out: (o, w) => add(OUT, o, w), lamp: lost, lost };
      for (const v of own(W, c)[e - c.ib]) { if (v[0] === 1) add(PATCH, c.pb + v[1], v[2]); else if (v[0] === 2) add(OUT, c.ob + v[1], v[2]); else { const g = toWorld(c, v[1], v[2], v[3], v[4]); sink.unit = v[5] > .01 / (W.m * W.m) ? 1 / (W.m * W.m) : v[5]; follow(W, g[0], g[1], g[2], g[3], v[5], 2, c.idx, sink, 1); } } }); return C; }
  /* 燈以線出發，直到寫進場或落到表面；落下時還記得自己的經歷 */
  function sources(W, seg) {
    const n = W.patches.length, S = { D: new Float64Array(n), T: new Float64Array(n), C: new Float64Array(n), out: new Float64Array(W.NO), lost: 0, flux: 0, hits: [] }; const l = W.lamp; if (!l.on) return S; const NA = W.lampA, NB = W.lampB, w = 1 / (NA * NB); S.flux = 1;
    const sink = { patch: (p, v, lab, u) => { (lab === 0 ? S.D : lab === 1 ? S.T : S.C)[p] += v; if (S.fine) S.fine(p, v, lab, u); }, out: (o, v) => { S.out[o] += v; }, lamp: v => S.lost += v, lost: v => S.lost += v, seg, unit: w }; S.fine = W.fine || null;
    for (let i = 0; i < NA; i++) for (let j = 0; j < NB; j++) { const a = (i + (j + .5) / NB) / NA * 2 * Math.PI, b = (-1 + 2 * (j + .5) / NB) * l.r, dx = Math.cos(a), dy = Math.sin(a), k = Math.sqrt(l.r * l.r - b * b) + 1e-6; follow(W, l.x - dy * b + dx * k, l.y + dx * b + dy * k, dx, dy, w, 0, -1, sink); }
    return S;
  }
  /* ---------- 求解：u = A u + b，線已經消去。每一輪多一次寬的散射 ---------- */
  const lampFlux = W => 4 * Math.PI * W.lamp.r;   // 亮度 1 的圓燈送出的通量（周長 × ∫ds）
  function build(W, old, what = 'all') { const A = old || {}; if (what === 'all' || what === 'geometry') { A.H = fromPatches(W); A.X = fromExits(W); A.G = relation(W); } if (what !== 'read') A.S = sources(W); W.A = A; return A; }
  function solve(W, o = {}) {
    const A = W.A, n = W.patches.length, out = [], R = o.rounds || 60, Phi = W.lamp.on ? lampFlux(W) : 0, lab = o.labels; const res = { E: [], Y: [], hist: [], rounds: 0, D: [], T: [] };
    for (let ch = 0; ch < 3; ch++) { const e0 = W.lamp.on ? W.lamp.e[ch] * Phi : 0, E = new Float64Array(n), Y = new Float64Array(W.NO), hist = []; let dE = new Float64Array(n), dY = new Float64Array(W.NO); const L = lab ? [new Float64Array(n), new Float64Array(n), new Float64Array(n)] : null;
      for (let p = 0; p < n; p++) dE[p] = o.src ? o.src(p, ch) : e0 * (A.S.D[p] + A.S.T[p] + A.S.C[p]); for (let q = 0; q < W.NO; q++) dY[q] = o.src ? 0 : e0 * A.S.out[q]; if (L) for (let p = 0; p < n; p++) { L[0][p] = e0 * A.S.D[p]; L[1][p] = e0 * A.S.T[p]; L[2][p] = e0 * A.S.C[p]; }
      let r = 0; const xin = new Float64Array(W.NI); for (; r < R; r++) { let top = 0; for (let p = 0; p < n; p++) { E[p] += dE[p]; top = Math.max(top, dE[p]); } for (let q = 0; q < W.NO; q++) { Y[q] += dY[q]; top = Math.max(top, dY[q]); } hist.push(o.history ? { E: E.slice(), d: dE.slice() } : null); if (top < 1e-9 * (e0 || 1)) break;
        const nE = new Float64Array(n), nY = new Float64Array(W.NO); xin.fill(0);
        const push = (C, q, v) => { for (let a = C.at[q]; a < C.at[q + 1]; a++) { const w = C.w[a] * v; if (C.k[a] === PATCH) nE[C.i[a]] += w; else if (C.k[a] === IN) xin[C.i[a]] += w; else nY[C.i[a]] += w; } };
        for (let p = 0; p < n; p++) if (dE[p] > 0) push(A.H, p, W.patches[p].rho[ch] * dE[p]); for (let q = 0; q < W.NO; q++) if (dY[q] > 0) push(A.X, q, dY[q]); for (let i = 0; i < W.NI; i++) if (xin[i] > 0) push(A.G, i, xin[i]); if (L) for (let p = 0; p < n; p++) L[2][p] += nE[p]; dE = nE; dY = nY; }
      res.E.push(E); res.Y.push(Y); res.hist.push(hist); res.rounds = Math.max(res.rounds, r); if (L) (res.L = res.L || []).push(L);
      res.D.push(Float64Array.from(A.S.D, v => v * e0)); res.T.push(Float64Array.from(A.S.T, v => v * e0)); }
    return W.sol = res;
  }
  /* ---------- 讀出 ---------- */
  // 同一面上相鄰片的平均之間線性內插（單位長度收到的通量）
  function recon(W, val, q, u) { const p = W.patches[q], n = p.wall ? p.wall.n : p.cell.side[p.f].n, b = p.wall ? p.wall.base : p.cell.side[p.f].base, i = p.i, d = u - .5, j = clampi(i + (d < 0 ? -1 : 1), n), a = Math.abs(d); return (val[b + i] * (1 - a) + val[b + j] * a) / p.len; }
  // 從一點朝一個方向看：每條分支的終點（表面、燈，或格子交出的場）
  function look(W, x, y, dx, dy, skip, cb) { follow(W, x, y, dx, dy, 1, 0, skip, { patch: (p, w, lab, u) => cb.surface(p, u, w, lab), lamp: (w, lab) => cb.lamp(w, lab), lost: () => {}, broad: (c, px, py, nx, ny, w, L) => cb.field && cb.field(c, px, py, nx, ny, w, L), seg: cb.seg }); }
  function connect(W, P, n = 12) { // 這一點直接看得見的燈（首飛）
    const l = W.lamp; if (!l.on) return 0; const ax = l.x - P.x, ay = l.y - P.y, d = Math.hypot(ax, ay), th = Math.atan2(ax * P.tx + ay * P.ty, ax * P.nx + ay * P.ny), al = Math.asin(Math.min(1, l.r / d)), lo = Math.max(-Math.PI / 2, th - al), hi = Math.min(Math.PI / 2, th + al); if (hi <= lo) return 0;
    const s0 = Math.sin(lo), s1 = Math.sin(hi); let v = 0; for (let i = 0; i < n; i++) { const s = s0 + (s1 - s0) * (i + .5) / n, c = Math.sqrt(Math.max(0, 1 - s * s)); start(W, P, s, c, (x, y, dx, dy, k) => look(W, x, y, dx, dy, k, { surface() {}, lamp: (w, lab) => { if (lab === 0) v += w; } })); } return v * (s1 - s0) / n; }
  function start(W, P, s, c, go) { const dx = P.tx * s + P.nx * c, dy = P.ty * s + P.ny * c; if (P.c) { const l = toLocal(P.c, P.x, P.y, dx, dy), o = leave(P.c, l[0], l[1], l[2], l[3]), g = toWorld(P.c, o.x, o.y, 0, 0); go(g[0], g[1], dx, dy, P.c.idx); } else go(P.x, P.y, dx, dy, -1); }
  /* 在表面上一點收到的光，四種讀法。回傳三個色頻的通量密度；parts 裡是 D、T、C */
  function gather(W, q, u, reader, o = {}) {
    const S = W.sol, P = patchPoint(W, q, u), E = [0, 1, 2].map(c => recon(W, S.E[c], q, u)); if (reader === 'field') return { e: E };
    const e = W.lamp.e, D = connect(W, P, o.nd || 12), N = o.n || 16, R = o.rnd || Math.random, T = [0, 0, 0], V = [0, 0, 0], VC = [0, 0, 0]; let turned = 0; const sh = R();
    for (let i = 0; i < N; i++) { const s = -1 + 2 * (i + (o.grid ? sh : R())) / N, c = Math.sqrt(Math.max(0, 1 - s * s)); start(W, P, s, c, (x, y, dx, dy, k) => look(W, x, y, dx, dy, k, { lamp: (w, lab) => { if (lab > 0) turned += w; }, surface: (p, uu, w) => { if (reader === 'flight') return; const rho = W.patches[p].rho; for (let ch = 0; ch < 3; ch++) V[ch] += w * rho[ch] * recon(W, S.E[ch], p, uu) / 2; } })); }
    const k = 2 / N; for (let ch = 0; ch < 3; ch++) { T[ch] = turned * k * e[ch]; V[ch] *= k; } const d = e.map(v => v * D);
    if (reader === 'ray') return { e: [0, 1, 2].map(c => d[c] + T[c] + V[c]), D: d, T, V };
    const Cq = [0, 1, 2].map(c => { const v = W.comp || (W.comp = [0, 1, 2].map(ch => Float64Array.from(S.E[ch], (x, i) => Math.max(0, x - S.D[ch][i] - S.T[ch][i])))); return recon(W, v[c], q, u); });
    return { e: [0, 1, 2].map(c => d[c] + T[c] + Cq[c]), D: d, T, C: Cq };
  }
  // Hybrid：同一片表面上的樣本一起決定權重，兩個完整的答案混合
  function hybrid(W, pts, o = {}) {
    const raw = pts.map(([q, u]) => { const f = gather(W, q, u, 'field').e, r = gather(W, q, u, 'ray', o); return { f, D: r.D, V: r.T.map((t, c) => t + r.V[c]) }; }), lum = v => v[0] + v[1] + v[2]; let a = 0, b = 0; for (const r of raw) { a += lum(r.D.map(v => v * v)); b += lum(r.f.map((v, c) => (v - r.D[c]) ** 2)); } const al = Math.min(1, a / Math.max(1e-12, b));
    const bar = raw.map(r => r.V.map((v, c) => Math.min(v, r.f[c]))), h = o.smooth || 6; return raw.map((r, i) => { const m = [0, 0, 0]; let n = 0; for (let j = Math.max(0, i - h); j <= Math.min(raw.length - 1, i + h); j++) { const w = 1 - Math.abs(j - i) / (h + 1); n += w; for (let c = 0; c < 3; c++) m[c] += w * bar[j][c]; } return { e: [0, 1, 2].map(c => (1 - al) * r.f[c] + al * (r.D[c] + m[c] / n + r.V[c] - bar[i][c])), alpha: al }; });
  }
  // 相機：一列像素。每個像素沿線走到表面，再由讀法決定那一點有多亮
  function pixels(W, cam, n) { const out = [], f = Math.tan(cam.fov / 2), cx = Math.cos(cam.a), cy = Math.sin(cam.a); for (let i = 0; i < n; i++) { const v = (1 - 2 * (i + .5) / n) * f, l = Math.hypot(1, v), dx = (cx - cy * v) / l, dy = (cy + cx * v) / l, t = [], lamp = []; look(W, cam.x, cam.y, dx, dy, -1, { surface: (p, u, w, lab) => t.push([p, u, w, lab]), lamp: w => lamp.push(w) }); out.push({ dx, dy, t, lamp: lamp.reduce((a, b) => a + b, 0) }); } return out; }
  const radiance = (W, q, e) => e.map((v, c) => v * W.patches[q].rho[c] / 2);

  /* 一個格子的矩陣：欄是進入面格，列是離開面格；場與線分開記 */
  function matrix(W, c) { const n = c.n, F = new Float64Array(n * n), R = new Float64Array(n * n), take = new Float64Array(n), A = own(W, c); for (let e = 0; e < n; e++) for (const v of A[e]) { if (v[0] === 0) R[entry(c, v[7], v[8], v[9]) * n + e] += v[5]; else if (v[0] === 2) F[v[1] * n + e] += v[2]; else { const q = c.pb + v[1], rho = (c.rho[0] + c.rho[1] + c.rho[2]) / 3; take[e] += v[2] * (1 - rho); const p = W.patches[q]; for (let i = 0; i < 3; i++) { const t = (p.i + (i + .5) / 3) * p.len - c.side[p.f].L / 2, k = p.f % 2 ? c.bx : c.by; spread(c, FN[p.f][0] * k + FT[p.f][0] * t, FN[p.f][1] * k + FT[p.f][1] * t, FN[p.f][0], FN[p.f][1], v[2] * rho / 3, null, (o, w) => { F[o * n + e] += w; }); } } } return { n, F, R, take }; }
  return { make, addCell, build, solve, sources, own, matrix, answer, leave, entry, entryNu, faceOf, inBin, facePoint, faceLen, FN, FT, spread, lobe, follow, look, fly, gather, hybrid, pixels, recon, radiance, connect, patchPoint, wallPatch, toLocal, toWorld, lampFlux, fresnel, start, PATCH, IN, OUT };
})();

/* ---------- 獨立的參考：不經過任何格子，直接在原始幾何上追路徑 ---------- */
const Plain = (() => {
  const EPS = 1e-7;
  function scene(W) { const s = []; for (const w of W.walls) s.push({ x: w.x, y: w.y, tx: w.tx, ty: w.ty, len: w.len, two: false, rho: w.rho, tag: ['w', w] });
    const discs = []; for (const c of W.cells) { const g = (x, y) => [c.x + x * c.ca - y * c.sa, c.y + x * c.sa + y * c.ca]; if (c.kind === 'glass') discs.push({ x: c.x, y: c.y, r: c.R }); else if (c.kind === 'mirror') { const a = g(-c.m, 0), b = g(c.m, 0), L = 2 * c.m; s.push({ x: a[0], y: a[1], tx: (b[0] - a[0]) / L, ty: (b[1] - a[1]) / L, len: L, two: true, mirror: c.refl }); }
      else if (c.kind === 'matte') for (let f = 0; f < 4; f++) { const h = f % 2 ? c.by : c.bx, k = f % 2 ? c.bx : c.by, n = Flat.FN[f], t = Flat.FT[f], a = g(n[0] * k - t[0] * h, n[1] * k - t[1] * h), b = g(n[0] * k + t[0] * h, n[1] * k + t[1] * h), L = 2 * h; s.push({ x: a[0], y: a[1], tx: (b[0] - a[0]) / L, ty: (b[1] - a[1]) / L, len: L, out: true, rho: c.rho, tag: ['b', c, f] }); } }
    for (const q of s) { q.nx = -q.ty; q.ny = q.tx; if (q.out) { q.nx = q.ty; q.ny = -q.tx; } } return { s, discs, lamp: W.lamp, W }; }
  function hit(G, x, y, dx, dy, inside) { let t = Infinity, o = null, k = 0; if (inside) { const d = inside, ax = x - d.x, ay = y - d.y, L = -2 * (ax * dx + ay * dy); return { t: L, k: 3, o: d, x: x + dx * L, y: y + dy * L }; }
    for (const q of G.s) { const den = dx * q.nx + dy * q.ny; if (den > -1e-12 && !q.two || Math.abs(den) < 1e-12) continue; const u = ((q.x - x) * q.nx + (q.y - y) * q.ny) / den; if (u <= EPS || u >= t) continue; const p = (x + dx * u - q.x) * q.tx + (y + dy * u - q.y) * q.ty; if (p < -1e-9 || p > q.len + 1e-9) continue; t = u; o = q; k = 1; }
    const l = G.lamp; if (l.on) { const ax = x - l.x, ay = y - l.y, b = ax * dx + ay * dy, D = b * b - (ax * ax + ay * ay - l.r * l.r); if (D > 0) { const u = -b - Math.sqrt(D); if (u > EPS && u < t) { t = u; k = 2; o = l; } } }
    for (const d of G.discs) { const ax = x - d.x, ay = y - d.y, b = ax * dx + ay * dy, D = b * b - (ax * ax + ay * ay - d.r * d.r); if (D > 0) { const u = -b - Math.sqrt(D); if (u > EPS && u < t) { t = u; k = 3; o = d; } } } return { t, k, o, x: x + dx * t, y: y + dy * t }; }
  // 走到下一個漫射面或燈；鏡面與玻璃沿路隨機選一支
  function chain(G, x, y, dx, dy, rnd, rec) { let w = 1, turned = false, inside = null; for (let i = 0; i < 200; i++) { const h = hit(G, x, y, dx, dy, inside); if (h.k === 0) return null; if (rec) rec(x, y, h.x, h.y); if (h.k === 2) return { lamp: true, w, turned, h }; if (h.k === 1 && h.o.mirror === undefined) return { w, turned, h, dx, dy }; turned = true; x = h.x; y = h.y;
      if (h.k === 1) { const b = 2 * (dx * h.o.nx + dy * h.o.ny); dx -= b * h.o.nx; dy -= b * h.o.ny; w *= h.o.mirror; continue; }
      let nx = (x - h.o.x) / h.o.r, ny = (y - h.o.y) / h.o.r, ci = -(dx * nx + dy * ny), eta = 1.5; if (inside) { nx = -nx; ny = -ny; ci = -ci; eta = 1 / 1.5; } const F = Flat.fresnel(ci, eta); if (rnd() < F) { dx += 2 * ci * nx; dy += 2 * ci * ny; } else { const e = 1 / eta, ct = Math.sqrt(Math.max(0, 1 - e * e * (1 - ci * ci))); dx = e * dx + (e * ci - ct) * nx; dy = e * dy + (e * ci - ct) * ny; inside = inside ? null : h.o; } const n = Math.hypot(dx, dy); dx /= n; dy /= n; } return null; }
  const patchOf = (G, h) => { const q = h.o, t = (h.x - q.x) * q.tx + (h.y - q.y) * q.ty; if (q.tag[0] === 'w') { const w = q.tag[1], i = Math.max(0, Math.min(w.n - 1, Math.floor(t / w.len * w.n))); return w.base + i; } const s = q.tag[1].side[q.tag[2]]; return s.base + Math.max(0, Math.min(s.n - 1, Math.floor(t / s.L * s.n))); };
  // 光粒子：每片表面收到的通量與標準誤差（只取一個色頻）
  function particles(W, N, ch, rnd) { const G = scene(W), n = W.patches.length, s = new Float64Array(n), s2 = new Float64Array(n), one = new Map(), Phi = Flat.lampFlux(W) * W.lamp.e[ch], l = W.lamp; for (let i = 0; i < N; i++) { one.clear(); const a = rnd() * 2 * Math.PI, b = (2 * rnd() - 1) * l.r; let dx = Math.cos(a), dy = Math.sin(a); const k = Math.sqrt(l.r * l.r - b * b) + 1e-6; let x = l.x - dy * b + dx * k, y = l.y + dx * b + dy * k, w = 1; for (let d = 0; d < 400; d++) { const c = chain(G, x, y, dx, dy, rnd); if (!c || c.lamp) break; w *= c.w; const p = patchOf(G, c.h); one.set(p, (one.get(p) || 0) + w); const rho = c.h.o.rho[ch]; if (rnd() > rho) break; const v = 2 * rnd() - 1, q = Math.sqrt(1 - v * v), o = c.h.o; x = c.h.x; y = c.h.y; dx = o.tx * v + o.nx * q; dy = o.ty * v + o.ny * q; } for (const [p, v] of one) { s[p] += v; s2[p] += v * v; } }
    const E = new Float64Array(n), se = new Float64Array(n); for (let p = 0; p < n; p++) { const m = s[p] / N; E[p] = m * Phi; se[p] = Math.sqrt(Math.max(0, s2[p] / N - m * m) / N) * Phi; } return { E, se }; }
  // 表面上一點收到的光（通量密度），一條路徑的估計：每次先直接連燈，再隨機走
  // 給了 stop 就只展開 stop.k 次：到那裡為止，改讀解好的光（stop.read）
  function at(G, P, rnd, rec, stop) { const L = [0, 0, 0], T = [1, 1, 1], e = G.lamp.e; let x = P.x, y = P.y, tx = P.tx, ty = P.ty, nx = P.nx, ny = P.ny, f = 1, here = stop && [stop.q, stop.u]; for (let d = 0; d < 60; d++) { if (stop && d === stop.k) { const v = stop.read(here[0], here[1]); for (let q = 0; q < 3; q++) L[q] += T[q] * v[q]; if (stop.at) stop.at(here[0], here[1], x, y); return L; } const l = G.lamp; if (l.on) { const ax = l.x - x, ay = l.y - y, r = Math.hypot(ax, ay), th = Math.atan2(ax * tx + ay * ty, ax * nx + ay * ny), al = Math.asin(Math.min(1, l.r / r)), lo = Math.max(-Math.PI / 2, th - al), hi = Math.min(Math.PI / 2, th + al); if (hi > lo) { const s0 = Math.sin(lo), s1 = Math.sin(hi), s = s0 + (s1 - s0) * rnd(), c = Math.sqrt(Math.max(0, 1 - s * s)), h = hit(G, x, y, tx * s + nx * c, ty * s + ny * c, null); if (h.k === 2) { for (let q = 0; q < 3; q++) L[q] += T[q] * f * (s1 - s0) * e[q]; if (rec) rec(x, y, h.x, h.y, true); } } }
      const s = 2 * rnd() - 1, c = Math.sqrt(1 - s * s), n = chain(G, x, y, tx * s + nx * c, ty * s + ny * c, rnd, rec); if (!n) break; if (n.lamp) { if (n.turned) for (let q = 0; q < 3; q++) L[q] += T[q] * f * 2 * n.w * e[q]; break; } const o = n.h.o; for (let q = 0; q < 3; q++) T[q] *= n.w * o.rho[q]; if (d > 3) { const p = Math.min(.95, Math.max(T[0], T[1], T[2])); if (rnd() > p) break; for (let q = 0; q < 3; q++) T[q] /= p; } x = n.h.x; y = n.h.y; tx = o.tx; ty = o.ty; nx = o.nx; ny = o.ny; if (stop) { const q = patchOf(G, n.h), p = G.W.patches[q], t = (x - o.x) * o.tx + (y - o.y) * o.ty; here = [q, Math.max(0, Math.min(1, t / p.len - p.i))]; } } return L; }
  return { scene, hit, chain, particles, at, patchOf };
})();

/* 這一頁所有圖共用的房間 */
const Room = (o = {}) => ({ w: 8, h: 4.4, rho: { floor: [.62, .60, .56], right: [.76, .17, .12], ceil: [.70, .69, .66], left: [.50, .52, .54] }, lamp: { x: 4.3, y: 3.95, r: .06, e: [30, 26, 20], ...(o.lamp || {}) },
  cells: [{ id: 'disc', kind: 'glass', x: 4.6, y: .98, hx: .6, hy: .6, R: .5, ...(o.disc || {}) }, { id: 'box', kind: 'matte', x: 1.75, y: .5, hx: .5, hy: .48, bx: .42, by: .4, rho: [.36, .48, .66], ...(o.box || {}) }, { id: 'mirror', kind: 'mirror', x: 6.75, y: .92, a: 1.92, hx: .82, hy: .1, m: .75, ...(o.mirror || {}) }].filter(c => !(o.without || []).includes(c.id)),
  cam: { x: .55, y: 2.75, a: -.42, fov: 1.05, ...(o.cam || {}) } });

if (typeof window !== 'undefined') window.BOLT_W.flat = { Flat: Flat, Plain: Plain, Room: Room };
if (typeof module !== 'undefined') module.exports = { Flat: Flat, Plain: Plain, Room: Room };
})();
