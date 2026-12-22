/* needs: _flat.js. bin-receivers: one stretch of floor, its light and the bins' averages, and two receivers of the same bins. The light is solved in the flat room; the errors are integrals over the stretch, not drawn by hand. */
BOLT_W.define('bin-receivers', function (root, W) {
  var T = W.T, FL = W.flat.Flat, A = 4, B = 5.5, WIDTHS = [1.5, .75, .5, .25, .125, .0625, .025], PIX = .025, wall = [2, 4], timer = 0, S = null, foot = null;
  var F = W.frame(root, T('The same averages, two receivers', '同樣的平均，兩位接收者'));
  var bw = W.slider(T('width of a bin', '面格的寬度'), 0, WIDTHS.length - 1, 1, 3, function (v) { return (WIDTHS[v] * 100).toFixed(WIDTHS[v] < .1 ? 1 : 0).replace(/\.0$/, '') + T(' cm', ' 公分'); }, function () { draw(); });
  var bx = W.slider(T('position of the glass ball', '玻璃球的位置'), 4.3, 4.8, .01, 4.6, function (v) { return v.toFixed(2) + ' m'; }, function () { make(false); draw(); clearTimeout(timer); timer = setTimeout(function () { make(true); draw(); }, 180); });
  F.controls.appendChild(bw.el); F.controls.appendChild(bx.el);
  var svg = W.svg(760, 392); F.view.appendChild(svg);
  var lum = function (v) { return (v[0] + v[1] + v[2]) / 3; };
  /* solve the room for this place of the ball; N samples of the floor's light on [A, B], and what the wall takes from each place */
  function make(fine) {
    var w = FL.make(W.flat.Room({ disc: { x: bx.get() } }), fine ? { mp: 8, md: 48, m: 4, lampA: 1440 } : { mp: 4, md: 24, m: 3, lampA: 720 }); FL.build(w); FL.solve(w, {});
    var f = w.walls[0], N = 480, rnd = W.rng(4), e = [], g = [], i, j;
    var at = function (x) { var u = x / f.len * f.n, q = Math.min(f.n - 1, Math.floor(u)); return [f.base + q, u - q]; };
    for (i = 0; i < N; i++) { var p = at(A + (B - A) * (i + .5) / N); e.push(lum(FL.gather(w, p[0], p[1], 'flight', { n: fine ? 420 : 24, rnd: rnd }).e)); }
    var G = []; for (i = 0; i <= 30; i++) { var q = at(A + (B - A) * i / 30 - (i === 30 ? 1e-6 : 0)), P = FL.patchPoint(w, q[0], q[1]), s0 = -P.x / Math.hypot(P.x, wall[0]), s1 = -P.x / Math.hypot(P.x, wall[1]), n = 40, sum = 0;
      for (j = 0; j < n; j++) { var s = s0 + (s1 - s0) * (j + .5) / n; FL.look(w, P.x, P.y, s, Math.sqrt(1 - s * s), -1, { lamp: function () {}, surface: function (k, u, t) { if (w.patches[k].wall === w.walls[3]) sum += t * (s1 - s0) / 2 / n; } }); } G.push(sum); }
    for (i = 0; i < N; i++) { var t = (i + .5) / N * 30, k = Math.min(29, Math.floor(t)); g.push(G[k] + (G[k + 1] - G[k]) * (t - k)); }
    if (foot === null) { var m = Math.max.apply(null, e) * .72, a = 0, c = 0; for (i = 0; i < N; i++) if (e[i] > m) { a += i + .5; c++; } foot = A + (B - A) * a / c / N; }
    S = { e: e, g: g, N: N, x: bx.get() };
  }
  function draw() {
    svg.textContent = ''; var N = S.N, e = S.e, h = WIDTHS[bw.get()], nb = Math.round((B - A) / h), m = [], cnt = [], i, b;
    for (b = 0; b < nb; b++) { m.push(0); cnt.push(0); }
    var bin = function (i) { return Math.min(nb - 1, Math.floor((i + .5) / N * nb)); };
    for (i = 0; i < N; i++) { m[bin(i)] += e[i]; cnt[bin(i)]++; } for (b = 0; b < nb; b++) m[b] /= cnt[b];
    var X0 = 52, XW = 690, Y0 = 250, YH = 206, top = 15, X = function (x) { return X0 + (x - A) / (B - A) * XW; }, Y = function (v) { return Y0 - Math.min(top, v) / top * YH; };
    [0, 5, 10, 15].forEach(function (v) { svg.appendChild(W.s('line', { x1: X0, x2: X0 + XW, y1: Y(v), y2: Y(v), class: 'wgrid' })); svg.appendChild(W.text(X0 - 8, Y(v) + 4, String(v), 'wt-m', 'end')); });
    svg.appendChild(W.text(X0, 22, T('light arriving on the floor, a metre', '地板每公尺收到的光'), 'wt-b'));
    for (b = 0; b < nb; b++) svg.appendChild(W.s('rect', { x: X(A + b * h), y: Y(m[b]), width: XW / nb, height: Y0 - Y(m[b]), class: 'wf wb', 'fill-opacity': .32, stroke: 'var(--card)', 'stroke-width': nb > 30 ? 0 : 1 }));
    /* the pixel's piece of floor */
    svg.appendChild(W.s('rect', { x: X(foot - PIX / 2), y: Y0 - YH, width: PIX / (B - A) * XW, height: YH, style: 'fill:var(--accent)', 'fill-opacity': .28 }));
    svg.appendChild(W.text(X(foot), Y0 - YH - 6, T('one pixel sees this', '一個像素看這裡'), '', 'middle'));
    var d = ''; for (i = 0; i < N; i++) d += (i ? 'L' : 'M') + (X0 + XW * (i + .5) / N).toFixed(1) + ',' + Y(e[i]).toFixed(1); svg.appendChild(W.s('path', { d: d, class: 'wln wk', 'stroke-width': 2, style: 'stroke:var(--fg)' }));
    var st = ''; for (b = 0; b < nb; b++) st += (b ? 'L' : 'M') + X(A + b * h).toFixed(1) + ',' + Y(m[b]).toFixed(1) + 'L' + X(A + (b + 1) * h).toFixed(1) + ',' + Y(m[b]).toFixed(1); svg.appendChild(W.s('path', { d: st, class: 'wln wb', 'stroke-width': 2.2 }));
    /* what the averages leave out: above zero in one part of a bin, below in another */
    var Z = 330, ZH = 46, z = function (v) { return Z - Math.max(-1, Math.min(1, v / 11)) * ZH; }, up = 'M' + X0 + ',' + Z, dn = up;
    for (i = 0; i < N; i++) { var x = (X0 + XW * (i + .5) / N).toFixed(1), r = e[i] - m[bin(i)]; up += 'L' + x + ',' + z(Math.max(0, r)).toFixed(1); dn += 'L' + x + ',' + z(Math.min(0, r)).toFixed(1); } up += 'L' + (X0 + XW) + ',' + Z; dn += 'L' + (X0 + XW) + ',' + Z;
    svg.appendChild(W.s('path', { d: up, class: 'wf wm', 'fill-opacity': .75 })); svg.appendChild(W.s('path', { d: dn, class: 'wf wm', 'fill-opacity': .35 })); svg.appendChild(W.s('line', { x1: X0, x2: X0 + XW, y1: Z, y2: Z, class: 'wmark' }));
    svg.appendChild(W.text(X0, 278, T('light minus its average: the signs cancel in every bin', '光減去平均：每一格裡有正有負，加起來是零'), 'wt-b')); svg.appendChild(W.text(X0 - 8, Z - 28, '+', 'wt-m', 'end')); svg.appendChild(W.text(X0 - 8, Z + 34, '−', 'wt-m', 'end')); svg.appendChild(W.text(X0 - 8, Z + 4, '0', 'wt-m', 'end'));
    [4, 4.5, 5, 5.5].forEach(function (v) { svg.appendChild(W.text(X(v), 388, v.toFixed(1) + ' m', 'wt-m', v === 4 ? 'start' : v === 5.5 ? 'end' : 'middle')); });
    var wa = 0, wb = 0, pa = 0, pb = 0, c = 0; for (i = 0; i < N; i++) { wa += e[i] * S.g[i]; wb += m[bin(i)] * S.g[i]; if (Math.abs(A + (B - A) * (i + .5) / N - foot) < PIX / 2) { pa += e[i]; pb += m[bin(i)]; c++; } }
    var pc = function (v) { var s = (v * 100).toFixed(Math.abs(v) < .0995 ? 1 : 0); return +s ? (v > 0 ? '+' : '') + s.replace('-', '−') + ' %' : '0 %'; };
    F.read.textContent = T('Read from the averages alone: a stretch of the left wall that sees this floor is off by ' + pc(wb / wa - 1) + ', the pixel by ' + pc(pb / pa - 1) + '. The bins keep the amount of light at any width; the detail inside a bin is gone, and only the pixel asks for it. Rays do not carry it either: they would have to bring the lower picture, which is negative in places.', '只用平均來讀：看著這段地板的左牆差 ' + pc(wb / wa - 1) + '，這個像素差 ' + pc(pb / pa - 1) + '。面格多寬，總量都對；格內的細節則消失了，只有像素在問它。光線也沒有替它補上：要補就得帶下圖那個差，而它有一部分是負的。');
    root.setAttribute('data-wall', (wb / wa - 1).toFixed(5)); root.setAttribute('data-pixel', (pb / pa - 1).toFixed(5));
  }
  make(true); draw();
});
