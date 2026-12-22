/* cost-frame: measured work of four scenes. fixed: made once for the scene, in 10^6 equivalent operations; px: the default read, a pixel; pt: path tracing, a pixel and a sample. From the runs' own cost tables at 1920 x 1080. */
BOLT_W.define('cost-frame', function (root, W) {
  var T = W.T, D = {"steps": {"en": "steps", "zh": "階梯", "fixed": 105, "px": 833, "pt": 2295}, "blog_spheres": {"en": "four spheres", "zh": "四顆球", "fixed": 571, "px": 5200, "pt": 1598}, "workshop": {"en": "workshop", "zh": "工作室", "fixed": 4164, "px": 4480, "pt": 1547}, "reading_room": {"en": "reading room", "zh": "閱讀室", "fixed": 7629, "px": 4369, "pt": 2091}}, scene = 'reading_room';
  var F = W.frame(root, T('The work of a pixel, as the picture grows', '畫面變大時，每個像素分到多少工作'));
  var tabs = W.choice(Object.keys(D).map(function (k) { return [k, T(D[k].en, D[k].zh)]; }), scene, function (k) { scene = k; draw(); }); tabs.style.gridColumn = '1 / -1'; F.controls.appendChild(tabs);
  var lg = W.slider(T('pixels', '像素數'), 4, 7, .05, 6.3, function (v) { return W.num(Math.pow(10, v), 0); }, draw), spp = W.slider(T('path tracing: samples a pixel', '路徑追蹤：每像素樣本數'), 0, 10, 1, 4, function (v) { return Math.pow(2, v); }, draw);
  F.controls.appendChild(lg.el); F.controls.appendChild(spp.el); var svg = W.svg(760, 268); F.view.appendChild(svg);
  function draw() {
    var d = D[scene], L = 66, R = 744, A = 12, B = 214, N = Math.pow(10, lg.get()), P = d.pt * Math.pow(2, spp.get()), X = function (n) { return L + (Math.log10(n) - 4) / 3 * (R - L); }, Y = function (v) { return B - (Math.log10(v) - 2.5) / 4 * (B - A); }, C = function (n) { return d.fixed * 1e6 / n + d.px; }, i, p = '';
    svg.textContent = '';
    for (i = 3; i <= 6; i++) { svg.appendChild(W.s('line', { x1: L, x2: R, y1: Y(Math.pow(10, i)), y2: Y(Math.pow(10, i)), class: 'wgrid' })); svg.appendChild(W.text(L - 8, Y(Math.pow(10, i)) + 4, ['1,000', '10,000', '100,000', '10⁶'][i - 3], 'wt-m', 'end')); }
    for (i = 4; i <= 7; i++) svg.appendChild(W.text(X(Math.pow(10, i)), B + 18, ['10,000', '100,000', '10⁶', '10⁷'][i - 4], 'wt-m', i === 4 ? 'start' : i === 7 ? 'end' : 'middle'));
    svg.appendChild(W.text((L + R) / 2, B + 40, T('pixels of the picture', '畫面的像素數'), 'wt-m', 'middle'));
    for (i = 4; i <= 7.001; i += .05) p += (p ? 'L' : 'M') + X(Math.pow(10, i)).toFixed(1) + ',' + Y(C(Math.pow(10, i))).toFixed(1);
    svg.appendChild(W.s('line', { x1: L, x2: R, y1: Y(P), y2: Y(P), class: 'wln', 'stroke-dasharray': '7 5' })); svg.appendChild(W.s('path', { d: p, class: 'wln wb' })); svg.appendChild(W.s('line', { x1: X(N), x2: X(N), y1: A, y2: B, class: 'wmark' }));
    svg.appendChild(W.s('circle', { cx: X(N), cy: Y(C(N)), r: 5, class: 'wf wb' })); svg.appendChild(W.s('circle', { cx: X(N), cy: Y(P), r: 5, class: 'wf' }));
    svg.appendChild(W.s('line', { x1: L, x2: L + 24, y1: B + 36, y2: B + 36, class: 'wln wb' })); svg.appendChild(W.text(L + 30, B + 40, 'Pluma', 'wt')); svg.appendChild(W.s('line', { x1: R - 130, x2: R - 106, y1: B + 36, y2: B + 36, class: 'wln', 'stroke-dasharray': '7 5' })); svg.appendChild(W.text(R - 100, B + 40, T('path tracing', '路徑追蹤'), 'wt'));
    F.read.textContent = T('Pluma: ' + W.num(C(N), 0) + ' equivalent operations a pixel, ' + Math.round(100 * d.fixed * 1e6 / N / C(N)) + '% of them made once for the scene. Path tracing: ' + W.num(P, 0) + '. The two pictures do not have the same error.', 'Pluma 每像素 ' + W.num(C(N), 0) + ' 次等價運算，其中 ' + Math.round(100 * d.fixed * 1e6 / N / C(N)) + '% 是整個場景只付一次的；路徑追蹤 ' + W.num(P, 0) + ' 次。兩張畫面的誤差並不相同。');
  }
  draw();
});
