/*
  Focus view of one spurion: its shape, and the action of the subgroup's generators on it.
  Loaded on the first click of an eye button; three.bundle.js only for the first O(3) spurion.

  A component p is drawn with radius |p(n)| over the unit circle or sphere, coloured by the sign of p.
  A group element acts by (g.p)(phi) = p(g^-1 phi), so its plot is the plot of p moved by g: applying a
  generator moves the drawing and evaluates nothing. The 3D scene is drawn on demand, never in a loop.
*/

const POS = '#008cf9', NEG = '#ebac23';            // normal12
const MS  = 650;                                    // duration of one generator

// ---------- small linear algebra ----------
const eye    = n => Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => +(i === j)));
const mul    = (A, B) => A.map(r => B[0].map((_, j) => r.reduce((s, a, k) => s + a * B[k][j], 0)));
const apply  = (A, v) => A.map(r => r.reduce((s, a, k) => s + a * v[k], 0));
const transp = A => A[0].map((_, j) => A.map(r => r[j]));
const near   = (A, B, e = 1e-8) => A.every((r, i) => r.every((a, j) => Math.abs(a - B[i][j]) < e));
const det    = A => A.length === 2 ? A[0][0] * A[1][1] - A[0][1] * A[1][0]
  : A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
    + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
const unit   = v => { const l = Math.hypot(...v); return v.map(x => x / l); };
const orderOf = A => { let M = A, k = 1; while (!near(M, eye(A.length)) && k < 200) { M = mul(A, M); k++; } return k; };

// rotation by th about the unit vector n
function rot3(n, th) {
  const [x, y, z] = n, c = Math.cos(th), s = Math.sin(th), t = 1 - c;
  return [[t * x * x + c, t * x * y - s * z, t * x * z + s * y],
          [t * x * y + s * z, t * y * y + c, t * y * z - s * x],
          [t * x * z - s * y, t * y * z + s * x, t * z * z + c]];
}
const rot2 = th => [[Math.cos(th), -Math.sin(th)], [Math.sin(th), Math.cos(th)]];

// axis n (first nonzero component positive, looking for z first) and angle of a proper rotation of R^3
function axisAngle(R) {
  const c = Math.max(-1, Math.min(1, (R[0][0] + R[1][1] + R[2][2] - 1) / 2));
  let th = Math.acos(c), n;
  if (th < 1e-8) return { n: [0, 0, 1], th: 0 };
  if (Math.PI - th < 1e-6) {                        // R + 1 = 2 n n^T
    const S = R.map((r, i) => r.map((a, j) => (a + (i === j)) / 2));
    const k = [0, 1, 2].reduce((b, i) => S[i][i] > S[b][b] ? i : b, 0);
    n = unit(S[k]);
  } else n = unit([R[2][1] - R[1][2], R[0][2] - R[2][0], R[1][0] - R[0][1]]);
  const lead = [2, 0, 1].map(i => n[i]).find(x => Math.abs(x) > 1e-8);
  if (lead < 0) { n = n.map(x => -x); th = -th; }
  return { n, th };
}

// p/q or p sqrt(m)/q or (a + b sqrt5)/q for a coefficient, else decimals
function numTeX(x) {
  if (Math.abs(x) < 1e-7) return '0';
  const s = x < 0 ? '-' : '', a = Math.abs(x), ok = (u, v) => Math.abs(u - v) < 1e-7;
  const frac = (num, q) => q === 1 ? num : `\\tfrac{${num}}{${q}}`;
  for (const m of [1, 2, 3, 5, 6, 10, 15]) for (let q = 1; q <= 24; q++) {
    const p = Math.round(a * q / Math.sqrt(m));
    if (p > 0 && p < 100 && ok(p * Math.sqrt(m) / q, a))
      return s + frac(m === 1 ? `${p}` : `${p === 1 ? '' : p}\\sqrt{${m}}`, q);
  }
  for (const m of [5, 3, 2]) for (let q = 1; q <= 12; q++) for (let b = -12; b <= 12; b++) if (b) {
    const r = a * q - b * Math.sqrt(m), i = Math.round(r);
    if (i && Math.abs(i) < 40 && Math.abs(r - i) < 1e-7) {
      const B = `${Math.abs(b) === 1 ? '' : Math.abs(b)}\\sqrt{${m}}`;
      const body = `${i}${b < 0 ? '-' : '+'}${B}`;
      return s + (q === 1 ? `\\left(${body}\\right)` : `\\tfrac{${body}}{${q}}`);
    }
  }
  return x.toFixed(3);
}
function combTerms(v, ids) {                        // sum_j v_j p_(ids_j), one TeX string per term
  const out = [];
  v.forEach((x, j) => {
    const t = numTeX(x); if (t === '0') return;
    const coef = t === '1' ? '' : t === '-1' ? '-' : t;
    out.push((out.length && !coef.startsWith('-') ? '+' : '') + coef + ` p_{${ids[j] + 1}}`);
  });
  return out.length ? out : ['0'];
}
const combTeX = (v, ids) => combTerms(v, ids).join('');

// ---------- polynomials ----------
const evalP = (p, x) => p.reduce((s, [c, e]) => s + c * e.reduce((t, k, i) => t * x[i] ** k, 1), 0);
const gradP = (p, x) => x.map((_, a) => p.reduce((s, [c, e]) =>
  e[a] ? s + c * e[a] * e.reduce((t, k, i) => t * x[i] ** (i === a ? k - 1 : k), 1) : s, 0));

// sample points for least squares: a spiral on the sphere (circle), off every symmetry plane
const sample = (n, K) => Array.from({ length: K }, (_, i) => {
  const b = 2.399963 * i + 0.37;
  if (n === 2) return [Math.cos(b), Math.sin(b)];
  const z = 1 - (2 * i + 1) / K, r = Math.sqrt(1 - z * z);
  return [r * Math.cos(b), r * Math.sin(b), z];
});
// C with target_k = sum_j C[j][k] basis_j, given values at the sample points (rows: points)
function solve(A, B) {
  const m = A[0].length, At = transp(A), R = mul(At, B), M = mul(At, A).map((r, i) => [...r, ...R[i]]);
  for (let i = 0; i < m; i++) {
    let k = i; for (let j = i + 1; j < m; j++) if (Math.abs(M[j][i]) > Math.abs(M[k][i])) k = j;
    [M[i], M[k]] = [M[k], M[i]];
    const d = M[i][i]; M[i] = M[i].map(x => x / d);
    for (let j = 0; j < m; j++) if (j !== i) { const f = M[j][i]; if (f) M[j] = M[j].map((x, l) => x - f * M[i][l]); }
  }
  return M.map(r => r.slice(m));
}
// indices of a maximal independent subset: a few catalog multiplets list one dependent component
function independent(comps, n) {
  const X = sample(n, 60), keep = [], Q = [];
  comps.forEach((p, k) => {
    let v = X.map(x => evalP(p, x)); const l0 = Math.hypot(...v);
    for (let t = 0; t < 2; t++) for (const q of Q) { const c = v.reduce((s, a, i) => s + a * q[i], 0); v = v.map((a, i) => a - c * q[i]); }
    const l = Math.hypot(...v);
    if (l > 1e-7 * l0) { keep.push(k); Q.push(v.map(a => a / l)); }
  });
  return keep;
}
// D with g.b_k = sum_j D[j][k] b_j for independent components b
function actionMatrix(basis, g) {
  const X = sample(g.length, 60), gi = transp(g);
  return solve(X.map(x => basis.map(p => evalP(p, x))), X.map(x => { const y = apply(gi, x); return basis.map(p => evalP(p, y)); }));
}
const expand = (basis, p, n) => { const X = sample(n, 60); return solve(X.map(x => basis.map(q => evalP(q, x))), X.map(x => [evalP(p, x)])).map(r => r[0]); };

// ---------- harmonic content ----------
/*
  Real spherical harmonics, orthonormal on the sphere, polar axis phi_3, no Condon-Shortley phase:
  Y_(l,m) = N P_l^|m|(cos th) x { sqrt2 cos(m ph), m > 0;  1, m = 0;  sqrt2 sin(|m| ph), m < 0 }.
*/
function realY(l, m, x) {
  const a = Math.abs(m), z = x[2], fact = k => k < 2 ? 1 : k * fact(k - 1);
  let re = 1, im = 0;                               // (x + i y)^a = sin^a(th) e^(i a ph)
  for (let i = 0; i < a; i++) [re, im] = [re * x[0] - im * x[1], re * x[1] + im * x[0]];
  let p0 = 1, p1; for (let i = 1; i <= a; i++) p0 *= 2 * i - 1;       // P_l^a / sin^a(th) by recursion in l
  if (l > a) { p1 = z * (2 * a + 1) * p0; for (let k = a + 2; k <= l; k++) [p0, p1] = [p1, ((2 * k - 1) * z * p1 - (k + a - 1) * p0) / (k - a)]; p0 = p1; }
  const N = Math.sqrt((2 * l + 1) / (4 * Math.PI) * fact(l - a) / fact(l + a));
  return N * p0 * (m === 0 ? 1 : Math.SQRT2 * (m > 0 ? re : im));
}
// rank of a component p = |x|^(d - r) h_r, from p itself: the r = d, d - 2, ... whose harmonics reproduce p
function rankOf(p, n) {
  const X = sample(n, 60), v = X.map(x => evalP(p, x)), top = Math.max(...v.map(Math.abs));
  for (let r = p[0][1].reduce((a, b) => a + b, 0); r > 0; r -= 2) {
    const B = n === 3 ? X.map(x => Array.from({ length: 2 * r + 1 }, (_, i) => realY(r, i - r, x)))
      : X.map(x => { const t = r * Math.atan2(x[1], x[0]); return [Math.cos(t), Math.sin(t)]; });
    const c = solve(B, v.map(a => [a]));
    if (B.every((b, i) => Math.abs(b.reduce((s, a, j) => s + a * c[j][0], 0) - v[i]) < 1e-7 * top)) return r;
  }
  return 0;
}
// coefficients of f (rank l on the sphere) on Y_(l,m), normalized to unit length: [[m, c], ...]
function harmonics(f, l) {
  const X = sample(3, 60), ms = Array.from({ length: 2 * l + 1 }, (_, i) => i - l);
  const c = solve(X.map(x => ms.map(m => realY(l, m, x))), X.map(x => [f(x)])).map(r => r[0]), n = Math.hypot(...c);
  return ms.map((m, i) => [m, c[i] / n]).filter(q => Math.abs(q[1]) > 1e-7).sort((a, b) => Math.abs(a[0]) - Math.abs(b[0]) || b[0] - a[0]);
}
// c as sqrt(p/q) when c^2 is a simple fraction, else decimals
function weightTeX(c) {
  const a = c * c; if (Math.abs(a - 1) < 1e-9) return '';
  for (let q = 2; q <= 256; q++) { const p = Math.round(a * q); if (p && Math.abs(p / q - a) < 1e-10) {
    const r = Math.sqrt(p), t = Math.sqrt(q), R = Number.isInteger(r), Q = Number.isInteger(t);
    return R && Q ? `\\tfrac{${r}}{${t}}` : `\\sqrt{\\tfrac{${p}}{${q}}}`; } }
  return Math.abs(c).toFixed(3) + '\\,';
}
// TeX pieces of the harmonic content of f: O(3) in Y_(l,m), O(2) as cos(r th - delta)
function contentTeX(f, r, n) {
  if (n === 3) {
    const h = harmonics(f, r);
    return h.map(([m, c], i) => (c < 0 ? '-' : i ? '+' : '') + weightTeX(c) + `Y_{${r},${m}}`);
  }
  if (r === 0) return [f([1, 0]) < 0 ? '-1' : '1'];
  const X = sample(2, 40), [[a], [b]] = solve(X.map(x => { const t = Math.atan2(x[1], x[0]); return [Math.cos(r * t), Math.sin(r * t)]; }), X.map(x => [f(x)]));
  const d = Math.atan2(b, a), th = `${r === 1 ? '' : r}\\theta`, is = x => Math.abs(d - x) < 1e-7;
  if (is(0)) return [`\\cos ${th}`]; if (is(Math.PI) || is(-Math.PI)) return [`-\\cos ${th}`];
  if (is(Math.PI / 2)) return [`\\sin ${th}`]; if (is(-Math.PI / 2)) return [`-\\sin ${th}`];
  return [`\\cos\\left(${th} ${d > 0 ? '-' : '+'} ${angTeX(Math.abs(d))}\\right)`];
}

// ---------- generators: name, order, and the path from 1 to g used to animate it ----------
function vecTeX(n) {
  const names = ['\\hat e_1', '\\hat e_2', '\\hat e_3'];
  for (let i = 0; i < 3; i++) if (Math.abs(Math.abs(n[i]) - 1) < 1e-8) return names[i];
  const small = Math.min(...n.map(Math.abs).filter(x => x > 1e-8)), r = n.map(x => x / small);
  if (r.every(x => Math.abs(x - Math.round(x)) < 1e-6)) return `(${r.map(x => Math.round(x)).join(',')})`;
  const t = r.map(numTeX);
  return t.some(x => x.includes('.')) ? `(${n.map(x => x.toFixed(2)).join(',')})` : `(${t.join(',').replace(/\\left|\\right/g, '')})`;
}
const angTeX = th => {
  const f = Math.abs(th) / Math.PI;
  for (let q = 1; q <= 12; q++) { const p = Math.round(f * q);
    if (p && Math.abs(p / q - f) < 1e-7) return `${th < 0 ? '-' : ''}${q === 1 ? (p === 1 ? '' : p) + '\\pi' : `${p === 1 ? '' : p}\\pi/${q}`}`; }
  return th.toFixed(2);
};
function describe(g) {
  const n = g.length, ord = orderOf(g), proper = det(g) > 0, I = eye(n);
  const refl = (v, t) => I.map((r, i) => r.map((a, j) => a - 2 * t * v[i] * v[j]));
  if (n === 2) {
    if (proper) { const th = Math.atan2(g[1][0], g[0][0]);
      return { g, ord, kind: 'rotation', label: ['Rotation', `\\theta = ${angTeX(th)}`], path: t => rot2(t * th), th }; }
    const a = Math.atan2(g[1][0], g[0][0]) / 2, line = [Math.cos(a), Math.sin(a)], nrm = [-line[1], line[0]];
    return { g, ord, kind: 'mirror', line, label: ['Reflection', `\\text{axis }\\theta = ${Math.abs(a) < 1e-9 ? '0' : angTeX(a)}`], path: t => refl(nrm, t) };
  }
  if (proper) { const { n: ax, th } = axisAngle(g);
    return { g, ord, kind: 'rotation', axis: ax, label: [`Rotation`, `${angTeX(th)}\\text{ about }${vecTeX(ax)}`], path: t => rot3(ax, t * th) }; }
  if (near(g, I.map(r => r.map(x => -x))))
    return { g, ord, kind: 'inversion', label: ['Inversion', '\\phi \\to -\\phi'], path: t => I.map(r => r.map(x => x * (1 - 2 * t))) };
  const { n: ax, th } = axisAngle(g.map(r => r.map(x => -x)));       // g = -R = (rotation by th +- pi) x (mirror)
  if (Math.abs(Math.abs(th) - Math.PI) < 1e-7)
    return { g, ord, kind: 'mirror', normal: ax, label: ['Reflection', `\\text{normal }${vecTeX(ax)}`], path: t => refl(ax, t) };
  const ph = th > 0 ? th - Math.PI : th + Math.PI;
  return { g, ord, kind: 'rotoreflection', axis: ax, normal: ax,
    label: ['Rotoreflection', `${angTeX(ph)}\\text{ about }${vecTeX(ax)}`],
    path: t => t < 0.5 ? rot3(ax, 2 * t * ph) : mul(refl(ax, 2 * t - 1), rot3(ax, ph)) };
}

// the MathJax drawing of phi_k as a standalone <svg>, em = pixels per em
function axisLabel(tex, k, em, color) {
  const d = document.createElement('div'); d.innerHTML = tex(`\\phi_{${k}}`);
  const l = d.querySelector('svg'), [, , w, h] = l.getAttribute('viewBox').split(/\s+/).map(Number);
  l.removeAttribute('style'); l.setAttribute('color', color);
  l.setAttribute('width', w * em / 1000); l.setAttribute('height', h * em / 1000);
  return { svg: l, w: w * em / 1000, h: h * em / 1000 };
}

// ---------- 2D plot (d3) ----------
function plot2D(host, d3, tex) {
  const S = 150, svg = d3.select(host).append('svg').attr('viewBox', '-200 -200 400 400').attr('class', 'plot2');
  const fixed = svg.append('g');
  fixed.append('circle').attr('r', S).attr('fill', 'none').attr('stroke', '#262626');
  [[1, 0, '1'], [0, 1, '2']].forEach(([x, y, k]) => {
    fixed.append('line').attr('x1', -182 * x).attr('y1', 182 * y).attr('x2', 182 * x).attr('y2', -182 * y).attr('stroke', '#3a3a3a');
    const l = axisLabel(tex, k, 17, '#b5b5b5');
    l.svg.setAttribute('x', x ? 196 - l.w : 7); l.svg.setAttribute('y', x ? -l.h - 5 : -194);
    fixed.node().appendChild(l.svg);
  });
  const shape = svg.append('g'), hint = svg.append('g');
  svg.append('clipPath').attr('id', 'fdisc').append('circle').attr('r', S);
  let p = null, curves = false;
  const setMatrix = m => shape.attr('transform', `matrix(${m[0][0]},${-m[1][0]},${-m[0][1]},${m[1][1]},0,0)`);  // y points down
  function draw() {
    shape.selectAll('*').remove();
    const K = 720, f = a => evalP(p, [Math.cos(a), Math.sin(a)]);
    let i0 = 0; while (i0 < K && f(2 * Math.PI * i0 / K) * f(2 * Math.PI * (i0 + 1) / K) > 0) i0++;
    const th = i => 2 * Math.PI * (i0 + 1 + i) / K, round = i0 === K;
    const r = Array.from({ length: K + 1 }, (_, i) => f(th(i)));
    const max = Math.max(...r.map(Math.abs));
    if (!curves) {
      const pt = i => { const a = th(i), q = S * Math.abs(r[i]) / max; return `${(q * Math.cos(a)).toFixed(2)},${(-q * Math.sin(a)).toFixed(2)}`; };
      for (const s of [1, -1]) {
        let d = '', open = false;
        for (let i = 0; i <= K; i++) {
          if (s * r[i] > 1e-9 * max) { d += (open ? 'L' : round ? 'M' : 'M0,0L') + pt(i); open = true; }
          else if (open) { d += 'Z'; open = false; }
        }
        if (d) shape.append('path').attr('d', d + (open ? 'Z' : '')).attr('fill', s > 0 ? POS : NEG).attr('fill-opacity', 0.55)
          .attr('stroke', s > 0 ? POS : NEG).attr('stroke-width', 1.6);
      }
      return;
    }
    const M = 121, vals = new Float64Array(M * M), c = i => (2 * i / (M - 1) - 1);
    for (let j = 0; j < M; j++) for (let i = 0; i < M; i++) vals[j * M + i] = evalP(p, [c(i), -c(j)]) / max;
    const path = d3.geoPath(d3.geoTransform({ point(x, y) { this.stream.point(((x - 0.5) / (M - 1) * 2 - 1) * S, ((y - 0.5) / (M - 1) * 2 - 1) * S); } }));
    const g = shape.append('g').attr('clip-path', 'url(#fdisc)');
    for (const v of [-0.75, -0.5, -0.25, -0.08, 0.08, 0.25, 0.5, 0.75])
      g.append('path').attr('d', path(d3.contours().size([M, M]).contour(v > 0 ? vals : vals.map(x => -x), Math.abs(v))))
        .attr('fill', 'none').attr('stroke', v > 0 ? POS : NEG).attr('stroke-width', 1.5).attr('stroke-opacity', 0.45 + 0.55 * Math.abs(v));
  }
  return {
    set(q) { p = q; draw(); }, matrix: setMatrix,
    curves(on) { curves = on; draw(); },
    hint(d) {
      hint.selectAll('*').remove();
      if (d && d.line) hint.append('line').attr('x1', -178 * d.line[0]).attr('y1', 178 * d.line[1]).attr('x2', 178 * d.line[0]).attr('y2', -178 * d.line[1])
        .attr('stroke', '#fff').attr('stroke-dasharray', '6 5');
      if (d && d.kind === 'rotation') {
        const R = 168, n = 40, pts = Array.from({ length: n + 1 }, (_, i) => [R * Math.cos(d.th * i / n), -R * Math.sin(d.th * i / n)]);
        hint.append('path').attr('d', 'M' + pts.join('L')).attr('fill', 'none').attr('stroke', '#fff').attr('stroke-dasharray', '6 5');
      }
    },
    resetView() {}, destroy() { svg.remove(); }
  };
}

// ---------- 3D plot (three.js), rendered on demand ----------
function plot3D(host, T, tex) {
  const scene = new T.Scene(), cam = new T.PerspectiveCamera(32, 1, 0.1, 50);
  const renderer = new T.WebGLRenderer({ antialias: true, alpha: true });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
  host.appendChild(renderer.domElement);
  cam.up.set(0, 0, 1);
  scene.add(new T.HemisphereLight(0xffffff, 0x555566, 1.9));
  const lamp = new T.DirectionalLight(0xffffff, 1.6); scene.add(lamp);
  const ctl = new T.OrbitControls(cam, renderer.domElement);
  ctl.enablePan = false; ctl.minDistance = 2.5; ctl.maxDistance = 12;
  let queued = false, dead = false;
  const draw = () => { if (queued || dead) return; queued = true;
    requestAnimationFrame(() => { queued = false; if (dead) return; lamp.position.copy(cam.position); renderer.render(scene, cam); }); };
  ctl.addEventListener('change', draw);

  const line = (a, b, color, dashed) => {
    const geo = new T.BufferGeometry().setFromPoints([new T.Vector3(...a), new T.Vector3(...b)]);
    const l = new T.Line(geo, dashed ? new T.LineDashedMaterial({ color, dashSize: 0.07, gapSize: 0.05 }) : new T.LineBasicMaterial({ color }));
    if (dashed) l.computeLineDistances();
    return l;
  };
  // fixed axes, so that turning the camera and applying a rotation look different
  for (let k = 0; k < 3; k++) {
    const e = [0, 0, 0]; e[k] = 1.3; scene.add(line(e.map(x => -x), e, 0x5a5a5a));
    const c = document.createElement('canvas'); c.width = c.height = 128;
    const map = new T.CanvasTexture(c), s = new T.Sprite(new T.SpriteMaterial({ map, transparent: true, depthTest: false }));
    s.scale.set(0.34, 0.34, 1); e[k] = 1.47; s.position.set(...e); scene.add(s);
    const l = axisLabel(tex, k + 1, 76, '#c4c4c4'), img = new Image();
    img.onload = () => { if (dead) return; c.getContext('2d').drawImage(img, (128 - l.w) / 2, (128 - l.h) / 2, l.w, l.h); map.needsUpdate = true; draw(); };
    img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(new XMLSerializer().serializeToString(l.svg));
  }
  // sphere grid, shared by all components
  const NU = 72, NV = 144, V = (NU + 1) * (NV + 1), dirs = [], index = [];
  for (let i = 0; i <= NU; i++) for (let j = 0; j <= NV; j++) {
    const a = Math.PI * i / NU, b = 2 * Math.PI * j / NV;
    dirs.push([Math.sin(a) * Math.cos(b), Math.sin(a) * Math.sin(b), Math.cos(a)]);
    if (i < NU && j < NV) { const k = i * (NV + 1) + j; index.push(k, k + NV + 1, k + 1, k + 1, k + NV + 1, k + NV + 2); }
  }
  const geo = new T.BufferGeometry(); geo.setIndex(index);
  for (const nm of ['position', 'normal', 'color']) geo.setAttribute(nm, new T.BufferAttribute(new Float32Array(3 * V), 3));
  const mesh = new T.Mesh(geo, new T.MeshStandardMaterial({ vertexColors: true, roughness: 0.55, metalness: 0.05, side: T.DoubleSide }));
  mesh.matrixAutoUpdate = false; mesh.frustumCulled = false; scene.add(mesh);
  const hint = new T.Group(); scene.add(hint);
  const cp = new T.Color(POS), cn = new T.Color(NEG);

  function set(p) {
    const val = dirs.map(n => evalP(p, n)), max = Math.max(...val.map(Math.abs)), deg = p[0][1].reduce((a, b) => a + b, 0);
    const P = geo.attributes.position.array, Nn = geo.attributes.normal.array, C = geo.attributes.color.array;
    dirs.forEach((n, k) => {
      const v = val[k] / max, r = Math.abs(v), s = v < 0 ? -1 : 1, g = gradP(p, n), c = v < 0 ? cn : cp;
      let m = n.map((x, a) => r * x - s * (g[a] / max - deg * v * x));      // normal of the surface r = |p(n)|
      const l = Math.hypot(...m) || 1;
      for (let a = 0; a < 3; a++) { P[3 * k + a] = r * n[a]; Nn[3 * k + a] = m[a] / l; }
      C[3 * k] = c.r; C[3 * k + 1] = c.g; C[3 * k + 2] = c.b;
    });
    for (const nm of ['position', 'normal', 'color']) geo.attributes[nm].needsUpdate = true;
    draw();
  }
  function resetView() { ctl.target.set(0, 0, 0); cam.position.set(4.3, 2.6, 2.7); ctl.update(); draw(); }
  function size() {
    const w = host.clientWidth, h = host.clientHeight; if (!w || !h) return;
    renderer.setSize(w, h, false); cam.aspect = w / h; cam.updateProjectionMatrix(); draw();
  }
  const ro = new ResizeObserver(size); ro.observe(host);
  size(); resetView();
  const clear = () => { hint.children.slice().forEach(o => { hint.remove(o); o.geometry.dispose(); o.material.dispose(); }); };
  return {
    set, resetView, curves() {},
    matrix(m) { mesh.matrix.set(...m[0], 0, ...m[1], 0, ...m[2], 0, 0, 0, 0, 1); mesh.matrixWorldNeedsUpdate = true; draw(); },
    hint(d) {
      clear();
      if (d && d.axis) hint.add(line(d.axis.map(x => -1.35 * x), d.axis.map(x => 1.35 * x), 0xffffff, true));
      if (d && d.normal) {
        const disc = new T.Mesh(new T.CircleGeometry(1.15, 48), new T.MeshBasicMaterial({ color: 0xffffff, transparent: true, opacity: 0.16, side: T.DoubleSide, depthWrite: false }));
        disc.lookAt(new T.Vector3(...d.normal)); hint.add(disc);
      }
      draw();
    },
    destroy() {
      dead = true; ro.disconnect(); ctl.dispose(); clear();
      scene.traverse(o => { if (o.geometry) o.geometry.dispose(); if (o.material) { if (o.material.map) o.material.map.dispose(); o.material.dispose(); } });
      renderer.dispose(); renderer.forceContextLoss(); renderer.domElement.remove();
    }
  };
}

// ---------- the view ----------
/*
  open({ host, d3, tex, n, gens, comps, caption }): builds the view in host and returns { destroy }.
  comps: the components of the spurion; gens: generator matrices; tex: TeX -> HTML.
*/
export async function open({ host, d3, tex, n, gens, comps, caption }) {
  const T = n === 3 ? await import('./three.bundle.js') : null;
  host.innerHTML = `
    <div class="fcomp"></div>
    <div class="fgrid">
      <div class="fplot"><div class="fstage"></div><button class="btn fview"></button></div>
      <div class="fgens"><div class="k">Generators</div><div class="flist"></div><button class="btn freset">Reset generators</button></div>
    </div>
    <div class="fout" aria-live="polite"></div>
    <div class="fharm"></div>
    <div class="fn">${caption} Distance from the origin is |p|; <span style="color:${POS}">blue</span> is p &gt; 0 and
      <span style="color:${NEG}">yellow</span> is p &lt; 0. Generators act on the left, the latest one leftmost.${n === 3 ? ` ${tex('Y_{\\ell,m}')}: orthonormal real harmonics about ${tex('\\phi_3')}, with ${tex('\\cos m\\varphi')} for ${tex('m>0')} and ${tex('\\sin|m|\\varphi')} for ${tex('m<0')}; ${tex('\\varphi')} is the azimuth.` : ''}<span class="fdep"></span></div>`;
  const $ = s => host.querySelector(s), stage = $('.fstage'), viewBtn = $('.fview');
  let plot;
  try { plot = n === 3 ? plot3D(stage, T, tex) : plot2D(stage, d3, tex); }
  catch (e) { stage.innerHTML = '<div class="empty">This browser could not start WebGL, so the 3D plot is unavailable.</div>'; plot = { set() {}, matrix() {}, hint() {}, resetView() {}, curves() {}, destroy() {} }; }

  const G = gens.map(describe), m = comps.length, rank = rankOf(comps[0], n),
    ids = independent(comps, n), basis = ids.map(k => comps[k]), D = gens.map(g => actionMatrix(basis, g));
  let comp = 0, word = [], cur = eye(n), raf = 0, lobes = true;

  if (n === 3) { viewBtn.textContent = 'Reset view'; viewBtn.onclick = () => plot.resetView(); }
  else { viewBtn.textContent = 'Level curves';
    viewBtn.onclick = () => { lobes = !lobes; plot.curves(!lobes); viewBtn.textContent = lobes ? 'Level curves' : 'Lobes'; }; }

  const start = k => expand(basis, comps[k], n);
  function vector() {                               // coefficients of g.p_comp on the components
    let v = start(comp);
    word.forEach(w => { for (let k = 0; k < w.k; k++) v = apply(D[w.i], v); });
    return v;
  }
  function product() { let M = eye(n); word.forEach(w => { for (let k = 0; k < w.k; k++) M = mul(G[w.i].g, M); }); return M; }
  // (l, m) or r of what is drawn, with its expansion
  function harmonic() {
    const v = vector(), f = x => basis.reduce((s, p, j) => s + v[j] * evalP(p, x), 0);
    const w = word.slice().reverse().map(x => `g_{${x.i + 1}}${x.k > 1 ? `^{${x.k}}` : ''}`).join('\\,');
    const name = (w ? `${w}\\cdot ` : '') + `p_{${comp + 1}}`, parts = contentTeX(f, rank, n);
    const one = n === 3 && parts.length === 1 ? harmonics(f, rank)[0][0] : null;
    const head = n === 2 ? `r = ${rank}` : one !== null ? `(\\ell, m) = (${rank}, ${one})` : `\\ell = ${rank}`;
    $('.fharm').innerHTML = `<span class="fhead">${tex(head)}</span> <span class="fmath">${tex(`${name}\\propto`)}</span> ` +
      parts.map((t, i) => `<span class="fmath">${tex((i ? '{}' : '') + t)}</span>`).join(' ');
  }
  function report() {
    harmonic();
    const p = `p_{${comp + 1}}`, last = word[word.length - 1];
    host.querySelectorAll('.fgen').forEach((b, i) => {
      const on = last && last.i === i;
      b.classList.toggle('on', word.some(w => w.i === i));
      b.querySelector('.cnt').textContent = on ? `${last.k}/${G[i].ord}` : `order ${G[i].ord}`;
    });
    $('.freset').disabled = !word.length;
    if (!word.length) { $('.fout').innerHTML = `<span class="k">Showing</span> ${tex(p)}`; return; }
    const w = word.slice().reverse().map(x => `g_{${x.i + 1}}${x.k > 1 ? `^{${x.k}}` : ''}`).join('\\,');
    const v = vector(), v0 = start(comp), same = v.every((x, j) => Math.abs(x - v0[j]) < 1e-7);
    const parts = combTerms(v, ids);
    $('.fout').innerHTML = `<span class="fmath">${tex(`${w}\\cdot ${p} =`)}</span> ` + parts.map(t => `<span class="fmath">${tex('{}' + t)}</span>`).join(' ') +
      (near(product(), eye(n)) ? `<div class="k">The product of these generators is the identity.</div>`
        : same ? `<div class="k">${tex(p)} is invariant under this element.</div>` : '');
  }
  function finish() { if (raf) { cancelAnimationFrame(raf); raf = 0; } cur = product(); plot.matrix(cur); }
  function animate(path, from, ms) {
    const t0 = performance.now(), ease = t => t < 0.5 ? 2 * t * t : 1 - 2 * (1 - t) ** 2;
    const step = now => {
      const t = Math.min(1, (now - t0) / ms);
      if (t >= 1) { raf = 0; plot.matrix(cur); return; }
      plot.matrix(mul(path(ease(t)), from)); raf = requestAnimationFrame(step);
    };
    raf = requestAnimationFrame(step);
  }
  const still = window.matchMedia && matchMedia('(prefers-reduced-motion: reduce)').matches;
  function press(i) {
    finish();                                       // a click during an animation completes it first
    const from = cur, last = word[word.length - 1];
    // only consecutive clicks combine: g^order = 1, but g h g h^-1 ... need not simplify
    if (last && last.i === i) { last.k++; if (last.k === G[i].ord) word.pop(); } else word.push({ i, k: 1 });
    cur = product(); report();
    if (still) plot.matrix(cur); else animate(G[i].path, from, MS);
  }
  function reset() { word = []; finish(); report(); }

  G.forEach((d, i) => {
    const b = document.createElement('button'); b.className = 'fgen';
    b.innerHTML = `<span>${tex(`g_{${i + 1}}`)} ${d.label[0]}</span><span class="fdesc">${tex(d.label[1])}</span><span class="cnt"></span>`;
    b.onclick = () => press(i);
    b.onmouseenter = b.onfocus = () => plot.hint(d); b.onmouseleave = b.onblur = () => plot.hint(null);
    $('.flist').appendChild(b);
  });
  $('.freset').onclick = reset;
  if (ids.length < m) {
    const k = comps.findIndex((_, j) => !ids.includes(j));
    $('.fdep').innerHTML = ` The listed components are dependent: ${tex(`p_{${k + 1}} = ${combTeX(start(k), ids)}`)}.`;
  }
  if (m > 1) {
    $('.fcomp').innerHTML = '<span class="k">Component</span>';
    comps.forEach((_, k) => { const b = document.createElement('button'); b.textContent = k + 1; b.setAttribute('aria-label', `Component ${k + 1}`);
      b.onclick = () => { comp = k; $('.fcomp').querySelectorAll('button').forEach((x, j) => x.classList.toggle('on', j === k)); plot.set(comps[k]); reset(); };
      if (!k) b.className = 'on'; $('.fcomp').appendChild(b); });
  }
  plot.set(comps[0]); plot.matrix(cur); report();
  return { destroy() { if (raf) cancelAnimationFrame(raf); plot.destroy(); host.innerHTML = ''; } };
}
export const _test = { rankOf, realY, harmonics, contentTeX, describe, independent, actionMatrix, numTeX, mul, near, orderOf };
