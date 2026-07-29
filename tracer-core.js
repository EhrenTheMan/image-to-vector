/*
 * tracer-core.js — Contour-tracing vectorizer core.
 *
 * Pure computation, no DOM. Runs identically on the main thread or in a Worker.
 * Port of src/trace_vectorizer.py.
 *
 * Pipeline:
 *   binarize (Otsu) -> despeckle / fill holes (connected components)
 *   -> trace boundaries (marching squares sub-pixel, or pixel lattice)
 *   -> Ramer-Douglas-Peucker simplify -> corner detection
 *   -> Schneider least-squares cubic Bezier fit -> SVG paths
 */
(function (root) {
  "use strict";

  // ---------------------------------------------------------------- binarize

  function otsuThreshold(gray) {
    const hist = new Float64Array(256);
    for (let i = 0; i < gray.length; i++) {
      // Matches NumPy's (gray_f32 * 255.0).astype(uint8): float32 math, then truncation.
      let v = Math.floor(Math.fround(gray[i] * 255));
      if (v < 0) v = 0;
      else if (v > 255) v = 255;
      hist[v]++;
    }

    const total = gray.length;
    if (total === 0) return 0.5;

    let sumTotal = 0;
    for (let i = 0; i < 256; i++) sumTotal += i * hist[i];

    let w0 = 0;
    let sum0 = 0;
    let best = -1;
    let bestT = 0;

    for (let t = 0; t < 256; t++) {
      w0 += hist[t];
      sum0 += t * hist[t];
      const w1 = total - w0;
      if (w0 <= 0 || w1 <= 0) continue;

      const m0 = sum0 / w0;
      const m1 = (sumTotal - sum0) / w1;
      const between = w0 * w1 * (m0 - m1) * (m0 - m1);
      if (between > best) {
        best = between;
        bestT = t;
      }
    }

    return bestT / 255;
  }

  // ------------------------------------------------- connected components

  function labelComponents(mask, w, h, connectivity) {
    const labels = new Int32Array(w * h);
    const parent = [0];

    function find(x) {
      let root = x;
      while (parent[root] !== root) root = parent[root];
      while (parent[x] !== root) {
        const nxt = parent[x];
        parent[x] = root;
        x = nxt;
      }
      return root;
    }

    function union(a, b) {
      const ra = find(a);
      const rb = find(b);
      if (ra === rb) return;
      if (ra < rb) parent[rb] = ra;
      else parent[ra] = rb;
    }

    let next = 1;
    const nb = [];

    for (let y = 0; y < h; y++) {
      for (let x = 0; x < w; x++) {
        const idx = y * w + x;
        if (!mask[idx]) continue;

        nb.length = 0;
        if (x > 0 && labels[idx - 1]) nb.push(labels[idx - 1]);
        if (y > 0) {
          const up = idx - w;
          if (labels[up]) nb.push(labels[up]);
          if (connectivity === 8) {
            if (x > 0 && labels[up - 1]) nb.push(labels[up - 1]);
            if (x + 1 < w && labels[up + 1]) nb.push(labels[up + 1]);
          }
        }

        if (nb.length === 0) {
          parent.push(next);
          labels[idx] = next;
          next++;
        } else {
          let m = nb[0];
          for (let k = 1; k < nb.length; k++) if (nb[k] < m) m = nb[k];
          labels[idx] = m;
          for (let k = 0; k < nb.length; k++) union(m, nb[k]);
        }
      }
    }

    const lut = new Int32Array(next);
    const remap = new Map();
    for (let lbl = 1; lbl < next; lbl++) {
      const root = find(lbl);
      let mapped = remap.get(root);
      if (mapped === undefined) {
        mapped = remap.size + 1;
        remap.set(root, mapped);
      }
      lut[lbl] = mapped;
    }
    for (let i = 0; i < labels.length; i++) labels[i] = lut[labels[i]];

    return { labels: labels, count: remap.size };
  }

  function removeSmallRegions(mask, w, h, minArea, connectivity) {
    if (minArea <= 1) return mask;

    const res = labelComponents(mask, w, h, connectivity);
    if (res.count === 0) return mask;

    const areas = new Int32Array(res.count + 1);
    for (let i = 0; i < res.labels.length; i++) areas[res.labels[i]]++;

    const keep = new Uint8Array(res.count + 1);
    for (let l = 1; l <= res.count; l++) keep[l] = areas[l] >= minArea ? 1 : 0;

    const out = new Uint8Array(mask.length);
    for (let i = 0; i < res.labels.length; i++) out[i] = keep[res.labels[i]];
    return out;
  }

  function cleanMask(mask, w, h, despeckle, fillHoles) {
    mask = removeSmallRegions(mask, w, h, despeckle, 8);
    if (fillHoles <= 1) return mask;

    const bg = new Uint8Array(mask.length);
    for (let i = 0; i < mask.length; i++) bg[i] = mask[i] ? 0 : 1;

    // Only fill interior holes; background touching the border stays background.
    const res = labelComponents(bg, w, h, 4);
    if (res.count === 0) return mask;

    const labels = res.labels;
    const outside = new Uint8Array(res.count + 1);
    for (let x = 0; x < w; x++) {
      outside[labels[x]] = 1;
      outside[labels[(h - 1) * w + x]] = 1;
    }
    for (let y = 0; y < h; y++) {
      outside[labels[y * w]] = 1;
      outside[labels[y * w + w - 1]] = 1;
    }

    const areas = new Int32Array(res.count + 1);
    for (let i = 0; i < labels.length; i++) areas[labels[i]]++;

    const fill = new Uint8Array(res.count + 1);
    for (let l = 1; l <= res.count; l++) {
      fill[l] = areas[l] < fillHoles && !outside[l] ? 1 : 0;
    }

    const out = new Uint8Array(mask.length);
    for (let i = 0; i < mask.length; i++) {
      out[i] = mask[i] || fill[labels[i]] ? 1 : 0;
    }
    return out;
  }

  // ------------------------------------------------ boundary tracing (pixel)

  function traceContoursPixel(mask, labels, w, h) {
    const stride = w + 1;
    const edges = new Map();

    function at(y, x) {
      if (y < 0 || y >= h || x < 0 || x >= w) return 0;
      return mask[y * w + x];
    }

    function addEdge(start, end, label) {
      let list = edges.get(start);
      if (list === undefined) {
        list = [];
        edges.set(start, list);
      }
      list.push(end, label);
    }

    for (let y = 0; y < h; y++) {
      for (let x = 0; x < w; x++) {
        if (!mask[y * w + x]) continue;
        const label = labels[y * w + x];

        // Each directed edge keeps foreground on its right, so outer contours
        // and holes come out with opposite winding automatically.
        if (!at(y - 1, x)) addEdge(y * stride + x, y * stride + x + 1, label);
        if (!at(y, x + 1)) addEdge(y * stride + x + 1, (y + 1) * stride + x + 1, label);
        if (!at(y + 1, x)) addEdge((y + 1) * stride + x + 1, (y + 1) * stride + x, label);
        if (!at(y, x - 1)) addEdge((y + 1) * stride + x, y * stride + x, label);
      }
    }

    const contours = [];

    while (edges.size > 0) {
      let start = -1;
      for (const k of edges.keys()) {
        start = k;
        break;
      }

      let cur = start;
      let prevDx = 0;
      let prevDy = 0;
      let label = 0;
      const pts = [];

      for (;;) {
        const options = edges.get(cur);
        if (options === undefined || options.length === 0) break;

        const cx = cur % stride;
        const cy = (cur - cx) / stride;
        pts.push([cx, cy]);

        let pick = 0;
        if (options.length > 2 && (prevDx !== 0 || prevDy !== 0)) {
          // Prefer the left turn so diagonally touching pixels stay connected.
          let bestRank = Infinity;
          for (let i = 0; i < options.length; i += 2) {
            const nv = options[i];
            const nx = nv % stride;
            const ny = (nv - nx) / stride;
            const rank = prevDx * (ny - cy) - prevDy * (nx - cx);
            if (rank < bestRank) {
              bestRank = rank;
              pick = i;
            }
          }
        }

        const nv = options[pick];
        const lb = options[pick + 1];
        options.splice(pick, 2);
        if (options.length === 0) edges.delete(cur);
        if (label === 0) label = lb;

        const nx = nv % stride;
        const ny = (nv - nx) / stride;
        prevDx = nx - cx;
        prevDy = ny - cy;
        cur = nv;
        if (cur === start) break;
      }

      if (pts.length >= 4) contours.push({ label: label || 1, points: pts });
    }

    return contours;
  }

  // --------------------------------------------- boundary tracing (subpixel)

  var PAIRS_BY_CASE = {
    1: [[3, 1]],
    2: [[1, 2]],
    3: [[3, 2]],
    4: [[0, 2]],
    6: [[0, 1]],
    7: [[0, 3]],
    8: [[0, 3]],
    9: [[0, 1]],
    11: [[0, 2]],
    12: [[3, 2]],
    13: [[1, 2]],
    14: [[3, 1]]
  };
  // side codes: 0 = Top, 1 = Bottom, 2 = Right, 3 = Left

  function traceContoursSubpixel(gray, w, h, threshold, foregroundDark, labels) {
    const H = h + 2;
    const W = w + 2;
    const padded = new Float64Array(H * W).fill(-1);

    for (let y = 0; y < h; y++) {
      const src = y * w;
      const dst = (y + 1) * W + 1;
      for (let x = 0; x < w; x++) {
        padded[dst + x] = foregroundDark ? threshold - gray[src + x] : gray[src + x] - threshold;
      }
    }

    const vertX = new Map();
    const vertY = new Map();

    // Edge id: (j * W + i) * 2 + kind. kind 0 = horizontal, 1 = vertical.
    function edgePoint(id) {
      const cached = vertX.get(id);
      if (cached !== undefined) return [cached, vertY.get(id)];

      const kind = id & 1;
      const cell = (id - kind) / 2;
      const i = cell % W;
      const j = (cell - i) / W;

      let px;
      let py;
      if (kind === 0) {
        const a = padded[j * W + i];
        const b = padded[j * W + i + 1];
        const t = Math.abs(a - b) > 1e-12 ? a / (a - b) : 0.5;
        px = i + t - 0.5;
        py = j - 0.5;
      } else {
        const a = padded[j * W + i];
        const b = padded[(j + 1) * W + i];
        const t = Math.abs(a - b) > 1e-12 ? a / (a - b) : 0.5;
        px = i - 0.5;
        py = j + t - 0.5;
      }

      vertX.set(id, px);
      vertY.set(id, py);
      return [px, py];
    }

    const adjacency = new Map();

    function connect(a, b) {
      let la = adjacency.get(a);
      if (la === undefined) {
        la = [];
        adjacency.set(a, la);
      }
      la.push(b);

      let lb = adjacency.get(b);
      if (lb === undefined) {
        lb = [];
        adjacency.set(b, lb);
      }
      lb.push(a);
    }

    for (let j = 0; j < H - 1; j++) {
      const row = j * W;
      const rowNext = (j + 1) * W;
      for (let i = 0; i < W - 1; i++) {
        const vTL = padded[row + i];
        const vTR = padded[row + i + 1];
        const vBR = padded[rowNext + i + 1];
        const vBL = padded[rowNext + i];

        const c =
          (vTL > 0 ? 8 : 0) | (vTR > 0 ? 4 : 0) | (vBR > 0 ? 2 : 0) | (vBL > 0 ? 1 : 0);
        if (c === 0 || c === 15) continue;

        let pairs;
        if (c === 5 || c === 10) {
          const center = 0.25 * (vTL + vTR + vBR + vBL);
          const primary = center > 0;
          if (c === 5) {
            pairs = primary ? [[0, 3], [1, 2]] : [[0, 2], [3, 1]];
          } else {
            pairs = primary ? [[0, 2], [3, 1]] : [[0, 3], [1, 2]];
          }
        } else {
          pairs = PAIRS_BY_CASE[c];
        }

        // side -> edge id
        const idT = (row + i) * 2;
        const idB = (rowNext + i) * 2;
        const idL = (row + i) * 2 + 1;
        const idR = (row + i + 1) * 2 + 1;
        const ids = [idT, idB, idR, idL];

        for (let p = 0; p < pairs.length; p++) {
          const ea = ids[pairs[p][0]];
          const eb = ids[pairs[p][1]];
          edgePoint(ea);
          edgePoint(eb);
          connect(ea, eb);
        }
      }
    }

    const contours = [];

    while (adjacency.size > 0) {
      let start = -1;
      for (const k of adjacency.keys()) {
        start = k;
        break;
      }

      const loop = [];
      let cur = start;
      let prev = -1;

      for (;;) {
        const options = adjacency.get(cur);
        if (options === undefined || options.length === 0) break;

        loop.push(edgePoint(cur));

        let pickIdx = -1;
        for (let i = 0; i < options.length; i++) {
          if (options[i] !== prev || options.length === 1) {
            pickIdx = i;
            break;
          }
        }
        if (pickIdx === -1) pickIdx = 0;

        const nxt = options[pickIdx];
        options.splice(pickIdx, 1);
        if (options.length === 0) adjacency.delete(cur);

        const back = adjacency.get(nxt);
        if (back !== undefined) {
          const bi = back.indexOf(cur);
          if (bi !== -1) back.splice(bi, 1);
          if (back.length === 0) adjacency.delete(nxt);
        }

        prev = cur;
        cur = nxt;
        if (cur === start) break;
      }

      if (loop.length >= 4) {
        contours.push({ label: labelForLoop(loop, labels, w, h), points: loop });
      }
    }

    return contours;
  }

  function labelForLoop(loop, labels, w, h) {
    const step = Math.max(1, Math.floor(loop.length / 8));
    for (let k = 0; k < loop.length; k += step) {
      const xi = Math.round(loop[k][0]);
      const yi = Math.round(loop[k][1]);
      for (let dy = -1; dy <= 1; dy++) {
        for (let dx = -1; dx <= 1; dx++) {
          const ny = yi + dy;
          const nx = xi + dx;
          if (ny >= 0 && ny < h && nx >= 0 && nx < w && labels[ny * w + nx]) {
            return labels[ny * w + nx];
          }
        }
      }
    }
    return 1;
  }

  // ------------------------------------------------------------- simplify

  function dropCollinear(points) {
    const n = points.length;
    if (n < 3) return points;

    const keep = [];
    for (let i = 0; i < n; i++) {
      const p = points[i];
      const pr = points[(i - 1 + n) % n];
      const nx = points[(i + 1) % n];
      const d1x = p[0] - pr[0];
      const d1y = p[1] - pr[1];
      const d2x = nx[0] - p[0];
      const d2y = nx[1] - p[1];
      if (Math.abs(d1x * d2y - d1y * d2x) > 1e-12) keep.push(p);
    }
    return keep.length >= 3 ? keep : points;
  }

  function rdpOpen(points, epsilon) {
    const n = points.length;
    if (n < 3) return points;

    const keep = new Uint8Array(n);
    keep[0] = 1;
    keep[n - 1] = 1;

    const stack = [[0, n - 1]];
    while (stack.length > 0) {
      const item = stack.pop();
      const first = item[0];
      const last = item[1];
      if (last <= first + 1) continue;

      const ax = points[first][0];
      const ay = points[first][1];
      const bx = points[last][0];
      const by = points[last][1];
      const abx = bx - ax;
      const aby = by - ay;
      const norm = Math.hypot(abx, aby);

      let bestDist = -1;
      let bestIdx = first + 1;

      for (let i = first + 1; i < last; i++) {
        const px = points[i][0];
        const py = points[i][1];
        const d =
          norm < 1e-12
            ? Math.hypot(px - ax, py - ay)
            : Math.abs(abx * (ay - py) - aby * (ax - px)) / norm;
        if (d > bestDist) {
          bestDist = d;
          bestIdx = i;
        }
      }

      if (bestDist > epsilon) {
        keep[bestIdx] = 1;
        stack.push([first, bestIdx]);
        stack.push([bestIdx, last]);
      }
    }

    const out = [];
    for (let i = 0; i < n; i++) if (keep[i]) out.push(points[i]);
    return out;
  }

  function rdpClosed(points, epsilon) {
    const n = points.length;
    if (n < 4) return points;

    let far = 0;
    let bestD = -1;
    for (let i = 0; i < n; i++) {
      const d = Math.hypot(points[i][0] - points[0][0], points[i][1] - points[0][1]);
      if (d > bestD) {
        bestD = d;
        far = i;
      }
    }
    if (far === 0) return points;

    const first = rdpOpen(points.slice(0, far + 1), epsilon);
    const second = rdpOpen(points.slice(far).concat([points[0]]), epsilon);
    const merged = first.slice(0, -1).concat(second.slice(0, -1));
    return merged.length >= 3 ? merged : points;
  }

  // ------------------------------------------------------- Bezier fitting

  function normalize(v) {
    const n = Math.hypot(v[0], v[1]);
    return n > 1e-12 ? [v[0] / n, v[1] / n] : [0, 0];
  }

  function bezierEval(bez, t) {
    const mt = 1 - t;
    const a = mt * mt * mt;
    const b = 3 * mt * mt * t;
    const c = 3 * mt * t * t;
    const d = t * t * t;
    return [
      bez[0][0] * a + bez[1][0] * b + bez[2][0] * c + bez[3][0] * d,
      bez[0][1] * a + bez[1][1] * b + bez[2][1] * c + bez[3][1] * d
    ];
  }

  function chordParameterize(points) {
    const n = points.length;
    const u = new Float64Array(n);
    for (let i = 1; i < n; i++) {
      u[i] = u[i - 1] + Math.hypot(points[i][0] - points[i - 1][0], points[i][1] - points[i - 1][1]);
    }
    const total = u[n - 1];
    if (total > 1e-12) {
      for (let i = 0; i < n; i++) u[i] /= total;
    } else {
      for (let i = 0; i < n; i++) u[i] = i / (n - 1);
    }
    return u;
  }

  function generateBezier(points, u, t1, t2) {
    const n = points.length;
    const p0 = points[0];
    const p3 = points[n - 1];

    let c00 = 0;
    let c01 = 0;
    let c11 = 0;
    let x0 = 0;
    let x1 = 0;

    for (let i = 0; i < n; i++) {
      const t = u[i];
      const mt = 1 - t;
      const b0 = mt * mt * mt;
      const b1 = 3 * mt * mt * t;
      const b2 = 3 * mt * t * t;
      const b3 = t * t * t;

      const a0x = t1[0] * b1;
      const a0y = t1[1] * b1;
      const a1x = t2[0] * b2;
      const a1y = t2[1] * b2;

      c00 += a0x * a0x + a0y * a0y;
      c01 += a0x * a1x + a0y * a1y;
      c11 += a1x * a1x + a1y * a1y;

      const tmpx = points[i][0] - (p0[0] * (b0 + b1) + p3[0] * (b2 + b3));
      const tmpy = points[i][1] - (p0[1] * (b0 + b1) + p3[1] * (b2 + b3));

      x0 += a0x * tmpx + a0y * tmpy;
      x1 += a1x * tmpx + a1y * tmpy;
    }

    const det = c00 * c11 - c01 * c01;
    const segLen = Math.hypot(p3[0] - p0[0], p3[1] - p0[1]);

    let alpha1;
    let alpha2;
    if (Math.abs(det) < 1e-12) {
      alpha1 = alpha2 = segLen / 3;
    } else {
      alpha1 = (c11 * x0 - c01 * x1) / det;
      alpha2 = (c00 * x1 - c01 * x0) / det;
    }
    if (alpha1 < 1e-6 || alpha2 < 1e-6) {
      alpha1 = alpha2 = segLen / 3;
    }

    return [
      p0,
      [p0[0] + t1[0] * alpha1, p0[1] + t1[1] * alpha1],
      [p3[0] + t2[0] * alpha2, p3[1] + t2[1] * alpha2],
      p3
    ];
  }

  function maxError(points, bez, u) {
    let bestIdx = 0;
    let bestDist = -1;
    for (let i = 0; i < points.length; i++) {
      const p = bezierEval(bez, u[i]);
      const dx = p[0] - points[i][0];
      const dy = p[1] - points[i][1];
      const d = dx * dx + dy * dy;
      if (d > bestDist) {
        bestDist = d;
        bestIdx = i;
      }
    }
    return [bestDist, bestIdx];
  }

  function reparameterize(points, u, bez) {
    const d1 = [
      [3 * (bez[1][0] - bez[0][0]), 3 * (bez[1][1] - bez[0][1])],
      [3 * (bez[2][0] - bez[1][0]), 3 * (bez[2][1] - bez[1][1])],
      [3 * (bez[3][0] - bez[2][0]), 3 * (bez[3][1] - bez[2][1])]
    ];
    const d2 = [
      [2 * (d1[1][0] - d1[0][0]), 2 * (d1[1][1] - d1[0][1])],
      [2 * (d1[2][0] - d1[1][0]), 2 * (d1[2][1] - d1[1][1])]
    ];

    const out = new Float64Array(u.length);
    for (let i = 0; i < u.length; i++) {
      const t = u[i];
      const mt = 1 - t;
      const b = bezierEval(bez, t);
      const px = b[0] - points[i][0];
      const py = b[1] - points[i][1];

      const p1x = d1[0][0] * mt * mt + d1[1][0] * 2 * mt * t + d1[2][0] * t * t;
      const p1y = d1[0][1] * mt * mt + d1[1][1] * 2 * mt * t + d1[2][1] * t * t;
      const p2x = d2[0][0] * mt + d2[1][0] * t;
      const p2y = d2[0][1] * mt + d2[1][1] * t;

      const denom = p1x * p1x + p1y * p1y + px * p2x + py * p2y;
      let nt = t;
      if (Math.abs(denom) > 1e-12) nt = t - (px * p1x + py * p1y) / denom;

      out[i] = nt < 0 ? 0 : nt > 1 ? 1 : nt;
    }
    return out;
  }

  function fitCubic(points, t1, t2, tol, depth) {
    depth = depth || 0;
    const n = points.length;
    if (n < 2) return [];

    if (n === 2) {
      const dist = Math.hypot(points[1][0] - points[0][0], points[1][1] - points[0][1]) / 3;
      return [
        [
          points[0],
          [points[0][0] + t1[0] * dist, points[0][1] + t1[1] * dist],
          [points[1][0] + t2[0] * dist, points[1][1] + t2[1] * dist],
          points[1]
        ]
      ];
    }

    let u = chordParameterize(points);
    let bez = generateBezier(points, u, t1, t2);
    let res = maxError(points, bez, u);
    const tolSq = tol * tol;

    if (res[0] < tolSq) return [bez];

    if (depth < 12 && res[0] < tolSq * 16) {
      for (let k = 0; k < 4; k++) {
        u = reparameterize(points, u, bez);
        bez = generateBezier(points, u, t1, t2);
        res = maxError(points, bez, u);
        if (res[0] < tolSq) return [bez];
      }
    }

    if (depth >= 16) return [bez];

    let split = res[1];
    if (split < 1) split = 1;
    if (split > n - 2) split = n - 2;

    const center = normalize([
      points[split - 1][0] - points[split + 1][0],
      points[split - 1][1] - points[split + 1][1]
    ]);

    const left = fitCubic(points.slice(0, split + 1), t1, center, tol, depth + 1);
    const right = fitCubic(points.slice(split), [-center[0], -center[1]], t2, tol, depth + 1);
    return left.concat(right);
  }

  function findCorners(points, angleDeg) {
    const n = points.length;
    if (n < 3) return [];

    const corners = [];
    for (let i = 0; i < n; i++) {
      const p = points[i];
      const pr = points[(i - 1 + n) % n];
      const nx = points[(i + 1) % n];

      const d1x = p[0] - pr[0];
      const d1y = p[1] - pr[1];
      const d2x = nx[0] - p[0];
      const d2y = nx[1] - p[1];

      const n1 = Math.hypot(d1x, d1y);
      const n2 = Math.hypot(d2x, d2y);
      if (n1 <= 1e-9 || n2 <= 1e-9) continue;

      let cos = (d1x * d2x + d1y * d2y) / (n1 * n2);
      if (cos < -1) cos = -1;
      else if (cos > 1) cos = 1;

      if ((Math.acos(cos) * 180) / Math.PI >= angleDeg) corners.push(i);
    }
    return corners;
  }

  function fitClosedContour(points, tol, cornerDeg, useCurves) {
    const n = points.length;
    if (n < 3) return [];

    if (!useCurves) {
      const segs = [];
      for (let i = 0; i < n; i++) {
        const a = points[i];
        const b = points[(i + 1) % n];
        segs.push([
          a,
          [a[0] + (b[0] - a[0]) / 3, a[1] + (b[1] - a[1]) / 3],
          [a[0] + (2 * (b[0] - a[0])) / 3, a[1] + (2 * (b[1] - a[1])) / 3],
          b
        ]);
      }
      return segs;
    }

    let corners = findCorners(points, cornerDeg);
    if (corners.length < 2) {
      corners = n >= 4 ? [0, Math.floor(n / 2)] : [0];
    }
    const cornerSet = new Set(corners);

    function tangentAt(i, outgoing) {
      const nxt = points[(i + 1) % n];
      const prv = points[(i - 1 + n) % n];
      if (outgoing) {
        if (cornerSet.has(i)) return normalize([nxt[0] - points[i][0], nxt[1] - points[i][1]]);
        return normalize([nxt[0] - prv[0], nxt[1] - prv[1]]);
      }
      if (cornerSet.has(i)) return normalize([prv[0] - points[i][0], prv[1] - points[i][1]]);
      return normalize([prv[0] - nxt[0], prv[1] - nxt[1]]);
    }

    const starts = corners.slice().sort(function (a, b) {
      return a - b;
    });

    let segments = [];
    for (let k = 0; k < starts.length; k++) {
      const start = starts[k];
      const end = starts[(k + 1) % starts.length];
      let count = (end - start + n) % n;
      if (count === 0) count = n;

      const chunk = [];
      for (let j = 0; j <= count; j++) chunk.push(points[(start + j) % n]);

      segments = segments.concat(fitCubic(chunk, tangentAt(start, true), tangentAt(end, false), tol));
    }

    return segments;
  }

  // ------------------------------------------------------------ SVG output

  function formatNumber(v, scale, precision) {
    const s = String(Number((v * scale).toFixed(precision)));
    return s === "-0" ? "0" : s;
  }

  function segmentsToPathData(segments, scale, precision) {
    if (segments.length === 0) return "";

    const f = function (v) {
      return formatNumber(v, scale, precision);
    };

    const parts = ["M " + f(segments[0][0][0]) + " " + f(segments[0][0][1])];
    for (let i = 0; i < segments.length; i++) {
      const b = segments[i];
      parts.push(
        "C " +
          f(b[1][0]) + " " + f(b[1][1]) + " " +
          f(b[2][0]) + " " + f(b[2][1]) + " " +
          f(b[3][0]) + " " + f(b[3][1])
      );
    }
    parts.push("Z");
    return parts.join(" ");
  }

  function buildSvg(width, height, components, opts) {
    const sw = Number((width * opts.scale).toFixed(4));
    const sh = Number((height * opts.scale).toFixed(4));

    const lines = [
      '<?xml version="1.0" encoding="UTF-8"?>',
      '<svg xmlns="http://www.w3.org/2000/svg" width="' + sw + '" height="' + sh +
        '" viewBox="0 0 ' + sw + " " + sh + '">'
    ];

    if (opts.background && opts.background !== "none") {
      lines.push('  <rect width="100%" height="100%" fill="' + opts.background + '"/>');
    }

    let paths = 0;
    for (let c = 0; c < components.length; c++) {
      const datas = [];
      for (let k = 0; k < components[c].length; k++) {
        const d = segmentsToPathData(components[c][k], opts.scale, opts.precision);
        if (d) datas.push(d);
      }
      if (datas.length === 0) continue;
      lines.push('  <path fill="' + opts.fill + '" fill-rule="evenodd" d="' + datas.join(" ") + '"/>');
      paths++;
    }

    lines.push("</svg>");
    return { svg: lines.join("\n") + "\n", paths: paths };
  }

  function buildSvgColor(width, height, layers, opts) {
    const sw = Number((width * opts.scale).toFixed(4));
    const sh = Number((height * opts.scale).toFixed(4));

    const lines = [
      '<?xml version="1.0" encoding="UTF-8"?>',
      '<svg xmlns="http://www.w3.org/2000/svg" width="' + sw + '" height="' + sh +
        '" viewBox="0 0 ' + sw + " " + sh + '">' 
    ];

    if (opts.background && opts.background !== "none") {
      lines.push('  <rect width="100%" height="100%" fill="' + opts.background + '"/>');
    }

    let paths = 0;
    for (let i = 0; i < layers.length; i++) {
      const layer = layers[i];
      const datas = [];
      for (let c = 0; c < layer.components.length; c++) {
        for (let k = 0; k < layer.components[c].length; k++) {
          const d = segmentsToPathData(layer.components[c][k], opts.scale, opts.precision);
          if (d) datas.push(d);
        }
      }
      if (datas.length === 0) continue;
      lines.push('  <path fill="' + layer.fill + '" fill-rule="evenodd" d="' + datas.join(" ") + '"/>');
      paths++;
    }

    lines.push("</svg>");
    return { svg: lines.join("\n") + "\n", paths: paths };
  }

  // ----------------------------------------------- logo color quantization

  function colorHex(r, g, b) {
    function h(v) {
      const s = v.toString(16);
      return s.length === 1 ? "0" + s : s;
    }
    return "#" + h(r) + h(g) + h(b);
  }

  function quantizeLogoColors(rgba, width, height, maxColors) {
    const n = width * height;
    const alphaMin = 12;

    const sample = [];
    const stride = Math.max(1, Math.floor(Math.sqrt(n / 12000)));
    for (let y = 0; y < height; y += stride) {
      for (let x = 0; x < width; x += stride) {
        const p = (y * width + x) * 4;
        if (rgba[p + 3] < alphaMin) continue;
        sample.push([rgba[p], rgba[p + 1], rgba[p + 2]]);
      }
    }
    if (sample.length === 0) {
      throw new Error("Image is fully transparent.");
    }

    let k = Math.max(2, Math.min(12, maxColors | 0));
    if (sample.length < k) k = sample.length;

    // Deterministic farthest-point seeding preserves distinct logo colors much
    // better than sequential picks from scan order.
    const centers = [];
    const first = sample[Math.floor(sample.length / 2)];
    centers.push([first[0], first[1], first[2]]);
    while (centers.length < k) {
      let bestIdx = 0;
      let bestDist = -1;
      for (let i = 0; i < sample.length; i++) {
        const r = sample[i][0];
        const g = sample[i][1];
        const b = sample[i][2];
        let nearest = Infinity;
        for (let c = 0; c < centers.length; c++) {
          const dr = r - centers[c][0];
          const dg = g - centers[c][1];
          const db = b - centers[c][2];
          const d = dr * dr + dg * dg + db * db;
          if (d < nearest) nearest = d;
        }
        if (nearest > bestDist) {
          bestDist = nearest;
          bestIdx = i;
        }
      }
      const s = sample[bestIdx];
      centers.push([s[0], s[1], s[2]]);
    }

    const assign = new Uint8Array(sample.length);
    for (let it = 0; it < 8; it++) {
      const sumR = new Float64Array(k);
      const sumG = new Float64Array(k);
      const sumB = new Float64Array(k);
      const cnt = new Float64Array(k);

      for (let i = 0; i < sample.length; i++) {
        const r = sample[i][0];
        const g = sample[i][1];
        const b = sample[i][2];
        let best = 0;
        let bestD = Infinity;
        for (let c = 0; c < k; c++) {
          const dr = r - centers[c][0];
          const dg = g - centers[c][1];
          const db = b - centers[c][2];
          const d = dr * dr + dg * dg + db * db;
          if (d < bestD) {
            bestD = d;
            best = c;
          }
        }
        assign[i] = best;
        sumR[best] += r;
        sumG[best] += g;
        sumB[best] += b;
        cnt[best] += 1;
      }

      for (let c = 0; c < k; c++) {
        if (cnt[c] > 0) {
          centers[c][0] = sumR[c] / cnt[c];
          centers[c][1] = sumG[c] / cnt[c];
          centers[c][2] = sumB[c] / cnt[c];
        }
      }
    }

    const labels = new Int16Array(n);
    const counts = new Int32Array(k);
    for (let i = 0; i < n; i++) {
      const p = i * 4;
      if (rgba[p + 3] < alphaMin) {
        labels[i] = -1;
        continue;
      }

      const r = rgba[p];
      const g = rgba[p + 1];
      const b = rgba[p + 2];
      let best = 0;
      let bestD = Infinity;
      for (let c = 0; c < k; c++) {
        const dr = r - centers[c][0];
        const dg = g - centers[c][1];
        const db = b - centers[c][2];
        const d = dr * dr + dg * dg + db * db;
        if (d < bestD) {
          bestD = d;
          best = c;
        }
      }
      labels[i] = best;
      counts[best]++;
    }

    return { labels: labels, centers: centers, counts: counts, k: k };
  }

  function pickBackgroundLabel(labels, counts, width, height) {
    const border = new Int32Array(counts.length);

    for (let x = 0; x < width; x++) {
      const t = labels[x];
      const b = labels[(height - 1) * width + x];
      if (t >= 0) border[t]++;
      if (b >= 0) border[b]++;
    }
    for (let y = 0; y < height; y++) {
      const l = labels[y * width];
      const r = labels[y * width + width - 1];
      if (l >= 0) border[l]++;
      if (r >= 0) border[r]++;
    }

    let best = -1;
    let bestCount = -1;
    for (let i = 0; i < border.length; i++) {
      if (border[i] > bestCount) {
        bestCount = border[i];
        best = i;
      }
    }
    if (best >= 0 && bestCount > 0) return best;

    for (let i = 0; i < counts.length; i++) {
      if (counts[i] > bestCount) {
        bestCount = counts[i];
        best = i;
      }
    }
    return best;
  }

  function traceColor(rgba, width, height, options, onProgress) {
    if (rgba instanceof ArrayBuffer) rgba = new Uint8ClampedArray(rgba);
    if (!(rgba instanceof Uint8ClampedArray)) {
      throw new Error("Color mode expects RGBA pixel data.");
    }

    const opts = {};
    for (var k in DEFAULTS) opts[k] = DEFAULTS[k];
    for (var k2 in options || {}) if (options[k2] !== undefined) opts[k2] = options[k2];

    const report = onProgress || function () {};
    const colorCount = Math.max(2, Math.min(12, opts.colorCount | 0 || 3));
    const colorMinArea = Math.max(1, opts.colorMinArea | 0 || 24);
    const bgColorDistance = Math.max(0, Math.min(300, Number(opts.bgColorDistance) || 0));
    const bgColorDistanceSq = bgColorDistance * bgColorDistance;
    const colorDespeckle = Math.max(opts.despeckle | 0 || 1, colorMinArea);
    const colorFillHoles = Math.max(opts.fillHoles | 0 || 1, Math.floor(colorMinArea / 2));

    report("Quantizing colors", 0.05);
    const q = quantizeLogoColors(rgba, width, height, colorCount);
    const bg = pickBackgroundLabel(q.labels, q.counts, width, height);
    const bgCenter = q.centers[bg];

    const n = width * height;
    const unionMask = new Uint8Array(n);
    const layers = [];
    let totalSegments = 0;
    let totalContours = 0;
    let totalComponents = 0;

    const binaryGray = new Float32Array(n);

    report("Tracing color layers", 0.2);
    const workLabels = [];
    for (let c = 0; c < q.k; c++) {
      if (c === bg) continue;
      if (q.counts[c] < colorMinArea) continue;

       // Remove soft background-adjacent tones (typical JPEG/WebP shadows)
       // when the user raises the background-distance slider.
      if (bgColorDistanceSq > 0) {
        const dr = q.centers[c][0] - bgCenter[0];
        const dg = q.centers[c][1] - bgCenter[1];
        const db = q.centers[c][2] - bgCenter[2];
        if (dr * dr + dg * dg + db * db < bgColorDistanceSq) continue;
      }

      workLabels.push(c);
    }
    if (workLabels.length === 0) {
      throw new Error("No color layers survived filtering. Increase color count or lower min color area.");
    }

    for (let wi = 0; wi < workLabels.length; wi++) {
      const label = workLabels[wi];
      const phase = wi / workLabels.length;
      report("Layer " + (wi + 1) + "/" + workLabels.length, 0.2 + phase * 0.55);

      const raw = new Uint8Array(n);
      for (let i = 0; i < n; i++) {
        if (q.labels[i] === label) raw[i] = 1;
      }

      const mask = cleanMask(raw, width, height, colorDespeckle, colorFillHoles);
      let area = 0;
      for (let i = 0; i < n; i++) {
        if (mask[i]) {
          unionMask[i] = 1;
          area++;
          binaryGray[i] = 0;
        } else {
          binaryGray[i] = 1;
        }
      }
      if (area < colorMinArea) continue;

      const cc = labelComponents(mask, width, height, 8);
      totalComponents += cc.count;

      const contours =
        opts.traceMode === "subpixel"
          ? traceContoursSubpixel(binaryGray, width, height, 0.5, true, cc.labels)
          : traceContoursPixel(mask, cc.labels, width, height);
      totalContours += contours.length;

      const grouped = new Map();
      for (let i = 0; i < contours.length; i++) {
        let pts = dropCollinear(contours[i].points);
        pts = rdpClosed(pts, opts.simplify);
        if (pts.length < 3) continue;

        const segs = fitClosedContour(pts, opts.curveError, opts.cornerThreshold, opts.curves);
        if (segs.length === 0) continue;

        const comp = contours[i].label;
        if (!grouped.has(comp)) grouped.set(comp, []);
        grouped.get(comp).push(segs);
        totalSegments += segs.length;
      }

      const keys = Array.from(grouped.keys()).sort(function (a, b) { return a - b; });
      const components = keys.map(function (key) { return grouped.get(key); });
      if (components.length === 0) continue;

      layers.push({
        fill: colorHex(
          Math.max(0, Math.min(255, Math.round(q.centers[label][0]))),
          Math.max(0, Math.min(255, Math.round(q.centers[label][1]))),
          Math.max(0, Math.min(255, Math.round(q.centers[label][2])))
        ),
        components: components,
        area: area
      });
    }

    if (layers.length === 0) {
      throw new Error("No vectorizable color layers found. Try raising color count or lowering filters.");
    }

    // Paint larger areas first so smaller logo details sit on top.
    layers.sort(function (a, b) { return b.area - a.area; });

    report("Writing SVG", 0.82);
    const built = buildSvgColor(width, height, layers, opts);

    report("Verifying", 0.94);
    const rendered = new Uint8Array(n);
    for (let i = 0; i < layers.length; i++) {
      const rr = rasterize(layers[i].components, width, height);
      for (let p = 0; p < n; p++) if (rr[p]) rendered[p] = 1;
    }
    const stats = accuracyReport(unionMask, rendered);

    report("Done", 1);

    return {
      svg: built.svg,
      paths: built.paths,
      segments: totalSegments,
      componentCount: totalComponents,
      contourCount: totalContours,
      threshold: NaN,
      foregroundDark: null,
      mask: unionMask,
      rendered: rendered,
      stats: stats,
      layerCount: layers.length,
      quantizedColors: q.k
    };
  }

  // ----------------------------------------------------- verification pass

  function flattenSegments(segments, samples) {
    samples = samples || 12;
    const pts = [];
    for (let i = 0; i < segments.length; i++) {
      const bez = segments[i];
      pts.push(bez[0]);
      for (let s = 1; s <= samples; s++) pts.push(bezierEval(bez, s / samples));
    }
    return pts;
  }

  function rasterize(components, w, h) {
    const canvas = new Uint8Array(w * h);

    const ex0 = [];
    const ey0 = [];
    const edxdy = [];
    const eylo = [];
    const eyhi = [];

    for (let c = 0; c < components.length; c++) {
      for (let k = 0; k < components[c].length; k++) {
        const poly = flattenSegments(components[c][k]);
        if (poly.length < 3) continue;

        for (let i = 0; i < poly.length; i++) {
          const a = poly[i];
          const b = poly[(i + 1) % poly.length];
          const dy = b[1] - a[1];
          if (Math.abs(dy) <= 1e-12) continue;

          ex0.push(a[0]);
          ey0.push(a[1]);
          edxdy.push((b[0] - a[0]) / dy);
          eylo.push(Math.min(a[1], b[1]));
          eyhi.push(Math.max(a[1], b[1]));
        }
      }
    }

    const m = ex0.length;
    if (m === 0) return canvas;

    const order = new Int32Array(m);
    for (let i = 0; i < m; i++) order[i] = i;
    Array.prototype.sort.call(order, function (a, b) {
      return eylo[a] - eylo[b];
    });

    let ptr = 0;
    let active = [];
    const xs = [];

    for (let y = 0; y < h; y++) {
      const sy = y + 0.5;

      while (ptr < m && eylo[order[ptr]] <= sy) {
        active.push(order[ptr]);
        ptr++;
      }
      if (active.length === 0) continue;

      let write = 0;
      for (let i = 0; i < active.length; i++) {
        if (eyhi[active[i]] > sy) active[write++] = active[i];
      }
      active.length = write;

      xs.length = 0;
      for (let i = 0; i < active.length; i++) {
        const e = active[i];
        if (eylo[e] <= sy && eyhi[e] > sy) xs.push(ex0[e] + (sy - ey0[e]) * edxdy[e]);
      }
      if (xs.length < 2) continue;

      xs.sort(function (a, b) {
        return a - b;
      });

      const rowOff = y * w;
      for (let i = 0; i + 1 < xs.length; i += 2) {
        let start = Math.ceil(xs[i] - 0.5);
        let end = Math.ceil(xs[i + 1] - 0.5);
        if (start < 0) start = 0;
        if (end > w) end = w;
        for (let x = start; x < end; x++) canvas[rowOff + x] = 1;
      }
    }

    return canvas;
  }

  function accuracyReport(target, rendered) {
    let tp = 0;
    let fp = 0;
    let fn = 0;
    let same = 0;

    for (let i = 0; i < target.length; i++) {
      const t = target[i] ? 1 : 0;
      const r = rendered[i] ? 1 : 0;
      if (t && r) tp++;
      else if (r) fp++;
      else if (t) fn++;
      if (t === r) same++;
    }

    const eps = 1e-9;
    const precision = tp / (tp + fp + eps);
    const recall = tp / (tp + fn + eps);

    return {
      iou: tp / (tp + fp + fn + eps),
      f1: (2 * precision * recall) / (precision + recall + eps),
      precision: precision,
      recall: recall,
      pixelAccuracy: same / target.length
    };
  }

  // ------------------------------------------------------------- pipeline

  var DEFAULTS = {
    threshold: "auto",
    foreground: "auto",
    colorMode: "mono",
    colorCount: 3,
    colorMinArea: 24,
    bgColorDistance: 22,
    traceMode: "subpixel",
    despeckle: 8,
    fillHoles: 8,
    simplify: 0.35,
    curveError: 0.35,
    cornerThreshold: 55,
    curves: false,
    scale: 1,
    precision: 2,
    fill: "#000000",
    background: "#ffffff"
  };

  function trace(gray, width, height, options, onProgress) {
    const opts = {};
    for (var k in DEFAULTS) opts[k] = DEFAULTS[k];
    for (var k2 in options || {}) if (options[k2] !== undefined) opts[k2] = options[k2];

    const report = onProgress || function () {};

    report("Binarizing", 0.05);
    // Rounded to float32 so `gray[i] <= thr` matches NumPy, which demotes the
    // scalar to the float32 array's dtype before comparing.
    const thr = Math.fround(
      opts.threshold === "auto" ? otsuThreshold(gray) : Number(opts.threshold)
    );

    const n = width * height;
    const dark = new Uint8Array(n);
    let darkCount = 0;
    for (let i = 0; i < n; i++) {
      if (gray[i] <= thr) {
        dark[i] = 1;
        darkCount++;
      }
    }

    let foregroundDark;
    if (opts.foreground === "dark") foregroundDark = true;
    else if (opts.foreground === "light") foregroundDark = false;
    else foregroundDark = darkCount / n <= 0.5;

    let mask;
    if (foregroundDark) {
      mask = dark;
    } else {
      mask = new Uint8Array(n);
      for (let i = 0; i < n; i++) mask[i] = dark[i] ? 0 : 1;
    }

    report("Cleaning up", 0.15);
    mask = cleanMask(mask, width, height, opts.despeckle, opts.fillHoles);

    let any = false;
    for (let i = 0; i < n; i++) {
      if (mask[i]) {
        any = true;
        break;
      }
    }
    if (!any) throw new Error("Nothing to trace: the mask is empty. Try a different threshold or foreground.");

    report("Finding components", 0.25);
    const cc = labelComponents(mask, width, height, 8);

    report("Tracing boundaries", 0.4);
    const contours =
      opts.traceMode === "subpixel"
        ? traceContoursSubpixel(gray, width, height, thr, foregroundDark, cc.labels)
        : traceContoursPixel(mask, cc.labels, width, height);

    report("Fitting curves", 0.6);
    const grouped = new Map();
    let totalSegments = 0;

    for (let i = 0; i < contours.length; i++) {
      let pts = dropCollinear(contours[i].points);
      pts = rdpClosed(pts, opts.simplify);
      if (pts.length < 3) continue;

      const segs = fitClosedContour(pts, opts.curveError, opts.cornerThreshold, opts.curves);
      if (segs.length === 0) continue;

      const label = contours[i].label;
      if (!grouped.has(label)) grouped.set(label, []);
      grouped.get(label).push(segs);
      totalSegments += segs.length;
    }

    const keys = Array.from(grouped.keys()).sort(function (a, b) {
      return a - b;
    });
    const components = keys.map(function (key) {
      return grouped.get(key);
    });

    report("Writing SVG", 0.85);
    const built = buildSvg(width, height, components, opts);

    report("Verifying", 0.95);
    const rendered = rasterize(components, width, height);
    const stats = accuracyReport(mask, rendered);

    report("Done", 1);

    return {
      svg: built.svg,
      paths: built.paths,
      segments: totalSegments,
      componentCount: cc.count,
      contourCount: contours.length,
      threshold: thr,
      foregroundDark: foregroundDark,
      mask: mask,
      rendered: rendered,
      stats: stats
    };
  }

  root.TracerCore = {
    trace: trace,
    traceColor: traceColor,
    otsuThreshold: otsuThreshold,
    DEFAULTS: DEFAULTS
  };
})(typeof self !== "undefined" ? self : this);
