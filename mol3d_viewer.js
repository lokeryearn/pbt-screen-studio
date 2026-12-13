/* PBT-Screen Studio — Zero-CDN Interactive 3D Molecular Viewport & 2D Pollutant Sketcher
 *
 * Features:
 *  - Smooth z-buffered Canvas 3D ball-and-stick renderer (Phong lighting, CPK colors,
 *    glowing emerald/teal Fluorine highlight, optional SHAP heat halos, 3D XYZ gizmo)
 *  - Mouse drag 360° rotation, wheel zoom, gentle auto-rotate toggle, atom hover tooltip
 *  - Pure-JS offline 3D conformer generator fallback (works even on file:// without RDKit!)
 *  - Lightweight 2D Pollutant Fragment Sketcher modal (benzene, biphenyl, perfluoro, halogens)
 */
(function (root, factory) {
  if (typeof module === "object" && module.exports) {
    module.exports = factory();
  } else {
    root.PBTMol3D = factory();
  }
})(typeof globalThis !== "undefined" ? globalThis : this, function () {
  "use strict";

  const CPK = {
    C: { base: "#384752", hi: "#788d9c", r: 0.72 },
    H: { base: "#cbd5e1", hi: "#f8fafc", r: 0.42 },
    F: { base: "#14b8a6", hi: "#99f6e4", r: 0.64, glow: "rgba(20, 184, 166, 0.55)" },
    Cl: { base: "#22c55e", hi: "#bbf7d0", r: 0.80, glow: "rgba(34, 197, 94, 0.35)" },
    Br: { base: "#b45309", hi: "#fde68a", r: 0.88, glow: "rgba(180, 83, 9, 0.35)" },
    I: { base: "#9333ea", hi: "#e9d5ff", r: 0.95 },
    O: { base: "#ef4444", hi: "#fecaca", r: 0.66 },
    N: { base: "#3b82f6", hi: "#bfdbfe", r: 0.68 },
    S: { base: "#eab308", hi: "#fef08a", r: 0.82 },
    P: { base: "#f97316", hi: "#fed7aa", r: 0.80 },
    Si: { base: "#64748b", hi: "#cbd5e1", r: 0.85 },
  };

  function generateOffline3D(smiles, atomShap = null) {
    if (!window.PBTBrowserEngine) throw new Error("Browser SMILES engine unavailable");
    const graph = window.PBTBrowserEngine.parseSmilesSingle(smiles);
    const { atoms, bonds } = graph;
    const N = atoms.length;
    if (!N) throw new Error("Empty molecule");

    // Extract 2D layout coordinates via same ring/chain solver, then lift cleanly into 3D!
    const svgText = window.PBTBrowserEngine.renderSmiles2DSvg(graph);
    // Compute deterministic 3D coordinates directly via spring-embedded rings + dihedral twist + sp3 z-puckering
    const L = 1.48;
    const x = new Float64Array(N);
    const y = new Float64Array(N);
    const z = new Float64Array(N);
    const placed = new Uint8Array(N);

    // Find small rings via BFS (fallback to larger macrocycles up to 24 if no small rings exist, e.g., HBCD)
    function findRings3D(maxLen) {
      const res = [];
      const seenR = new Set();
      for (const b of bonds) {
        if (!b.inRing) continue;
        const parent = new Int32Array(N).fill(-1);
        const dist = new Int32Array(N).fill(-1);
        const q = [b.u];
        dist[b.u] = 0;
        let ok = false;
        while (q.length && !ok) {
          const cur = q.shift();
          if (dist[cur] >= maxLen - 1) break;
          for (const nb of atoms[cur].neighbors) {
            if ((cur === b.u && nb.to === b.v) || (cur === b.v && nb.to === b.u)) continue;
            if (dist[nb.to] === -1) {
              dist[nb.to] = dist[cur] + 1;
              parent[nb.to] = cur;
              if (nb.to === b.v) { ok = true; break; }
              q.push(nb.to);
            }
          }
        }
        if (ok) {
          const cyc = [];
          let cur = b.v;
          while (cur !== -1) { cyc.push(cur); cur = parent[cur]; }
          if (cyc.length >= 3 && cyc.length <= maxLen) {
            const key = cyc.slice().sort((a, b) => a - b).join(",");
            if (!seenR.has(key)) { seenR.add(key); res.push(cyc); }
          }
        }
      }
      res.sort((a, b) => a.length - b.length);
      return res;
    }
    let rings = findRings3D(8);
    if (!rings.length) rings = findRings3D(24);
    const inSmallRing = new Uint8Array(N);
    for (const r of rings) for (const u of r) inSmallRing[u] = 1;

    function placeRing3D(cyc, ringIdx, anchorA = -1, anchorB = -1) {
      const k = cyc.length;
      const rad = L / (2 * Math.sin(Math.PI / k));
      // Alternate biphenyl dihedral tilt (~38 deg) for realistic non-planar 3D geometry
      const tilt = (ringIdx % 2 === 1) ? 0.65 : 0.0;
      if (anchorA < 0) {
        for (let i = 0; i < k; i++) {
          const ang = (2 * Math.PI * i) / k;
          x[cyc[i]] = rad * Math.cos(ang);
          y[cyc[i]] = rad * Math.sin(ang);
          z[cyc[i]] = atoms[cyc[i]].aromatic ? 0 : (i % 2 === 0 ? 0.24 : -0.24);
          placed[cyc[i]] = 1;
        }
        return;
      }
      if (anchorB >= 0) {
        const ia = cyc.indexOf(anchorA), ib = cyc.indexOf(anchorB);
        const dir = ((ib - ia + k) % k === 1) ? 1 : -1;
        const mx = (x[anchorA] + x[anchorB]) / 2, my = (y[anchorA] + y[anchorB]) / 2;
        const dx = x[anchorB] - x[anchorA], dy = y[anchorB] - y[anchorA];
        const dlen = Math.hypot(dx, dy) || L;
        const ap = rad * Math.cos(Math.PI / k);
        let nx = -dy / dlen, ny = dx / dlen;
        let sp = 0, sn = 0;
        for (let u = 0; u < N; u++) {
          if (!placed[u] || u === anchorA || u === anchorB) continue;
          if (Math.hypot(mx + nx * ap - x[u], my + ny * ap - y[u]) < Math.hypot(mx - nx * ap - x[u], my - ny * ap - y[u])) sp++; else sn++;
        }
        if (sp > sn) { nx = -nx; ny = -ny; }
        const cx = mx + nx * ap, cy = my + ny * ap;
        const angA = Math.atan2(y[anchorA] - cy, x[anchorA] - cx);
        let step = Math.atan2(y[anchorB] - cy, x[anchorB] - cx) - angA;
        while (step > Math.PI) step -= 2 * Math.PI;
        while (step < -Math.PI) step += 2 * Math.PI;
        const sgn = step >= 0 ? 1 : -1;
        for (let t = 0; t < k; t++) {
          const u = cyc[(ia + dir * t + k) % k];
          if (!placed[u]) {
            const ang = angA + sgn * t * (2 * Math.PI / k);
            x[u] = cx + rad * Math.cos(ang);
            y[u] = cy + rad * Math.sin(ang);
            z[u] = atoms[u].aromatic ? (z[anchorA] + z[anchorB]) / 2 : (t % 2 === 0 ? 0.28 : -0.28);
            placed[u] = 1;
          }
        }
      } else {
        const ia = cyc.indexOf(anchorA);
        let bx = 0, by = 0, bc = 0;
        for (const nb of atoms[anchorA].neighbors) if (placed[nb.to]) { bx += x[nb.to]; by += y[nb.to]; bc++; }
        const outAng = bc ? Math.atan2(y[anchorA] - by / bc, x[anchorA] - bx / bc) : 0;
        const cx = x[anchorA] + rad * Math.cos(outAng), cy = y[anchorA] + rad * Math.sin(outAng);
        const startAng = outAng + Math.PI;
        for (let t = 0; t < k; t++) {
          const u = cyc[(ia + t) % k];
          if (!placed[u]) {
            const ang = startAng + t * (2 * Math.PI / k);
            const lx = rad * Math.cos(ang - outAng), ly = rad * Math.sin(ang - outAng);
            const ry = ly * Math.cos(tilt), rz = ly * Math.sin(tilt);
            x[u] = cx + lx * Math.cos(outAng) - ry * Math.sin(outAng);
            y[u] = cy + lx * Math.sin(outAng) + ry * Math.cos(outAng);
            z[u] = z[anchorA] + rz + (atoms[u].aromatic ? 0 : (t % 2 === 0 ? 0.22 : -0.22));
            placed[u] = 1;
          }
        }
      }
    }

    if (rings.length) placeRing3D(rings[0], 0);
    else { x[0] = 0; y[0] = 0; z[0] = 0; placed[0] = 1; }

    let progress = true, guard = 0, rCount = 1;
    while (progress && guard++ < N + rings.length + 12) {
      progress = false;
      for (const r of rings) {
        const pl = r.filter((u) => placed[u]);
        if (pl.length >= 2 && pl.length < r.length) {
          let a = -1, b = -1;
          for (let i = 0; i < r.length; i++) {
            const u = r[i], v = r[(i + 1) % r.length];
            if (placed[u] && placed[v]) { a = u; b = v; break; }
          }
          placeRing3D(r, rCount++, a >= 0 ? a : pl[0], b);
          progress = true;
        }
      }
      if (progress) continue;
      for (const r of rings) {
        const pl = r.filter((u) => placed[u]);
        if (pl.length === 1 && r.length > 1) { placeRing3D(r, rCount++, pl[0], -1); progress = true; }
      }
      if (progress) continue;
      // Place macrocycle bridges spanning two placed small-ring anchors along a gentle 3D outward arch
      let didMacro = false;
      const isMacroUnpl = (u) => !placed[u] && atoms[u].inRing && !inSmallRing[u];
      for (let start = 0; start < N; start++) {
        if (!isMacroUnpl(start)) continue;
        const plNbs = atoms[start].neighbors.map((nb) => nb.to).filter((v) => placed[v]);
        if (!plNbs.length) continue;
        const anchorA = plNbs[0];
        const path = [start];
        const vis = new Set([start]);
        let cur = start, anchorB = -1;
        while (path.length < N) {
          const nxt = atoms[cur].neighbors.map((nb) => nb.to).filter((v) => isMacroUnpl(v) && !vis.has(v));
          if (nxt.length) { cur = nxt[0]; vis.add(cur); path.push(cur); continue; }
          const endPl = atoms[cur].neighbors.map((nb) => nb.to).filter((v) => placed[v] && v !== anchorA);
          if (endPl.length) anchorB = endPl[0];
          break;
        }
        if (anchorB < 0 || path.length < 2) continue;
        const m = path.length;
        const xA = x[anchorA], yA = y[anchorA], zA = z[anchorA];
        const xB = x[anchorB], yB = y[anchorB], zB = z[anchorB];
        const dx = xB - xA, dy = yB - yA, dAB = Math.hypot(dx, dy) || L;
        const mx = (xA + xB) / 2, my = (yA + yB) / 2;
        let nx = -dy / dAB, ny = dx / dAB;
        let cxC = 0, cyC = 0, cN = 0;
        for (let u = 0; u < N; u++) if (placed[u]) { cxC += x[u]; cyC += y[u]; cN++; }
        if (cN > 0 && (mx - cxC / cN) * nx + (my - cyC / cN) * ny < 0) { nx = -nx; ny = -ny; }
        const ratio = Math.max(1.06, ((m + 1) * L * 0.94) / Math.max(dAB, 0.4));
        let lo = 0.4, hi = 1.72 * Math.PI;
        for (let it = 0; it < 18; it++) {
          const mid = (lo + hi) / 2;
          if ((mid / 2) / Math.max(1e-6, Math.sin(mid / 2)) < ratio) lo = mid; else hi = mid;
        }
        const phi = (lo + hi) / 2;
        const R = dAB / (2 * Math.max(1e-6, Math.sin(phi / 2)));
        const dC = -R * Math.cos(phi / 2);
        const cx = mx + nx * dC, cy = my + ny * dC;
        const angA = Math.atan2(yA - cy, xA - cx), angB = Math.atan2(yB - cy, xB - cx);
        let dCCW = angB - angA; while (dCCW <= 0) dCCW += 2 * Math.PI;
        const dCW = dCCW - 2 * Math.PI;
        const dotCCW = ((cx + R * Math.cos(angA + dCCW / 2)) - mx) * nx + ((cy + R * Math.sin(angA + dCCW / 2)) - my) * ny;
        const dotCW = ((cx + R * Math.cos(angA + dCW / 2)) - mx) * nx + ((cy + R * Math.sin(angA + dCW / 2)) - my) * ny;
        const sweep = dotCCW >= dotCW ? dCCW : dCW;
        for (let k = 0; k < m; k++) {
          const frac = (k + 1) / (m + 1);
          const ang = angA + sweep * frac;
          const u = path[k];
          x[u] = cx + R * Math.cos(ang);
          y[u] = cy + R * Math.sin(ang);
          z[u] = zA + (zB - zA) * frac + Math.sin(frac * Math.PI) * 1.15 + (k % 2 === 0 ? 0.22 : -0.22);
          placed[u] = 1;
        }
        didMacro = true;
      }
      if (didMacro) { progress = true; continue; }
      for (let u = 0; u < N; u++) {
        if (!placed[u]) continue;
        const unpl = atoms[u].neighbors.map((nb) => nb.to).filter((v) => !placed[v]);
        if (!unpl.length) continue;
        const plNbs = atoms[u].neighbors.map((nb) => nb.to).filter((v) => placed[v]);
        let baseAng = 0;
        if (plNbs.length === 1) {
          const prevAng = Math.atan2(y[u] - y[plNbs[0]], x[u] - x[plNbs[0]]);
          baseAng = prevAng + (u % 2 === 0 ? 0.52 : -0.52);
        } else if (plNbs.length >= 2) {
          let sx = 0, sy = 0;
          for (const v of plNbs) { const dl = Math.hypot(x[v] - x[u], y[v] - y[u]) || 1; sx += (x[v] - x[u]) / dl; sy += (y[v] - y[u]) / dl; }
          baseAng = Math.atan2(-sy, -sx);
        }
        const isSp3 = !atoms[u].aromatic && !atoms[u].neighbors.some((nb) => nb.order >= 2);
        const heavy = unpl.filter((v) => atoms[v].neighbors.length > 1);
        const leaves = unpl.filter((v) => atoms[v].neighbors.length <= 1);
        const ordered = [];
        if (unpl.length === 3 && heavy.length === 1 && leaves.length === 2) {
          ordered.push({ v: leaves[0], off: -Math.PI * 0.52, zs: 0.78 });
          ordered.push({ v: heavy[0], off: 0, zs: (u % 2 === 0 ? 0.36 : -0.36) });
          ordered.push({ v: leaves[1], off: Math.PI * 0.52, zs: -0.78 });
        } else {
          unpl.forEach((v, idx) => {
            const off = unpl.length === 1 ? 0 : (idx - (unpl.length - 1) / 2) * 0.95;
            const zs = isSp3 ? ((idx % 2 === 0 ? 1 : -1) * (unpl.length >= 2 ? 0.78 : 0.45)) : 0.0;
            ordered.push({ v, off, zs });
          });
        }
        let hitNewRing = false;
        ordered.forEach(({ v, off, zs }) => {
          const xyLen = Math.sqrt(Math.max(0.4, L * L - zs * zs));
          x[v] = x[u] + xyLen * Math.cos(baseAng + off);
          y[v] = y[u] + xyLen * Math.sin(baseAng + off);
          z[v] = z[u] + zs;
          placed[v] = 1;
          if (inSmallRing[v]) hitNewRing = true;
        });
        progress = true;
        if (hitNewRing) break;
      }
    }

    // 3D spring relaxation for clean tetrahedral/chain spacing
    for (let it = 0; it < 30; it++) {
      const fx = new Float64Array(N), fy = new Float64Array(N), fz = new Float64Array(N);
      for (let i = 0; i < N; i++) {
        for (let j = i + 1; j < N; j++) {
          const dx = x[j] - x[i], dy = y[j] - y[i], dz = z[j] - z[i];
          const d = Math.hypot(dx, dy, dz) || 0.05;
          if (d < 1.35) {
            const rep = (1.35 - d) * 0.20 / d;
            fx[i] -= dx * rep; fy[i] -= dy * rep; fz[i] -= dz * rep;
            fx[j] += dx * rep; fy[j] += dy * rep; fz[j] += dz * rep;
          }
        }
      }
      for (const b of bonds) {
        const dx = x[b.v] - x[b.u], dy = y[b.v] - y[b.u], dz = z[b.v] - z[b.u];
        const d = Math.hypot(dx, dy, dz) || 0.05;
        const pull = (d - L) * 0.25 / d;
        fx[b.u] += dx * pull; fy[b.u] += dy * pull; fz[b.u] += dz * pull;
        fx[b.v] -= dx * pull; fy[b.v] -= dy * pull; fz[b.v] -= dz * pull;
      }
      for (let i = 0; i < N; i++) {
        if (!inSmallRing[i]) { x[i] += fx[i]; y[i] += fy[i]; z[i] += fz[i]; }
      }
    }

    let mx = 0, my = 0, mz = 0;
    for (let i = 0; i < N; i++) { mx += x[i]; my += y[i]; mz += z[i]; }
    mx /= N; my /= N; mz /= N;

    return {
      canonical_smiles: smiles.trim(),
      formula: window.PBTBrowserEngine.extractFeatures(smiles).formula,
      method: "Browser 3D Approx",
      n_heavy: N,
      atoms: atoms.map((a, i) => ({
        el: a.elem,
        x: +(x[i] - mx).toFixed(4),
        y: +(y[i] - my).toFixed(4),
        z: +(z[i] - mz).toFixed(4),
        arom: !!a.aromatic,
        ring: !!a.inRing,
        hal: a.elem === "F" || a.elem === "Cl" || a.elem === "Br" || a.elem === "I",
        shap: atomShap && i < atomShap.length ? atomShap[i] : 0,
      })),
      bonds: bonds.map((b) => ({ u: b.u, v: b.v, order: b.order })),
    };
  }

  function mountViewer(canvas, conf, options = {}) {
    if (!canvas || !conf || !conf.atoms || !conf.atoms.length) return null;
    const ctx = canvas.getContext("2d");
    const dpr = window.devicePixelRatio || 1;
    let rotY = options.rotY ?? 0.45;
    let rotX = options.rotX ?? 0.25;
    let zoom = 1.0;
    let autoSpin = options.autoSpin !== false;
    let showLabels = options.showLabels !== false;
    let showShapHalo = options.showShapHalo !== false;
    let curLang = options.lang || "zh";
    let dragging = false, lastX = 0, lastY = 0;
    let rafId = null, destroyed = false;
    let hoveredIdx = -1;
    let lastProjected = [];

    const maxRad = Math.max(2.2, ...conf.atoms.map((a) => Math.hypot(a.x, a.y, a.z) + 1.0));

    function project(x, y, z, w, h) {
      const cy = Math.cos(rotY), sy = Math.sin(rotY);
      const cx = Math.cos(rotX), sx = Math.sin(rotX);
      const x1 = x * cy + z * sy;
      const z1 = -x * sy + z * cy;
      const y2 = y * cx - z1 * sx;
      const z2 = y * sx + z1 * cx;
      const fov = 14.0;
      const persp = fov / (fov - z2 * 0.45);
      const scale = (Math.min(w, h) * 0.35 / maxRad) * zoom * persp;
      return { sx: w / 2 + x1 * scale, sy: h / 2 - y2 * scale - 6, z: z2, scale, persp };
    }

    function drawAxisGizmo(w, h) {
      const gx = w - 42, gy = 40, glen = 22;
      const axes = [
        { v: [1, 0, 0], lbl: "X", col: "#ef4444" },
        { v: [0, 1, 0], lbl: "Y", col: "#10b981" },
        { v: [0, 0, 1], lbl: "Z", col: "#38bdf8" },
      ];
      const cy = Math.cos(rotY), sy = Math.sin(rotY), cx = Math.cos(rotX), sx = Math.sin(rotX);
      const mapped = axes.map((a) => {
        const [vx, vy, vz] = a.v;
        const x1 = vx * cy + vz * sy, z1 = -vx * sy + vz * cy;
        const y2 = vy * cx - z1 * sx, z2 = vy * sx + z1 * cx;
        return { ...a, px: gx + x1 * glen, py: gy - y2 * glen, z: z2 };
      }).sort((a, b) => a.z - b.z);
      mapped.forEach((a) => {
        ctx.beginPath();
        ctx.moveTo(gx, gy);
        ctx.lineTo(a.px, a.py);
        ctx.strokeStyle = a.col;
        ctx.lineWidth = 1.6;
        ctx.stroke();
        ctx.fillStyle = a.col;
        ctx.font = "700 10px ui-monospace, monospace";
        ctx.textAlign = "center";
        ctx.textBaseline = "middle";
        ctx.fillText(a.lbl, gx + (a.px - gx) * 1.32, gy + (a.py - gy) * 1.32);
      });
    }

    function draw() {
      if (destroyed) return;
      const rect = canvas.getBoundingClientRect();
      const w = Math.max(260, rect.width || 460);
      const h = Math.max(220, rect.height || 340);
      if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) {
        canvas.width = Math.round(w * dpr);
        canvas.height = Math.round(h * dpr);
      }
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

      // Deep marine-slate radial laboratory viewport background (ChemViz3D style)
      const bg = ctx.createRadialGradient(w * 0.45, h * 0.42, 20, w * 0.5, h * 0.5, Math.max(w, h) * 0.72);
      bg.addColorStop(0, "#123440");
      bg.addColorStop(0.65, "#0b222b");
      bg.addColorStop(1, "#07161c");
      ctx.fillStyle = bg;
      ctx.fillRect(0, 0, w, h);

      // Subtle coordinate grid halo
      ctx.strokeStyle = "rgba(148, 210, 219, 0.05)";
      ctx.lineWidth = 1;
      for (let gx = 40; gx < w; gx += 48) { ctx.beginPath(); ctx.moveTo(gx, 0); ctx.lineTo(gx, h); ctx.stroke(); }
      for (let gy = 40; gy < h; gy += 48) { ctx.beginPath(); ctx.moveTo(0, gy); ctx.lineTo(w, gy); ctx.stroke(); }

      const proj = conf.atoms.map((a, idx) => ({ ...a, idx, ...project(a.x, a.y, a.z, w, h) }));
      lastProjected = proj;

      // Build depth-sorted draw queue (bonds + atoms interleaved by midpoint z)
      const items = [];
      conf.bonds.forEach((b) => {
        const p1 = proj[b.u], p2 = proj[b.v];
        if (!p1 || !p2) return;
        items.push({ kind: "bond", z: (p1.z + p2.z) / 2 - 0.05, p1, p2, order: b.order });
      });
      proj.forEach((p) => items.push({ kind: "atom", z: p.z, p }));
      items.sort((a, b) => a.z - b.z);

      for (const it of items) {
        if (it.kind === "bond") {
          const { p1, p2, order } = it;
          const dx = p2.sx - p1.sx, dy = p2.sy - p1.sy, dist = Math.hypot(dx, dy) || 1;
          const nx = -dy / dist, ny = dx / dist;
          const depthAlpha = Math.max(0.35, Math.min(1, 0.72 + (it.z / (maxRad * 2)) * 0.35));
          const baseW = Math.max(2.2, Math.min(6.5, ((p1.scale + p2.scale) * 0.5) * 0.14));

          function drawCyl(ox, oy, lw, dashed = false, col = null) {
            ctx.save();
            ctx.beginPath();
            if (dashed) ctx.setLineDash([4, 3]);
            ctx.moveTo(p1.sx + ox, p1.sy + oy);
            ctx.lineTo(p2.sx + ox, p2.sy + oy);
            ctx.strokeStyle = col || `rgba(186, 208, 218, ${depthAlpha.toFixed(2)})`;
            ctx.lineWidth = lw;
            ctx.lineCap = "round";
            ctx.stroke();
            ctx.restore();
          }

          if (order === 2) {
            const off = baseW * 0.72;
            drawCyl(nx * off, ny * off, baseW * 0.68);
            drawCyl(-nx * off, -ny * off, baseW * 0.68);
          } else if (order === 3) {
            const off = baseW * 0.95;
            drawCyl(0, 0, baseW * 0.6);
            drawCyl(nx * off, ny * off, baseW * 0.55);
            drawCyl(-nx * off, -ny * off, baseW * 0.55);
          } else if (order === 4) {
            const off = baseW * 0.65;
            drawCyl(0, 0, baseW * 0.85);
            drawCyl(nx * off, ny * off, baseW * 0.45, true, "rgba(45, 212, 191, 0.72)");
          } else {
            drawCyl(0, 0, baseW);
          }
        } else {
          const p = it.p;
          const sty = CPK[p.el] || { base: "#64748b", hi: "#cbd5e1", r: 0.7 };
          const rad = Math.max(5.5, Math.min(24, p.scale * sty.r * 0.46));

          // Graded SHAP heat aura (intensity & radius scale continuously with |SHAP|; dashed hotspot ring only for dominant atoms >= 0.50!)
          const absShap = Math.abs(p.shap || 0);
          if (showShapHalo && absShap >= 0.28) {
            const isPosShap = p.shap > 0;
            const norm = Math.min(1.0, absShap);
            const alpha = (0.14 + 0.68 * Math.pow(norm, 1.35)).toFixed(2);
            const haloRad = rad * (1.50 + 1.05 * norm);
            const gCol = isPosShap ? `rgba(248, 113, 113, ${alpha})` : `rgba(45, 212, 191, ${alpha})`;
            const gr = ctx.createRadialGradient(p.sx, p.sy, rad * 0.52, p.sx, p.sy, haloRad);
            gr.addColorStop(0, gCol);
            gr.addColorStop(1, "rgba(0,0,0,0)");
            ctx.fillStyle = gr;
            ctx.beginPath();
            ctx.arc(p.sx, p.sy, haloRad, 0, Math.PI * 2);
            ctx.fill();
            // Dashed ring ONLY for primary hotspot atoms (|SHAP| >= 0.50) so focal motifs stand out sharply!
            if (absShap >= 0.50) {
              ctx.save();
              ctx.beginPath();
              ctx.setLineDash([3, 2.5]);
              ctx.arc(p.sx, p.sy, rad * (1.36 + 0.22 * norm), 0, Math.PI * 2);
              const rAlpha = (0.45 + 0.45 * norm).toFixed(2);
              ctx.strokeStyle = isPosShap ? `rgba(248, 113, 113, ${rAlpha})` : `rgba(94, 234, 212, ${rAlpha})`;
              ctx.lineWidth = norm >= 0.80 ? 1.7 : 1.25;
              ctx.stroke();
              ctx.restore();
            }
          } else if (sty.glow) {
            const gr = ctx.createRadialGradient(p.sx, p.sy, rad * 0.6, p.sx, p.sy, rad * 2.1);
            gr.addColorStop(0, sty.glow);
            gr.addColorStop(1, "rgba(0,0,0,0)");
            ctx.fillStyle = gr;
            ctx.beginPath();
            ctx.arc(p.sx, p.sy, rad * 2.1, 0, Math.PI * 2);
            ctx.fill();
          }

          // Phong-shaded 3D sphere
          const grad = ctx.createRadialGradient(p.sx - rad * 0.32, p.sy - rad * 0.32, rad * 0.08, p.sx, p.sy, rad);
          grad.addColorStop(0, sty.hi);
          grad.addColorStop(0.58, sty.base);
          grad.addColorStop(1, "#091217");
          ctx.fillStyle = grad;
          ctx.beginPath();
          ctx.arc(p.sx, p.sy, rad, 0, Math.PI * 2);
          ctx.fill();

          if (p.idx === hoveredIdx) {
            ctx.strokeStyle = "#5eead4";
            ctx.lineWidth = 2;
            ctx.stroke();
          }

          if (showLabels && (p.el !== "C" || conf.atoms.length <= 24)) {
            ctx.fillStyle = p.el === "F" || p.el === "H" ? "#062129" : "#f8fafc";
            ctx.font = `700 ${Math.max(9, Math.min(12.5, rad * 0.82)).toFixed(0)}px -apple-system, sans-serif`;
            ctx.textAlign = "center";
            ctx.textBaseline = "middle";
            ctx.fillText(p.el, p.sx, p.sy + 0.5);
          }
        }
      }

      drawAxisGizmo(w, h);

      // SHAP heat-zone legend pill top-left when SHAP overlay is active
      const hasAnyShap = conf.atoms.some((a) => Math.abs(a.shap || 0) >= 0.20);
      if (hoveredIdx >= 0 && proj[hoveredIdx]) {
        const ha = proj[hoveredIdx];
        const txt = `Atom #${ha.idx + 1} (${ha.el})${ha.ring ? " · Ring" : ""}${ha.arom ? " · Arom" : ""}${ha.shap ? ` · SHAP ${ha.shap > 0 ? "+" : ""}${ha.shap.toFixed(2)}` : ""}`;
        ctx.font = "600 11px ui-monospace, monospace";
        const tw = ctx.measureText(txt).width + 16;
        ctx.fillStyle = "rgba(10, 28, 36, 0.88)";
        ctx.beginPath();
        ctx.roundRect(12, 12, tw, 24, 6);
        ctx.fill();
        ctx.strokeStyle = "rgba(94, 234, 212, 0.45)";
        ctx.lineWidth = 1;
        ctx.stroke();
        ctx.fillStyle = "#ccfbf1";
        ctx.textAlign = "left";
        ctx.textBaseline = "middle";
        ctx.fillText(txt, 20, 24);
      } else if (showShapHalo && hasAnyShap) {
        const txt = curLang === "en" ? "Atom SHAP Map: Red ↑ Hotspot · Teal ↓ Protective" : "SHAP 原子映射: 强红↑ 核心风险 · 强青↓ 抑制位点";
        ctx.font = "600 10.8px -apple-system, sans-serif";
        const tw = ctx.measureText(txt).width + 18;
        ctx.fillStyle = "rgba(10, 28, 36, 0.82)";
        ctx.beginPath();
        ctx.roundRect(12, 12, tw, 24, 6);
        ctx.fill();
        ctx.strokeStyle = "rgba(94, 234, 212, 0.35)";
        ctx.lineWidth = 1;
        ctx.stroke();
        ctx.fillStyle = "#e2f8f5";
        ctx.textAlign = "left";
        ctx.textBaseline = "middle";
        ctx.fillText(txt, 21, 24);
      }
    }

    function loop() {
      if (destroyed) return;
      if (autoSpin && !dragging) rotY += 0.0065;
      draw();
      rafId = requestAnimationFrame(loop);
    }

    const onDown = (e) => { dragging = true; lastX = e.clientX; lastY = e.clientY; canvas.style.cursor = "grabbing"; };
    const onMove = (e) => {
      if (dragging) {
        rotY += (e.clientX - lastX) * 0.011;
        rotX = Math.max(-1.45, Math.min(1.45, rotX + (e.clientY - lastY) * 0.011));
        lastX = e.clientX; lastY = e.clientY;
        return;
      }
      const rect = canvas.getBoundingClientRect();
      const mx = e.clientX - rect.left, my = e.clientY - rect.top;
      let best = -1, bestD = 18;
      for (const p of lastProjected) {
        const d = Math.hypot(p.sx - mx, p.sy - my);
        if (d < bestD) { bestD = d; best = p.idx; }
      }
      hoveredIdx = best;
    };
    const onUp = () => { dragging = false; canvas.style.cursor = "grab"; };
    const onWheel = (e) => { e.preventDefault(); zoom = Math.max(0.55, Math.min(2.3, zoom * (e.deltaY > 0 ? 0.92 : 1.08))); };

    canvas.style.cursor = "grab";
    canvas.addEventListener("mousedown", onDown);
    window.addEventListener("mousemove", onMove);
    window.addEventListener("mouseup", onUp);
    canvas.addEventListener("wheel", onWheel, { passive: false });
    loop();

    return {
      toggleSpin() { autoSpin = !autoSpin; return autoSpin; },
      toggleLabels() { showLabels = !showLabels; return showLabels; },
      toggleShap() { showShapHalo = !showShapHalo; return showShapHalo; },
      setLang(l) { curLang = l === "en" ? "en" : "zh"; },
      reset() { rotY = 0.45; rotX = 0.25; zoom = 1.0; },
      destroy() {
        destroyed = true;
        if (rafId) cancelAnimationFrame(rafId);
        canvas.removeEventListener("mousedown", onDown);
        window.removeEventListener("mousemove", onMove);
        window.removeEventListener("mouseup", onUp);
        canvas.removeEventListener("wheel", onWheel);
      },
    };
  }

  // ==================== LIGHTWEIGHT POLLUTANT 2D FRAGMENT SKETCHER ====================
  const FRAGMENTS = [
    { name: "苯环 (Benzene)", name_en: "Benzene Ring", smi: "c1ccccc1", cat: "骨架", cat_en: "Core" },
    { name: "联苯 (Biphenyl)", name_en: "Biphenyl", smi: "c1ccc(-c2ccccc2)cc1", cat: "骨架", cat_en: "Core" },
    { name: "二苯醚 (Diphenyl ether)", name_en: "Diphenyl Ether", smi: "c1ccc(Oc2ccccc2)cc1", cat: "骨架", cat_en: "Core" },
    { name: "环己基联苯 (LCM 核)", name_en: "Cyclohexyl Biphenyl (LCM)", smi: "C1CCC(c2ccc(-c3ccccc3)cc2)CC1", cat: "骨架", cat_en: "Core" },
    { name: "萘环 (Naphthalene)", name_en: "Naphthalene", smi: "c1ccc2ccccc2c1", cat: "骨架", cat_en: "Core" },
    { name: "全氟丁基链 (C4F9)", name_en: "Perfluorobutyl (C4F9)", smi: "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)", cat: "全氟", cat_en: "PFAS" },
    { name: "全氟辛酸 (PFOA)", name_en: "PFOA", smi: "O=C(O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F", cat: "经典", cat_en: "Classic" },
    { name: "五氯联苯 (PCB-126)", name_en: "PCB-126", smi: "Clc1cc(-c2cc(Cl)c(Cl)c(Cl)c2)ccc1Cl", cat: "经典", cat_en: "Classic" },
    { name: "四溴二苯醚 (BDE-47)", name_en: "BDE-47", smi: "Brc1ccc(Oc2ccc(Br)cc2Br)c(Br)c1", cat: "经典", cat_en: "Classic" },
    { name: "双酚 A (BPA)", name_en: "Bisphenol A (BPA)", smi: "CC(C)(c1ccc(O)cc1)c1ccc(O)cc1", cat: "经典", cat_en: "Classic" },
    { name: "四氟联苯 (Ring-F)", name_en: "Tetrafluorobiphenyl (Ring-F)", smi: "Fc1ccc(-c2cc(F)c(F)c(F)c2)cc1", cat: "环氟", cat_en: "Ring-F" },
    { name: "六溴环十二烷 (HBCD)", name_en: "HBCD (12-ring)", smi: "BrC1CCC(Br)C(Br)CCC(Br)C(Br)CCC1Br", cat: "经典", cat_en: "Classic" },
  ];

  const SUBSTITUENTS = [
    { label: "+ 氟 (-F)", label_en: "+ Fluoro (-F)", group: "F", fn: (s, idx) => appendSub(s, "F", idx) },
    { label: "+ 氯 (-Cl)", label_en: "+ Chloro (-Cl)", group: "Cl", fn: (s, idx) => appendSub(s, "Cl", idx) },
    { label: "+ 溴 (-Br)", label_en: "+ Bromo (-Br)", group: "Br", fn: (s, idx) => appendSub(s, "Br", idx) },
    { label: "+ 三氟甲基 (-CF3)", label_en: "+ Trifluoromethyl (-CF3)", group: "C(F)(F)F", fn: (s, idx) => appendSub(s, "C(F)(F)F", idx) },
    { label: "+ 羧酸 (-COOH)", label_en: "+ Carboxyl (-COOH)", group: "C(=O)O", fn: (s, idx) => appendSub(s, "C(=O)O", idx) },
    { label: "+ 羟基 (-OH)", label_en: "+ Hydroxyl (-OH)", group: "O", fn: (s, idx) => appendSub(s, "O", idx) },
    { label: "+ 磺酸 (-SO3H)", label_en: "+ Sulfonic (-SO3H)", group: "S(=O)(=O)O", fn: (s, idx) => appendSub(s, "S(=O)(=O)O", idx) },
    { label: "+ 丙基链 (-CCC)", label_en: "+ Propyl (-CCC)", group: "CCC", fn: (s, idx) => appendSub(s, "CCC", idx) },
  ];

  function appendSub(smi, group, atomIdx) {
    if (typeof window !== "undefined" && window.PBTBrowserEngine && window.PBTBrowserEngine.attachGroupToSmiles) {
      const res = window.PBTBrowserEngine.attachGroupToSmiles(smi, atomIdx, group);
      return res.ok ? res.smiles : smi;
    }
    const s = (smi || "").trim();
    if (!s) return group;
    return `${s}(${group})`;
  }

  return {
    generateOffline3D,
    mountViewer,
    FRAGMENTS,
    SUBSTITUENTS,
  };
});
