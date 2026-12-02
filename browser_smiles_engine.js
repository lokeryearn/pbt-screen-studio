/* Pure-JS SMILES molecular graph parser, descriptor & circular fingerprint engine,
 * 2D SVG molecular sketcher, and compact GBDT + local tree-path attribution runner.
 *
 * Dual-environment UMD: works identically in Node.js (for exact training/eval parity)
 * and in any browser (including offline file://index.html with zero Python backend).
 */
(function (root, factory) {
  if (typeof module === "object" && module.exports) {
    module.exports = factory();
  } else {
    root.PBTBrowserEngine = factory();
  }
})(typeof globalThis !== "undefined" ? globalThis : this, function () {
  "use strict";

  const ATOMIC_WT = {
    H: 1.00794, B: 10.811, C: 12.0107, N: 14.0067, O: 15.9994, F: 18.9984,
    Si: 28.0855, P: 30.9738, S: 32.065, Cl: 35.453, Br: 79.904, I: 126.9045,
    Na: 22.9898, K: 39.0983, Ca: 40.078, Mg: 24.305, Al: 26.9815, Fe: 55.845,
    Zn: 65.38, Cu: 63.546, Sn: 118.71, Hg: 200.59, Pb: 207.2, As: 74.9216, Se: 78.96,
  };
  const VALENCES = {
    B: [3], C: [4], N: [3, 5], O: [2], F: [1], P: [3, 5], S: [2, 4, 6],
    Cl: [1], Br: [1], I: [1], Si: [4], Se: [2, 4, 6], As: [3, 5],
  };
  const HALOGENS = new Set(["F", "Cl", "Br", "I"]);
  const ORGANIC_SUBSET = new Set(["B", "C", "N", "O", "P", "S", "F", "Cl", "Br", "I"]);
  const AROMATIC_LOWER = new Set(["b", "c", "n", "o", "p", "s"]);
  const TWO_CHAR_ELEMS = new Set(["Cl", "Br", "Si", "Na", "Ca", "Mg", "Al", "Fe", "Zn", "Cu", "Sn", "Hg", "Pb", "As", "Se"]);
  const ATOM_COLORS = {
    O: "#dc2626", N: "#2563eb", F: "#0d9488", Cl: "#15803d",
    Br: "#9a3412", I: "#7c3aed", S: "#b45309", P: "#ea580c", Si: "#475569", B: "#be185d",
  };

  function parseSmilesSingle(smi) {
    const atoms = [];
    const bonds = [];
    const stack = [];
    const rings = new Map();
    let prev = -1;
    let pendingBond = 0; // 0=implicit, 1=single, 2=double, 3=triple, 4=aromatic
    let i = 0;
    const n = smi.length;

    function addBond(u, v, order) {
      if (u === v) throw new Error("Self-loop bond in SMILES");
      let o = order;
      if (o === 0) {
        o = atoms[u].aromatic && atoms[v].aromatic ? 4 : 1;
      }
      bonds.push({ u, v, order: o });
      atoms[u].neighbors.push({ to: v, order: o, idx: bonds.length - 1 });
      atoms[v].neighbors.push({ to: u, order: o, idx: bonds.length - 1 });
    }

    while (i < n) {
      const ch = smi[i];
      if (ch === " " || ch === "\t" || ch === "\r" || ch === "\n") { i++; continue; }
      if (ch === "-") { pendingBond = 1; i++; continue; }
      if (ch === "=") { pendingBond = 2; i++; continue; }
      if (ch === "#") { pendingBond = 3; i++; continue; }
      if (ch === ":") { pendingBond = 4; i++; continue; }
      if (ch === "/" || ch === "\\") { i++; continue; } // stereo bond markers
      if (ch === "(") {
        if (prev < 0) throw new Error("Branch '(' without preceding atom");
        stack.push(prev);
        i++;
        continue;
      }
      if (ch === ")") {
        if (!stack.length) throw new Error("Unmatched ')' in SMILES");
        prev = stack.pop();
        pendingBond = 0;
        i++;
        continue;
      }
      if (ch === ".") {
        prev = -1;
        pendingBond = 0;
        i++;
        continue;
      }
      // Ring closure
      if ((ch >= "0" && ch <= "9") || ch === "%") {
        let rnum;
        if (ch === "%") {
          if (i + 2 >= n) throw new Error("Incomplete %ring closure");
          rnum = smi.slice(i + 1, i + 3);
          if (!/^\d\d$/.test(rnum)) throw new Error("Invalid %ring number");
          i += 3;
        } else {
          rnum = ch;
          i++;
        }
        if (prev < 0) throw new Error("Ring digit without preceding atom");
        if (rings.has(rnum)) {
          const open = rings.get(rnum);
          rings.delete(rnum);
          const bo = pendingBond || open.bond || 0;
          addBond(open.atom, prev, bo);
        } else {
          rings.set(rnum, { atom: prev, bond: pendingBond });
        }
        pendingBond = 0;
        continue;
      }

      // Bracket atom [...]
      if (ch === "[") {
        const close = smi.indexOf("]", i + 1);
        if (close < 0) throw new Error("Unclosed '[' in SMILES");
        const inner = smi.slice(i + 1, close);
        let p = 0;
        while (p < inner.length && inner[p] >= "0" && inner[p] <= "9") p++; // isotope
        if (p >= inner.length) throw new Error("Empty bracket atom");
        let elem = "";
        let aromatic = false;
        const c1 = inner[p];
        if (c1 >= "a" && c1 <= "z") {
          aromatic = true;
          elem = c1.toUpperCase();
          p++;
          if (p < inner.length && inner[p] >= "a" && inner[p] <= "z" && (elem + inner[p] === "Se" || elem + inner[p] === "As")) {
            elem += inner[p];
            p++;
          }
        } else if (c1 >= "A" && c1 <= "Z") {
          elem = c1;
          p++;
          if (p < inner.length && inner[p] >= "a" && inner[p] <= "z") {
            elem += inner[p];
            p++;
          }
        } else {
          throw new Error(`Invalid bracket atom [${inner}]`);
        }
        // Skip chirality @ / @@
        while (p < inner.length && inner[p] === "@") p++;
        // Explicit H count
        let expH = 0;
        if (p < inner.length && inner[p] === "H") {
          p++;
          let hStr = "";
          while (p < inner.length && inner[p] >= "0" && inner[p] <= "9") { hStr += inner[p]; p++; }
          expH = hStr ? parseInt(hStr, 10) : 1;
        }
        // Charge
        let charge = 0;
        if (p < inner.length && (inner[p] === "+" || inner[p] === "-")) {
          const sign = inner[p] === "+" ? 1 : -1;
          let count = 0;
          while (p < inner.length && inner[p] === (sign > 0 ? "+" : "-")) { count++; p++; }
          let dStr = "";
          while (p < inner.length && inner[p] >= "0" && inner[p] <= "9") { dStr += inner[p]; p++; }
          charge = sign * (dStr ? parseInt(dStr, 10) : count);
        }
        const idx = atoms.length;
        atoms.push({ idx, elem, aromatic, charge, expH, bracket: true, implicitH: expH, neighbors: [] });
        if (prev >= 0) addBond(prev, idx, pendingBond);
        prev = idx;
        pendingBond = 0;
        i = close + 1;
        continue;
      }

      // Organic subset atom
      let elem = null;
      let aromatic = false;
      if (i + 1 < n && TWO_CHAR_ELEMS.has(smi.slice(i, i + 2)) && ORGANIC_SUBSET.has(smi.slice(i, i + 2))) {
        elem = smi.slice(i, i + 2);
        i += 2;
      } else if (AROMATIC_LOWER.has(ch)) {
        elem = ch.toUpperCase();
        aromatic = true;
        i += 1;
      } else if (ORGANIC_SUBSET.has(ch)) {
        elem = ch;
        i += 1;
      } else {
        throw new Error(`Unsupported character '${ch}' at pos ${i} in SMILES`);
      }

      const idx = atoms.length;
      atoms.push({ idx, elem, aromatic, charge: 0, expH: null, bracket: false, implicitH: 0, neighbors: [] });
      if (prev >= 0) addBond(prev, idx, pendingBond);
      prev = idx;
      pendingBond = 0;
    }

    if (stack.length) throw new Error("Unclosed '(' in SMILES");
    if (rings.size) throw new Error(`Unclosed ring(s): ${Array.from(rings.keys()).join(", ")}`);
    if (!atoms.length) throw new Error("Empty SMILES");

    // Compute implicit H for non-bracket organic atoms
    for (const a of atoms) {
      if (a.bracket) {
        a.implicitH = a.expH || 0;
        continue;
      }
      let bondSum = 0;
      let hasArom = false;
      for (const nb of a.neighbors) {
        if (nb.order === 4) { bondSum += 1.5; hasArom = true; }
        else bondSum += nb.order;
      }
      // Adjust aromatic valence approximation (c in ring with 2 arom + 1 single = 4; c with 2 arom = 3 -> 1 H; n with 2 arom = 3 -> 0 H)
      const vals = VALENCES[a.elem] || [0];
      if (a.aromatic) {
        if (a.elem === "C") a.implicitH = Math.max(0, 4 - Math.ceil(bondSum));
        else if (a.elem === "N") a.implicitH = Math.max(0, 3 - Math.ceil(bondSum));
        else if (a.elem === "P") a.implicitH = Math.max(0, 3 - Math.ceil(bondSum));
        else a.implicitH = 0;
      } else {
        const eff = Math.ceil(bondSum);
        let target = vals[vals.length - 1];
        for (const v of vals) { if (v >= eff) { target = v; break; } }
        a.implicitH = Math.max(0, target - eff);
      }
    }

    // Keep largest heavy-atom connected component (salt stripping matching RDKit standardization)
    const compId = new Int32Array(atoms.length).fill(-1);
    const comps = [];
    for (let s = 0; s < atoms.length; s++) {
      if (compId[s] !== -1) continue;
      const q = [s];
      compId[s] = comps.length;
      const members = [];
      let wt = 0;
      let heavy = 0;
      while (q.length) {
        const u = q.shift();
        members.push(u);
        const a = atoms[u];
        if (a.elem !== "H") heavy++;
        wt += (ATOMIC_WT[a.elem] || 12.0) + a.implicitH * ATOMIC_WT.H;
        for (const nb of a.neighbors) {
          if (compId[nb.to] === -1) { compId[nb.to] = comps.length; q.push(nb.to); }
        }
      }
      comps.push({ members, heavy, wt });
    }
    comps.sort((a, b) => (b.heavy - a.heavy) || (b.wt - a.wt));
    const keepSet = new Set(comps[0].members);
    if (comps.length > 1) {
      const idxMap = new Map();
      const newAtoms = [];
      for (const oldIdx of comps[0].members) {
        idxMap.set(oldIdx, newAtoms.length);
        const a = atoms[oldIdx];
        newAtoms.push({ ...a, idx: newAtoms.length, neighbors: [] });
      }
      const newBonds = [];
      for (const b of bonds) {
        if (keepSet.has(b.u) && keepSet.has(b.v)) {
          const nu = idxMap.get(b.u), nv = idxMap.get(b.v);
          newBonds.push({ u: nu, v: nv, order: b.order });
          newAtoms[nu].neighbors.push({ to: nv, order: b.order, idx: newBonds.length - 1 });
          newAtoms[nv].neighbors.push({ to: nu, order: b.order, idx: newBonds.length - 1 });
        }
      }
      return finalizeGraph(newAtoms, newBonds, smi.trim());
    }
    return finalizeGraph(atoms, bonds, smi.trim());
  }

  function finalizeGraph(atoms, bonds, rawSmiles) {
    const N = atoms.length;
    const E = bonds.length;
    // Exact bridge / ring-bond detection via Tarjan's algorithm
    const disc = new Int32Array(N).fill(-1);
    const low = new Int32Array(N);
    const isRingBond = new Uint8Array(E).fill(1);
    let timer = 0;
    function dfs(u, parentBond) {
      disc[u] = low[u] = timer++;
      for (const nb of atoms[u].neighbors) {
        if (nb.idx === parentBond) continue;
        if (disc[nb.to] === -1) {
          dfs(nb.to, nb.idx);
          low[u] = Math.min(low[u], low[nb.to]);
          if (low[nb.to] > disc[u]) {
            isRingBond[nb.idx] = 0; // bridge => non-ring bond
          }
        } else {
          low[u] = Math.min(low[u], disc[nb.to]);
        }
      }
    }
    for (let u = 0; u < N; u++) if (disc[u] === -1) dfs(u, -1);

    const isRingAtom = new Uint8Array(N);
    for (let e = 0; e < E; e++) {
      bonds[e].inRing = !!isRingBond[e];
      if (isRingBond[e]) {
        isRingAtom[bonds[e].u] = 1;
        isRingAtom[bonds[e].v] = 1;
      }
    }
    for (let u = 0; u < N; u++) atoms[u].inRing = !!isRingAtom[u];

    return { atoms, bonds, rawSmiles, numRings: Math.max(0, E - N + 1) };
  }

  function fnv1a(str) {
    let h = 0x811c9dc5;
    for (let i = 0; i < str.length; i++) {
      h ^= str.charCodeAt(i);
      h = Math.imul(h, 0x01000193) >>> 0;
    }
    return h >>> 0;
  }

  function computeCircularFp(graph, nBits) {
    const { atoms } = graph;
    const N = atoms.length;
    const fp = new Uint8Array(nBits);
    let inv = new Uint32Array(N);
    for (let i = 0; i < N; i++) {
      const a = atoms[i];
      inv[i] = fnv1a(`${a.elem}|${a.neighbors.length}|${a.implicitH}|${a.aromatic ? 1 : 0}|${a.inRing ? 1 : 0}|${a.charge}`);
      fp[inv[i] % nBits] = 1;
    }
    for (let iter = 1; iter <= 2; iter++) {
      const next = new Uint32Array(N);
      for (let i = 0; i < N; i++) {
        const pairs = atoms[i].neighbors.map((nb) => `${nb.order}:${inv[nb.to]}`).sort();
        next[i] = fnv1a(`${iter}|${inv[i]}|${pairs.join(",")}`);
        fp[next[i] % nBits] = 1;
      }
      inv = next;
    }
    return fp;
  }

  function computeFormula(graph) {
    const cnt = {};
    let hTot = 0;
    for (const a of graph.atoms) {
      if (a.elem === "H") hTot += 1;
      else {
        cnt[a.elem] = (cnt[a.elem] || 0) + 1;
        hTot += a.implicitH;
      }
    }
    if (hTot > 0) cnt.H = hTot;
    const keys = Object.keys(cnt).sort((a, b) => {
      if (a === "C") return -1;
      if (b === "C") return 1;
      if (a === "H" && cnt.C) return -1;
      if (b === "H" && cnt.C) return 1;
      return a.localeCompare(b);
    });
    return keys.map((k) => k + (cnt[k] > 1 ? String(cnt[k]) : "")).join("");
  }

  function extractFeatures(smi) {
    const graph = parseSmilesSingle(smi);
    const { atoms, bonds, numRings } = graph;
    const N = atoms.length;
    const E = bonds.length;

    let molWt = 0, heavy = 0, totalH = 0;
    let nC = 0, nN = 0, nO = 0, nS = 0, nP = 0, nSi = 0, nF = 0, nCl = 0, nBr = 0, nI = 0;
    let ringAtoms = 0, aromAtoms = 0, aliphRingAtoms = 0, hetRingAtoms = 0;
    let ringFCount = 0, cf23Count = 0, aromClBrCount = 0;
    let hDonors = 0, hAcceptors = 0, tpsa = 0, logp = 0;
    let maxDeg = 0, branchAtoms = 0, degSqSum = 0;

    let fgCarbonyl = 0, fgCarboxylic = 0, fgEster = 0, fgAmide = 0, fgSulfonyl = 0;
    let fgHydroxyl = 0, fgAmine = 0, fgEther = 0, fgNitro = 0, fgCyano = 0;

    const elemSet = new Set();

    for (let i = 0; i < N; i++) {
      const a = atoms[i];
      const deg = a.neighbors.length;
      if (a.elem !== "H") heavy++;
      totalH += a.implicitH + (a.elem === "H" ? 1 : 0);
      molWt += (ATOMIC_WT[a.elem] || 12.0) + a.implicitH * ATOMIC_WT.H;
      elemSet.add(a.elem);
      if (deg > maxDeg) maxDeg = deg;
      if (deg >= 3) branchAtoms++;
      degSqSum += deg * deg;

      if (a.inRing) {
        ringAtoms++;
        if (a.aromatic) aromAtoms++;
        else aliphRingAtoms++;
        if (a.elem !== "C") hetRingAtoms++;
      } else if (a.aromatic) {
        aromAtoms++;
      }

      const nbs = a.neighbors;
      const nbElems = nbs.map((nb) => atoms[nb.to].elem);
      const hasDoubleO = nbs.some((nb) => nb.order === 2 && atoms[nb.to].elem === "O");
      const doubleOCount = nbs.filter((nb) => nb.order === 2 && atoms[nb.to].elem === "O").length;
      const singleO = nbs.filter((nb) => nb.order === 1 && atoms[nb.to].elem === "O");
      const singleN = nbs.filter((nb) => nb.order === 1 && atoms[nb.to].elem === "N");

      switch (a.elem) {
        case "C": {
          nC++;
          const fNbs = nbElems.filter((e) => e === "F").length;
          if (fNbs >= 2) cf23Count++;
          const hetNbs = nbElems.filter((e) => e !== "C" && e !== "H").length;
          if (a.aromatic) {
            logp += hetNbs > 0 ? 0.14 : 0.30;
          } else {
            const hasTriple = nbs.some((nb) => nb.order === 3);
            const hasDouble = nbs.some((nb) => nb.order === 2);
            if (hasTriple) logp += 0.33;
            else if (hasDouble) logp += hasDoubleO ? -0.10 : 0.26;
            else logp += (hetNbs === 0 ? 0.45 : (fNbs >= 2 ? 0.48 : 0.08));
          }
          if (hasDoubleO) {
            fgCarbonyl++;
            if (singleO.some((nb) => atoms[nb.to].implicitH > 0 || atoms[nb.to].charge < 0)) fgCarboxylic++;
            else if (singleO.some((nb) => atoms[nb.to].neighbors.length >= 2)) fgEster++;
            if (singleN.length > 0) fgAmide++;
          }
          if (nbs.some((nb) => nb.order === 3 && atoms[nb.to].elem === "N")) fgCyano++;
          break;
        }
        case "N": {
          nN++;
          if (a.implicitH > 0) hDonors++;
          if (a.charge <= 0) hAcceptors++;
          // Ertl TPSA for N
          const hasTrip = nbs.some((nb) => nb.order === 3);
          const hasDbl = nbs.some((nb) => nb.order === 2);
          if (a.aromatic) tpsa += a.implicitH > 0 ? 15.79 : 12.89;
          else if (hasTrip) tpsa += 23.79;
          else if (hasDbl) tpsa += a.implicitH > 0 ? 23.85 : 12.36;
          else if (a.implicitH >= 2) tpsa += 26.02;
          else if (a.implicitH === 1) tpsa += 12.03;
          else tpsa += 3.24;
          logp += a.aromatic ? -0.32 : (a.implicitH > 0 ? -0.78 : -0.45);
          if (doubleOCount >= 1 && singleO.some((nb) => atoms[nb.to].charge < 0 || atoms[nb.to].neighbors.length === 1)) {
            fgNitro++;
          } else if (doubleOCount >= 2) {
            fgNitro++;
          } else if (!a.aromatic && !nbs.some((nb) => atoms[nb.to].elem === "C" && atoms[nb.to].neighbors.some((x) => x.order === 2 && atoms[x.to].elem === "O"))) {
            fgAmine++;
          }
          break;
        }
        case "O": {
          nO++;
          if (a.implicitH > 0) hDonors++;
          hAcceptors++;
          // Ertl TPSA for O
          if (a.aromatic) tpsa += 13.14;
          else if (nbs.some((nb) => nb.order === 2)) tpsa += 17.07;
          else if (a.implicitH > 0) tpsa += 20.23;
          else tpsa += 9.23;
          logp += a.implicitH > 0 ? -0.68 : (nbs.some((nb) => nb.order === 2) ? -0.42 : -0.25);
          if (a.implicitH > 0 && !nbs.some((nb) => atoms[nb.to].elem === "C" && atoms[nb.to].neighbors.some((x) => x.order === 2 && atoms[x.to].elem === "O"))) {
            fgHydroxyl++;
          }
          if (deg === 2 && nbElems.every((e) => e === "C") && !nbs.some((nb) => atoms[nb.to].neighbors.some((x) => x.order === 2 && atoms[x.to].elem === "O"))) {
            fgEther++;
          }
          break;
        }
        case "S": {
          nS++;
          if (doubleOCount >= 2) { fgSulfonyl++; tpsa += 34.14; logp -= 0.70; }
          else { tpsa += a.aromatic ? 28.24 : 25.30; logp += 0.55; }
          break;
        }
        case "P": { nP++; tpsa += 9.81; logp += 0.40; break; }
        case "Si": { nSi++; logp += 0.75; break; }
        case "F": {
          nF++;
          logp += 0.38;
          if (nbs.some((nb) => atoms[nb.to].inRing)) ringFCount++;
          break;
        }
        case "Cl": {
          nCl++;
          logp += 0.69;
          if (nbs.some((nb) => atoms[nb.to].aromatic)) aromClBrCount++;
          break;
        }
        case "Br": {
          nBr++;
          logp += 0.85;
          if (nbs.some((nb) => atoms[nb.to].aromatic)) aromClBrCount++;
          break;
        }
        case "I": { nI++; logp += 1.08; break; }
        default: break;
      }
    }

    const nHal = nF + nCl + nBr + nI;
    const isRingF = (nF > 0 && nCl === 0 && nBr === 0 && nI === 0 && ringFCount > 0) ? 1 : 0;

    let nDbl = 0, nTrip = 0, nAromB = 0, nRot = 0;
    for (const b of bonds) {
      if (b.order === 2) nDbl++;
      else if (b.order === 3) nTrip++;
      else if (b.order === 4) nAromB++;
      if (b.order === 1 && !b.inRing) {
        const au = atoms[b.u], av = atoms[b.v];
        if (au.neighbors.length > 1 && av.neighbors.length > 1) {
          // Exclude amide C-N
          const isAmide = (au.elem === "C" && av.elem === "N" && au.neighbors.some((x) => x.order === 2 && atoms[x.to].elem === "O"))
            || (av.elem === "C" && au.elem === "N" && av.neighbors.some((x) => x.order === 2 && atoms[x.to].elem === "O"));
          if (!isAmide) nRot++;
        }
      }
    }

    const aromRingsEst = aromAtoms >= 5 ? Math.max(1, Math.round((nAromB - aromAtoms) + 1)) : 0;
    const pctCarbon = heavy > 0 ? nC / heavy : 0;
    const halFrac = heavy > 0 ? nHal / heavy : 0;
    const hetFrac = heavy > 0 ? (heavy - nC) / heavy : 0;
    const fracBranch = heavy > 0 ? branchAtoms / heavy : 0;
    const complexity = heavy > 1 ? Math.log2(heavy) * (degSqSum / heavy) * (1 + 0.18 * elemSet.size) * 14.0 : 0;

    const descNames = [
      "MolWt", "HeavyAtomCount", "TotalH", "NumC", "NumN", "NumO", "NumS", "NumP", "NumSi",
      "NumF", "NumCl", "NumBr", "NumI", "NumHalogens", "PctCarbon", "HalogenFrac", "HetFrac",
      "NumBonds", "NumDoubleBonds", "NumTripleBonds", "NumAromaticBonds", "NumRings",
      "RingAtoms", "AromaticAtoms", "AromaticRingsEst", "AliphRingAtoms", "HetRingAtoms",
      "RingFCount", "IsRingF", "CF2_CF3_Count", "AromaticClBrCount",
      "NumHDonors", "NumHAcceptors", "TPSA", "LogP", "NumRotatableBonds",
      "MaxDegree", "FracBranch", "Complexity",
      "FG_Carbonyl", "FG_CarboxylicAcid", "FG_Ester", "FG_Amide", "FG_Sulfonyl",
      "FG_Hydroxyl", "FG_Amine", "FG_Ether", "FG_Nitro", "FG_Cyano",
    ];
    const descVals = [
      molWt, heavy, totalH, nC, nN, nO, nS, nP, nSi,
      nF, nCl, nBr, nI, nHal, pctCarbon, halFrac, hetFrac,
      E, nDbl, nTrip, nAromB, numRings,
      ringAtoms, aromAtoms, aromRingsEst, aliphRingAtoms, hetRingAtoms,
      ringFCount, isRingF, cf23Count, aromClBrCount,
      hDonors, hAcceptors, tpsa, logp, nRot,
      maxDeg, fracBranch, complexity,
      fgCarbonyl, fgCarboxylic, fgEster, fgAmide, fgSulfonyl,
      fgHydroxyl, fgAmine, fgEther, fgNitro, fgCyano,
    ];

    const fp = computeCircularFp(graph, 128);
    const features = descVals.slice();
    for (let k = 0; k < fp.length; k++) features.push(fp[k]);

    const featureNames = descNames.slice();
    for (let k = 0; k < fp.length; k++) featureNames.push(`CFP_${k}`);

    const fgList = [];
    if (nHal > 0) fgList.push("卤素取代");
    if (aromAtoms >= 5) fgList.push("芳香环");
    if (fgCarbonyl > 0) fgList.push("羰基");
    if (fgCarboxylic > 0) fgList.push("羧酸");
    if (fgEster > 0) fgList.push("酯");
    if (fgAmide > 0) fgList.push("酰胺");
    if (fgSulfonyl > 0) fgList.push("磺酰基");
    if (fgHydroxyl > 0) fgList.push("羟基");
    if (fgAmine > 0) fgList.push("胺");
    if (fgEther > 0) fgList.push("醚");
    if (fgNitro > 0) fgList.push("硝基");
    if (cf23Count > 0) fgList.push("多氟/全氟碳链");

    const descMap = {};
    descNames.forEach((k, idx) => { descMap[k] = descVals[idx]; });
    // Aliases matching live RDKit descriptor table keys
    descMap.NumAromaticRings = aromRingsEst;
    descMap.BertzCT = complexity;

    return {
      graph,
      formula: computeFormula(graph),
      descriptors: descMap,
      functionalGroups: fgList,
      isRingF: !!isRingF,
      ringFCount,
      fp128: fp,
      features,
      featureNames,
    };
  }

  // ==================== CLEAN 2D SVG MOLECULE SKETCHER ====================
  function findSmallRings(graph, maxLen = 8) {
    const { atoms } = graph;
    const N = atoms.length;
    const rings = [];
    const seen = new Set();
    // BFS shortest cycle containing each ring bond
    for (const b of graph.bonds) {
      if (!b.inRing) continue;
      const parent = new Int32Array(N).fill(-1);
      const dist = new Int32Array(N).fill(-1);
      const q = [b.u];
      dist[b.u] = 0;
      let found = false;
      while (q.length && !found) {
        const cur = q.shift();
        if (dist[cur] >= maxLen - 1) break;
        for (const nb of atoms[cur].neighbors) {
          if ((cur === b.u && nb.to === b.v) || (cur === b.v && nb.to === b.u)) continue;
          if (dist[nb.to] === -1) {
            dist[nb.to] = dist[cur] + 1;
            parent[nb.to] = cur;
            if (nb.to === b.v) { found = true; break; }
            q.push(nb.to);
          }
        }
      }
      if (found) {
        const cycle = [];
        let cur = b.v;
        while (cur !== -1) { cycle.push(cur); cur = parent[cur]; }
        if (cycle.length >= 3 && cycle.length <= maxLen) {
          const key = cycle.slice().sort((x, y) => x - y).join(",");
          if (!seen.has(key)) { seen.add(key); rings.push(cycle); }
        }
      }
    }
    rings.sort((a, b) => a.length - b.length);
    return rings;
  }

  function renderSmiles2DSvg(graph) {
    const { atoms, bonds } = graph;
    const N = atoms.length;
    if (N === 1) {
      const a = atoms[0];
      const lbl = a.elem + (a.implicitH > 0 ? "H" + (a.implicitH > 1 ? a.implicitH : "") : "");
      return `<svg viewBox="0 0 260 180" xmlns="http://www.w3.org/2000/svg"><rect width="260" height="180" fill="#ffffff"/>` +
        `<text x="130" y="96" text-anchor="middle" font-size="24" font-weight="700" font-family="Helvetica, Arial, sans-serif" fill="${ATOM_COLORS[a.elem] || "#0f242d"}">${lbl}</text></svg>`;
    }

    const L = 34;
    const x = new Float64Array(N);
    const y = new Float64Array(N);
    const placed = new Uint8Array(N);
    const depth = new Int32Array(N);
    let rings = findSmallRings(graph, 8);
    // Support pure macrocycles with no small rings (e.g., 12-membered HBCD)
    if (!rings.length) {
      rings = findSmallRings(graph, 24);
    }
    const inSmallRing = new Uint8Array(N);
    for (const r of rings) {
      for (const u of r) inSmallRing[u] = 1;
    }

    function placeRing(cycle, anchorA = -1, anchorB = -1) {
      const k = cycle.length;
      const rad = L / (2 * Math.sin(Math.PI / k));
      if (anchorA < 0) {
        for (let i = 0; i < k; i++) {
          const ang = (2 * Math.PI * i) / k - Math.PI / 2;
          x[cycle[i]] = rad * Math.cos(ang);
          y[cycle[i]] = rad * Math.sin(ang);
          placed[cycle[i]] = 1;
        }
        return;
      }
      if (anchorB >= 0) {
        const ia = cycle.indexOf(anchorA), ib = cycle.indexOf(anchorB);
        const dir = ((ib - ia + k) % k === 1) ? 1 : -1;
        const mx = (x[anchorA] + x[anchorB]) / 2;
        const my = (y[anchorA] + y[anchorB]) / 2;
        const dx = x[anchorB] - x[anchorA], dy = y[anchorB] - y[anchorA];
        const dlen = Math.hypot(dx, dy) || L;
        const apothem = rad * Math.cos(Math.PI / k);
        let nx = -dy / dlen, ny = dx / dlen;
        let scorePos = 0, scoreNeg = 0;
        for (let u = 0; u < N; u++) {
          if (!placed[u] || u === anchorA || u === anchorB) continue;
          const d1 = Math.hypot(mx + nx * apothem - x[u], my + ny * apothem - y[u]);
          const d2 = Math.hypot(mx - nx * apothem - x[u], my - ny * apothem - y[u]);
          if (d1 < d2) scorePos++; else scoreNeg++;
        }
        if (scorePos > scoreNeg) { nx = -nx; ny = -ny; }
        const cx = mx + nx * apothem, cy = my + ny * apothem;
        const angA = Math.atan2(y[anchorA] - cy, x[anchorA] - cx);
        const angB = Math.atan2(y[anchorB] - cy, x[anchorB] - cx);
        let step = angB - angA;
        while (step > Math.PI) step -= 2 * Math.PI;
        while (step < -Math.PI) step += 2 * Math.PI;
        const sgn = step >= 0 ? 1 : -1;
        for (let t = 0; t < k; t++) {
          const node = cycle[(ia + dir * t + k) % k];
          if (!placed[node]) {
            const ang = angA + sgn * t * (2 * Math.PI / k);
            x[node] = cx + rad * Math.cos(ang);
            y[node] = cy + rad * Math.sin(ang);
            placed[node] = 1;
          }
        }
      } else {
        const ia = cycle.indexOf(anchorA);
        let bx = 0, by = 0, bc = 0;
        for (const nb of atoms[anchorA].neighbors) {
          if (placed[nb.to]) { bx += x[nb.to]; by += y[nb.to]; bc++; }
        }
        const outAng = bc ? Math.atan2(y[anchorA] - by / bc, x[anchorA] - bx / bc) : 0;
        const cx = x[anchorA] + rad * Math.cos(outAng);
        const cy = y[anchorA] + rad * Math.sin(outAng);
        const startAng = outAng + Math.PI;
        for (let t = 0; t < k; t++) {
          const node = cycle[(ia + t) % k];
          if (!placed[node]) {
            const ang = startAng + t * (2 * Math.PI / k);
            x[node] = cx + rad * Math.cos(ang);
            y[node] = cy + rad * Math.sin(ang);
            placed[node] = 1;
          }
        }
      }
    }

    // Place macrocycle bridge paths (atoms with inRing && !inSmallRing) along clean outward circular arcs!
    function placeMacrocycleBridges() {
      let didAny = false;
      const isMacroUnplaced = (u) => !placed[u] && atoms[u].inRing && !inSmallRing[u];
      for (let start = 0; start < N; start++) {
        if (!isMacroUnplaced(start)) continue;
        // Find an endpoint adjacent to a placed anchor atom
        const plNbs = atoms[start].neighbors.map((nb) => nb.to).filter((v) => placed[v]);
        if (!plNbs.length) continue;
        const anchorA = plNbs[0];
        // Walk along unplaced macrocycle ring atoms until reaching another placed anchor B
        const path = [start];
        const visited = new Set([start]);
        let cur = start;
        let anchorB = -1;
        while (path.length < N) {
          const nextMacro = atoms[cur].neighbors
            .map((nb) => nb.to)
            .filter((v) => isMacroUnplaced(v) && !visited.has(v));
          if (nextMacro.length) {
            cur = nextMacro[0];
            visited.add(cur);
            path.push(cur);
            continue;
          }
          const endPl = atoms[cur].neighbors
            .map((nb) => nb.to)
            .filter((v) => placed[v] && v !== anchorA);
          if (endPl.length) anchorB = endPl[0];
          break;
        }
        if (anchorB < 0 || path.length < 2) continue;

        // Compute outward circular arc from anchorA to anchorB of target arc length s = (m+1)*L
        const m = path.length;
        const xA = x[anchorA], yA = y[anchorA];
        const xB = x[anchorB], yB = y[anchorB];
        const dx = xB - xA, dy = yB - yA;
        const dAB = Math.hypot(dx, dy) || L;
        const mx = (xA + xB) / 2, my = (yA + yB) / 2;
        let nx = -dy / dAB, ny = dx / dAB;
        // Pick outward normal away from placed core centroid
        let cxCore = 0, cyCore = 0, cCnt = 0;
        for (let u = 0; u < N; u++) { if (placed[u]) { cxCore += x[u]; cyCore += y[u]; cCnt++; } }
        if (cCnt > 0) {
          cxCore /= cCnt; cyCore /= cCnt;
          if ((mx - cxCore) * nx + (my - cyCore) * ny < 0) { nx = -nx; ny = -ny; }
        }

        const targetS = (m + 1) * L * 0.96;
        const ratio = Math.max(1.06, targetS / Math.max(dAB, 1));
        // Solve (phi/2)/sin(phi/2) = ratio for phi in (0.4, 1.72*pi)
        let lo = 0.4, hi = 1.72 * Math.PI;
        for (let it = 0; it < 20; it++) {
          const mid = (lo + hi) / 2;
          const val = (mid / 2) / Math.max(1e-6, Math.sin(mid / 2));
          if (val < ratio) lo = mid; else hi = mid;
        }
        const phi = (lo + hi) / 2;
        const R = dAB / (2 * Math.max(1e-6, Math.sin(phi / 2)));
        const dCenter = -R * Math.cos(phi / 2);
        const cx = mx + nx * dCenter;
        const cy = my + ny * dCenter;
        const angA = Math.atan2(yA - cy, xA - cx);
        const angB = Math.atan2(yB - cy, xB - cx);

        // Pick sweep direction whose midpoint lies on the outward (+nx, +ny) side
        let dCCW = angB - angA;
        while (dCCW <= 0) dCCW += 2 * Math.PI;
        const dCW = dCCW - 2 * Math.PI;
        const midCCW = angA + dCCW / 2;
        const midCW = angA + dCW / 2;
        const dotCCW = ((cx + R * Math.cos(midCCW)) - mx) * nx + ((cy + R * Math.sin(midCCW)) - my) * ny;
        const dotCW = ((cx + R * Math.cos(midCW)) - mx) * nx + ((cy + R * Math.sin(midCW)) - my) * ny;
        const sweep = dotCCW >= dotCW ? dCCW : dCW;

        for (let k = 0; k < m; k++) {
          const ang = angA + sweep * ((k + 1) / (m + 1));
          const u = path[k];
          x[u] = cx + R * Math.cos(ang);
          y[u] = cy + R * Math.sin(ang);
          placed[u] = 1;
        }
        didAny = true;
      }
      return didAny;
    }

    // Place seed (first ring if any, else atom 0)
    if (rings.length) {
      placeRing(rings[0]);
    } else {
      x[0] = 0; y[0] = 0; placed[0] = 1;
    }

    // Iteratively place remaining small rings, macrocycle bridges, then pendant chains
    let progress = true;
    let guard = 0;
    while (progress && guard++ < N + rings.length + 14) {
      progress = false;
      // 1. Place any small ring sharing >=2 placed atoms, then 1 placed atom
      for (const r of rings) {
        const pl = r.filter((u) => placed[u]);
        if (pl.length >= 2 && pl.length < r.length) {
          let a = -1, b = -1;
          for (let i = 0; i < r.length; i++) {
            const u = r[i], v = r[(i + 1) % r.length];
            if (placed[u] && placed[v]) { a = u; b = v; break; }
          }
          placeRing(r, a >= 0 ? a : pl[0], b);
          progress = true;
        }
      }
      if (progress) continue;
      for (const r of rings) {
        const pl = r.filter((u) => placed[u]);
        if (pl.length === 1 && r.length > 1) {
          placeRing(r, pl[0], -1);
          progress = true;
        }
      }
      if (progress) continue;
      // 2. Place any macrocycle bridges spanning two placed small-ring anchors!
      if (placeMacrocycleBridges()) { progress = true; continue; }
      // 3. Place unplaced neighbors of placed atoms; IMMEDIATELY break back to Step 1
      //    as soon as any unplaced atom belonging to a small ring is placed (fixes biphenyl/diphenyl ether/etc.!)
      for (let pass = 0; pass < 2 && !progress; pass++) {
        for (let u = 0; u < N; u++) {
          if (!placed[u]) continue;
          const unpl = atoms[u].neighbors
            .map((nb) => nb.to)
            .filter((v) => !placed[v] && (pass === 1 || !(atoms[v].inRing && !inSmallRing[v])));
          if (!unpl.length) continue;
          const plNbs = atoms[u].neighbors.map((nb) => nb.to).filter((v) => placed[v]);
          let hitNewRing = false;

          // Separate backbone continuations (deg > 1) from terminal leaves (deg === 1, e.g. F/Cl/Br/=O/-CH3)
          const heavy = unpl.filter((v) => atoms[v].neighbors.length > 1);
          const leaves = unpl.filter((v) => atoms[v].neighbors.length <= 1);
          const ordered = [];
          if (unpl.length === 3 && heavy.length === 1 && leaves.length === 2) {
            // Classic -CF2- / -C(Me)2- chain unit: backbone straight ahead, 2 leaves perpendicular (+90/-90)!
            ordered.push({ v: leaves[0], angOff: -Math.PI / 2 });
            ordered.push({ v: heavy[0], angOff: 0 });
            ordered.push({ v: leaves[1], angOff: Math.PI / 2 });
          } else if (unpl.length === 3 && heavy.length === 2 && leaves.length === 1) {
            // Bulky tertiary/quaternary junction: space two heavy branches wide (+/-75 deg), leaf straight
            ordered.push({ v: heavy[0], angOff: -Math.PI * 0.42 });
            ordered.push({ v: leaves[0], angOff: 0 });
            ordered.push({ v: heavy[1], angOff: Math.PI * 0.42 });
          } else if (unpl.length === 3) {
            ordered.push({ v: unpl[0], angOff: -Math.PI / 2 });
            ordered.push({ v: unpl[1], angOff: 0 });
            ordered.push({ v: unpl[2], angOff: Math.PI / 2 });
          } else if (unpl.length === 2) {
            ordered.push({ v: unpl[0], angOff: -Math.PI / 3 });
            ordered.push({ v: unpl[1], angOff: Math.PI / 3 });
          } else {
            const hasTrip = atoms[u].neighbors.some((nb) => nb.order === 3);
            const zig = (plNbs.length === 1 && !hasTrip) ? (depth[u] % 2 === 0 ? 0.52 : -0.52) : 0;
            unpl.forEach((v, idx) => {
              const off = unpl.length === 1 ? zig : (idx - (unpl.length - 1) / 2) * (Math.PI * 0.45);
              ordered.push({ v, angOff: off });
            });
          }

          let baseAng = 0;
          if (plNbs.length === 1) {
            baseAng = Math.atan2(y[u] - y[plNbs[0]], x[u] - x[plNbs[0]]);
          } else if (plNbs.length >= 2) {
            let sx = 0, sy = 0;
            for (const v of plNbs) {
              const dx = x[v] - x[u], dy = y[v] - y[u], dl = Math.hypot(dx, dy) || 1;
              sx += dx / dl; sy += dy / dl;
            }
            baseAng = Math.atan2(-sy, -sx);
          }

          ordered.forEach(({ v, angOff }) => {
            x[v] = x[u] + L * Math.cos(baseAng + angOff);
            y[v] = y[u] + L * Math.sin(baseAng + angOff);
            placed[v] = 1;
            depth[v] = depth[u] + 1;
            if (inSmallRing[v]) hitNewRing = true;
          });
          progress = true;
          if (hitNewRing) break;
        }
      }
    }

    // Smooth force relaxation: preserve small rigid rings, relax macrocycle & pendant substituents cleanly
    for (let it = 0; it < 48; it++) {
      const fx = new Float64Array(N), fy = new Float64Array(N);
      for (let i = 0; i < N; i++) {
        for (let j = i + 1; j < N; j++) {
          const dx = x[j] - x[i], dy = y[j] - y[i];
          const d = Math.hypot(dx, dy) || 0.1;
          const minD = (inSmallRing[i] || inSmallRing[j]) ? L * 0.96 : L * 1.04;
          if (d < minD) {
            const rep = (minD - d) * 0.24 / d;
            fx[i] -= dx * rep; fy[i] -= dy * rep;
            fx[j] += dx * rep; fy[j] += dy * rep;
          }
        }
      }
      for (const b of bonds) {
        const dx = x[b.v] - x[b.u], dy = y[b.v] - y[b.u];
        const d = Math.hypot(dx, dy) || 0.1;
        const pull = (d - L) * 0.22 / d;
        fx[b.u] += dx * pull; fy[b.u] += dy * pull;
        fx[b.v] -= dx * pull; fy[b.v] -= dy * pull;
      }
      for (let i = 0; i < N; i++) {
        if (!inSmallRing[i]) {
          x[i] += Math.max(-8, Math.min(8, fx[i]));
          y[i] += Math.max(-8, Math.min(8, fy[i]));
        }
      }
    }

    let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
    for (let i = 0; i < N; i++) {
      if (x[i] < minX) minX = x[i]; if (x[i] > maxX) maxX = x[i];
      if (y[i] < minY) minY = y[i]; if (y[i] > maxY) maxY = y[i];
    }
    const pad = 28;
    const vw = Math.max(200, (maxX - minX) + pad * 2);
    const vh = Math.max(150, (maxY - minY) + pad * 2);
    const ox = (vw - (maxX - minX)) / 2 - minX;
    const oy = (vh - (maxY - minY)) / 2 - minY;

    // Map each ring bond to its containing small ring centroid so double/aromatic inner lines always face INWARD
    const ringCentroids = rings.map((r) => {
      let rx = 0, ry = 0;
      for (const u of r) { rx += x[u]; ry += y[u]; }
      return { set: new Set(r), cx: rx / r.length + ox, cy: ry / r.length + oy };
    });

    let svgBonds = "";
    for (const b of bonds) {
      const x1 = x[b.u] + ox, y1 = y[b.u] + oy, x2 = x[b.v] + ox, y2 = y[b.v] + oy;
      const dx = x2 - x1, dy = y2 - y1, d = Math.hypot(dx, dy) || 1;
      let nx = -dy / d, ny = dx / d;
      const mx = (x1 + x2) / 2, my = (y1 + y2) / 2;
      const hostRing = ringCentroids.find((rc) => rc.set.has(b.u) && rc.set.has(b.v));
      if (hostRing && (hostRing.cx - mx) * nx + (hostRing.cy - my) * ny < 0) {
        nx = -nx; ny = -ny;
      }
      if (b.order === 2) {
        if (hostRing) {
          const o = 4.4, trim = 0.14;
          const ix1 = x1 + dx * trim + nx * o, iy1 = y1 + dy * trim + ny * o;
          const ix2 = x2 - dx * trim + nx * o, iy2 = y2 - dy * trim + ny * o;
          svgBonds += `<line x1="${x1.toFixed(1)}" y1="${y1.toFixed(1)}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="#1e293b" stroke-width="1.7" stroke-linecap="round"/>` +
            `<line x1="${ix1.toFixed(1)}" y1="${iy1.toFixed(1)}" x2="${ix2.toFixed(1)}" y2="${iy2.toFixed(1)}" stroke="#1e293b" stroke-width="1.5" stroke-linecap="round"/>`;
        } else {
          const o = 2.6;
          svgBonds += `<line x1="${(x1+nx*o).toFixed(1)}" y1="${(y1+ny*o).toFixed(1)}" x2="${(x2+nx*o).toFixed(1)}" y2="${(y2+ny*o).toFixed(1)}" stroke="#1e293b" stroke-width="1.6"/>` +
            `<line x1="${(x1-nx*o).toFixed(1)}" y1="${(y1-ny*o).toFixed(1)}" x2="${(x2-nx*o).toFixed(1)}" y2="${(y2-ny*o).toFixed(1)}" stroke="#1e293b" stroke-width="1.6"/>`;
        }
      } else if (b.order === 3) {
        const o = 3.2;
        svgBonds += `<line x1="${x1.toFixed(1)}" y1="${y1.toFixed(1)}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="#1e293b" stroke-width="1.5"/>` +
          `<line x1="${(x1+nx*o).toFixed(1)}" y1="${(y1+ny*o).toFixed(1)}" x2="${(x2+nx*o).toFixed(1)}" y2="${(y2+ny*o).toFixed(1)}" stroke="#1e293b" stroke-width="1.4"/>` +
          `<line x1="${(x1-nx*o).toFixed(1)}" y1="${(y1-ny*o).toFixed(1)}" x2="${(x2-nx*o).toFixed(1)}" y2="${(y2-ny*o).toFixed(1)}" stroke="#1e293b" stroke-width="1.4"/>`;
      } else if (b.order === 4) {
        const o = 4.2, trim = 0.14;
        const ix1 = x1 + dx * trim + nx * o, iy1 = y1 + dy * trim + ny * o;
        const ix2 = x2 - dx * trim + nx * o, iy2 = y2 - dy * trim + ny * o;
        svgBonds += `<line x1="${x1.toFixed(1)}" y1="${y1.toFixed(1)}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="#1e293b" stroke-width="1.7" stroke-linecap="round"/>` +
          `<line x1="${ix1.toFixed(1)}" y1="${iy1.toFixed(1)}" x2="${ix2.toFixed(1)}" y2="${iy2.toFixed(1)}" stroke="#0e5a6d" stroke-width="1.25" stroke-dasharray="3.2,2.4" stroke-linecap="round"/>`;
      } else {
        svgBonds += `<line x1="${x1.toFixed(1)}" y1="${y1.toFixed(1)}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="#1e293b" stroke-width="1.7" stroke-linecap="round"/>`;
      }
    }

    let svgAtoms = "";
    for (let i = 0; i < N; i++) {
      const a = atoms[i];
      if (a.elem === "C" && a.neighbors.length >= 2 && a.charge === 0) continue;
      if (a.elem === "C" && a.neighbors.length === 1 && N > 4 && a.charge === 0) continue;
      const cx = x[i] + ox, cy = y[i] + oy;
      let lbl = a.elem;
      if (a.implicitH > 0) lbl += "H" + (a.implicitH > 1 ? a.implicitH : "");
      if (a.charge > 0) lbl += (a.charge > 1 ? a.charge : "") + "+";
      if (a.charge < 0) lbl += (a.charge < -1 ? -a.charge : "") + "-";
      const col = ATOM_COLORS[a.elem] || "#0f242d";
      const bw = Math.max(14, lbl.length * 8.2);
      svgAtoms += `<rect x="${(cx - bw/2).toFixed(1)}" y="${(cy - 8).toFixed(1)}" width="${bw.toFixed(1)}" height="16" rx="4" fill="#ffffff"/>` +
        `<text x="${cx.toFixed(1)}" y="${(cy + 4.5).toFixed(1)}" text-anchor="middle" font-size="12.5" font-weight="700" font-family="Helvetica, Arial, sans-serif" fill="${col}">${lbl}</text>`;
    }

    return `<svg viewBox="0 0 ${vw.toFixed(1)} ${vh.toFixed(1)}" xmlns="http://www.w3.org/2000/svg"><rect width="${vw.toFixed(1)}" height="${vh.toFixed(1)}" fill="#ffffff"/>${svgBonds}${svgAtoms}</svg>`;
  }

  // ==================== COMPACT GBDT INFERENCE + LOCAL ATTRIBUTION ====================
  function predictOffline(smi, model) {
    if (!model) throw new Error("Offline GBDT model not loaded.");
    const ex = extractFeatures(smi);
    const x = ex.features;
    let margin = model.init_logit;
    const contrib = new Float64Array(x.length);
    const lr = model.learning_rate;

    for (const tree of model.trees) {
      // Compact tree format: [feat[], thresh[], left[], right[], value[]]
      const [feat, thresh, left, right, val] = tree;
      let node = 0;
      while (left[node] !== -1) {
        const f = feat[node];
        const nextNode = x[f] <= thresh[node] ? left[node] : right[node];
        // Saabas local feature attribution: change in expected node value along decision path
        contrib[f] += lr * (val[nextNode] - val[node]);
        node = nextNode;
      }
      margin += lr * val[node];
    }

    const prob = 1.0 / (1.0 + Math.exp(-Math.max(-20, Math.min(20, margin))));
    const threshold = model.threshold || 0.581;
    const pred = prob >= threshold ? 1 : 0;

    // Approximate Tanimoto AD against compact 128-bit dev reference sample (4 packed 32-bit ints per dev mol)
    let maxSim = 0;
    let bestRefIdx = -1;
    let rfP03 = 0, rfN03 = 0, rfP05 = 0, rfN05 = 0;
    const qWords = new Uint32Array(4);
    let qPop = 0;
    for (let k = 0; k < 128; k++) {
      if (ex.fp128[k]) {
        qWords[k >>> 5] |= (1 << (k & 31)) >>> 0;
        qPop++;
      }
    }
    function popcnt32(v) {
      v = v - ((v >>> 1) & 0x55555555);
      v = (v & 0x33333333) + ((v >>> 2) & 0x33333333);
      return (((v + (v >>> 4)) & 0x0f0f0f0f) * 0x01010101) >>> 24;
    }

    const refs = model.dev_refs || [];
    const topNeighbors = [];
    for (let r = 0; r < refs.length; r++) {
      const [w0, w1, w2, w3, lbl, isRf, rIdx] = refs[r];
      const inter = popcnt32(qWords[0] & w0) + popcnt32(qWords[1] & w1) + popcnt32(qWords[2] & w2) + popcnt32(qWords[3] & w3);
      const rPop = popcnt32(w0) + popcnt32(w1) + popcnt32(w2) + popcnt32(w3);
      const union = qPop + rPop - inter;
      const sim = union > 0 ? inter / union : 0;
      if (sim > maxSim) { maxSim = sim; bestRefIdx = rIdx; }
      if (ex.isRingF && isRf) {
        if (sim >= 0.30) { if (lbl === 1) rfP03++; else rfN03++; }
        if (sim >= 0.50) { if (lbl === 1) rfP05++; else rfN05++; }
      }
      if (topNeighbors.length < 5 || sim > topNeighbors[topNeighbors.length - 1].similarity) {
        topNeighbors.push({ index: rIdx, similarity: sim, label: lbl, tier: isRf ? "Ring-F Dev" : "Dev", smiles: "" });
        topNeighbors.sort((a, b) => b.similarity - a.similarity);
        if (topNeighbors.length > 5) topNeighbors.pop();
      }
    }

    // Aggregate top local feature attributions (group CFP bits cleanly with descriptors)
    const shapItems = [];
    for (let f = 0; f < ex.featureNames.length; f++) {
      if (Math.abs(contrib[f]) < 1e-4) continue;
      const fname = ex.featureNames[f];
      shapItems.push({
        feature: fname,
        shap: contrib[f],
        smarts: fname.startsWith("CFP_") ? "r=2 圆形分子子结构位" : "分子图理化/官能团描述符",
      });
    }
    shapItems.sort((a, b) => Math.abs(b.shap) - Math.abs(a.shap));

    const adStatus = maxSim >= 0.30 ? "AD-in" : "AD-out";
    const tdist = Math.abs(prob - threshold);
    const flags = [];
    if (adStatus === "AD-out") flags.push("ad_out");
    if (tdist < 0.05) flags.push("near_threshold");
    const reviewTier = adStatus === "AD-out" ? (prob >= 0.80 ? 3 : 4) : (prob >= 0.80 ? (flags.length ? 2 : 1) : 4);

    return {
      mode: "browser_offline_gbdt",
      model_version: model.version,
      model_metrics: model.metrics,
      input_smiles: smi,
      canonical_smiles: smi.trim(),
      formula: ex.formula,
      probability: prob,
      decision_threshold: threshold,
      prediction: pred,
      threshold_distance: tdist,
      ad_similarity: maxSim,
      ad_status: adStatus,
      review_tier: reviewTier,
      flags,
      ring_f: {
        is_ring_f: ex.isRingF,
        p03: rfP03, g03: rfN03, both03: rfP03 > 0 && rfN03 > 0,
        p05: rfP05, g05: rfN05, both05: rfP05 > 0 && rfN05 > 0,
      },
      svg: renderSmiles2DSvg(ex.graph),
      descriptors: ex.descriptors,
      functional_groups: ex.functionalGroups,
      top_shap: shapItems.slice(0, 12),
      atom_shap: estimateAtomShap(ex.graph, shapItems.slice(0, 12)),
      similar_compounds: topNeighbors,
    };
  }

  // ==================== ATOM-LEVEL SHAP PROJECTION (Chemically Grounded & Substructure-Aware) ====================
  function estimateAtomShap(smiOrGraph, shapList) {
    const graph = typeof smiOrGraph === "string" ? parseSmilesSingle(smiOrGraph) : smiOrGraph;
    const { atoms } = graph;
    const N = atoms.length;
    if (!N) return [];
    const scores = new Float64Array(N);
    const items = Array.isArray(shapList) ? shapList : [];

    const isHal = (el) => el === "F" || el === "Cl" || el === "Br" || el === "I";
    const isPolar = (el) => el === "O" || el === "N";
    const isCarbonylC = (i) => atoms[i].elem === "C" && atoms[i].neighbors.some((nb) => nb.order === 2 && atoms[nb.to].elem === "O");
    const isCarbonylO = (i) => atoms[i].elem === "O" && atoms[i].neighbors.some((nb) => nb.order === 2 && atoms[nb.to].elem === "C");
    const isQuatC = (i) => atoms[i].elem === "C" && atoms[i].neighbors.filter((nb) => atoms[nb.to].elem === "C").length >= 3 && atoms[i].neighbors.length >= 4;
    const isRingJunction = (i) => atoms[i].inRing && atoms[i].neighbors.filter((nb) => atoms[nb.to].inRing).length >= 3;

    // Helper: distribute feature SHAP `val` across matched atom indices (scaled inversely by sqrt(count) so specific motifs stand out sharply)
    function distribute(indices, val, gain = 1.0) {
      if (!indices.length) return;
      const w = (val * gain) / Math.pow(indices.length, 0.55);
      for (const idx of indices) scores[idx] += w;
    }

    for (const item of items) {
      const f = String(item.feature || "");
      const v = Number(item.shap) || 0;
      if (Math.abs(v) < 1e-4) continue;

      if (f === "LogP") {
        if (v > 0) {
          // High lipophilicity raising risk: distribute gently across hydrophobic atoms ONLY (never polar O/N or carbonyl C=O)
          const lipo = [];
          for (let i = 0; i < N; i++) {
            const a = atoms[i];
            if (isHal(a.elem) || a.elem === "S") lipo.push(i);
            else if (a.elem === "C" && !isCarbonylC(i) && !a.neighbors.some((nb) => isPolar(atoms[nb.to].elem))) lipo.push(i);
          }
          distribute(lipo, v, 0.52);
        } else {
          // Low lipophilicity lowering risk: localize strongly to polar O/N (and mildly to polar-bonded C)
          const pol = [], adj = [];
          for (let i = 0; i < N; i++) {
            if (isPolar(atoms[i].elem)) pol.push(i);
            else if (atoms[i].elem === "C" && atoms[i].neighbors.some((nb) => isPolar(atoms[nb.to].elem))) adj.push(i);
          }
          if (pol.length) {
            distribute(pol, v, 1.15);
            distribute(adj, v, 0.30);
          } else {
            // Non-polar small hydrocarbon with low LogP
            distribute(Array.from({ length: N }, (_, k) => k), v, 0.45);
          }
        }
      } else if (f === "NumHalogens" || f === "HalogenFrac" || f === "NumF" || f === "NumCl" || f === "NumBr" || f === "NumI" || f === "RingFCount" || f === "CF2_CF3_Count" || f === "AromaticClBrCount" || f === "FP_134" || f === "FP_107") {
        // Only localize to actual halogen atoms (and ipso-C for FP_107); absent halogens (0 hits) are molecule-level absence and do not paint arbitrary carbons!
        const hals = [], ipso = [];
        for (let i = 0; i < N; i++) {
          const a = atoms[i];
          const match = (f === "NumF" || f === "RingFCount" || f === "CF2_CF3_Count") ? a.elem === "F"
            : (f === "NumCl" ? a.elem === "Cl" : (f === "NumBr" ? a.elem === "Br" : (f === "NumI" ? a.elem === "I" : isHal(a.elem))));
          if (match) {
            hals.push(i);
            for (const nb of a.neighbors) ipso.push(nb.to);
          }
        }
        if (hals.length) {
          distribute(hals, v, 1.35);
          distribute([...new Set(ipso)], v, f === "FP_107" ? 0.80 : 0.35);
        }
      } else if (f === "FP_154" || f === "FG_Carbonyl" || f === "FG_CarboxylicAcid" || f === "FG_Ester" || f === "FG_Amide") {
        // Carbonyl C=O exact motif
        const hits = [];
        for (let i = 0; i < N; i++) {
          if (isCarbonylC(i) || isCarbonylO(i)) hits.push(i);
        }
        distribute(hits, v, 1.45);
      } else if (f === "FP_66") {
        // Quaternary carbon [#6]~[#6](~[#6])(~[#6])~*
        const hits = [];
        for (let i = 0; i < N; i++) if (isQuatC(i)) hits.push(i);
        distribute(hits, v, 1.45);
      } else if (f === "FP_112") {
        // Any 4-connected heavy atom *~*(~*)(~*)~*
        const hits = [];
        for (let i = 0; i < N; i++) if (atoms[i].neighbors.length >= 4) hits.push(i);
        distribute(hits, v, 1.30);
      } else if (f === "FP_105") {
        // Fused ring bridgehead *@*(@*)@*
        const hits = [];
        for (let i = 0; i < N; i++) if (isRingJunction(i)) hits.push(i);
        distribute(hits, v, 1.45);
      } else if (f === "FP_101" || f === "FP_145" || f === "FP_163" || f === "AromaticAtoms" || f === "AromaticRingsEst" || f === "NumAromaticRings" || f === "NumAromaticBonds") {
        const hits = [];
        for (let i = 0; i < N; i++) {
          if (f.includes("Aromatic") ? atoms[i].aromatic : atoms[i].inRing) hits.push(i);
        }
        distribute(hits, v, 0.72);
      } else if (f === "TPSA" || f === "NumO" || f === "NumN" || f === "NumHDonors" || f === "NumHAcceptors" || f === "HetFrac" || f.startsWith("FG_")) {
        const pol = [];
        for (let i = 0; i < N; i++) if (isPolar(atoms[i].elem) || atoms[i].elem === "S" || atoms[i].elem === "P") pol.push(i);
        if (v < 0 && pol.length) {
          // Polar atoms actively reducing PBT risk (high TPSA / polar functional groups)
          distribute(pol, v, 1.25);
        } else if (v > 0 && f !== "TPSA") {
          distribute(pol, v, 0.85);
        } else if (v > 0 && f === "TPSA") {
          // Positive TPSA SHAP means LOW polarity (absence of polar surface) raises risk -> subtle boost on nonpolar ring/branched carbons, NEVER on O/N!
          const nonpol = [];
          for (let i = 0; i < N; i++) if (atoms[i].elem === "C" && !isCarbonylC(i) && !atoms[i].neighbors.some((nb) => isPolar(atoms[nb.to].elem))) nonpol.push(i);
          distribute(nonpol, v, 0.30);
        }
      } else if (f === "BertzCT" || f === "Complexity" || f === "MolWt" || f === "ExactMolWt" || f === "HeavyAtomCount" || f === "RingAtoms" || f === "NumRings") {
        const hubs = [];
        for (let i = 0; i < N; i++) if (atoms[i].inRing || atoms[i].neighbors.length >= 3) hubs.push(i);
        distribute(hubs.length ? hubs : Array.from({ length: N }, (_, k) => k), v, 0.40);
      }
    }

    let maxAbs = 0;
    for (let i = 0; i < N; i++) {
      const a = Math.abs(scores[i]);
      if (a > maxAbs) maxAbs = a;
    }
    if (maxAbs < 1e-6) {
      for (let i = 0; i < N; i++) {
        const a = atoms[i];
        scores[i] = isHal(a.elem) ? 0.85 : (isPolar(a.elem) ? -0.60 : (a.aromatic ? 0.35 : 0.0));
      }
      maxAbs = 1.0;
    }
    return Array.from(scores, (val) => +(val / maxAbs).toFixed(3));
  }

  return {
    parseSmilesSingle,
    extractFeatures,
    renderSmiles2DSvg,
    estimateAtomShap,
    predictOffline,
  };
});
