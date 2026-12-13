/* HelixForge Visualization & 3D Molecular Engine (WebGL 3Dmol + Local Canvas Fallback) */

const BioViz = (() => {
  const AA_COLORS = {
    A: "#2A6F6F", V: "#2A6F6F", I: "#2A6F6F", L: "#2A6F6F", M: "#2A6F6F", F: "#1D4E4E", W: "#1D4E4E", P: "#6A5B8E",
    G: "#7A827E", S: "#3A8767", T: "#3A8767", C: "#C48A1A", Y: "#2B8A82", N: "#3A8767", Q: "#3A8767",
    D: "#C1652F", E: "#C1652F", K: "#326B96", R: "#265578", H: "#7D5BA6",
    "-": "#8B8D89",
  };
  const NT_COLORS = { A: "#2E856E", T: "#C1652F", U: "#C1652F", C: "#2A6F6F", G: "#C48A1A" };
  const ELEM_COLORS = { C: "#94a3b8", N: "#38bdf8", O: "#f43f5e", S: "#fbbf24", P: "#f97316", H: "#e2e8f0" };
  const ELEM_RADII = { C: 0.72, N: 0.68, O: 0.65, S: 0.95, P: 0.95, H: 0.42 };
  const PALETTE = ["#2A6F6F", "#C1652F", "#326B96", "#7D5BA6", "#4F7D4A", "#B88424", "#9E4F6C"];

  function plddtColor(score) {
    if (score >= 90) return "#0053d6";
    if (score >= 70) return "#65cbf3";
    if (score >= 50) return "#ffdb13";
    return "#ff7d45";
  }

  function hslColor(t) {
    return `hsl(${Math.round(t * 270)}, 72%, 48%)`;
  }

  function clearEl(el) {
    while (el.firstChild) el.removeChild(el.firstChild);
  }

  /* Theme parity: canvas charts repaint from live CSS tokens. */
  const redrawRegistry = new Map();

  function cssToken(name, fallback) {
    try {
      const v = getComputedStyle(document.documentElement).getPropertyValue(name).trim();
      return v || fallback;
    } catch (_) {
      return fallback;
    }
  }

  function hexToRgb(hex) {
    const h = String(hex || "").replace("#", "").trim();
    if (h.length === 3) return [parseInt(h[0] + h[0], 16), parseInt(h[1] + h[1], 16), parseInt(h[2] + h[2], 16)];
    if (h.length >= 6) return [parseInt(h.slice(0, 2), 16), parseInt(h.slice(2, 4), 16), parseInt(h.slice(4, 6), 16)];
    return [78, 154, 147];
  }

  function heatRamp() {
    return [
      hexToRgb(cssToken("--heat-lo", "#E6F0EE")),
      hexToRgb(cssToken("--heat-mid", "#4E9A93")),
      hexToRgb(cssToken("--heat-hi", "#144A47")),
    ];
  }

  function rampColor(t, ramp) {
    const x = Math.max(0, Math.min(1, t));
    const [a, b, c] = ramp;
    const lo = x < 0.5 ? a : b;
    const hi = x < 0.5 ? b : c;
    const k = x < 0.5 ? x * 2 : (x - 0.5) * 2;
    return [
      Math.round(lo[0] + (hi[0] - lo[0]) * k),
      Math.round(lo[1] + (hi[1] - lo[1]) * k),
      Math.round(lo[2] + (hi[2] - lo[2]) * k),
    ];
  }

  if (typeof window !== "undefined") {
    window.addEventListener("hf:theme", () => {
      redrawRegistry.forEach((fn, el) => {
        if (!el || !el.isConnected) {
          redrawRegistry.delete(el);
          return;
        }
        try {
          fn();
        } catch (_) {}
      });
    });
  }

  function escSvg(s) {
    return String(s ?? "").replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
  }

  /* 1. Hybrid WebGL (3Dmol.js) + Offline Canvas 3D Molecular Viewer */
  class Bio3DViewer {
    constructor(containerEl) {
      this.container = containerEl;
      this.use3Dmol = typeof window.$3Dmol !== "undefined";
      this.glViewer = null;
      this.canvas = null;
      this.ctx = null;

      this.structure = null;
      this.pockets = [];
      this.style = "cartoon";
      this.colorMode = "plddt";
      this.bgColor = "#0B1011";
      this.rotX = 0.35;
      this.rotY = 0.55;
      this.zoom = 1.0;
      this.spinning = false;
      this.showSurface = false;
      this.selectedChain = null;
      this.selectedResidues = new Set();
      this.measurePair = [];
      this.center = { x: 0, y: 0, z: 0 };
      this.radius = 20;
      this._dragging = false;
      this._last = { x: 0, y: 0 };

      this._initBackend();
    }

    _initBackend() {
      clearEl(this.container);
      if (this.use3Dmol) {
        const div = document.createElement("div");
        div.style.cssText = "width:100%;height:100%;position:relative;";
        this.container.appendChild(div);
        this.glViewer = window.$3Dmol.createViewer(div, { backgroundColor: this.bgColor });
      } else {
        const canvas = document.createElement("canvas");
        canvas.width = 620;
        canvas.height = 410;
        canvas.style.cssText = "width:100%;height:100%;display:block;cursor:grab;";
        this.container.appendChild(canvas);
        this.canvas = canvas;
        this.ctx = canvas.getContext("2d");
        this._bindCanvasEvents();
        this._animLoop();
      }
    }

    _bindCanvasEvents() {
      this.canvas.addEventListener("mousedown", (e) => {
        this._dragging = true;
        this._last = { x: e.clientX, y: e.clientY };
      });
      window.addEventListener("mouseup", () => { this._dragging = false; });
      window.addEventListener("mousemove", (e) => {
        if (!this._dragging) return;
        const dx = e.clientX - this._last.x;
        const dy = e.clientY - this._last.y;
        this._last = { x: e.clientX, y: e.clientY };
        this.rotY += dx * 0.01;
        this.rotX += dy * 0.01;
        this.render();
      });
      this.canvas.addEventListener("wheel", (e) => {
        e.preventDefault();
        this.zoom = Math.max(0.25, Math.min(4.5, this.zoom * (e.deltaY > 0 ? 0.92 : 1.08)));
        this.render();
      }, { passive: false });
    }

    _animLoop() {
      if (!this.use3Dmol && this.spinning && this.structure) {
        this.rotY += 0.015;
        this.render();
      }
      if (!this.use3Dmol) requestAnimationFrame(() => this._animLoop());
    }

    setStructure(data) {
      this.structure = data;
      this.pockets = [];
      this.selectedChain = null;
      this.selectedResidues.clear();
      this.measurePair = [];

      if (this.use3Dmol && this.glViewer && data.pdb_text) {
        this.glViewer.clear();
        this.glViewer.removeAllSurfaces();
        this.glViewer.removeAllShapes();
        this.glViewer.addModel(data.pdb_text, "pdb");
        this._apply3DmolStyle();
        this.glViewer.zoomTo();
        this.glViewer.render();
        return;
      }

      const pts = data.atoms && data.atoms.length ? data.atoms : data.backbone || [];
      if (!pts.length) return;
      let sx = 0, sy = 0, sz = 0;
      for (const p of pts) { sx += p.x; sy += p.y; sz += p.z; }
      this.center = { x: sx / pts.length, y: sy / pts.length, z: sz / pts.length };
      let maxD = 1;
      for (const p of pts) {
        const d = Math.hypot(p.x - this.center.x, p.y - this.center.y, p.z - this.center.z);
        if (d > maxD) maxD = d;
      }
      this.radius = maxD;
      this.zoom = 1.0;
      this.render();
    }

    showPockets(pockets) {
      this.pockets = pockets || [];
      if (this.use3Dmol && this.glViewer) {
        this.glViewer.removeAllShapes();
        this.pockets.slice(0, 4).forEach((pk, idx) => {
          const [x, y, z] = pk.centroid;
          this.glViewer.addSphere({
            center: { x, y, z },
            radius: Math.max(2.2, Math.min(5.0, Math.cbrt(pk.volume_a3) * 0.45)),
            color: idx === 0 ? "#2A6F6F" : "#C1652F",
            opacity: 0.48,
          });
        });
        this.glViewer.render();
      } else {
        this.render();
      }
    }

    _apply3DmolStyle() {
      if (!this.glViewer) return;
      const v = this.glViewer;
      v.setBackgroundColor(this.bgColor);
      v.setStyle({}, {});
      v.removeAllSurfaces();

      let colorSpec = {};
      if (this.colorMode === "plddt") {
        colorSpec = { colorfunc: (atom) => plddtColor(atom.b ?? 75) };
      } else if (this.colorMode === "ss") {
        colorSpec = { colorscheme: "ssPyMol" };
      } else if (this.colorMode === "rainbow") {
        colorSpec = { color: "spectrum" };
      } else if (this.colorMode === "chain") {
        colorSpec = { colorscheme: "chain" };
      } else {
        colorSpec = { colorscheme: "Jmol" };
      }

      const sel = this.selectedChain ? { chain: this.selectedChain } : {};
      if (this.style === "cartoon") {
        v.setStyle(sel, { cartoon: colorSpec });
      } else if (this.style === "ballstick") {
        v.setStyle(sel, { stick: { radius: 0.16, ...colorSpec }, sphere: { scale: 0.28, ...colorSpec } });
      } else if (this.style === "spacefill") {
        v.setStyle(sel, { sphere: colorSpec });
      } else {
        v.setStyle(sel, { line: colorSpec });
      }

      if (this.selectedResidues.size > 0) {
        v.addStyle({ resi: [...this.selectedResidues] }, { stick: { radius: 0.25, color: "#ffffff" } });
      }

      if (this.showSurface) {
        v.addSurface(window.$3Dmol.SurfaceType.SAS, { opacity: 0.65, color: this.colorMode === "plddt" ? "white" : "lightblue" }, sel);
      }
      v.spin(this.spinning ? "y" : false);
      v.render();
    }

    _project(x, y, z, w, h) {
      const dx = x - this.center.x, dy = y - this.center.y, dz = z - this.center.z;
      const cy = Math.cos(this.rotY), sy = Math.sin(this.rotY);
      const cx = Math.cos(this.rotX), sx = Math.sin(this.rotX);
      const x1 = dx * cy - dz * sy;
      const z1 = dx * sy + dz * cy;
      const y2 = dy * cx - z1 * sx;
      const z2 = dy * sx + z1 * cx;
      const fov = this.radius * 3.2;
      const scale = (Math.min(w, h) * 0.42 * this.zoom) / Math.max(this.radius, 1);
      const persp = fov / Math.max(fov - z2, 2);
      return { sx: w / 2 + x1 * scale * persp, sy: h / 2 - y2 * scale * persp, z: z2, scale: scale * persp };
    }

    _getColor(item, idx, total) {
      if (this.selectedResidues.has(item.resseq)) return "#ffffff";
      if (this.colorMode === "plddt") return plddtColor(item.bfactor ?? 75);
      if (this.colorMode === "ss") return item.ss === "H" ? "#f43f5e" : (item.ss === "E" ? "#f59e0b" : "#38bdf8");
      if (this.colorMode === "chain") {
        const chains = this.structure.chains || ["A"];
        return PALETTE[Math.max(0, chains.indexOf(item.chain)) % PALETTE.length];
      }
      if (this.colorMode === "element" && item.elem) return ELEM_COLORS[item.elem] || "#94a3b8";
      return hslColor(idx / Math.max(total - 1, 1));
    }

    render() {
      if (this.use3Dmol) { this._apply3DmolStyle(); return; }
      const ctx = this.ctx;
      const w = this.canvas.width, h = this.canvas.height;
      ctx.fillStyle = this.bgColor;
      ctx.fillRect(0, 0, w, h);
      if (!this.structure) return;

      const atoms = this.structure.atoms || [];
      const bb = this.structure.backbone || [];

      if (this.style === "cartoon" && bb.length > 1) {
        if (this.showSurface) {
          for (const b of bb) {
            if (this.selectedChain && b.chain !== this.selectedChain) continue;
            const p = this._project(b.x, b.y, b.z, w, h);
            ctx.beginPath();
            ctx.arc(p.sx, p.sy, Math.max(6, 2.2 * p.scale), 0, Math.PI * 2);
            ctx.fillStyle = "rgba(73, 160, 155, 0.14)";
            ctx.fill();
          }
        }
        const segs = [];
        for (let i = 0; i < bb.length - 1; i++) {
          const a = bb[i], b = bb[i + 1];
          if (a.chain !== b.chain) continue;
          if (this.selectedChain && a.chain !== this.selectedChain) continue;
          const pa = this._project(a.x, a.y, a.z, w, h);
          const pb = this._project(b.x, b.y, b.z, w, h);
          segs.push({ pa, pb, a, i, z: (pa.z + pb.z) / 2 });
        }
        segs.sort((u, v) => u.z - v.z);
        for (const seg of segs) {
          ctx.beginPath();
          ctx.moveTo(seg.pa.sx, seg.pa.sy);
          ctx.lineTo(seg.pb.sx, seg.pb.sy);
          ctx.strokeStyle = this._getColor(seg.a, seg.i, bb.length);
          ctx.lineWidth = Math.max(2, (seg.a.ss === "H" ? 7 : 4.5) * (seg.pa.scale / 12));
          ctx.lineCap = "round";
          ctx.stroke();
        }
      } else {
        const projAtoms = [];
        for (let i = 0; i < atoms.length; i++) {
          const a = atoms[i];
          if (this.selectedChain && a.chain !== this.selectedChain) continue;
          projAtoms.push({ idx: i, a, p: this._project(a.x, a.y, a.z, w, h) });
        }
        const mapProj = new Map(projAtoms.map((pa) => [pa.idx, pa]));
        if (this.style !== "spacefill" && this.structure.bonds) {
          ctx.lineWidth = this.style === "wireframe" ? 1.4 : 2.1;
          for (const [u, v] of this.structure.bonds) {
            const pu = mapProj.get(u), pv = mapProj.get(v);
            if (!pu || !pv) continue;
            ctx.beginPath();
            ctx.moveTo(pu.p.sx, pu.p.sy);
            ctx.lineTo(pv.p.sx, pv.p.sy);
            ctx.strokeStyle = this._getColor(pu.a, pu.idx, atoms.length);
            ctx.stroke();
          }
        }
        if (this.style !== "wireframe") {
          projAtoms.sort((u, v) => u.p.z - v.p.z);
          for (const item of projAtoms) {
            const rBase = ELEM_RADII[item.a.elem] || 0.7;
            const mult = this.style === "spacefill" ? 1.85 : 0.45;
            const rad = Math.max(1.8, rBase * mult * item.p.scale);
            ctx.beginPath();
            ctx.arc(item.p.sx, item.p.sy, rad, 0, Math.PI * 2);
            ctx.fillStyle = this._getColor(item.a, item.idx, atoms.length);
            ctx.fill();
          }
        }
      }

      for (const pk of this.pockets.slice(0, 3)) {
        const [x, y, z] = pk.centroid;
        const p = this._project(x, y, z, w, h);
        ctx.beginPath();
        ctx.arc(p.sx, p.sy, Math.max(8, 2.8 * p.scale), 0, Math.PI * 2);
        ctx.fillStyle = "rgba(42, 111, 111, 0.35)";
        ctx.fill();
        ctx.strokeStyle = "#49A09B";
        ctx.lineWidth = 1.5;
        ctx.stroke();
      }
    }

    exportPNG() {
      if (this.use3Dmol && this.glViewer) return this.glViewer.pngURI();
      if (this.canvas) return this.canvas.toDataURL("image/png");
      return null;
    }

    runCommand(cmdRaw) {
      const cmd = cmdRaw.trim();
      if (!cmd) return "Empty command.";
      const parts = cmd.toLowerCase().split(/\s+/);
      const op = parts[0];
      if (op === "style" && parts[1]) {
        const map = { cartoon: "cartoon", ribbon: "cartoon", ball: "ballstick", ballstick: "ballstick", sticks: "ballstick", sphere: "spacefill", spacefill: "spacefill", cpk: "spacefill", wire: "wireframe", wireframe: "wireframe" };
        if (map[parts[1]]) { this.style = map[parts[1]]; this.render(); return `Style -> ${this.style}`; }
      }
      if (op === "color" && parts[1]) {
        const map = { plddt: "plddt", bfactor: "plddt", ss: "ss", secondary: "ss", rainbow: "rainbow", chain: "chain", element: "element", cpk: "element" };
        if (map[parts[1]]) { this.colorMode = map[parts[1]]; this.render(); return `Color -> ${this.colorMode}`; }
      }
      if (op === "spin") {
        this.spinning = parts[1] !== "off";
        this.render();
        return `Spin ${this.spinning ? "ON" : "OFF"}`;
      }
      if (op === "surface" || op === "coulombic") {
        this.showSurface = parts[1] !== "off";
        this.render();
        return `Surface ${this.showSurface ? "ON" : "OFF"}`;
      }
      if (op === "bg" && parts[1]) {
        this.bgColor = parts[1] === "white" ? "#FAF9F4" : (parts[1] === "navy" ? "#0b132b" : "#0B1011");
        this.render();
        return `Background -> ${parts[1]}`;
      }
      if (op === "select" && parts[1]) {
        if (parts[1] === "all" || parts[1] === "clear") {
          this.selectedChain = null;
          this.selectedResidues.clear();
          this.render();
          return "Cleared selection.";
        }
        if (parts[1].startsWith(":")) {
          const rest = parts[1].slice(1);
          if (/^[a-z]$/i.test(rest)) {
            this.selectedChain = rest.toUpperCase();
            this.render();
            return `Selected chain ${this.selectedChain}`;
          }
          const nums = rest.split(",").map((x) => parseInt(x, 10)).filter((n) => !isNaN(n));
          this.selectedResidues = new Set(nums);
          this.render();
          return `Highlighted residues: ${[...this.selectedResidues].join(", ")}`;
        }
      }
      if (op === "reset") {
        this.rotX = 0.35; this.rotY = 0.55; this.zoom = 1.0; this.selectedChain = null; this.selectedResidues.clear();
        if (this.use3Dmol && this.glViewer) this.glViewer.zoomTo();
        this.render();
        return "Camera & selection reset.";
      }
      if (op === "help") {
        return "Commands: style [cartoon|ballstick|spacefill|wireframe], color [plddt|ss|rainbow|chain|element], spin [on|off], surface [on|off], bg [black|navy|white], select [:A | :10,20 | all], open <PDB_ID>, kvfinder, reset";
      }
      return `Unknown command '${cmd}'. Type 'help'.`;
    }
  }

  /* 2. Line Chart SVG (Editorial Textbook Style) */
  function renderLineChart(container, seriesList, opts = {}) {
    clearEl(container);
    const w = opts.width || 620, h = opts.height || 228;
    const pad = { l: 50, r: 18, t: 24, b: 32 };
    const iw = w - pad.l - pad.r, ih = h - pad.t - pad.b;

    let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;
    for (const s of seriesList) {
      for (const pt of s.points) {
        if (pt[0] < minX) minX = pt[0];
        if (pt[0] > maxX) maxX = pt[0];
        if (pt[1] < minY) minY = pt[1];
        if (pt[1] > maxY) maxY = pt[1];
      }
    }
    if (opts.minY !== undefined) minY = opts.minY;
    if (opts.maxY !== undefined) maxY = opts.maxY;
    if (minX === maxX) maxX = minX + 1;
    if (minY === maxY) maxY = minY + 1;

    const sx = (x) => pad.l + ((x - minX) / (maxX - minX)) * iw;
    const sy = (y) => pad.t + ih - ((y - minY) / (maxY - minY)) * ih;

    let html = `<svg viewBox="0 0 ${w} ${h}" width="100%" style="max-height:${h}px">`;
    for (let g = 0; g <= 4; g++) {
      const gy = pad.t + (ih * g) / 4;
      const val = (maxY - ((maxY - minY) * g) / 4).toFixed(2);
      html += `<line x1="${pad.l}" y1="${gy}" x2="${w - pad.r}" y2="${gy}" stroke="var(--plot-grid)" stroke-width="1"/>`;
      html += `<text x="${pad.l - 7}" y="${gy + 4}" fill="var(--plot-text)" font-family="var(--mono)" font-size="10" text-anchor="end">${val}</text>`;
    }
    if (opts.refY !== undefined) {
      const ry = sy(opts.refY);
      html += `<line x1="${pad.l}" y1="${ry}" x2="${w - pad.r}" y2="${ry}" stroke="var(--rust)" stroke-dasharray="4 3" stroke-width="1.3"/>`;
    }
    html += `<line x1="${pad.l}" y1="${h - pad.b}" x2="${w - pad.r}" y2="${h - pad.b}" stroke="var(--plot-axis)"/>`;
    html += `<line x1="${pad.l}" y1="${pad.t}" x2="${pad.l}" y2="${h - pad.b}" stroke="var(--plot-axis)"/>`;

    seriesList.forEach((s, idx) => {
      const col = s.color || PALETTE[idx % PALETTE.length];
      const d = s.points.map((pt, i) => `${i === 0 ? "M" : "L"}${sx(pt[0]).toFixed(1)},${sy(pt[1]).toFixed(1)}`).join(" ");
      html += `<path d="${d}" fill="none" stroke="${col}" stroke-width="2.1" stroke-linejoin="round"/>`;
      html += `<rect x="${pad.l + idx * 140}" y="5" width="9" height="9" fill="${col}" rx="2"/>`;
      html += `<text x="${pad.l + idx * 140 + 13}" y="13" fill="var(--ink-soft)" font-family="var(--sans)" font-weight="500" font-size="10.5">${escSvg(s.label)}</text>`;
    });

    if (opts.xLabel) html += `<text x="${w / 2}" y="${h - 6}" fill="var(--plot-text)" font-family="var(--sans)" font-size="10.5" text-anchor="middle">${escSvg(opts.xLabel)}</text>`;
    html += `</svg>`;
    container.innerHTML = html;
  }

  /* 3. Interactive DP Matrix Inspector */
  function renderDPMatrix(container, matrix, tokens1, tokens2, path, cellDetails, onCellClick) {
    if (!matrix || !matrix.length) {
      container.innerHTML = `<div class="viz-empty">DP table omitted for sequences &gt; 2,500 cells.</div>`;
      return;
    }
    const rows = matrix.length, cols = matrix[0].length;
    const cell = Math.max(22, Math.min(34, Math.floor(540 / Math.max(rows, cols))));
    const w = (cols + 1) * cell, h = (rows + 1) * cell;
    const pathSet = new Set((path || []).map(([r, c]) => `${r},${c}`));
    let minV = Infinity, maxV = -Infinity;
    for (const row of matrix) for (const v of row) { if (v < minV) minV = v; if (v > maxV) maxV = v; }
    const span = Math.max(maxV - minV, 1);

    let svg = `<svg width="${w}" height="${h}" viewBox="0 0 ${w} ${h}">`;
    for (let j = 1; j < cols; j++) {
      const lbl = escSvg(String(tokens2[j - 1] || "").slice(0, 4));
      svg += `<text x="${(j + 1.5) * cell}" y="${cell * 0.7}" fill="var(--teal-deep)" font-size="10.5" font-weight="600" font-family="var(--mono)" text-anchor="middle">${lbl}</text>`;
    }
    for (let i = 1; i < rows; i++) {
      const lbl = escSvg(String(tokens1[i - 1] || "").slice(0, 4));
      svg += `<text x="${cell * 0.5}" y="${(i + 1.65) * cell}" fill="var(--rust)" font-size="10.5" font-weight="600" font-family="var(--mono)" text-anchor="middle">${lbl}</text>`;
    }
    for (let i = 0; i < rows; i++) {
      for (let j = 0; j < cols; j++) {
        const val = matrix[i][j];
        const norm = (val - minV) / span;
        const onPath = pathSet.has(`${i},${j}`);
        const bg = onPath ? "#C1652F" : `rgba(42, 111, 111, ${(0.08 + 0.42 * norm).toFixed(2)})`;
        const textFill = onPath ? "#FFFFFF" : "var(--ink)";
        svg += `<g class="dp-cell" data-r="${i}" data-c="${j}" style="cursor:pointer">`;
        svg += `<rect x="${(j + 1) * cell}" y="${(i + 1) * cell}" width="${cell - 2}" height="${cell - 2}" fill="${bg}" stroke="var(--line)" stroke-width="0.6" rx="3"/>`;
        if (cell >= 18) {
          svg += `<text x="${(j + 1.5) * cell - 0.5}" y="${(i + 1.65) * cell}" fill="${textFill}" font-size="9.5" font-weight="${onPath ? 700 : 500}" font-family="var(--mono)" text-anchor="middle">${val}</text>`;
        }
        svg += `</g>`;
      }
    }
    svg += `</svg>`;
    container.innerHTML = svg;
    if (onCellClick && cellDetails) {
      container.querySelectorAll(".dp-cell").forEach((g) => {
        g.addEventListener("click", () => {
          const r = parseInt(g.dataset.r, 10), c = parseInt(g.dataset.c, 10);
          onCellClick(r, c, cellDetails[r][c]);
        });
      });
    }
  }

  /* 4. Interactive Heatmap (PAE, Contact Map, DMS) */
  function renderHeatmap(container, matrix, label, reverseColor = false, onClickCell = null) {
    if (!matrix || !matrix.length) {
      container.innerHTML = `<div class="viz-empty">No matrix available.</div>`;
      return;
    }
    const n = matrix.length, m = matrix[0].length;
    const sizeW = Math.min(340, Math.max(240, m * 5));
    const sizeH = Math.min(280, Math.max(200, n * 10));
    const cw = sizeW / m, ch = sizeH / n;
    let minV = Infinity, maxV = -Infinity;
    for (const r of matrix) for (const v of r) { if (v < minV) minV = v; if (v > maxV) maxV = v; }
    const span = Math.max(maxV - minV, 1e-6);

    const canvas = document.createElement("canvas");
    canvas.width = sizeW; canvas.height = sizeH;
    canvas.style.cssText = `border-radius:6px;border:1px solid var(--line);cursor:${onClickCell ? "crosshair" : "default"};display:block;`;
    const ctx = canvas.getContext("2d");

    const paint = () => {
      const ramp = heatRamp();
      for (let i = 0; i < n; i++) {
        for (let j = 0; j < m; j++) {
          let t = (matrix[i][j] - minV) / span;
          if (reverseColor) t = 1 - t;
          const [r, g, b] = rampColor(t, ramp);
          ctx.fillStyle = `rgb(${r},${g},${b})`;
          ctx.fillRect(j * cw, i * ch, Math.ceil(cw), Math.ceil(ch));
        }
      }
    };
    paint();
    redrawRegistry.set(container, paint);
    clearEl(container);
    const title = document.createElement("div");
    title.style.cssText = "font-size:11.5px;color:var(--ink-soft);margin-bottom:8px;font-family:var(--mono);";
    title.textContent = `${label} (${n}x${m}, ${minV.toFixed(2)}–${maxV.toFixed(2)})`;
    container.appendChild(title);
    container.appendChild(canvas);

    if (onClickCell) {
      canvas.addEventListener("click", (e) => {
        const rect = canvas.getBoundingClientRect();
        const col = Math.min(m - 1, Math.max(0, Math.floor(((e.clientX - rect.left) / rect.width) * m)));
        const row = Math.min(n - 1, Math.max(0, Math.floor(((e.clientY - rect.top) / rect.height) * n)));
        onClickCell(row, col, matrix[row][col]);
      });
    }
  }

  /* 5. Scatter Plot (scRNA-seq PCA, Volcano, 2D MCMC, MC Pi) */
  function renderScatterPlot(container, points, opts = {}) {
    clearEl(container);
    const w = opts.width || 520, h = opts.height || 300;
    const pad = { l: 48, r: 18, t: 18, b: 34 };
    const iw = w - pad.l - pad.r, ih = h - pad.t - pad.b;

    let minX = opts.minX ?? Infinity, maxX = opts.maxX ?? -Infinity;
    let minY = opts.minY ?? Infinity, maxY = opts.maxY ?? -Infinity;
    if (opts.minX === undefined || opts.maxX === undefined || opts.minY === undefined || opts.maxY === undefined) {
      for (const p of points) {
        if (opts.minX === undefined && p.x < minX) minX = p.x;
        if (opts.maxX === undefined && p.x > maxX) maxX = p.x;
        if (opts.minY === undefined && p.y < minY) minY = p.y;
        if (opts.maxY === undefined && p.y > maxY) maxY = p.y;
      }
      const dx = Math.max((maxX - minX) * 0.08, 0.5);
      const dy = Math.max((maxY - minY) * 0.08, 0.5);
      if (opts.minX === undefined) minX -= dx;
      if (opts.maxX === undefined) maxX += dx;
      if (opts.minY === undefined) minY -= dy;
      if (opts.maxY === undefined) maxY += dy;
    }

    const sx = (x) => pad.l + ((x - minX) / Math.max(maxX - minX, 1e-6)) * iw;
    const sy = (y) => pad.t + ih - ((y - minY) / Math.max(maxY - minY, 1e-6)) * ih;

    let svg = `<svg viewBox="0 0 ${w} ${h}" width="100%" style="max-height:${h}px">`;
    svg += `<rect x="${pad.l}" y="${pad.t}" width="${iw}" height="${ih}" fill="var(--plot-surface)" stroke="var(--line)"/>`;
    if (opts.circleUnit) {
      const cx = sx(0), cy = sy(0), rx = Math.abs(sx(1) - sx(0)), ry = Math.abs(sy(0) - sy(1));
      svg += `<ellipse cx="${cx}" cy="${cy}" rx="${rx}" ry="${ry}" fill="none" stroke="var(--teal)" stroke-width="1.6"/>`;
    }
    if (opts.vLines) {
      for (const vx of opts.vLines) {
        svg += `<line x1="${sx(vx)}" y1="${pad.t}" x2="${sx(vx)}" y2="${h - pad.b}" stroke="var(--plot-axis)" stroke-dasharray="4 3"/>`;
      }
    }
    if (opts.hLines) {
      for (const hy of opts.hLines) {
        svg += `<line x1="${pad.l}" y1="${sy(hy)}" x2="${w - pad.r}" y2="${sy(hy)}" stroke="var(--plot-axis)" stroke-dasharray="4 3"/>`;
      }
    }

    for (const p of points) {
      const col = p.color || PALETTE[(p.group || 0) % PALETTE.length];
      svg += `<circle cx="${sx(p.x).toFixed(1)}" cy="${sy(p.y).toFixed(1)}" r="${p.r || 3.4}" fill="${col}" opacity="${p.opacity || 0.85}">`;
      if (p.tip) svg += `<title>${escSvg(p.tip)}</title>`;
      svg += `</circle>`;
      if (p.textLabel) {
        svg += `<text x="${(sx(p.x) + 5).toFixed(1)}" y="${(sy(p.y) + 3).toFixed(1)}" fill="var(--ink)" font-size="9.5" font-family="var(--mono)">${escSvg(p.textLabel)}</text>`;
      }
    }
    if (opts.xLabel) svg += `<text x="${w / 2}" y="${h - 7}" fill="var(--plot-text)" font-family="var(--sans)" font-size="10.5" text-anchor="middle">${escSvg(opts.xLabel)}</text>`;
    if (opts.yLabel) svg += `<text x="14" y="${h / 2}" fill="var(--plot-text)" font-family="var(--sans)" font-size="10.5" text-anchor="middle" transform="rotate(-90 14 ${h / 2})">${escSvg(opts.yLabel)}</text>`;
    svg += `</svg>`;
    container.innerHTML = svg;
  }

  /* 6. TSP Interactive City Tour */
  function renderTSPTour(container, cities, tour, onAddCity) {
    const size = 340;
    const sx = (x) => (x / 100) * (size - 24) + 12;
    const sy = (y) => (y / 100) * (size - 24) + 12;
    let svg = `<svg width="${size}" height="${size}" viewBox="0 0 ${size} ${size}" style="cursor:crosshair;background:var(--plot-surface);border-radius:8px;border:1px solid var(--line)">`;
    if (tour && tour.length > 1) {
      for (let i = 0; i < tour.length; i++) {
        const a = cities[tour[i]], b = cities[tour[(i + 1) % tour.length]];
        svg += `<line x1="${sx(a[0]).toFixed(1)}" y1="${sy(a[1]).toFixed(1)}" x2="${sx(b[0]).toFixed(1)}" y2="${sy(b[1]).toFixed(1)}" stroke="var(--teal)" stroke-width="1.9"/>`;
      }
    }
    cities.forEach((c, idx) => {
      svg += `<circle cx="${sx(c[0]).toFixed(1)}" cy="${sy(c[1]).toFixed(1)}" r="4.8" fill="${idx === 0 ? "#2A6F6F" : "#C1652F"}" stroke="var(--panel)" stroke-width="1.2"/>`;
    });
    svg += `</svg>`;
    container.innerHTML = svg;
    if (onAddCity) {
      const svgEl = container.querySelector("svg");
      svgEl.addEventListener("click", (e) => {
        const rect = svgEl.getBoundingClientRect();
        const x = Math.round(((e.clientX - rect.left - 12) / (rect.width - 24)) * 1000) / 10;
        const y = Math.round(((e.clientY - rect.top - 12) / (rect.height - 24)) * 1000) / 10;
        if (x >= 2 && x <= 98 && y >= 2 && y <= 98) onAddCity([x, y]);
      });
    }
  }

  /* 7. 2D Ising Ferromagnet Spin Grid */
  function renderIsingGrid(container, grid) {
    const L = grid.length;
    const size = 260, cell = size / L;
    const canvas = document.createElement("canvas");
    canvas.width = size; canvas.height = size;
    canvas.style.cssText = "border-radius:6px;border:1px solid var(--line);display:block;";
    const ctx = canvas.getContext("2d");
    const paint = () => {
      const up = cssToken("--teal", "#1F6B67");
      const down = cssToken("--rust", "#B45A28");
      for (let i = 0; i < L; i++) {
        for (let j = 0; j < L; j++) {
          ctx.fillStyle = grid[i][j] === 1 ? up : down;
          ctx.fillRect(j * cell, i * cell, Math.ceil(cell), Math.ceil(cell));
        }
      }
    };
    paint();
    redrawRegistry.set(container, paint);
    clearEl(container);
    container.appendChild(canvas);
  }

  /* 8. Sequence Logo */
  function renderSequenceLogo(container, logoCols) {
    const colW = 34, h = 144, padB = 22;
    const maxBits = 2.1;
    const w = Math.max(240, logoCols.length * colW + 24);
    let svg = `<svg width="${w}" height="${h}" viewBox="0 0 ${w} ${h}">`;
    svg += `<line x1="10" y1="${h - padB}" x2="${w - 10}" y2="${h - padB}" stroke="var(--plot-axis)"/>`;
    logoCols.forEach((col, ci) => {
      const entries = Object.entries(col).filter(([, bits]) => bits > 0.02).sort((a, b) => a[1] - b[1]);
      let yCur = h - padB;
      const x = 14 + ci * colW;
      for (const [sym, bits] of entries) {
        const pxH = (bits / maxBits) * (h - padB - 12);
        const colFill = NT_COLORS[sym] || AA_COLORS[sym] || "#2A6F6F";
        const scaleY = pxH / 20;
        svg += `<text x="${x + colW / 2 - 2}" y="${yCur}" fill="${colFill}" font-family="var(--mono)" font-weight="700" font-size="24" text-anchor="middle" transform="translate(0,${yCur}) scale(1,${Math.max(0.15, scaleY).toFixed(2)}) translate(0,${-yCur})">${escSvg(sym)}</text>`;
        yCur -= pxH;
      }
      svg += `<text x="${x + colW / 2 - 2}" y="${h - 6}" fill="var(--plot-text)" font-family="var(--mono)" font-size="10" text-anchor="middle">${ci + 1}</text>`;
    });
    svg += `</svg>`;
    container.innerHTML = svg;
  }

  /* 9. 2D HP Lattice Fold */
  function renderLatticeFold(container, data) {
    const coords = data.coordinates || [];
    const seq = data.hp_sequence || "";
    const contacts = data.contact_pairs || [];
    if (!coords.length) return;
    const xs = coords.map((c) => c[0]), ys = coords.map((c) => c[1]);
    const minX = Math.min(...xs), maxX = Math.max(...xs);
    const minY = Math.min(...ys), maxY = Math.max(...ys);
    const spanX = Math.max(maxX - minX + 2, 4), spanY = Math.max(maxY - minY + 2, 4);
    const step = Math.min(36, Math.floor(260 / Math.max(spanX, spanY)));
    const w = (spanX + 1) * step, h = (spanY + 1) * step;
    const px = (x) => (x - minX + 1.2) * step;
    const py = (y) => (y - minY + 1.2) * step;

    let svg = `<svg viewBox="0 0 ${w} ${h}" width="100%" style="max-height:${h}px">`;
    for (const [i, j] of contacts) {
      svg += `<line x1="${px(coords[i][0])}" y1="${py(coords[i][1])}" x2="${px(coords[j][0])}" y2="${py(coords[j][1])}" stroke="var(--warn)" stroke-width="2" stroke-dasharray="4 3"/>`;
    }
    for (let i = 0; i < coords.length - 1; i++) {
      svg += `<line x1="${px(coords[i][0])}" y1="${py(coords[i][1])}" x2="${px(coords[i + 1][0])}" y2="${py(coords[i + 1][1])}" stroke="var(--muted)" stroke-width="3"/>`;
    }
    for (let i = 0; i < coords.length; i++) {
      const fill = seq[i] === "H" ? "#C1652F" : "#2A6F6F";
      svg += `<circle cx="${px(coords[i][0])}" cy="${py(coords[i][1])}" r="${step * 0.34}" fill="${fill}" stroke="var(--panel)" stroke-width="2"/>`;
      svg += `<text x="${px(coords[i][0])}" y="${py(coords[i][1]) + 4}" fill="#ffffff" font-family="var(--mono)" font-size="9.5" font-weight="700" text-anchor="middle">${seq[i]}${i + 1}</text>`;
    }
    svg += `</svg>`;
    container.innerHTML = svg;
  }

  /* 10. Ramachandran Plot */
  function renderRamachandran(container, points) {
    const size = 260, pad = 30, inner = size - pad * 2;
    const sx = (phi) => pad + ((phi + 180) / 360) * inner;
    const sy = (psi) => pad + ((180 - psi) / 360) * inner;
    let svg = `<svg width="${size}" height="${size}" viewBox="0 0 ${size} ${size}">`;
    svg += `<rect x="${pad}" y="${pad}" width="${inner}" height="${inner}" fill="var(--plot-surface)" stroke="var(--line)"/>`;
    svg += `<rect x="${sx(-100)}" y="${sy(-15)}" width="${sx(-30) - sx(-100)}" height="${sy(-75) - sy(-15)}" fill="rgba(193,101,47,0.16)" rx="6"/>`;
    svg += `<rect x="${sx(-165)}" y="${sy(170)}" width="${sx(-85) - sx(-165)}" height="${sy(90) - sy(170)}" fill="rgba(217,155,38,0.16)" rx="6"/>`;
    svg += `<line x1="${sx(0)}" y1="${pad}" x2="${sx(0)}" y2="${size - pad}" stroke="var(--line)" stroke-dasharray="3 3"/>`;
    svg += `<line x1="${pad}" y1="${sy(0)}" x2="${size - pad}" y2="${sy(0)}" stroke="var(--line)" stroke-dasharray="3 3"/>`;
    points.forEach((p, idx) => {
      const col = p.ss === "H" ? "#C1652F" : (p.ss === "E" ? "#D99B26" : "#2A6F6F");
      svg += `<circle cx="${sx(p.phi).toFixed(1)}" cy="${sy(p.psi).toFixed(1)}" r="3.3" fill="${col}" data-rama="${idx}" style="cursor:pointer"><title>${escSvg(p.resname)}${p.resseq} (${p.phi}, ${p.psi}) — click to highlight in 3D</title></circle>`;
    });
    svg += `<text x="${size / 2}" y="${size - 6}" fill="var(--plot-text)" font-size="10" text-anchor="middle">Phi (&phi;)</text>`;
    svg += `<text x="11" y="${size / 2}" fill="var(--plot-text)" font-size="10" text-anchor="middle" transform="rotate(-90 11 ${size / 2})">Psi (&psi;)</text>`;
    svg += `</svg>`;
    container.innerHTML = svg;
    container.querySelectorAll("circle[data-rama]").forEach((dot) => {
      dot.addEventListener("click", () => {
        const pt = points[Number(dot.dataset.rama)];
        if (!pt) return;
        if (typeof window.__hfSelectResidue === "function") window.__hfSelectResidue(pt.resseq, pt.chain);
        window.dispatchEvent(new CustomEvent("hf:residue", { detail: pt }));
      });
    });
  }

  /* 11. Virtual Agarose Gel (Authentic UV Transilluminator) */
  function renderAgaroseGel(container, fragments) {
    const ladder = [10000, 5000, 3000, 2000, 1500, 1000, 750, 500, 250, 100];
    const w = 320, h = 240;
    const yPos = (bp) => 28 + (1 - Math.log10(Math.max(bp, 50)) / Math.log10(15000)) * (h - 50);
    let svg = `<svg width="${w}" height="${h}" viewBox="0 0 ${w} ${h}"><rect x="0" y="0" width="${w}" height="${h}" fill="#141A19" rx="6"/>`;
    svg += `<text x="70" y="18" fill="#8B9691" font-size="10.5" text-anchor="middle">Ladder</text>`;
    svg += `<text x="205" y="18" fill="#82CFC8" font-size="10.5" text-anchor="middle">Digest (${fragments.length} bands)</text>`;
    for (const bp of ladder) {
      const y = yPos(bp);
      svg += `<rect x="42" y="${y}" width="56" height="2.8" fill="#52605B" rx="1"/><text x="36" y="${y + 3}" fill="#8B9691" font-size="9" text-anchor="end">${bp}</text>`;
    }
    for (const bp of fragments) {
      const y = yPos(bp);
      svg += `<rect x="165" y="${y}" width="80" height="4" fill="#5AC29E" rx="2"/><text x="252" y="${y + 4}" fill="#82CFC8" font-size="10" font-family="var(--mono)">${bp} bp</text>`;
    }
    svg += `</svg>`;
    container.innerHTML = svg;
  }

  /* 12. Phylogenetic Tree SVG */
  function renderPhyloTree(container, tree) {
    let leaves = [];
    function collect(node) { if (!node.children || !node.children.length) { leaves.push(node); return; } node.children.forEach(collect); }
    collect(tree);
    const rowH = 28, h = Math.max(150, leaves.length * rowH + 30), w = 540;
    const leafY = new Map();
    leaves.forEach((lf, i) => leafY.set(lf, 24 + i * rowH));
    function assignCoords(node, depth) {
      const x = depth + (node.branch_length || 0);
      if (!node.children || !node.children.length) return { y: leafY.get(node), maxX: x };
      const res = node.children.map((c) => assignCoords(c, x));
      return { y: res.reduce((a, b) => a + b.y, 0) / res.length, maxX: Math.max(...res.map((r) => r.maxX)) };
    }
    const rootInfo = assignCoords(tree, 0);
    const scaleX = (w - 170) / Math.max(rootInfo.maxX, 0.05);
    let svg = `<svg width="100%" viewBox="0 0 ${w} ${h}" style="max-height:${h}px">`;
    function draw(node, parentX) {
      const nx = parentX + (node.branch_length || 0) * scaleX;
      if (!node.children || !node.children.length) {
        const y = leafY.get(node);
        svg += `<line x1="${parentX}" y1="${y}" x2="${nx}" y2="${y}" stroke="var(--teal)" stroke-width="2"/><circle cx="${nx}" cy="${y}" r="3.6" fill="var(--rust)"/>`;
        svg += `<text x="${nx + 8}" y="${y + 4}" fill="var(--ink)" font-size="11.5" font-weight="600" font-family="var(--mono)">${escSvg(node.name)}</text>`;
        return y;
      }
      const ys = node.children.map((c) => draw(c, nx));
      const yMid = ys.reduce((a, b) => a + b, 0) / ys.length;
      svg += `<line x1="${parentX}" y1="${yMid}" x2="${nx}" y2="${yMid}" stroke="var(--teal)" stroke-width="2"/>`;
      svg += `<line x1="${nx}" y1="${Math.min(...ys)}" x2="${nx}" y2="${Math.max(...ys)}" stroke="var(--teal)" stroke-width="2"/>`;
      return yMid;
    }
    draw(tree, 22);
    svg += `</svg>`;
    container.innerHTML = svg;
  }

  /* 13. RNA Arc Diagram */
  function renderRnaArcs(container, seq, pairs) {
    const n = seq.length, step = Math.max(13, Math.min(24, Math.floor(600 / Math.max(n, 1))));
    const w = Math.max(300, n * step + 40), h = Math.min(240, Math.max(140, Math.floor(w * 0.42))), baseY = h - 30;
    let svg = `<svg viewBox="0 0 ${w} ${h}" width="100%" style="max-height:${h}px">`;
    for (const [i, j] of pairs) {
      const x1 = 20 + i * step, x2 = 20 + j * step, rx = (x2 - x1) / 2, ry = Math.min(baseY - 12, rx * 0.85);
      const col = (seq[i] === "G" && seq[j] === "C") || (seq[i] === "C" && seq[j] === "G") ? "#2A6F6F" : "#C1652F";
      svg += `<path d="M ${x1} ${baseY - 8} A ${rx} ${ry} 0 0 1 ${x2} ${baseY - 8}" fill="none" stroke="${col}" stroke-width="2" opacity="0.88"/>`;
    }
    for (let i = 0; i < n; i++) {
      svg += `<text x="${20 + i * step}" y="${baseY + 8}" fill="${NT_COLORS[seq[i]] || "var(--ink)"}" font-family="var(--mono)" font-size="11.5" font-weight="700" text-anchor="middle">${escSvg(seq[i])}</text>`;
    }
    svg += `</svg>`;
    container.innerHTML = svg;
  }

  /* 14. De Bruijn Graph SVG */
  function renderDeBruijnGraph(container, nodes, edges) {
    const n = Math.min(nodes.length, 40), subNodes = nodes.slice(0, n);
    const w = 520, h = 270, cx = w / 2, cy = h / 2, r = 102;
    const pos = new Map();
    subNodes.forEach((nd, i) => {
      const a = (2 * Math.PI * i) / Math.max(n, 1);
      pos.set(nd, { x: cx + r * Math.cos(a), y: cy + r * Math.sin(a) });
    });
    let svg = `<svg width="100%" viewBox="0 0 ${w} ${h}" style="max-height:${h}px"><defs><marker id="arrow" viewBox="0 0 10 10" refX="14" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse"><path d="M 0 1 L 10 5 L 0 9 z" fill="var(--teal)"/></marker></defs>`;
    for (const e of edges) {
      const p1 = pos.get(e.from), p2 = pos.get(e.to);
      if (!p1 || !p2) continue;
      svg += `<line x1="${p1.x.toFixed(1)}" y1="${p1.y.toFixed(1)}" x2="${p2.x.toFixed(1)}" y2="${p2.y.toFixed(1)}" stroke="rgba(42,111,111,0.55)" stroke-width="1.5" marker-end="url(#arrow)"/>`;
    }
    for (const [nd, p] of pos.entries()) {
      svg += `<circle cx="${p.x.toFixed(1)}" cy="${p.y.toFixed(1)}" r="14" fill="var(--teal-wash)" stroke="var(--teal)" stroke-width="1.5"/>`;
      svg += `<text x="${p.x.toFixed(1)}" y="${(p.y + 3).toFixed(1)}" fill="var(--teal-deep)" font-size="8.5" font-weight="600" font-family="var(--mono)" text-anchor="middle">${escSvg(nd)}</text>`;
    }
    svg += `</svg>`;
    container.innerHTML = svg;
  }

  /* 15. Interactive A* / Dijkstra Grid Pathfinding */
  function renderGridPathfinding(container, size, walls, start, goal, visited, path, onToggleWall) {
    const cell = Math.max(14, Math.min(24, Math.floor(350 / size)));
    const w = size * cell, h = size * cell;
    const wallSet = new Set((walls || []).map(([r, c]) => `${r},${c}`));
    const visSet = new Set((visited || []).map(([r, c]) => `${r},${c}`));
    const pathSet = new Set((path || []).map(([r, c]) => `${r},${c}`));

    let svg = `<svg width="${w}" height="${h}" viewBox="0 0 ${w} ${h}" style="cursor:pointer;border:1px solid var(--line);border-radius:6px;background:var(--plot-surface)">`;
    for (let r = 0; r < size; r++) {
      for (let c = 0; c < size; c++) {
        const k = `${r},${c}`;
        let fill = "var(--panel)";
        if (wallSet.has(k)) fill = "#4B5450";
        else if (r === start[0] && c === start[1]) fill = "#2A6F6F";
        else if (r === goal[0] && c === goal[1]) fill = "#C1652F";
        else if (pathSet.has(k)) fill = "#D99B26";
        else if (visSet.has(k)) fill = "rgba(42, 111, 111, 0.25)";
        svg += `<rect class="pf-cell" data-r="${r}" data-c="${c}" x="${c * cell}" y="${r * cell}" width="${cell - 1}" height="${cell - 1}" fill="${fill}" stroke="var(--line)" stroke-width="0.5" rx="2"/>`;
      }
    }
    svg += `</svg>`;
    container.innerHTML = svg;
    if (onToggleWall) {
      container.querySelectorAll(".pf-cell").forEach((el) => {
        el.addEventListener("click", () => onToggleWall(parseInt(el.dataset.r, 10), parseInt(el.dataset.c, 10)));
      });
    }
  }

  /* 16. Polymer Molecular Dynamics Snapshot */
  function renderPolymerMD(container, coords, boxSize) {
    const size = 280;
    const sc = (v) => 12 + (v / Math.max(boxSize, 1)) * (size - 24);
    let svg = `<svg width="${size}" height="${size}" viewBox="0 0 ${size} ${size}" style="background:var(--plot-surface);border:1px solid var(--line);border-radius:8px">`;
    for (let i = 0; i < coords.length - 1; i++) {
      svg += `<line x1="${sc(coords[i][0]).toFixed(1)}" y1="${sc(coords[i][1]).toFixed(1)}" x2="${sc(coords[i + 1][0]).toFixed(1)}" y2="${sc(coords[i + 1][1]).toFixed(1)}" stroke="var(--muted)" stroke-width="2.5"/>`;
    }
    coords.forEach((p, idx) => {
      svg += `<circle cx="${sc(p[0]).toFixed(1)}" cy="${sc(p[1]).toFixed(1)}" r="6" fill="${idx === 0 ? "#C1652F" : "#2A6F6F"}" stroke="var(--panel)" stroke-width="1.5"/>`;
    });
    svg += `</svg>`;
    container.innerHTML = svg;
  }

  /* 17. GWAS Manhattan Plot */
  function renderManhattanPlot(container, snps, gwThresh) {
    const pts = snps.map((s) => ({
      x: s.index,
      y: s.neg_log10_p,
      color: s.neg_log10_p >= gwThresh ? "#C1652F" : (s.chr % 2 === 0 ? "#2A6F6F" : "#6B9B9B"),
      r: s.neg_log10_p >= gwThresh ? 4.2 : 2.3,
      textLabel: s.rsid.includes("(") ? s.rsid : "",
      tip: `${s.rsid} (chr${s.chr}:${s.pos}) p=${s.p_value}`,
    }));
    renderScatterPlot(container, pts, { hLines: [gwThresh], xLabel: "Genomic Position (Chromosomes 1..12)", yLabel: "-log10(p)", height: 270 });
  }

  /* 18. 3D Off-Lattice REMC Protein Fold (Interactive Drag-to-Rotate Projection) */
  function render3dRemcFold(container, coords3d, hpSeq) {
    if (!coords3d || !coords3d.length) return;
    const w = 360, h = 280;
    const mx = coords3d.reduce((s, p) => s + p[0], 0) / coords3d.length;
    const my = coords3d.reduce((s, p) => s + p[1], 0) / coords3d.length;
    const mz = coords3d.reduce((s, p) => s + p[2], 0) / coords3d.length;
    const pts = coords3d.map(([x, y, z]) => [x - mx, y - my, z - mz]);
    const maxR = Math.max(2.0, ...pts.map((p) => Math.hypot(p[0], p[1], p[2])));
    let yaw = 0.55, pitch = 0.35;
    let dragging = false, lx = 0, ly = 0;

    function draw() {
      const cy = Math.cos(yaw), sy = Math.sin(yaw), cp = Math.cos(pitch), sp = Math.sin(pitch);
      const proj = pts.map(([x, y, z], idx) => {
        const x1 = x * cy - z * sy, z1 = x * sy + z * cy;
        const y2 = y * cp - z1 * sp, z2 = y * sp + z1 * cp;
        const scale = 100 / maxR;
        return { sx: w / 2 + x1 * scale, sy: h / 2 - y2 * scale, z: z2, idx, res: hpSeq[idx] || "P" };
      });
      let svg = `<svg viewBox="0 0 ${w} ${h}" width="100%" style="max-height:${h}px;cursor:grab;user-select:none">`;
      svg += `<rect x="0" y="0" width="${w}" height="${h}" fill="var(--plot-surface)" rx="6"/>`;
      for (let i = 0; i < proj.length - 1; i++) {
        svg += `<line x1="${proj[i].sx.toFixed(1)}" y1="${proj[i].sy.toFixed(1)}" x2="${proj[i + 1].sx.toFixed(1)}" y2="${proj[i + 1].sy.toFixed(1)}" stroke="var(--muted)" stroke-width="2.5" opacity="0.8"/>`;
      }
      proj.slice().sort((a, b) => a.z - b.z).forEach((p) => {
        const r = Math.max(7, Math.min(13, 9.5 + p.z * 0.8));
        const fill = p.res === "H" ? "#C1652F" : "#2A6F6F";
        svg += `<circle cx="${p.sx.toFixed(1)}" cy="${p.sy.toFixed(1)}" r="${r.toFixed(1)}" fill="${fill}" stroke="var(--panel)" stroke-width="1.6"/>`;
        svg += `<text x="${p.sx.toFixed(1)}" y="${(p.sy + 3.2).toFixed(1)}" fill="#fff" font-family="var(--mono)" font-size="8.5" font-weight="700" text-anchor="middle">${p.res}${p.idx + 1}</text>`;
      });
      svg += `<text x="10" y="${h - 8}" fill="var(--plot-text)" font-family="var(--mono)" font-size="9.5">Drag to rotate 3D REMC fold (H=orange, P=teal)</text></svg>`;
      container.innerHTML = svg;
      const el = container.querySelector("svg");
      el.addEventListener("mousedown", (e) => { dragging = true; lx = e.clientX; ly = e.clientY; el.style.cursor = "grabbing"; });
    }
    const onMove = (e) => {
      if (!dragging || !container.isConnected) { dragging = false; return; }
      yaw += (e.clientX - lx) * 0.012; pitch += (e.clientY - ly) * 0.012; lx = e.clientX; ly = e.clientY; draw();
    };
    const onUp = () => { dragging = false; };
    window.addEventListener("mousemove", onMove);
    window.addEventListener("mouseup", onUp);
    draw();
  }

  /* 19. Histogram / Distribution Chart */
  function renderBarHistogram(container, bins, opts = {}) {
    if (!bins || !bins.length) return;
    const w = opts.width || 420, h = opts.height || 230, padL = 42, padR = 16, padT = 16, padB = 34;
    const innerW = w - padL - padR, innerH = h - padT - padB;
    const maxC = Math.max(1, ...bins.map((b) => b.count));
    const xs = bins.map((b) => b.bin_center);
    const minX = Math.min(...xs), maxX = Math.max(...xs), spanX = Math.max(maxX - minX, 1e-4);
    const barW = Math.max(6, (innerW / bins.length) - 2);
    let svg = `<svg viewBox="0 0 ${w} ${h}" width="100%" style="max-height:${h}px">`;
    svg += `<rect x="${padL}" y="${padT}" width="${innerW}" height="${innerH}" fill="var(--plot-surface)" stroke="var(--line)"/>`;
    bins.forEach((b, i) => {
      const bh = (b.count / maxC) * (innerH - 8);
      const bx = padL + (i / bins.length) * innerW + 1;
      const by = padT + innerH - bh;
      svg += `<rect x="${bx.toFixed(1)}" y="${by.toFixed(1)}" width="${barW.toFixed(1)}" height="${bh.toFixed(1)}" fill="${opts.color || "#2A6F6F"}" opacity="0.82" rx="2"><title>${b.bin_center}: ${b.count}</title></rect>`;
    });
    if (opts.refX !== undefined && opts.refX >= minX && opts.refX <= maxX) {
      const rx = padL + ((opts.refX - minX) / spanX) * innerW;
      svg += `<line x1="${rx.toFixed(1)}" y1="${padT}" x2="${rx.toFixed(1)}" y2="${padT + innerH}" stroke="var(--rust)" stroke-width="2" stroke-dasharray="4 3"/>`;
    }
    svg += `<text x="${padL}" y="${h - 10}" fill="var(--plot-text)" font-family="var(--mono)" font-size="9.5">${minX.toFixed(2)}</text>`;
    svg += `<text x="${w - padR}" y="${h - 10}" fill="var(--plot-text)" font-family="var(--mono)" font-size="9.5" text-anchor="end">${maxX.toFixed(2)}</text>`;
    svg += `<text x="${padL + innerW / 2}" y="${h - 10}" fill="var(--plot-text)" font-family="var(--mono)" font-size="10" text-anchor="middle">${escSvg(opts.xLabel || "Value")}</text>`;
    svg += `</svg>`;
    container.innerHTML = svg;
  }

  return {
    Bio3DViewer,
    renderLineChart,
    renderDPMatrix,
    renderHeatmap,
    renderScatterPlot,
    renderTSPTour,
    renderIsingGrid,
    renderSequenceLogo,
    renderLatticeFold,
    renderRamachandran,
    renderAgaroseGel,
    renderPhyloTree,
    renderRnaArcs,
    renderDeBruijnGraph,
    renderGridPathfinding,
    renderPolymerMD,
    renderManhattanPlot,
    render3dRemcFold,
    renderBarHistogram,
  };
})();
