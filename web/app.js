"use strict";
/* UnzipLab demo. Reads results computed by core/validate.py and
   core/sensitivity.py; does no physics itself. */

const DATA = "../data/";
const PULL_NM_PER_S = 180; // display speed of the animation only
const CHART_INTERVAL_MS = 70;
const ZOOM_HALF_WIDTH_NM = 250;
const VISIBLE_BP = 13;
const FORCE_AXIS = [0, 27];
const COMPLEMENT = { A: "T", T: "A", G: "C", C: "G" };
const $ = (id) => document.getElementById(id);
const PLOT_CONFIG = { displayModeBar: false, responsive: true };

let grid, params, sequence, extra;
let curve, lam = 0, playing = false, lastFrame = 0, lastChart = 0;

const css = (name) => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
const fmt = (x, digits = 0) =>
  x.toLocaleString("en-US", { minimumFractionDigits: digits, maximumFractionDigits: digits });

/* ---------- data ---------- */

async function load(name, kind) {
  const response = await fetch(DATA + name);
  if (!response.ok) throw new Error(`${name}: HTTP ${response.status}`);
  return response[kind]();
}

/* Same strand as core.ensemble.load_lambda_hairpin: from the open end toward the loop. */
function hairpinStem(fasta, spec) {
  const genome = fasta.split(/\r?\n/).filter((l) => !l.startsWith(">")).join("");
  const piece = genome.slice(spec.start_1based - 1, spec.end_1based);
  return [...piece].reverse().map((b) => COMPLEMENT[b]).join("");
}

function withPositions(c) {
  return { ...c, x: c.force.map((_, i) => (i + 1) * grid.trap_step_nm) };
}

function interpolate(values, position) {
  const at = position / grid.trap_step_nm - 1;
  if (at <= 0) return (values[0] * position) / grid.trap_step_nm; // from zero at zero distance
  const i = Math.min(Math.floor(at), values.length - 2);
  return values[i] + (values[i + 1] - values[i]) * (at - i);
}

/* ---------- animation ---------- */

function drawScene() {
  const last = curve.x[curve.x.length - 1];
  const open = interpolate(curve.open_bp, lam);
  // A narrower drawing on phones keeps the letters readable.
  const width = innerWidth < 760 ? 460 : 900;
  $("scene").setAttribute("viewBox", `0 0 ${width} 350`);
  const cx = width / 2;
  const spread = 95 + (cx - 195) * (lam / last);
  const forkY = 262, rise = 15, beadY = 290;
  const left = cx - spread, right = cx + spread;
  const n = Math.floor(open), part = open - n;
  const remaining = sequence.length - n;
  const ink = "var(--ink-2)";
  const parts = [];

  // Laser focus, drawn as an hourglass around the trapped bead.
  parts.push(`<path d="M${right - 34} 215 Q${right} 290 ${right - 34} 345 H${right + 50}
    Q${right + 16} 290 ${right + 50} 215 Z" fill="#dc3c3d" opacity=".16"/>`);
  parts.push(`<text x="${right + 8}" y="208" text-anchor="middle" font-size="13" fill="${ink}">laser trap</text>`);
  // Pipette holding the left bead.
  parts.push(`<path d="M0 282 H${left - 26} V298 H0" fill="none" stroke="${ink}" stroke-width="2"/>`);
  parts.push(`<text x="${left}" y="336" text-anchor="middle" font-size="13" fill="${ink}">pipette</text>`);

  const half = 17;
  const closed = remaining > 0;
  if (closed) {
    parts.push(`<path d="M${left} ${beadY} Q${cx - 60} ${beadY} ${cx - half} ${forkY}
      M${right} ${beadY} Q${cx + 60} ${beadY} ${cx + half} ${forkY}" fill="none"
      stroke="var(--ink)" stroke-width="2.5" stroke-linecap="round"/>`);
    // Duplex: the next base pairs waiting to open.
    const shown = Math.min(VISIBLE_BP, remaining);
    const top = forkY - (shown - part) * rise;
    const y0 = Math.max(top, 30);
    parts.push(`<path d="M${cx - half} ${forkY} V${y0} M${cx + half} ${forkY} V${y0}"
      stroke="var(--ink)" stroke-width="2.5"/>`);
    if (remaining <= VISIBLE_BP) {
      parts.push(`<path d="M${cx - half} ${y0} C${cx - 34} ${y0 - 34} ${cx + 34} ${y0 - 34} ${cx + half} ${y0}"
        fill="none" stroke="var(--ink)" stroke-width="2.5"/>`);
    } else {
      parts.push(`<text x="${cx}" y="20" text-anchor="middle" font-size="13" fill="${ink}">${fmt(remaining - shown)} more base pairs</text>`);
    }
    for (let i = 0; i < shown; i++) {
      const base = sequence[n + i];
      const y = forkY - (i + 0.5 - part) * rise;
      const colour = base === "G" || base === "C" ? "var(--gc)" : "var(--at)";
      const alpha = i === 0 ? 1 - part : 1;
      parts.push(`<g opacity="${alpha.toFixed(2)}">
        <rect x="${cx - half + 2}" y="${y - rise / 2 + 1}" width="${half - 3}" height="${rise - 2}" rx="3" fill="${colour}"/>
        <rect x="${cx + 1}" y="${y - rise / 2 + 1}" width="${half - 3}" height="${rise - 2}" rx="3" fill="${colour}"/>
        <text x="${cx - half - 11}" y="${y + 4}" text-anchor="middle" font-size="12" fill="var(--ink)">${base}</text>
        <text x="${cx + half + 11}" y="${y + 4}" text-anchor="middle" font-size="12" fill="var(--ink)">${COMPLEMENT[base]}</text></g>`);
    }
  } else {
    parts.push(`<path d="M${left} ${beadY} H${right}" stroke="var(--ink)" stroke-width="2.5"/>
      <text x="${cx}" y="265" text-anchor="middle" font-size="15" fill="var(--ink)">Fully unzipped</text>`);
  }
  // The trapped bead lags behind the trap centre as the force grows.
  const beadX = right + 8 - interpolate(curve.force, lam) * 0.5;
  parts.push(`<circle cx="${left}" cy="${beadY}" r="24" fill="var(--axis)" stroke="var(--surface)" stroke-width="2"/>`);
  parts.push(`<circle cx="${beadX}" cy="${beadY}" r="24" fill="var(--axis)" stroke="var(--surface)" stroke-width="2"/>`);
  $("scene").innerHTML = parts.join("");
}

/* ---------- charts ---------- */

function layout(xTitle, yTitle, extra = {}) {
  const axis = {
    gridcolor: css("--grid"), linecolor: css("--axis"), zeroline: false, fixedrange: true,
    tickfont: { color: css("--ink-2") },
  };
  const title = (text) => ({ text, font: { size: 13, color: css("--ink-2") } });
  return {
    margin: { l: 48, r: 12, t: 10, b: 44 }, showlegend: false, hovermode: "x",
    paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "rgba(0,0,0,0)",
    font: { family: "system-ui, -apple-system, Segoe UI, sans-serif", size: 12, color: css("--ink") },
    hoverlabel: { bgcolor: css("--surface"), bordercolor: css("--axis"), font: { color: css("--ink") } },
    ...extra,
    xaxis: { ...axis, title: title(xTitle), showgrid: false, ...extra.xaxis },
    yaxis: { ...axis, title: title(yTitle), ...extra.yaxis },
  };
}

const line = (x, y) => ({
  x, y, mode: "lines", line: { color: css("--gc"), width: 2 },
  hovertemplate: "%{x:,.0f} nm: %{y:.2f} pN<extra></extra>",
});

function dot() {
  return {
    x: [lam], y: [interpolate(curve.force, lam)], mode: "markers", hoverinfo: "skip",
    cliponaxis: false, marker: { color: css("--at"), size: 11, line: { color: css("--surface"), width: 2 } },
  };
}

function drawFull() {
  const last = curve.x[curve.x.length - 1];
  Plotly.react("full", [line(curve.x, curve.force), dot()],
    layout("Trap position (nm)", "Force (pN)", {
      xaxis: { range: [0, last], tickformat: ",d" }, yaxis: { range: FORCE_AXIS },
    }), PLOT_CONFIG);
}

function drawZoom() {
  const last = curve.x[curve.x.length - 1];
  const centre = Math.min(Math.max(lam, ZOOM_HALF_WIDTH_NM), last - ZOOM_HALF_WIDTH_NM);
  const from = centre - ZOOM_HALF_WIDTH_NM, to = centre + ZOOM_HALF_WIDTH_NM;
  const i = Math.max(0, Math.floor(from / grid.trap_step_nm) - 1);
  const j = Math.ceil(to / grid.trap_step_nm) + 1;
  const y = curve.force.slice(i, j);
  const low = Math.min(...y), high = Math.max(...y);
  // At least 5 pN tall, so small ripples are not blown up to look like rips.
  const pad = Math.max(0.4, (5 - (high - low)) / 2);
  Plotly.react("zoom", [line(curve.x.slice(i, j), y), dot()],
    layout("Trap position (nm)", "Force (pN)", {
      xaxis: { range: [from, to], tickformat: ",d" }, yaxis: { range: [low - pad, high + pad] },
    }), PLOT_CONFIG);
}

function drawTrend() {
  const t = grid.curves.map((c) => c.t_celsius);
  const f = grid.curves.map((c) => c.mean_force);
  const paper = params.ssdna_vs_temperature.value;
  const now = t.indexOf(curve.t_celsius);
  Plotly.react("trend", [
    { x: t, y: f, name: "Our model", mode: "lines", line: { color: css("--gc"), width: 2 },
      hovertemplate: "Our model: %{y:.2f} pN<extra></extra>" },
    { x: paper.T_celsius, y: paper.mean_force, name: "Measured, Rissone et al. 2025", mode: "markers",
      marker: { color: css("--at"), size: 9, line: { color: css("--surface"), width: 2 } },
      hovertemplate: "Measured: %{y:.2f} pN<extra></extra>" },
    { x: [t[now]], y: [f[now]], mode: "markers", showlegend: false, hoverinfo: "skip",
      marker: { color: css("--gc"), size: 12, line: { color: css("--surface"), width: 2 } } },
  ], layout("Temperature (°C)", "Mean unzipping force (pN)", {
    showlegend: true, hovermode: "x unified",
    legend: { x: 1, xanchor: "right", y: 1, font: { color: css("--ink-2") } },
    xaxis: { range: [5.5, 43.5] }, yaxis: { range: [12, 22] },
  }), PLOT_CONFIG);
}

/* ---------- extensions ---------- */

function drawLandscape() {
  const g = extra.landscape;
  // Low energy is where the molecule is, so it gets the strongest colour.
  const dark = matchMedia("(prefers-color-scheme: dark)").matches;
  const ramp = ["#0e3d7e", "#1b64be", "#338ced", "#84b9f3", "#cce3fd"];
  const steps = dark ? [...ramp].reverse() : ramp;
  const scale = steps.map((c, i) => [i / steps.length, c]).concat([[1, css("--surface")]]);
  // Most probable state at each trap position.
  const best = g.trap_position.map((_, j) => {
    let k = 0;
    g.energy_kbt.forEach((r, i) => { if (r[j] < g.energy_kbt[k][j]) k = i; });
    return g.open_bp[k];
  });
  Plotly.react("landscape", [
    { type: "heatmap", x: g.trap_position, y: g.open_bp, z: g.energy_kbt, colorscale: scale,
      zmin: 0, zmax: g.max_kbt,
      colorbar: { thickness: 12, outlinewidth: 0, tickfont: { color: css("--ink-2") },
        title: { text: "kBT", font: { color: css("--ink-2") } } },
      hovertemplate: "%{x} nm, %{y} open: %{z} kBT<extra></extra>" },
    { x: g.trap_position, y: best, mode: "lines", hoverinfo: "skip",
      line: { color: css("--at"), width: 2, shape: "hvh" } },
  ], layout("Trap position (nm)", "Open base pairs", {
    hovermode: "closest", xaxis: { tickformat: ",d" }, yaxis: { tickformat: ",d", showgrid: false },
    margin: { l: 60, r: 12, t: 10, b: 44 },
  }), PLOT_CONFIG);
  let jump = 1;
  for (let j = 1; j < best.length; j++) if (best[j] - best[j - 1] > best[jump] - best[jump - 1]) jump = j;
  $("landscape-note").textContent =
    `Colour shows how far each state lies above the most stable one. Near ${fmt(g.trap_position[jump])} nm two ` +
    `separate valleys have equal energy, and the most stable state (orange line) switches from ` +
    `${fmt(best[jump - 1])} to ${fmt(best[jump])} open base pairs. The strands suddenly get longer, so the force drops.`;
}

function drawTornado() {
  const rows = [...extra.tornado].reverse(); // Plotly draws the first row at the bottom
  const bar = (key, name, colour, text) => ({
    type: "bar", orientation: "h", name, y: rows.map((r) => r.motif), x: rows.map((r) => r[key]),
    width: 0.62, marker: { color: css(colour) },
    customdata: rows.map((r) => 100 * r.fraction),
    hovertemplate: `%{y}, ${text}: %{x:+.3f} pN<br>%{customdata:.1f}% of the stacks<extra></extra>`,
  });
  const by = extra.shift_kcal_mol;
  Plotly.react("tornado", [
    bar("less_stable", `${by} kcal/mol less stable`, "--at", "less stable"),
    bar("more_stable", `${by} kcal/mol more stable`, "--gc", "more stable"),
  ], layout("Change in mean unzipping force (pN)", "", {
    barmode: "overlay", hovermode: "closest", showlegend: true, margin: { l: 62, r: 12, t: 10, b: 44 },
    legend: { orientation: "h", x: 0, y: 1.02, yanchor: "bottom", font: { color: css("--ink-2") } },
    yaxis: { showgrid: false }, xaxis: { showgrid: true, zeroline: true, zerolinecolor: css("--axis") },
  }), PLOT_CONFIG);
  const top = extra.tornado[0], low = extra.tornado[extra.tornado.length - 1];
  $("tornado-note").textContent =
    `Each stack of two neighbouring pairs is shifted by ${by} kcal/mol on its own. The effect follows how often ` +
    `the stack occurs: ${top.motif} makes up ${(100 * top.fraction).toFixed(0)}% of this DNA and matters most, ` +
    `${low.motif} makes up ${(100 * low.fraction).toFixed(0)}% and matters least.`;
}

function drawSets() {
  const base = withPositions(grid.curves.find((c) => c.t_celsius === extra.t_celsius));
  const other = extra.measured.force;
  const from = 1000, to = 2000; // a window short enough to see single rips
  const inside = (y) => {
    const x = y.map((_, i) => (i + 1) * extra.trap_step_nm);
    const keep = x.map((v, i) => i).filter((i) => x[i] >= from && x[i] <= to);
    return { x: keep.map((i) => x[i]), y: keep.map((i) => y[i]) };
  };
  const trace = (y, name, colour) => ({
    ...inside(y), name, mode: "lines", line: { color: css(colour), width: 2 },
    hovertemplate: `${name}: %{y:.2f} pN<extra></extra>`,
  });
  Plotly.react("sets", [
    trace(base.force, "Melting, 2004", "--gc"), trace(other, "Unzipping, 2025", "--at"),
  ], layout("Trap position (nm)", "Force (pN)", {
    showlegend: true, hovermode: "x unified",
    legend: { orientation: "h", x: 0, y: 1.02, yanchor: "bottom", font: { color: css("--ink-2") } },
    xaxis: { range: [from, to], tickformat: ",d" },
  }), PLOT_CONFIG);
  $("sets-note").textContent =
    `Energies from melting experiments (SantaLucia 2004) give a mean force of ${extra.base_mean_force.toFixed(1)} pN. ` +
    `Energies the 2025 paper extracted from its own unzipping curves give ${extra.measured.mean_force.toFixed(1)} pN.`;
}

function drawExtensions() {
  drawLandscape();
  drawTornado();
  drawSets();
}

/* ---------- tables ---------- */

function row(cells) {
  const tr = document.createElement("tr");
  for (const [text, numeric, tag] of cells) {
    const td = tr.insertCell();
    if (numeric) td.className = "num";
    if (tag) {
      const span = document.createElement("span");
      span.className = "tag";
      span.textContent = text;
      td.append(span);
    } else if (text instanceof Node) td.append(text);
    else td.textContent = text;
  }
  return tr;
}

function link(source) {
  const a = document.createElement("a");
  a.href = source.url;
  a.textContent = source.citation;
  return a;
}

function fillTables(sources) {
  for (const b of grid.benchmarks) {
    const digits = b.key.includes("slope") ? 3 : 2;
    const sign = b.difference_percent > 0 ? "+" : "";
    $("bench").append(row([
      [b.label], [b.kind, false, true], [b.paper.toFixed(digits), true], [b.model.toFixed(digits), true],
      [`${sign}${b.difference_percent.toFixed(1)}%`, true],
    ]));
  }
  const why = grid.diagnosis;
  const slope = grid.benchmarks.find((b) => b.key === "mean_force_slope");
  $("reading").textContent =
    `Our DNA differs from the paper's, and composition alone can move the force: ${why.windows} other pieces of ` +
    `lambda DNA would open between ${why.window_force_min.toFixed(1)} and ${why.window_force_max.toFixed(1)} pN at 25 °C. ` +
    `The slope is the stronger test. Ours is ${slope.difference_percent.toFixed(0)}% too steep, outside the paper's error ` +
    "bar of 0.003 pN/K. The likely cause is the entropy in the melting energies.";
  const paper = params.ssdna_vs_temperature.value;
  for (const c of grid.curves) {
    const i = paper.T_celsius.indexOf(c.t_celsius);
    $("trend-table").append(row([
      [String(c.t_celsius), true], [c.mean_force.toFixed(2), true],
      [i < 0 ? "–" : paper.mean_force[i].toFixed(2), true],
    ]));
  }
  const spec = params.hairpin_sequence.value;
  const listed = [
    ["Salt (NaCl)", "salt_nacl", "1 mol/L"],
    ["Base-pair energies", "nn_santalucia2004", "10 motifs, ΔH and ΔS"],
    ["ssDNA elasticity", "ssdna_vs_temperature", "10 temperatures"],
    ["Helix diameter", "helix_diameter"],
    ["Trap and handle stiffness", "effective_stiffness"],
    ["Loop energy", "loop_free_energy"],
    ["Loop energy at other temperatures", "loop_free_energy", "same as 25 °C", "ASSUMPTION"],
    ["DNA hairpin", "hairpin_sequence", `${fmt(spec.length_bp)} bp, ${spec.accession}`],
  ];
  for (const [name, key, text, status] of listed) {
    const p = params[key];
    const spread = p.uncertainty ? ` ± ${p.uncertainty}` : "";
    const unit = String(p.unit).replace("um", "µm");
    $("params").append(row([
      [name], [text ?? `${p.value}${spread} ${unit}`, true], [status ?? p.status, false, true],
      [status ? "None. The loop energy was measured at 25 °C only." : link(sources[p.source])],
    ]));
  }
}

/* ---------- state ---------- */

function update(chartsToo = true) {
  $("lam").value = lam;
  $("lam-out").textContent = `${fmt(lam)} nm`;
  $("s-force").textContent = `${interpolate(curve.force, lam).toFixed(1)} pN`;
  $("s-open").textContent =
    `${fmt(Math.round(interpolate(curve.open_bp, lam)))} / ${fmt(sequence.length)}`;
  drawScene();
  if (chartsToo) { drawFull(); drawZoom(); }
}

function setTemperature(t) {
  curve = withPositions(grid.curves.find((c) => c.t_celsius === t));
  const last = curve.x[curve.x.length - 1];
  lam = Math.min(lam, last);
  $("lam").max = last;
  $("t-out").textContent = `${t} °C`;
  $("s-mean").textContent = `${curve.mean_force.toFixed(1)} pN`;
  update();
  drawTrend();
}

function setPlaying(on) {
  playing = on;
  $("play").textContent = on ? "Pause" : "Pull";
  if (on) {
    if (lam >= curve.x[curve.x.length - 1]) lam = 0;
    lastFrame = performance.now();
    requestAnimationFrame(frame);
  }
}

function frame(now) {
  if (!playing) return;
  const last = curve.x[curve.x.length - 1];
  // Cap the time step so a background tab does not jump ahead.
  const seconds = Math.min(Math.max(now - lastFrame, 0), 100) / 1000;
  lam = Math.min(last, lam + PULL_NM_PER_S * seconds);
  lastFrame = now;
  const done = lam >= last;
  const charts = done || now - lastChart > CHART_INTERVAL_MS;
  if (charts) lastChart = now;
  update(charts);
  if (done) setPlaying(false);
  else requestAnimationFrame(frame);
}

async function start() {
  try {
    if (!window.Plotly) throw new Error("the chart library did not load");
    const [g, p, fasta, e] = await Promise.all([
      load("grid.json", "json"), load("params.json", "json"), load("lambda_J02459.fasta", "text"),
      load("extensions.json", "json"),
    ]);
    grid = g;
    extra = e;
    params = p.parameters;
    sequence = hairpinStem(fasta, params.hairpin_sequence.value);
    fillTables(p.sources);
    lam = 1500; // start in the middle of the action
    setTemperature(Number($("t").value));
    drawExtensions();
  } catch (error) {
    $("error").hidden = false;
    $("error").textContent = `The demo could not start (${error.message}). It must be opened from a ` +
      "web server, not directly from a file.";
    return;
  }
  $("t").addEventListener("input", (e) => setTemperature(Number(e.target.value)));
  $("lam").addEventListener("input", (e) => { setPlaying(false); lam = Number(e.target.value); update(); });
  $("play").addEventListener("click", () => setPlaying(!playing));
  $("full").on("plotly_click", (e) => { setPlaying(false); lam = e.points[0].x; update(); });
  addEventListener("resize", drawScene);
  matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => {
    update();
    drawTrend();
    drawExtensions();
  });
}

start();
