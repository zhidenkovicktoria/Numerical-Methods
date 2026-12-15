const INTEGRALS = [
  {
    id: 0,
    dim: 2,
    dimLabel: "двойной",
    formula: "f(x, y) = e<sup>x + y</sup>",
    symbolic: (lim) =>
      `I = (e<sup>${fmtBound(lim.bx)}</sup> − e<sup>${fmtBound(lim.ax)}</sup>)(e<sup>${fmtBound(lim.by)}</sup> − e<sup>${fmtBound(lim.ay)}</sup>)`,
  },
  {
    id: 1,
    dim: 2,
    dimLabel: "двойной",
    formula: "f(x, y) = sin(x + y)",
    symbolic: (lim) =>
      `I = −sin(${fmtBound(lim.bx)}+${fmtBound(lim.by)}) + sin(${fmtBound(lim.ax)}+${fmtBound(lim.by)}) + sin(${fmtBound(lim.bx)}+${fmtBound(lim.ay)}) − sin(${fmtBound(lim.ax)}+${fmtBound(lim.ay)})`,
  },
  {
    id: 2,
    dim: 3,
    dimLabel: "тройной",
    formula: "f(x, y, z) = e<sup>x + y + z</sup>",
    symbolic: (lim) =>
      `I = (e<sup>${fmtBound(lim.bx)}</sup> − e<sup>${fmtBound(lim.ax)}</sup>)(e<sup>${fmtBound(lim.by)}</sup> − e<sup>${fmtBound(lim.ay)}</sup>)(e<sup>${fmtBound(lim.bz)}</sup> − e<sup>${fmtBound(lim.az)}</sup>)`,
  },
];

const $ = (id) => document.getElementById(id);
const charts = {};
let worker = null;
let ready = false;
let running = false;
let runReq = 0;
let exactReq = 0;
let lastExact = NaN;

const css = getComputedStyle(document.documentElement);
const color = (name) => css.getPropertyValue(name).trim();

if (location.protocol === "file:") $("file-warning").hidden = false;

function fmtBound(x) {
  if (!Number.isFinite(x)) return "?";
  return String(x).replace(".", ",");
}

function fmt(x, sig = 8) {
  if (typeof x !== "number" || Number.isNaN(x)) return "не определена";
  if (!Number.isFinite(x)) return "не число";
  const ax = Math.abs(x);
  if (ax !== 0 && (ax < 1e-4 || ax >= 1e7)) return x.toExponential(6).replace(".", ",");
  return x.toLocaleString("ru-RU", { maximumSignificantDigits: sig });
}

function fmtInt(x) {
  return Math.round(x).toLocaleString("ru-RU");
}

function fmtTime(ms) {
  if (!Number.isFinite(ms)) return "—";
  if (ms < 1000) return `${ms.toLocaleString("ru-RU", { maximumFractionDigits: 2 })} мс`;
  return `${(ms / 1000).toLocaleString("ru-RU", { maximumFractionDigits: 2 })} с`;
}

function fmtOrder(x) {
  if (!Number.isFinite(x)) return "—";
  return x.toLocaleString("ru-RU", { minimumFractionDigits: 2, maximumFractionDigits: 2 });
}

function parseLoose(text) {
  const raw = String(text).trim().replace(/\s/g, "").replace(",", ".");
  if (raw === "") return NaN;
  return Number(raw);
}

function currentIntegral() {
  return INTEGRALS[Number($("integral").value)] || INTEGRALS[0];
}

function readLimits() {
  const lim = {
    ax: parseLoose($("ax").value),
    bx: parseLoose($("bx").value),
    ay: parseLoose($("ay").value),
    by: parseLoose($("by").value),
    az: parseLoose($("az").value),
    bz: parseLoose($("bz").value),
  };
  return lim;
}

function showAlert(text) {
  const el = $("alert");
  el.hidden = false;
  el.textContent = text;
}

function hideAlert() {
  $("alert").hidden = true;
  $("alert").textContent = "";
}

function setBusy(on) {
  running = on;
  $("run-all").disabled = on || !ready;
  $("run-one").disabled = on || !ready;
  $("reset").disabled = on;
  $("progress").hidden = !on;
  if (!on) $("progress-bar").style.width = "0%";
}

function applyIntegralView() {
  const spec = currentIntegral();
  $("dim-badge").textContent = spec.dimLabel;
  $("formula").innerHTML = spec.formula;
  $("z-fields").hidden = spec.dim === 2;
  $("nz-field").hidden = spec.dim === 2 || $("sync").checked;
  $("ny-field").hidden = $("sync").checked;
  $("n-label").textContent = $("sync").checked
    ? "Число отрезков n по каждой оси"
    : "Число отрезков по осям";
  $("splits").classList.toggle("single", $("sync").checked);
  const lim = readLimits();
  if ([lim.ax, lim.bx, lim.ay, lim.by, lim.az, lim.bz].every(Number.isFinite)) {
    $("symbolic").innerHTML = spec.symbolic(lim);
  } else {
    $("symbolic").textContent = "Введите конечные пределы, чтобы увидеть формулу точного значения.";
  }
}

function highlightChips() {
  const n = parseLoose($("nx").value);
  document.querySelectorAll("#quad-chips button").forEach((btn) => {
    btn.classList.toggle("is-on", Number(btn.dataset.n) === n);
  });
  const mc = parseLoose($("nmc").value);
  document.querySelectorAll("#mc-chips button").forEach((btn) => {
    btn.classList.toggle("is-on", Number(btn.dataset.mc) === mc);
  });
}

function updateCost() {
  const spec = currentIntegral();
  const nx = parseLoose($("nx").value);
  const ny = $("sync").checked ? nx : parseLoose($("ny").value);
  const nz = $("sync").checked ? nx : parseLoose($("nz").value);
  const nMc = parseLoose($("nmc").value);
  const repeats = parseLoose($("repeats").value);
  if (![nx, ny, nz, nMc, repeats].every((v) => Number.isFinite(v) && v > 0)) {
    $("cost").textContent = "";
    return;
  }
  const cells = spec.dim === 3 ? nx * ny * nz : nx * ny;
  $("cost").textContent = `Таблица: около ${fmtInt(cells)} ячеек на квадратурный метод и ${fmtInt(nMc * repeats)} проб Монте-Карло. Графики добавят серию более мелких и крупных сеток.`;
}

function validate() {
  const spec = currentIntegral();
  const lim = readLimits();
  const fields = [
    ["X от", lim.ax],
    ["X до", lim.bx],
    ["Y от", lim.ay],
    ["Y до", lim.by],
  ];
  if (spec.dim === 3) fields.push(["Z от", lim.az], ["Z до", lim.bz]);
  for (const [label, value] of fields) {
    if (!Number.isFinite(value)) return `Поле «${label}» должно быть конечным числом.`;
    if (Math.abs(value) > 1e6) return `Поле «${label}» слишком велико по модулю.`;
  }
  if (!(lim.ax < lim.bx)) return "Нижняя граница X должна быть меньше верхней.";
  if (!(lim.ay < lim.by)) return "Нижняя граница Y должна быть меньше верхней.";
  if (spec.dim === 3 && !(lim.az < lim.bz)) return "Нижняя граница Z должна быть меньше верхней.";

  const sync = $("sync").checked;
  let nx = parseLoose($("nx").value);
  let ny = sync ? nx : parseLoose($("ny").value);
  let nz = sync ? nx : parseLoose($("nz").value);
  const axes = spec.dim === 3 ? [["nₓ", nx], ["nᵧ", ny], ["n_z", nz]] : [["nₓ", nx], ["nᵧ", ny]];
  for (const [label, value] of axes) {
    if (!Number.isInteger(value)) return `${label} должно быть целым числом.`;
    if (value < 1) return `${label} должно быть не меньше 1.`;
    if (value > (spec.dim === 3 ? 200 : 2000)) {
      return `${label} слишком велико. Для ${spec.dim === 3 ? "тройного" : "двойного"} интеграла максимум ${spec.dim === 3 ? "200" : "2 000"}.`;
    }
  }
  const cells = spec.dim === 3 ? nx * ny * nz : nx * ny;
  const cellCap = spec.dim === 3 ? 1_000_000 : 4_000_000;
  if (cells > cellCap) {
    return `Сетка слишком плотная: ${fmtInt(cells)} ячеек. Уменьшите число отрезков (максимум около ${fmtInt(cellCap)} ячеек).`;
  }

  const nMc = parseLoose($("nmc").value);
  const repeats = parseLoose($("repeats").value);
  if (!Number.isInteger(nMc) || nMc < 1 || nMc > 1_000_000) {
    return "Число точек Монте-Карло N должно быть целым от 1 до 1 000 000.";
  }
  if (!Number.isInteger(repeats) || repeats < 1 || repeats > 200) {
    return "Число повторов M должно быть целым от 1 до 200.";
  }
  if (nMc * repeats > 100_000_000) {
    return "Произведение N×M больше 100 000 000. Уменьшите число точек или повторов, иначе расчёт слишком долгий.";
  }
  const seed = parseLoose($("seed").value);
  if (!Number.isInteger(seed) || seed < 0 || seed > 4294967295) {
    return "Seed должен быть целым числом от 0 до 4 294 967 295.";
  }
  if (Number.isFinite(lastExact) && !Number.isFinite(lastExact)) {
    return "Точное значение не является конечным числом.";
  }
  return null;
}

function payload(methods) {
  const spec = currentIntegral();
  const sync = $("sync").checked;
  const nx = parseLoose($("nx").value);
  return {
    id: spec.id,
    lim: readLimits(),
    methods,
    nx,
    ny: sync ? nx : parseLoose($("ny").value),
    nz: sync ? nx : parseLoose($("nz").value),
    nMc: parseLoose($("nmc").value),
    repeats: parseLoose($("repeats").value),
    tableRepeats: parseLoose($("repeats").value),
    seed: parseLoose($("seed").value),
  };
}

function requestExact() {
  if (!ready) return;
  const spec = currentIntegral();
  const lim = readLimits();
  const needed = [lim.ax, lim.bx, lim.ay, lim.by];
  if (spec.dim === 3) needed.push(lim.az, lim.bz);
  applyIntegralView();
  if (!needed.every(Number.isFinite) || !(lim.ax < lim.bx) || !(lim.ay < lim.by) || (spec.dim === 3 && !(lim.az < lim.bz))) {
    lastExact = NaN;
    $("exact-value").textContent = "—";
    return;
  }
  exactReq += 1;
  worker.postMessage({ type: "exact", reqId: exactReq, id: spec.id, lim });
}

function run(methods) {
  const error = validate();
  if (error) {
    showAlert(error);
    return;
  }
  if (Number.isFinite(lastExact) === false && $("exact-value").textContent !== "…") {
    if (!Number.isFinite(lastExact)) {
      showAlert("Точное значение не является конечным числом. Уменьшите пределы интегрирования.");
      return;
    }
  }
  hideAlert();
  runReq += 1;
  setBusy(true);
  $("status").textContent = "Счёт идёт в модуле C++. Страницу можно прокручивать.";
  worker.postMessage({ type: "run", reqId: runReq, ...payload(methods) });
}

function nodesText(row, dim) {
  if (row.key === "mc") {
    return `N = ${fmtInt(row.samples)}, повторов ${fmtInt(row.repeats)}`;
  }
  if (row.key === "mid") {
    const grid = dim === 3 ? `${fmtInt(row.nx)} × ${fmtInt(row.ny)} × ${fmtInt(row.nz)}` : `${fmtInt(row.nx)} × ${fmtInt(row.ny)}`;
    return `${grid} ячеек`;
  }
  const gx = row.nx + 1;
  const gy = row.ny + 1;
  const gz = row.nz + 1;
  const grid = dim === 3 ? `${fmtInt(gx)} × ${fmtInt(gy)} × ${fmtInt(gz)}` : `${fmtInt(gx)} × ${fmtInt(gy)}`;
  const segments = dim === 3 ? `${fmtInt(row.nx)} × ${fmtInt(row.ny)} × ${fmtInt(row.nz)}` : `${fmtInt(row.nx)} × ${fmtInt(row.ny)}`;
  return `${grid} узлов, отрезков ${segments}`;
}

function renderTable(result) {
  const body = $("result-table").querySelector("tbody");
  body.replaceChildren();
  for (const row of result.rows) {
    const tr = document.createElement("tr");
    const rel = Number.isFinite(row.relError) ? fmt(row.relError, 4) : "не определена";
    const extra =
      row.key === "mc"
        ? `<span class="sub">среднее по ${fmtInt(row.repeats)} запускам<br>последний запуск: ${fmt(row.last)}<br>RMSE: ${fmt(row.rmse, 4)}</span>`
        : `<span class="sub">nₓ=${fmtInt(row.nx)}, nᵧ=${fmtInt(row.ny)}${result.dim === 3 ? `, n_z=${fmtInt(row.nz)}` : ""}</span>`;
    tr.innerHTML = `
      <td><span class="method-name">${row.name}</span>${extra}</td>
      <td class="num">${fmt(row.value)}</td>
      <td class="num">${fmt(result.exact)}</td>
      <td class="num">${fmt(row.absError, 4)}</td>
      <td class="num">${rel}</td>
      <td class="num">${fmtTime(row.timeMs)}</td>
      <td>${nodesText(row, result.dim)}</td>`;
    body.appendChild(tr);
  }
  const notes = $("notes");
  notes.replaceChildren();
  for (const text of result.notes) {
    const li = document.createElement("li");
    li.textContent = text;
    notes.appendChild(li);
  }
  $("table-note").textContent =
    "Численное значение Монте-Карло в таблице — среднее независимых запусков. Абсолютная погрешность для него считается от этого среднего; разброс показывает RMSE.";
}

function baseScales(xTitle, yTitle, xLog, yLog) {
  const grid = "rgba(243, 239, 228, 0.08)";
  const axis = (title, log) => ({
    type: log ? "logarithmic" : "linear",
    title: { display: true, text: title },
    grid: { color: grid },
    ticks: { maxTicksLimit: 8, color: color("--muted") },
  });
  return {
    responsive: true,
    maintainAspectRatio: false,
    interaction: { mode: "nearest", intersect: false },
    plugins: {
      legend: {
        position: "bottom",
        labels: { color: color("--fg"), boxWidth: 12, padding: 14, font: { family: color("--font") ? undefined : "sans-serif" } },
      },
      tooltip: {
        callbacks: {
          label(ctx) {
            const y = ctx.parsed.y;
            return `${ctx.dataset.label}: ${fmt(y, 6)}`;
          },
        },
      },
    },
    scales: {
      x: axis(xTitle, xLog),
      y: axis(yTitle, yLog),
    },
  };
}

function mount(id, config) {
  if (charts[id]) charts[id].destroy();
  charts[id] = new Chart($(id), config);
}

function finitePairs(xs, ys, floor = 0) {
  const out = [];
  xs.forEach((x, i) => {
    const y = ys[i];
    if (x > 0 && y > floor && Number.isFinite(x) && Number.isFinite(y)) out.push({ x, y });
  });
  return out;
}

function orderLabel(name, order) {
  const p = order && Number.isFinite(order.slope) ? ` · p̂ = ${fmtOrder(order.slope)}` : "";
  return name + p;
}

function renderOrders(result) {
  const rows = [
    ["mid", "Средние прямоугольники", 2],
    ["trap", "Трапеции", 2],
    ["simp", "Симпсон", 4],
    ["mc", "Монте-Карло", -0.5],
  ];
  const body = $("order-table").querySelector("tbody");
  body.replaceChildren();
  for (const [key, title, theory] of rows) {
    const fit = result.orders[key];
    if (!fit) continue;
    const tr = document.createElement("tr");
    tr.innerHTML = `
      <td>${title}</td>
      <td class="num">${fmtOrder(fit.slope)}</td>
      <td class="num">${fmtOrder(theory)}</td>
      <td class="num">${Number.isFinite(fit.r2) ? fmtOrder(fit.r2) : "—"}</td>
      <td class="num">${fmtInt(fit.used || 0)}</td>`;
    body.appendChild(tr);
  }
}

function theoryLine(points, slope) {
  if (points.length < 2 || !Number.isFinite(slope)) return null;
  const anchor = points[points.length - 1];
  const intercept = anchor.y - slope * anchor.x;
  return [points[0], points[points.length - 1]].map((p) => ({ x: p.x, y: intercept + slope * p.x }));
}

function setFigure(figId, canvasId, visible) {
  $(figId).hidden = !visible;
  if (!visible && charts[canvasId]) {
    charts[canvasId].destroy();
    delete charts[canvasId];
  }
}

function renderCharts(result) {
  Chart.defaults.color = color("--muted");
  Chart.defaults.borderColor = "rgba(243,239,228,0.08)";
  Chart.defaults.font.family = '"Plex Sans", "Segoe UI", sans-serif';

  const { series, exact, orders } = result;
  const hasQuad = Boolean(series.mid || series.trap || series.simp);
  setFigure("fig-quad-value", "chart-quad-value", hasQuad);
  setFigure("fig-abs", "chart-abs", hasQuad);
  setFigure("fig-order", "chart-order", hasQuad);
  setFigure("fig-mc-value", "chart-mc-value", series.nMc.length > 0);
  setFigure("fig-rmse", "chart-rmse", series.nMc.length > 0);
  setFigure("fig-mc-order", "chart-mc-order", series.nMc.length > 0);

  const styles = {
    mid: color("--chart-mid"),
    trap: color("--chart-trap"),
    simp: color("--chart-simp"),
  };
  const titles = {
    mid: "Средние прямоугольники",
    trap: "Трапеции",
    simp: "Симпсон",
  };

  if (hasQuad) {
    const datasets = [];
    for (const key of ["mid", "trap", "simp"]) {
      if (!series[key]) continue;
      datasets.push({
        label: titles[key],
        data: series.nQuad.map((n, i) => ({ x: n, y: series[key].value[i] })),
        borderColor: styles[key],
        backgroundColor: styles[key],
        tension: 0.15,
        pointRadius: 3,
      });
    }
    datasets.push({
      label: "Точное значение",
      data: series.nQuad.map((n) => ({ x: n, y: exact })),
      borderColor: color("--chart-exact"),
      pointRadius: 0,
      borderDash: [6, 4],
      borderWidth: 1.5,
    });
    const opt = baseScales("число отрезков n", "значение интеграла", true, false);
    opt.scales.y.grace = "10%";
    mount("chart-quad-value", { type: "line", data: { datasets }, options: opt });

    const absSets = [];
    for (const key of ["mid", "trap", "simp"]) {
      if (!series[key]) continue;
      const data = finitePairs(series.h, series[key].abs, 0);
      if (!data.length) continue;
      absSets.push({
        label: titles[key],
        data,
        borderColor: styles[key],
        backgroundColor: styles[key],
        pointRadius: 3,
        tension: 0.05,
      });
    }
    mount("chart-abs", {
      type: "line",
      data: { datasets: absSets },
      options: baseScales("шаг сетки h", "абсолютная погрешность E", true, true),
    });

    const orderSets = [];
    for (const key of ["mid", "trap", "simp"]) {
      if (!series[key]) continue;
      const raw = finitePairs(series.h, series[key].abs, result.yFloor);
      const data = raw.map((p) => ({ x: Math.log(p.x), y: Math.log(p.y) }));
      if (data.length) {
        orderSets.push({
          label: orderLabel(titles[key], orders[key]),
          data,
          borderColor: styles[key],
          backgroundColor: styles[key],
          pointRadius: 3,
        });
      }
    }
    const guide = color("--chart-guide");
    const anchorMid = finitePairs(series.h, (series.mid || series.trap || { abs: [] }).abs || [], result.yFloor).map(
      (p) => ({ x: Math.log(p.x), y: Math.log(p.y) }),
    );
    const anchorSimp = series.simp
      ? finitePairs(series.h, series.simp.abs, result.yFloor).map((p) => ({ x: Math.log(p.x), y: Math.log(p.y) }))
      : [];
    const line2 = theoryLine(anchorMid, 2);
    const line4 = theoryLine(anchorSimp, 4);
    if (line2) {
      orderSets.push({
        label: "Теория, наклон 2",
        data: line2,
        borderColor: guide,
        borderDash: [5, 5],
        pointRadius: 0,
        borderWidth: 1.25,
      });
    }
    if (line4) {
      orderSets.push({
        label: "Теория, наклон 4",
        data: line4,
        borderColor: guide,
        borderDash: [2, 4],
        pointRadius: 0,
        borderWidth: 1.25,
      });
    }
    mount("chart-order", {
      type: "line",
      data: { datasets: orderSets },
      options: baseScales("ln(h)", "ln(E)", false, false),
    });
  }

  if (series.nMc.length) {
    const mcOpt = baseScales("число точек N", "среднее значение", true, false);
    mcOpt.scales.y.grace = "10%";
    mount("chart-mc-value", {
      type: "line",
      data: {
        datasets: [
          {
            label: "Среднее повторов",
            data: series.nMc.map((n, i) => ({ x: n, y: series.mcMean[i] })),
            borderColor: color("--chart-mid"),
            backgroundColor: color("--chart-mid"),
            pointRadius: 3,
          },
          {
            label: "Точное значение",
            data: series.nMc.map((n) => ({ x: n, y: exact })),
            borderColor: color("--chart-exact"),
            borderDash: [6, 4],
            pointRadius: 0,
            borderWidth: 1.5,
          },
        ],
      },
      options: mcOpt,
    });

    const rmse = finitePairs(series.nMc, series.mcRmse, 0);
    mount("chart-rmse", {
      type: "line",
      data: {
        datasets: [
          {
            label: "RMSE",
            data: rmse,
            borderColor: color("--chart-simp"),
            backgroundColor: color("--chart-simp"),
            pointRadius: 3,
          },
        ],
      },
      options: baseScales("число точек N", "RMSE", true, true),
    });

    const logged = finitePairs(series.nMc, series.mcRmse, result.yFloor).map((p) => ({
      x: Math.log(p.x),
      y: Math.log(p.y),
    }));
    const sets = [];
    if (logged.length) {
      sets.push({
        label: orderLabel("Монте-Карло", orders.mc),
        data: logged,
        borderColor: color("--chart-mid"),
        backgroundColor: color("--chart-mid"),
        pointRadius: 3,
      });
    }
    const slope = theoryLine(logged, -0.5);
    if (slope) {
      sets.push({
        label: "Теория, наклон −0,5",
        data: slope,
        borderColor: color("--chart-guide"),
        borderDash: [5, 5],
        pointRadius: 0,
      });
    }
    mount("chart-mc-order", {
      type: "line",
      data: { datasets: sets },
      options: baseScales("ln(N)", "ln(RMSE)", false, false),
    });
  }
}

function showResult(result) {
  $("results").hidden = false;
  $("charts").hidden = false;
  renderTable(result);
  renderOrders(result);
  requestAnimationFrame(() => renderCharts(result));
  if (window.matchMedia("(max-width: 900px)").matches) {
    $("results").scrollIntoView({ behavior: window.matchMedia("(prefers-reduced-motion: reduce)").matches ? "auto" : "smooth", block: "start" });
  }
}

function resetForm() {
  $("integral").value = "0";
  $("ax").value = "0";
  $("bx").value = "1";
  $("ay").value = "0";
  $("by").value = "1";
  $("az").value = "0";
  $("bz").value = "1";
  $("sync").checked = true;
  $("nx").value = "32";
  $("ny").value = "32";
  $("nz").value = "32";
  $("nmc").value = "10000";
  $("repeats").value = "100";
  $("seed").value = "42";
  $("one-method").value = "mid";
  hideAlert();
  $("status").textContent = "";
  $("results").hidden = true;
  $("charts").hidden = true;
  for (const id of Object.keys(charts)) {
    charts[id].destroy();
    delete charts[id];
  }
  applyIntegralView();
  highlightChips();
  updateCost();
  requestExact();
}

function bootWorker() {
  worker = new Worker(new URL("./worker.js", import.meta.url), { type: "module" });
  worker.onmessage = (event) => {
    const msg = event.data;
    if (msg.type === "ready") {
      ready = true;
      $("core-status").textContent = "Вычислительное ядро: C++ / WebAssembly";
      $("core-status").classList.add("is-ready");
      setBusy(false);
      requestExact();
      return;
    }
    if (msg.type === "fatal") {
      $("core-status").textContent = "Модуль C++ не загрузился";
      showAlert(msg.message);
      return;
    }
    if (msg.type === "exact") {
      if (msg.reqId !== exactReq) return;
      lastExact = msg.value;
      $("exact-value").textContent = Number.isFinite(msg.value)
        ? fmt(msg.value, 12)
        : "не является конечным числом — уменьшите пределы";
      return;
    }
    if (msg.type === "progress" && msg.reqId === runReq) {
      $("progress-bar").style.width = `${Math.round(msg.fraction * 100)}%`;
      $("status").textContent = msg.message;
      return;
    }
    if (msg.type === "error" && msg.reqId === runReq) {
      setBusy(false);
      $("status").textContent = "";
      showAlert(msg.message);
      return;
    }
    if (msg.type === "result" && msg.reqId === runReq) {
      setBusy(false);
      $("status").textContent = "Готово. Графики построены по фактически посчитанным точкам.";
      showResult(msg.result);
    }
  };
  worker.onerror = () => {
    showAlert("Фоновый расчёт остановился из-за ошибки загрузки модуля.");
    setBusy(false);
  };
}

document.querySelectorAll("#quad-chips button").forEach((btn) => {
  btn.addEventListener("click", () => {
    $("nx").value = btn.dataset.n;
    if ($("sync").checked) {
      $("ny").value = btn.dataset.n;
      $("nz").value = btn.dataset.n;
    }
    highlightChips();
    updateCost();
  });
});
document.querySelectorAll("#mc-chips button").forEach((btn) => {
  btn.addEventListener("click", () => {
    $("nmc").value = btn.dataset.mc;
    highlightChips();
    updateCost();
  });
});

for (const id of ["ax", "bx", "ay", "by", "az", "bz", "nx", "ny", "nz", "nmc", "repeats", "seed"]) {
  $(id).addEventListener("input", () => {
    if (id === "nx" && $("sync").checked) {
      $("ny").value = $("nx").value;
      $("nz").value = $("nx").value;
    }
    highlightChips();
    updateCost();
    if (["ax", "bx", "ay", "by", "az", "bz"].includes(id)) requestExact();
  });
}

$("integral").addEventListener("change", () => {
  applyIntegralView();
  updateCost();
  requestExact();
});
$("sync").addEventListener("change", () => {
  if ($("sync").checked) {
    $("ny").value = $("nx").value;
    $("nz").value = $("nx").value;
  }
  applyIntegralView();
  updateCost();
});
$("lab-form").addEventListener("submit", (event) => {
  event.preventDefault();
  run(["mid", "trap", "simp", "mc"]);
});
$("run-one").addEventListener("click", () => run([$("one-method").value]));
$("reset").addEventListener("click", resetForm);
$("random-seed").addEventListener("click", () => {
  const buf = new Uint32Array(1);
  crypto.getRandomValues(buf);
  $("seed").value = String(buf[0]);
});

applyIntegralView();
highlightChips();
updateCost();
$("run-all").disabled = true;
$("run-one").disabled = true;
bootWorker();
