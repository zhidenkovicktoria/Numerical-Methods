// Оркестрация расчётов. Сами интегралы считает модуль C++ / WebAssembly.
import createIntegrateModule from "./wasm/integrate.js";

const Y_FLOOR = 1e-12;
const METHOD_INDEX = { mid: 0, trap: 1, simp: 2 };

let mod = null;
let job = 0;

function readDoubles(ptr, n) {
  const out = new Array(n);
  for (let i = 0; i < n; i += 1) out[i] = mod.getValue(ptr + i * 8, "double");
  return out;
}

function quad(id, method, lim, nx, ny, nz) {
  const ptr = mod._malloc(11 * 8);
  try {
    mod._quad_integrate(id, method, lim.ax, lim.bx, lim.ay, lim.by, lim.az, lim.bz, nx | 0, ny | 0, nz | 0, ptr);
    const a = readDoubles(ptr, 11);
    return {
      value: a[0],
      absError: a[1],
      relError: a[2],
      timeMs: a[3],
      nodes: a[4],
      nx: a[5],
      ny: a[6],
      nz: a[7],
      adjX: a[8] === 1,
      adjY: a[9] === 1,
      adjZ: a[10] === 1,
    };
  } finally {
    mod._free(ptr);
  }
}

function mcBatch(id, lim, samples, repeats, offset, seed, exact) {
  const ptr = mod._malloc(5 * 8);
  try {
    mod._mc_batch(
      id,
      lim.ax,
      lim.bx,
      lim.ay,
      lim.by,
      lim.az,
      lim.bz,
      samples | 0,
      repeats | 0,
      offset | 0,
      seed >>> 0,
      exact,
      ptr,
    );
    const a = readDoubles(ptr, 5);
    return { sum: a[0], sumSq: a[1], last: a[2], timeMs: a[3], count: a[4] };
  } finally {
    mod._free(ptr);
  }
}

function fit(xs, ys) {
  const n = xs.length;
  if (n < 2) return { slope: NaN, intercept: NaN, r2: NaN, used: 0 };
  const xp = mod._malloc(n * 8);
  const yp = mod._malloc(n * 8);
  const out = mod._malloc(4 * 8);
  try {
    for (let i = 0; i < n; i += 1) {
      mod.setValue(xp + i * 8, xs[i], "double");
      mod.setValue(yp + i * 8, ys[i], "double");
    }
    mod._loglog_fit(xp, yp, n, Y_FLOOR, out);
    const a = readDoubles(out, 4);
    return { slope: a[0], intercept: a[1], r2: a[2], used: a[3] };
  } finally {
    mod._free(xp);
    mod._free(yp);
    mod._free(out);
  }
}

function yieldNow() {
  return new Promise((resolve) => setTimeout(resolve, 0));
}

function quadLevels(dim) {
  return dim === 3 ? [4, 8, 16, 32, 64] : [4, 8, 16, 32, 64, 128, 256];
}

function stepH(lim, n, dim) {
  const hx = (lim.bx - lim.ax) / n;
  const hy = (lim.by - lim.ay) / n;
  if (dim === 3) {
    const hz = (lim.bz - lim.az) / n;
    return Math.cbrt(hx * hy * hz);
  }
  return Math.sqrt(hx * hy);
}

function repeatsForLevel(samples, requested) {
  const cap = 5_000_000;
  let repeats = Math.floor(cap / samples);
  if (repeats < 1) repeats = 1;
  if (repeats > requested) repeats = requested;
  if (requested >= 8 && repeats < 8 && samples * 8 <= 12_000_000) repeats = 8;
  return repeats;
}

function batchSize(samples) {
  return Math.max(1, Math.min(25, Math.floor(2_000_000 / Math.max(1, samples))));
}

async function accumulateMc(id, lim, samples, repeats, seed, exact, onStep, signal) {
  let sum = 0;
  let sumSq = 0;
  let last = 0;
  let timeMs = 0;
  let count = 0;
  let offset = 0;
  while (offset < repeats) {
    if (signal.aborted()) {
      const error = new Error("cancelled");
      error.cancelled = true;
      throw error;
    }
    const take = Math.min(batchSize(samples), repeats - offset);
    const part = mcBatch(id, lim, samples, take, offset, seed, exact);
    sum += part.sum;
    sumSq += part.sumSq;
    last = part.last;
    timeMs += part.timeMs;
    count += part.count;
    offset += take;
    onStep();
    await yieldNow();
  }
  if (!count) throw new Error("Монте-Карло не выполнил ни одного запуска.");
  return {
    mean: sum / count,
    rmse: Math.sqrt(sumSq / count),
    last,
    timeMs,
    repeats: count,
    samples,
  };
}

function relError(approx, exact) {
  if (!Number.isFinite(approx) || !Number.isFinite(exact) || exact === 0) return NaN;
  return Math.abs(approx - exact) / Math.abs(exact);
}

async function compute(msg, myJob) {
  const signal = { aborted: () => myJob !== job };
  const { id, lim, methods } = msg;
  const dim = id === 2 ? 3 : 2;
  const exact = mod._exact_value(id, lim.ax, lim.bx, lim.ay, lim.by, lim.az, lim.bz);
  if (!Number.isFinite(exact)) {
    throw new Error("Точное значение не является конечным числом. Уменьшите пределы: экспонента переполняет тип double.");
  }

  const levels = quadLevels(dim);
  const quadMethods = methods.filter((name) => name !== "mc");
  const wantMc = methods.includes("mc");
  const mcLevels = [100, 1000, 10000, 100000, 1000000];
  let steps = 0;
  for (const name of quadMethods) steps += 1 + levels.length;
  if (wantMc) {
    steps += Math.ceil(msg.tableRepeats / batchSize(msg.nMc));
    for (const n of mcLevels) steps += Math.ceil(repeatsForLevel(n, msg.repeats) / batchSize(n));
  }
  let done = 0;
  const tick = (message) => {
    done += 1;
    self.postMessage({
      type: "progress",
      reqId: msg.reqId,
      fraction: Math.min(1, done / Math.max(1, steps)),
      message,
    });
  };

  const names = {
    mid: "Средние прямоугольники",
    trap: "Трапеции",
    simp: "Симпсон",
    mc: "Монте-Карло",
  };
  const rows = [];
  const notes = [];
  const adjustments = [];

  for (const name of quadMethods) {
    if (signal.aborted()) throw Object.assign(new Error("cancelled"), { cancelled: true });
    const raw = quad(id, METHOD_INDEX[name], lim, msg.nx, msg.ny, dim === 3 ? msg.nz : 1);
    if (!Number.isFinite(raw.value)) {
      throw new Error("Квадратура вернула нечисловой результат. Проверьте пределы и число разбиений.");
    }
    if (name === "simp") {
      const bits = [];
      if (raw.adjX) bits.push(`nₓ: ${msg.nx} → ${raw.nx}`);
      if (raw.adjY) bits.push(`nᵧ: ${msg.ny} → ${raw.ny}`);
      if (dim === 3 && raw.adjZ) bits.push(`n_z: ${msg.nz} → ${raw.nz}`);
      if (bits.length) adjustments.push(bits.join(", "));
    }
    rows.push({
      key: name,
      name: names[name],
      value: raw.value,
      absError: raw.absError,
      relError: raw.relError,
      timeMs: raw.timeMs,
      nodes: raw.nodes,
      nx: raw.nx,
      ny: raw.ny,
      nz: raw.nz,
      samples: 0,
      repeats: 0,
      mean: null,
      rmse: null,
      last: null,
    });
    tick(`${names[name]}, таблица`);
    await yieldNow();
  }

  let mcRow = null;
  if (wantMc) {
    const stats = await accumulateMc(id, lim, msg.nMc, msg.tableRepeats, msg.seed, exact, () => {
      tick(`Монте-Карло, таблица, N = ${msg.nMc.toLocaleString("ru-RU")}`);
    }, signal);
    mcRow = {
      key: "mc",
      name: names.mc,
      value: stats.mean,
      absError: Math.abs(stats.mean - exact),
      relError: relError(stats.mean, exact),
      timeMs: stats.timeMs,
      nodes: stats.samples,
      nx: 0,
      ny: 0,
      nz: 0,
      samples: stats.samples,
      repeats: stats.repeats,
      mean: stats.mean,
      rmse: stats.rmse,
      last: stats.last,
    };
    rows.push(mcRow);
    if (stats.repeats !== msg.repeats) {
      notes.push(
        `В таблице число повторов Монте-Карло уменьшено с ${msg.repeats} до ${stats.repeats}: произведение N×M ограничено, чтобы расчёт не занимал память и не подвешивал вкладку.`,
      );
    }
  }

  const series = {
    nQuad: levels,
    h: levels.map((n) => stepH(lim, n, dim)),
    mid: null,
    trap: null,
    simp: null,
    nMc: [],
    mcMean: [],
    mcRmse: [],
    mcRepeats: [],
  };

  for (const name of quadMethods) {
    const values = [];
    const abs = [];
    for (const n of levels) {
      if (signal.aborted()) throw Object.assign(new Error("cancelled"), { cancelled: true });
      const raw = quad(id, METHOD_INDEX[name], lim, n, n, dim === 3 ? n : 1);
      values.push(raw.value);
      abs.push(raw.absError);
      tick(`${names[name]}, сходимость, n = ${n}`);
      await yieldNow();
    }
    series[name] = { value: values, abs };
  }

  let reduced = false;
  if (wantMc) {
    for (const n of mcLevels) {
      const repeats = repeatsForLevel(n, msg.repeats);
      if (repeats < msg.repeats) reduced = true;
      const stats = await accumulateMc(id, lim, n, repeats, msg.seed, exact, () => {
        tick(`Монте-Карло, сходимость, N = ${n.toLocaleString("ru-RU")}`);
      }, signal);
      series.nMc.push(n);
      series.mcMean.push(stats.mean);
      series.mcRmse.push(stats.rmse);
      series.mcRepeats.push(stats.repeats);
    }
  }

  if (adjustments.length) {
    notes.unshift(
      `Для Симпсона число отрезков по каждой оси должно быть чётным, поэтому оно увеличено: ${adjustments.join("; ")}.`,
    );
  }
  if (reduced) {
    notes.push(
      "На графике Монте-Карло для больших N число независимых повторов меньше выбранного M (не больше нескольких миллионов проб на уровень), иначе вкладка надолго перестаёт отвечать. RMSE всё равно считается по повторным запускам.",
    );
  }

  const orders = {};
  let dropped = false;
  for (const name of ["mid", "trap", "simp"]) {
    if (!series[name]) {
      orders[name] = null;
      continue;
    }
    const xs = [];
    const ys = [];
    series.h.forEach((h, i) => {
      const e = series[name].abs[i];
      if (!(e > Y_FLOOR)) dropped = true;
      xs.push(h);
      ys.push(e);
    });
    orders[name] = fit(xs, ys);
  }
  if (wantMc) {
    series.mcRmse.forEach((e) => {
      if (!(e > Y_FLOOR)) dropped = true;
    });
    orders.mc = fit(series.nMc, series.mcRmse);
  } else {
    orders.mc = null;
  }
  if (dropped) {
    notes.push(
      "Точки с абсолютной погрешностью не выше 10⁻¹² исключены из логарифмических графиков и из оценки порядка: дальше влияет машинная точность, а логарифм нуля не определён.",
    );
  }

  return { exact, dim, rows, series, orders, notes, yFloor: Y_FLOOR };
}

self.onmessage = (event) => {
  const msg = event.data;
  if (!mod) return;
  if (msg.type === "cancel") {
    job += 1;
    return;
  }
  if (msg.type === "exact") {
    const value = mod._exact_value(msg.id, msg.lim.ax, msg.lim.bx, msg.lim.ay, msg.lim.by, msg.lim.az, msg.lim.bz);
    self.postMessage({ type: "exact", reqId: msg.reqId, value });
    return;
  }
  if (msg.type === "run") {
    job += 1;
    const myJob = job;
    compute(msg, myJob)
      .then((result) => {
        if (myJob === job) self.postMessage({ type: "result", reqId: msg.reqId, result });
      })
      .catch((error) => {
        if (error && error.cancelled) return;
        if (myJob === job) {
          self.postMessage({
            type: "error",
            reqId: msg.reqId,
            message: error && error.message ? error.message : "Не удалось выполнить расчёт.",
          });
        }
      });
  }
};

createIntegrateModule()
  .then((ready) => {
    mod = ready;
    self.postMessage({ type: "ready" });
  })
  .catch((error) => {
    self.postMessage({
      type: "fatal",
      message: error && error.message ? error.message : "Не удалось загрузить модуль WebAssembly.",
    });
  });
