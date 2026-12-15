// Проверка уже собранного модуля WebAssembly в Node.js.
import { dirname, join } from "node:path";
import { fileURLToPath, pathToFileURL } from "node:url";

const root = dirname(dirname(fileURLToPath(import.meta.url)));
const createIntegrateModule = (await import(pathToFileURL(join(root, "web/wasm/integrate.js")).href)).default;
const m = await createIntegrateModule();

let failed = 0;
function expect(ok, message) {
  if (ok) console.log("OK  ", message);
  else {
    console.log("FAIL", message);
    failed += 1;
  }
}
function close(got, want, tol, message) {
  expect(Number.isFinite(got) && Math.abs(got - want) <= tol, `${message}: ${got} против ${want}`);
}

function read(ptr, n) {
  const out = [];
  for (let i = 0; i < n; i += 1) out.push(m.getValue(ptr + i * 8, "double"));
  return out;
}
function quad(id, method, nx, ny, nz) {
  const ptr = m._malloc(11 * 8);
  m._quad_integrate(id, method, 0, 1, 0, 1, 0, 1, nx, ny, nz, ptr);
  const row = read(ptr, 11);
  m._free(ptr);
  return row;
}

const e = Math.E;
const exact2 = (e - 1) ** 2;
const exactSin = 2 * Math.sin(1) - Math.sin(2);
const exact3 = (e - 1) ** 3;
close(m._exact_value(0, 0, 1, 0, 1, 0, 1), exact2, 1e-12, "точное e^{x+y}");
close(m._exact_value(1, 0, 1, 0, 1, 0, 1), exactSin, 1e-12, "точное sin(x+y)");
close(m._exact_value(2, 0, 1, 0, 1, 0, 1), exact3, 1e-12, "точное e^{x+y+z}");

const simp = quad(0, 2, 32, 32, 1);
close(simp[0], exact2, 5e-8, "Симпсон 2D, n=32");
const mid16 = quad(0, 0, 16, 16, 1);
const mid32 = quad(0, 0, 32, 32, 1);
const order = Math.log(mid16[1] / mid32[1]) / Math.log(2);
expect(order > 1.8 && order < 2.2, `порядок прямоугольников в WASM ≈ ${order}`);

const odd = quad(2, 2, 15, 16, 16);
expect(odd[8] === 1 && odd[5] === 16, "нечётный nₓ Симпсона увеличен до 16");
close(odd[0], exact3, 1e-5, "Симпсон 3D после коррекции");

const ptr = m._malloc(5 * 8);
m._mc_batch(0, 0, 1, 0, 1, 0, 1, 20000, 15, 0, 42, exact2, ptr);
const mc = read(ptr, 5);
m._free(ptr);
const mean = mc[0] / mc[4];
const rmse = Math.sqrt(mc[1] / mc[4]);
expect(Math.abs(mean - exact2) < 0.03 && rmse < 0.03, `Монте-Карло mean=${mean} rmse=${rmse}`);

if (failed) {
  console.log("Провалено:", failed);
  process.exit(1);
}
console.log("Модуль WebAssembly прошёл проверки.");
