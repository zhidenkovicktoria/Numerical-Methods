// C-интерфейс вычислительного ядра для WebAssembly.
// Вся арифметика интегралов выполняется здесь, в C++, а не в JavaScript.

#include "integrate.hpp"

#include <emscripten/emscripten.h>

namespace {

QuadMethod method_from_id(int method) {
  if (method == 1) return QuadMethod::Trapezoid;
  if (method == 2) return QuadMethod::Simpson;
  return QuadMethod::Midpoint;
}

template <int Id>
void quad_into(int method, const Domain& d, int nx, int ny, int nz, double* out) {
  const int dim = Id == 2 ? 3 : 2;
  const QuadResult r =
      integrate_quad(method_from_id(method), Integrand<Id>{}, dim, d, nx, ny, nz);
  const double exact = exact_integral(Id, d);
  out[0] = r.value;
  out[1] = absolute_error(r.value, exact);
  out[2] = relative_error(r.value, exact);
  out[3] = r.milliseconds;
  out[4] = static_cast<double>(r.nodes);
  out[5] = static_cast<double>(r.nx);
  out[6] = static_cast<double>(r.ny);
  out[7] = static_cast<double>(r.nz);
  out[8] = r.nx_adjusted ? 1.0 : 0.0;
  out[9] = r.ny_adjusted ? 1.0 : 0.0;
  out[10] = r.nz_adjusted ? 1.0 : 0.0;
}

template <int Id>
void mc_into(const Domain& d, int samples, int repeats, int offset, unsigned int seed, double exact,
             double* out) {
  const int dim = Id == 2 ? 3 : 2;
  const McBatch b = monte_carlo_batch(Integrand<Id>{}, dim, d, samples, repeats, offset, seed, exact);
  out[0] = b.sum_values;
  out[1] = b.sum_sq_err;
  out[2] = b.last;
  out[3] = b.milliseconds;
  out[4] = static_cast<double>(b.count);
}

}  // namespace

extern "C" {

EMSCRIPTEN_KEEPALIVE
double exact_value(int id, double ax, double bx, double ay, double by, double az, double bz) {
  Domain d{ax, bx, ay, by, az, bz};
  return exact_integral(id, d);
}

// out[11]: value, abs, rel, ms, nodes, nx, ny, nz, adj_x, adj_y, adj_z
EMSCRIPTEN_KEEPALIVE
void quad_integrate(int id, int method, double ax, double bx, double ay, double by, double az,
                    double bz, int nx, int ny, int nz, double* out) {
  if (!out) return;
  Domain d{ax, bx, ay, by, az, bz};
  if (id == 0) quad_into<0>(method, d, nx, ny, nz, out);
  else if (id == 1) quad_into<1>(method, d, nx, ny, nz, out);
  else if (id == 2) quad_into<2>(method, d, nx, ny, nz, out);
  else out[0] = std::numeric_limits<double>::quiet_NaN();
}

// out[5]: sum(values), sum((I-exact)^2), last, ms, count
EMSCRIPTEN_KEEPALIVE
void mc_batch(int id, double ax, double bx, double ay, double by, double az, double bz, int samples,
              int repeats, int repeat_offset, unsigned int seed, double exact, double* out) {
  if (!out) return;
  Domain d{ax, bx, ay, by, az, bz};
  if (id == 0) mc_into<0>(d, samples, repeats, repeat_offset, seed, exact, out);
  else if (id == 1) mc_into<1>(d, samples, repeats, repeat_offset, seed, exact, out);
  else if (id == 2) mc_into<2>(d, samples, repeats, repeat_offset, seed, exact, out);
  else out[0] = std::numeric_limits<double>::quiet_NaN();
}

// out[4]: slope, intercept, r2, used
EMSCRIPTEN_KEEPALIVE
void loglog_fit(const double* xs, const double* ys, int n, double y_floor, double* out) {
  if (!out) return;
  const Fit fit = loglog_regression(xs, ys, n, y_floor);
  out[0] = fit.slope;
  out[1] = fit.intercept;
  out[2] = fit.r2;
  out[3] = static_cast<double>(fit.used);
}

}
