#pragma once

// Численное интегрирование по прямоугольнику (2D) и параллелепипеду (3D).
// Реализованы составные формулы средних прямоугольников, трапеций и Симпсона
// (тензорное произведение одномерных весов) и метод Монте-Карло.

#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>

struct Domain {
  double ax, bx;
  double ay, by;
  double az, bz;
};

struct QuadResult {
  double value;
  double milliseconds;
  std::int64_t nodes;
  int nx;
  int ny;
  int nz;
  bool nx_adjusted;
  bool ny_adjusted;
  bool nz_adjusted;
};

struct McBatch {
  double sum_values;
  double sum_sq_err;
  double last;
  double milliseconds;
  int count;
};

struct Fit {
  double slope;
  double intercept;
  double r2;
  int used;
};

inline bool is_dim3(int integral_id) { return integral_id == 2; }

// Точные первообразные выбранных подынтегральных функций.
// №1: ∫_a^b ∫_c^d exp(x+y) dy dx = (e^b - e^a)(e^d - e^c)
// №2: ∫_a^b ∫_c^d sin(x+y) dy dx = -sin(b+d) + sin(a+d) + sin(b+c) - sin(a+c)
// №3: ∫ exp(x+y+z) = (e^b-e^a)(e^d-e^c)(e^g-e^e)
inline double exact_integral(int integral_id, const Domain& d) {
  switch (integral_id) {
    case 0: {
      return (std::exp(d.bx) - std::exp(d.ax)) * (std::exp(d.by) - std::exp(d.ay));
    }
    case 1: {
      return -std::sin(d.bx + d.by) + std::sin(d.ax + d.by) + std::sin(d.bx + d.ay) -
             std::sin(d.ax + d.ay);
    }
    case 2: {
      return (std::exp(d.bx) - std::exp(d.ax)) * (std::exp(d.by) - std::exp(d.ay)) *
             (std::exp(d.bz) - std::exp(d.az));
    }
    default:
      return std::numeric_limits<double>::quiet_NaN();
  }
}

inline double absolute_error(double approx, double exact) {
  if (!std::isfinite(approx) || !std::isfinite(exact)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return std::fabs(approx - exact);
}

// Относительная погрешность не определена при нулевом точном значении.
inline double relative_error(double approx, double exact) {
  if (!std::isfinite(approx) || !std::isfinite(exact) || exact == 0.0) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  return std::fabs(approx - exact) / std::fabs(exact);
}

template <int Id>
struct Integrand {
  double operator()(double x, double y, double z) const {
    if constexpr (Id == 0) {
      return std::exp(x + y);
    } else if constexpr (Id == 1) {
      return std::sin(x + y);
    } else if constexpr (Id == 2) {
      return std::exp(x + y + z);
    } else {
      return std::numeric_limits<double>::quiet_NaN();
    }
  }
};

inline double trap_weight(int i, int n) { return (i == 0 || i == n) ? 0.5 : 1.0; }

// Крайние узлы — 1, нечётный индекс — 4, чётный внутренний — 2.
inline double simpson_weight(int i, int n) {
  if (i == 0 || i == n) return 1.0;
  return (i & 1) ? 4.0 : 2.0;
}

// Симпсону нужно чётное число отрезков. Нечётное увеличиваем на 1, меньше 2 — до 2.
inline int even_segments(int n, bool* changed) {
  int used = n;
  if (used < 2) used = 2;
  if (used & 1) ++used;
  if (changed) *changed = used != n;
  return used;
}

inline QuadResult nan_quad() {
  QuadResult r{};
  r.value = std::numeric_limits<double>::quiet_NaN();
  r.milliseconds = 0;
  r.nodes = 0;
  return r;
}

template <typename F>
QuadResult midpoint_2d(const F& f, const Domain& d, int nx, int ny) {
  if (nx < 1 || ny < 1) return nan_quad();
  const double hx = (d.bx - d.ax) / static_cast<double>(nx);
  const double hy = (d.by - d.ay) / static_cast<double>(ny);
  const auto t0 = std::chrono::steady_clock::now();
  double sum = 0.0;
  for (int i = 0; i < nx; ++i) {
    const double x = d.ax + (static_cast<double>(i) + 0.5) * hx;
    for (int j = 0; j < ny; ++j) {
      const double y = d.ay + (static_cast<double>(j) + 0.5) * hy;
      sum += f(x, y, 0.0);
    }
  }
  const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  QuadResult r{};
  r.value = hx * hy * sum;
  r.milliseconds = ms;
  r.nodes = static_cast<std::int64_t>(nx) * ny;
  r.nx = nx;
  r.ny = ny;
  r.nz = 0;
  return r;
}

template <typename F>
QuadResult midpoint_3d(const F& f, const Domain& d, int nx, int ny, int nz) {
  if (nx < 1 || ny < 1 || nz < 1) return nan_quad();
  const double hx = (d.bx - d.ax) / static_cast<double>(nx);
  const double hy = (d.by - d.ay) / static_cast<double>(ny);
  const double hz = (d.bz - d.az) / static_cast<double>(nz);
  const auto t0 = std::chrono::steady_clock::now();
  double sum = 0.0;
  for (int i = 0; i < nx; ++i) {
    const double x = d.ax + (static_cast<double>(i) + 0.5) * hx;
    for (int j = 0; j < ny; ++j) {
      const double y = d.ay + (static_cast<double>(j) + 0.5) * hy;
      for (int k = 0; k < nz; ++k) {
        const double z = d.az + (static_cast<double>(k) + 0.5) * hz;
        sum += f(x, y, z);
      }
    }
  }
  const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  QuadResult r{};
  r.value = hx * hy * hz * sum;
  r.milliseconds = ms;
  r.nodes = static_cast<std::int64_t>(nx) * ny * nz;
  r.nx = nx;
  r.ny = ny;
  r.nz = nz;
  return r;
}

template <typename F>
QuadResult trapezoid_2d(const F& f, const Domain& d, int nx, int ny) {
  if (nx < 1 || ny < 1) return nan_quad();
  const double hx = (d.bx - d.ax) / static_cast<double>(nx);
  const double hy = (d.by - d.ay) / static_cast<double>(ny);
  const auto t0 = std::chrono::steady_clock::now();
  double sum = 0.0;
  for (int i = 0; i <= nx; ++i) {
    const double x = d.ax + static_cast<double>(i) * hx;
    const double wx = trap_weight(i, nx);
    for (int j = 0; j <= ny; ++j) {
      const double y = d.ay + static_cast<double>(j) * hy;
      sum += wx * trap_weight(j, ny) * f(x, y, 0.0);
    }
  }
  const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  QuadResult r{};
  r.value = hx * hy * sum;
  r.milliseconds = ms;
  r.nodes = static_cast<std::int64_t>(nx + 1) * (ny + 1);
  r.nx = nx;
  r.ny = ny;
  r.nz = 0;
  return r;
}

template <typename F>
QuadResult trapezoid_3d(const F& f, const Domain& d, int nx, int ny, int nz) {
  if (nx < 1 || ny < 1 || nz < 1) return nan_quad();
  const double hx = (d.bx - d.ax) / static_cast<double>(nx);
  const double hy = (d.by - d.ay) / static_cast<double>(ny);
  const double hz = (d.bz - d.az) / static_cast<double>(nz);
  const auto t0 = std::chrono::steady_clock::now();
  double sum = 0.0;
  for (int i = 0; i <= nx; ++i) {
    const double x = d.ax + static_cast<double>(i) * hx;
    const double wx = trap_weight(i, nx);
    for (int j = 0; j <= ny; ++j) {
      const double y = d.ay + static_cast<double>(j) * hy;
      const double wy = trap_weight(j, ny);
      for (int k = 0; k <= nz; ++k) {
        const double z = d.az + static_cast<double>(k) * hz;
        sum += wx * wy * trap_weight(k, nz) * f(x, y, z);
      }
    }
  }
  const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  QuadResult r{};
  r.value = hx * hy * hz * sum;
  r.milliseconds = ms;
  r.nodes = static_cast<std::int64_t>(nx + 1) * (ny + 1) * (nz + 1);
  r.nx = nx;
  r.ny = ny;
  r.nz = nz;
  return r;
}

template <typename F>
QuadResult simpson_2d(const F& f, const Domain& d, int nx_in, int ny_in) {
  bool cx = false, cy = false;
  const int nx = even_segments(nx_in, &cx);
  const int ny = even_segments(ny_in, &cy);
  const double hx = (d.bx - d.ax) / static_cast<double>(nx);
  const double hy = (d.by - d.ay) / static_cast<double>(ny);
  const auto t0 = std::chrono::steady_clock::now();
  double sum = 0.0;
  for (int i = 0; i <= nx; ++i) {
    const double x = d.ax + static_cast<double>(i) * hx;
    const double wx = simpson_weight(i, nx);
    for (int j = 0; j <= ny; ++j) {
      const double y = d.ay + static_cast<double>(j) * hy;
      sum += wx * simpson_weight(j, ny) * f(x, y, 0.0);
    }
  }
  const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  QuadResult r{};
  // I ≈ (hx hy / 9) Σ w_i w_j f
  r.value = (hx * hy / 9.0) * sum;
  r.milliseconds = ms;
  r.nodes = static_cast<std::int64_t>(nx + 1) * (ny + 1);
  r.nx = nx;
  r.ny = ny;
  r.nz = 0;
  r.nx_adjusted = cx;
  r.ny_adjusted = cy;
  return r;
}

template <typename F>
QuadResult simpson_3d(const F& f, const Domain& d, int nx_in, int ny_in, int nz_in) {
  bool cx = false, cy = false, cz = false;
  const int nx = even_segments(nx_in, &cx);
  const int ny = even_segments(ny_in, &cy);
  const int nz = even_segments(nz_in, &cz);
  const double hx = (d.bx - d.ax) / static_cast<double>(nx);
  const double hy = (d.by - d.ay) / static_cast<double>(ny);
  const double hz = (d.bz - d.az) / static_cast<double>(nz);
  const auto t0 = std::chrono::steady_clock::now();
  double sum = 0.0;
  for (int i = 0; i <= nx; ++i) {
    const double x = d.ax + static_cast<double>(i) * hx;
    const double wx = simpson_weight(i, nx);
    for (int j = 0; j <= ny; ++j) {
      const double y = d.ay + static_cast<double>(j) * hy;
      const double wy = simpson_weight(j, ny);
      for (int k = 0; k <= nz; ++k) {
        const double z = d.az + static_cast<double>(k) * hz;
        sum += wx * wy * simpson_weight(k, nz) * f(x, y, z);
      }
    }
  }
  const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  QuadResult r{};
  // I ≈ (hx hy hz / 27) Σ w_i w_j w_k f
  r.value = (hx * hy * hz / 27.0) * sum;
  r.milliseconds = ms;
  r.nodes = static_cast<std::int64_t>(nx + 1) * (ny + 1) * (nz + 1);
  r.nx = nx;
  r.ny = ny;
  r.nz = nz;
  r.nx_adjusted = cx;
  r.ny_adjusted = cy;
  r.nz_adjusted = cz;
  return r;
}

enum class QuadMethod { Midpoint = 0, Trapezoid = 1, Simpson = 2 };

template <typename F>
QuadResult integrate_quad(QuadMethod method, const F& f, int dim, const Domain& d, int nx, int ny, int nz) {
  if (dim == 3) {
    if (method == QuadMethod::Midpoint) return midpoint_3d(f, d, nx, ny, nz);
    if (method == QuadMethod::Trapezoid) return trapezoid_3d(f, d, nx, ny, nz);
    return simpson_3d(f, d, nx, ny, nz);
  }
  if (method == QuadMethod::Midpoint) return midpoint_2d(f, d, nx, ny);
  if (method == QuadMethod::Trapezoid) return trapezoid_2d(f, d, nx, ny);
  return simpson_2d(f, d, nx, ny);
}

// Независимый seed каждого повтора: один базовый seed воспроизводит всю серию.
inline std::uint32_t mix_seed(std::uint32_t x) {
  x ^= x >> 16;
  x *= 0x7feb352du;
  x ^= x >> 15;
  x *= 0x846ca68bu;
  x ^= x >> 16;
  return x == 0u ? 1u : x;
}

inline std::uint32_t mc_seed(std::uint32_t base, std::uint32_t samples, std::uint32_t repeat_index) {
  const std::uint32_t x = base ^ (samples * 0x9e3779b9u) ^ ((repeat_index + 1u) * 0x85ebca6bu);
  return mix_seed(x);
}

template <typename F>
McBatch monte_carlo_batch(const F& f, int dim, const Domain& d, int samples, int repeats,
                          int repeat_offset, std::uint32_t base_seed, double exact) {
  McBatch batch{};
  if (samples < 1 || repeats < 1 || (dim != 2 && dim != 3)) return batch;
  const double volume = (d.bx - d.ax) * (d.by - d.ay) * (dim == 3 ? (d.bz - d.az) : 1.0);
  std::uniform_real_distribution<double> ux(d.ax, d.bx);
  std::uniform_real_distribution<double> uy(d.ay, d.by);
  std::uniform_real_distribution<double> uz(d.az, d.bz);
  const auto t0 = std::chrono::steady_clock::now();
  for (int r = 0; r < repeats; ++r) {
    const auto index = static_cast<std::uint32_t>(repeat_offset + r);
    std::mt19937 rng(mc_seed(base_seed, static_cast<std::uint32_t>(samples), index));
    double acc = 0.0;
    if (dim == 3) {
      for (int i = 0; i < samples; ++i) acc += f(ux(rng), uy(rng), uz(rng));
    } else {
      for (int i = 0; i < samples; ++i) acc += f(ux(rng), uy(rng), 0.0);
    }
    const double estimate = volume * (acc / static_cast<double>(samples));
    const double err = estimate - exact;
    batch.sum_values += estimate;
    batch.sum_sq_err += err * err;
    batch.last = estimate;
    batch.count += 1;
  }
  batch.milliseconds =
      std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  return batch;
}

// Линейная регрессия ln(y) = intercept + slope * ln(x).
// Точки с неположительным x, неконечными значениями или y <= y_floor отбрасываются:
// логарифм нулевой погрешности не определён, а слишком малая погрешность — шум double.
inline Fit loglog_regression(const double* xs, const double* ys, int n, double y_floor) {
  Fit fit{};
  fit.slope = std::numeric_limits<double>::quiet_NaN();
  fit.intercept = std::numeric_limits<double>::quiet_NaN();
  fit.r2 = std::numeric_limits<double>::quiet_NaN();
  if (!xs || !ys || n <= 0) return fit;

  double sx = 0, sy = 0, sxx = 0, sxy = 0;
  for (int i = 0; i < n; ++i) {
    const double x = xs[i];
    const double y = ys[i];
    if (!(x > 0.0) || !(y > y_floor) || !std::isfinite(x) || !std::isfinite(y)) continue;
    const double lx = std::log(x);
    const double ly = std::log(y);
    sx += lx;
    sy += ly;
    sxx += lx * lx;
    sxy += lx * ly;
    ++fit.used;
  }
  if (fit.used < 2) return fit;
  const double m = static_cast<double>(fit.used);
  const double denom = m * sxx - sx * sx;
  if (!(std::fabs(denom) > 0.0)) return fit;
  fit.slope = (m * sxy - sx * sy) / denom;
  fit.intercept = (sy - fit.slope * sx) / m;
  const double mean_y = sy / m;
  double ss_tot = 0, ss_res = 0;
  for (int i = 0; i < n; ++i) {
    const double x = xs[i];
    const double y = ys[i];
    if (!(x > 0.0) || !(y > y_floor) || !std::isfinite(x) || !std::isfinite(y)) continue;
    const double lx = std::log(x);
    const double ly = std::log(y);
    const double pred = fit.intercept + fit.slope * lx;
    ss_tot += (ly - mean_y) * (ly - mean_y);
    ss_res += (ly - pred) * (ly - pred);
  }
  fit.r2 = ss_tot == 0.0 ? 1.0 : 1.0 - ss_res / ss_tot;
  return fit;
}
