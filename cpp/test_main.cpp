// Проверка формул, весов и порядков сходимости на аналитических интегралах.
#include "integrate.hpp"

#include <cmath>
#include <iostream>
#include <string>

namespace {

int g_failed = 0;

void expect(bool ok, const std::string& message) {
  if (ok) {
    std::cout << "OK   " << message << "\n";
  } else {
    std::cout << "FAIL " << message << "\n";
    ++g_failed;
  }
}

void expect_close(double got, double want, double tol, const std::string& message) {
  const bool ok = std::isfinite(got) && std::isfinite(want) && std::fabs(got - want) <= tol;
  if (ok) {
    std::cout << "OK   " << message << "\n";
  } else {
    std::cout << "FAIL " << message << " got " << got << " want " << want << "\n";
    ++g_failed;
  }
}

Domain unit2() { return Domain{0, 1, 0, 1, 0, 1}; }
Domain unit3() { return Domain{0, 1, 0, 1, 0, 1}; }

double order_from_ratio(double coarse, double fine) { return std::log(coarse / fine) / std::log(2.0); }

}  // namespace

int main() {
  const double e = std::exp(1.0);
  const double exact_exp2 = (e - 1.0) * (e - 1.0);
  const double exact_sin = 2.0 * std::sin(1.0) - std::sin(2.0);
  const double exact_exp3 = (e - 1.0) * (e - 1.0) * (e - 1.0);

  expect_close(exact_integral(0, unit2()), exact_exp2, 1e-12, "точное e^{x+y} на [0,1]^2");
  expect_close(exact_integral(1, unit2()), exact_sin, 1e-12, "точное sin(x+y) на [0,1]^2");
  expect_close(exact_integral(2, unit3()), exact_exp3, 1e-12, "точное e^{x+y+z} на [0,1]^3");

  Domain shifted{0.2, 1.4, -0.3, 0.8, 0.5, 1.1};
  const double manual_sin = -std::sin(shifted.bx + shifted.by) + std::sin(shifted.ax + shifted.by) +
                            std::sin(shifted.bx + shifted.ay) - std::sin(shifted.ax + shifted.ay);
  expect_close(exact_integral(1, shifted), manual_sin, 1e-12, "sin на сдвинутой области");
  expect(std::isnan(relative_error(1.0, 0.0)), "относительная погрешность при нуле не определена");

  auto constant = [](double, double, double) { return 1.0; };
  auto linear = [](double x, double y, double) { return x + y; };
  auto cubic = [](double x, double, double) { return x * x * x; };
  Domain box{0, 2, 0, 3, 0, 4};
  Domain lin_box{0, 2, -1, 3, 0, 1};

  expect_close(midpoint_2d(constant, box, 3, 5).value, 6.0, 1e-12, "прямоугольники: константа, площадь 6");
  expect_close(trapezoid_2d(constant, box, 3, 5).value, 6.0, 1e-12, "трапеции: константа, площадь 6");
  expect_close(simpson_2d(constant, box, 4, 4).value, 6.0, 1e-12, "Симпсон: константа, площадь 6");
  expect_close(midpoint_3d(constant, box, 3, 4, 5).value, 24.0, 1e-12, "прямоугольники 3D: объём 24");
  expect_close(trapezoid_3d(constant, box, 3, 4, 5).value, 24.0, 1e-12, "трапеции 3D: объём 24");
  expect_close(simpson_3d(constant, box, 4, 4, 4).value, 24.0, 1e-12, "Симпсон 3D: объём 24");

  expect_close(midpoint_2d(linear, lin_box, 5, 7).value, 16.0, 1e-10, "прямоугольники точны для x+y");
  expect_close(trapezoid_2d(linear, lin_box, 5, 7).value, 16.0, 1e-10, "трапеции точны для x+y");
  expect_close(simpson_2d(linear, lin_box, 4, 6).value, 16.0, 1e-10, "Симпсон точен для x+y");
  expect_close(simpson_2d(cubic, unit2(), 4, 4).value, 0.25, 1e-12, "Симпсон точен для x^3");
  expect_close(simpson_3d(cubic, unit3(), 4, 4, 4).value, 0.25, 1e-12, "Симпсон 3D точен для x^3");
  expect(std::fabs(trapezoid_2d(cubic, unit2(), 2, 2).value - 0.25) > 1e-4,
         "трапеции не точны для x^3 — веса отличаются от Симпсона");

  auto odd = simpson_2d(cubic, unit2(), 5, 5);
  expect(odd.nx == 6 && odd.ny == 6 && odd.nx_adjusted && odd.ny_adjusted,
         "нечётное число отрезков Симпсона увеличивается до чётного");
  expect_close(odd.value, simpson_2d(cubic, unit2(), 6, 6).value, 0.0, "скорректированный Симпсон совпадает с n=6");

  Integrand<0> exp2;
  Integrand<1> sin2;
  Integrand<2> exp3;
  const double ref_exp = exact_integral(0, unit2());
  const double ref_exp3 = exact_integral(2, unit3());

  const double mid64 = std::fabs(midpoint_2d(exp2, unit2(), 64, 64).value - ref_exp);
  const double trap64 = std::fabs(trapezoid_2d(exp2, unit2(), 64, 64).value - ref_exp);
  const double simp64 = std::fabs(simpson_2d(exp2, unit2(), 64, 64).value - ref_exp);
  expect(mid64 < 1e-3 && trap64 < 1e-3 && simp64 < 1e-8, "малые ошибки на e^{x+y}, n=64");
  expect(simp64 < mid64 * 1e-3 && simp64 < trap64 * 1e-3, "Симпсон заметно точнее на гладкой функции");

  auto err_mid = [&](int n) { return std::fabs(midpoint_2d(exp2, unit2(), n, n).value - ref_exp); };
  auto err_trap = [&](int n) { return std::fabs(trapezoid_2d(exp2, unit2(), n, n).value - ref_exp); };
  auto err_simp = [&](int n) { return std::fabs(simpson_2d(exp2, unit2(), n, n).value - ref_exp); };
  const double p_mid = order_from_ratio(err_mid(16), err_mid(32));
  const double p_trap = order_from_ratio(err_trap(16), err_trap(32));
  const double p_simp = order_from_ratio(err_simp(8), err_simp(16));
  std::cout << "     порядки 2D: прямоуг. " << p_mid << ", трапеции " << p_trap << ", Симпсон " << p_simp
            << "\n";
  expect(p_mid > 1.8 && p_mid < 2.2, "порядок средних прямоугольников около 2");
  expect(p_trap > 1.8 && p_trap < 2.2, "порядок трапеций около 2");
  expect(p_simp > 3.6 && p_simp < 4.4, "порядок Симпсона около 4");
  expect(err_mid(32) < err_mid(8) && err_trap(32) < err_trap(8) && err_simp(32) < err_simp(8),
         "ошибка квадратур убывает при измельчении сетки");

  Domain other{0.5, 1.7, -0.4, 0.6, 0, 1};
  const double ref_other = exact_integral(1, other);
  expect(std::fabs(simpson_2d(sin2, other, 32, 32).value - ref_other) < 5e-8,
         "Симпсон sin(x+y) на другой прямоугольной области");

  const double e3_8 = std::fabs(midpoint_3d(exp3, unit3(), 8, 8, 8).value - ref_exp3);
  const double e3_16 = std::fabs(midpoint_3d(exp3, unit3(), 16, 16, 16).value - ref_exp3);
  const double s3_8 = std::fabs(simpson_3d(exp3, unit3(), 8, 8, 8).value - ref_exp3);
  const double s3_16 = std::fabs(simpson_3d(exp3, unit3(), 16, 16, 16).value - ref_exp3);
  const double p3 = order_from_ratio(e3_8, e3_16);
  const double ps3 = order_from_ratio(s3_8, s3_16);
  std::cout << "     порядки 3D: прямоуг. " << p3 << ", Симпсон " << ps3 << "\n";
  expect(p3 > 1.8 && p3 < 2.2, "порядок прямоугольников в 3D около 2");
  expect(ps3 > 3.5 && ps3 < 4.5, "порядок Симпсона в 3D около 4");
  const double t3_8 = std::fabs(trapezoid_3d(exp3, unit3(), 8, 8, 8).value - ref_exp3);
  const double t3_16 = std::fabs(trapezoid_3d(exp3, unit3(), 16, 16, 16).value - ref_exp3);
  std::cout << "     порядок трапеций 3D: " << order_from_ratio(t3_8, t3_16) << "\n";
  expect(order_from_ratio(t3_8, t3_16) > 1.8 && order_from_ratio(t3_8, t3_16) < 2.2,
         "порядок трапеций в 3D около 2");
  expect(t3_16 < t3_8, "ошибка трапеций в 3D убывает");

  auto ones = [](double, double, double) { return 1.0; };
  McBatch mc_box = monte_carlo_batch(ones, 2, box, 2000, 5, 0, 42u, 6.0);
  expect_close(mc_box.last, 6.0, 1e-9, "Монте-Карло точен на константе (площадь)");
  McBatch mc_box3 = monte_carlo_batch(ones, 3, box, 2000, 3, 0, 7u, 24.0);
  expect_close(mc_box3.last, 24.0, 1e-9, "Монте-Карло точен на константе (объём)");

  McBatch a = monte_carlo_batch(exp2, 2, unit2(), 1000, 1, 0, 42u, ref_exp);
  McBatch b = monte_carlo_batch(exp2, 2, unit2(), 1000, 1, 0, 42u, ref_exp);
  McBatch c = monte_carlo_batch(exp2, 2, unit2(), 1000, 1, 0, 43u, ref_exp);
  expect_close(a.last, b.last, 0.0, "один и тот же seed воспроизводит выборку");
  expect(a.last != c.last, "другой seed даёт другую выборку");

  McBatch coarse = monte_carlo_batch(exp2, 2, unit2(), 1000, 40, 0, 123u, ref_exp);
  McBatch fine = monte_carlo_batch(exp2, 2, unit2(), 100000, 40, 0, 123u, ref_exp);
  const double rmse_c = std::sqrt(coarse.sum_sq_err / coarse.count);
  const double rmse_f = std::sqrt(fine.sum_sq_err / fine.count);
  std::cout << "     RMSE Монте-Карло N=1000: " << rmse_c << ", N=100000: " << rmse_f << "\n";
  expect(rmse_f < rmse_c * 0.25, "RMSE убывает примерно как 1/sqrt(N)");
  const double mean_f = fine.sum_values / fine.count;
  expect(std::fabs(mean_f - ref_exp) < 0.02, "среднее повторов Монте-Карло близко к точному");

  McBatch mc3 = monte_carlo_batch(exp3, 3, unit3(), 20000, 20, 0, 99u, ref_exp3);
  expect(std::fabs(mc3.sum_values / mc3.count - ref_exp3) < 0.05, "Монте-Карло 3D близок к (e-1)^3");

  const double hs[] = {1.0 / 8, 1.0 / 16, 1.0 / 32, 1.0 / 64};
  const double es[] = {err_mid(8), err_mid(16), err_mid(32), err_mid(64)};
  Fit fit = loglog_regression(hs, es, 4, 1e-14);
  std::cout << "     регрессия прямоугольников: p = " << fit.slope << ", R2 = " << fit.r2 << "\n";
  expect(fit.used == 4 && fit.slope > 1.85 && fit.slope < 2.15, "регрессия ln E от ln h даёт порядок 2");

  const double zeros[] = {0.0, 1e-16, 1e-3};
  const double hx[] = {0.5, 0.25, 0.125};
  Fit filtered = loglog_regression(hx, zeros, 3, 1e-12);
  expect(filtered.used == 1, "нулевая и машинно-малая погрешность исключаются из регрессии");

  const auto t0 = std::chrono::steady_clock::now();
  monte_carlo_batch(exp2, 2, unit2(), 1000000, 1, 0, 1u, ref_exp);
  const double ms =
      std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  std::cout << "     бенчмарк: 1e6 точек e^{x+y} за " << ms << " мс\n";

  if (g_failed) {
    std::cout << "Провалено проверок: " << g_failed << "\n";
    return 1;
  }
  std::cout << "Все проверки пройдены.\n";
  return 0;
}
