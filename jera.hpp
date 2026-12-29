#pragma once

#include <cmath>
#include <vector>
#include <string>
#include <map>

namespace jera {
    constexpr double rho = 1.324717957244746;
    constexpr double phi = 1.618033988749895;
    constexpr double e   = 2.718281828459045;
    constexpr double pi  = 3.141592653589793;
    constexpr double tau = 2.0 * 3.141592653589793;

    namespace JERA {
        template <typename Func>
        double sum(int upb, int lwb, Func fn) {
            double rsum = 0.0;
            for (int n = lwb; n <= upb; ++n) {
                rsum += fn(n);
            }
            return rsum;
        }

        template <typename Func>
        double prod(int upb, int lwb, Func fn) {
            double rprod = 1.0;
            for (int n = lwb; n <= upb; ++n) {
                rprod *= fn(n);
            }
            return rprod;
        }

        template <typename Func>
        double integrate(double lwb, double upb, Func fn) {
            const int steps = 10000;
            const double dx = (upb - lwb) / steps;

            const double fnlwb = fn(lwb);
            const double fnupb = fn(upb);

            const double oddInt = sum(steps / 2, 1, [&](int n) {
                return fn(lwb + (2 * n - 1) * dx);
            });
            const double evenInt = sum(steps / 2 - 1, 1, [&](int n) {
                return fn(lwb + (2 * n) * dx);
            });

            return (dx / 3.0) * (fnlwb + fnupb + 4.0 * oddInt + 2.0 * evenInt);
        }

        inline double gamma(double z) {
            return integrate(0.0, 100.0, [&](double x) {
                return std::pow(x, z - 1.0) * std::pow(jera::e, -x);
            });
        }

        inline double fact(double x) {
            return gamma(x + 1.0);
        }

        inline double nthroot(double n, double x) {
            return std::pow(x, 1.0 / n);
        }

        inline double log(double n, double x) {
            return std::log10(x) / std::log10(n);
        }

        inline double ln(double x) {
            return log(jera::e, x);
        }

        inline double sin(double x)   { return std::sin(x); }
        inline double cos(double x)   { return std::cos(x); }
        inline double tan(double x)   { return std::tan(x); }
        inline double sec(double x)   { return 1.0 / std::cos(x); }
        inline double csc(double x)   { return 1.0 / std::sin(x); }
        inline double cot(double x)   { return 1.0 / std::tan(x); }

        inline double sinh(double x)  { return std::sinh(x); }
        inline double cosh(double x)  { return std::cosh(x); }
        inline double tanh(double x)  { return std::tanh(x); }
        inline double sech(double x)  { return 1.0 / std::cosh(x); }
        inline double csch(double x)  { return 1.0 / std::sinh(x); }
        inline double coth(double x)  { return 1.0 / std::tanh(x); }

        inline double asin(double x)  { return std::asin(x); }
        inline double acos(double x)  { return std::acos(x); }
        inline double atan(double x)  { return std::atan(x); }
        inline double asec(double x)  { return std::acos(1.0 / x); }
        inline double acsc(double x)  { return std::asin(1.0 / x); }
        inline double acot(double x)  { return std::atan(1.0 / x); }

        inline double asinh(double x) { return std::asinh(x); }
        inline double acosh(double x) { return std::acosh(x); }
        inline double atanh(double x) { return std::atanh(x); }
        inline double asech(double x) { return std::acosh(1.0 / x); }
        inline double acsch(double x) { return std::asinh(1.0 / x); }
        inline double acoth(double x) { return std::atanh(1.0 / x); }

        namespace nabla {
            using Point = std::map<std::string, double>;

            template <typename Func>
            double pder(Func fn, const std::string& tvar, Point P) {
                const double h = 1e-7;
                Point plus = P;
                Point minus = P;
                plus[tvar] += h;
                minus[tvar] -= h;
                return (fn(plus) - fn(minus)) / (2.0 * h);
            }

            template <typename Func>
            std::vector<double> grad(Func fn, const Point& P) {
                std::vector<double> res;
                for (const auto& [var, val] : P) {
                    res.push_back(pder(fn, var, P));
                }
                return res;
            }

            template <typename Func>
            double div(const std::vector<Func>& field, const Point& P) {
                double total = 0.0;
                size_t i = 0;
                for (const auto& [var, val] : P) {
                    if (i < field.size()) {
                        total += pder(field[i], var, P);
                        ++i;
                    }
                }
                return total;
            }

            template <typename Func>
            std::vector<double> curl(const std::vector<Func>& field, const Point& P) {
                double cx = pder(field[2], "y", P) - pder(field[1], "z", P);
                double cy = pder(field[0], "z", P) - pder(field[2], "x", P);
                double cz = pder(field[1], "x", P) - pder(field[0], "y", P);
                return {cx, cy, cz};
            }

            template <typename Func>
            double lapl(Func fn, const Point& P) {
                const double h = 1e-5;
                const double center = fn(P);
                double laplt = 0.0;
                for (const auto& [tvar, val] : P) {
                    Point plus = P;
                    Point minus = P;
                    plus[tvar] += h;
                    minus[tvar] -= h;
                    laplt += (fn(plus) - 2.0 * center + fn(minus)) / (h * h);
                }
                return laplt;
            }
        }
    }
}
