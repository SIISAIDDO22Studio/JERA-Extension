using System;
using System.Collections.Generic;

namespace JeraLib
{
    public static class jera
    {
        public const double rho = 1.324717957244746;
        public const double phi = 1.618033988749895;
        public const double e   = 2.718281828459045;
        public const double pi  = 3.141592653589793;
        public const double tau = 2.0 * 3.141592653589793;

        public static class JERA
        {
            public static double sum(int upb, int lwb, Func<int, double> fn)
            {
                double rsum = 0.0;
                for (int n = lwb; n <= upb; n++)
                {
                    rsum += fn(n);
                }
                return rsum;
            }

            public static double prod(int upb, int lwb, Func<int, double> fn)
            {
                double rprod = 1.0;
                for (int n = lwb; n <= upb; n++)
                {
                    rprod *= fn(n);
                }
                return rprod;
            }

            public static double Integrate(double lwb, double upb, Func<double, double> fn)
            {
                const int steps = 10000;
                double dx = (upb - lwb) / steps;

                double fnlwb = fn(lwb);
                double fnupb = fn(upb);

                double oddInt = sum(steps / 2, 1, n => fn(lwb + (2 * n - 1) * dx));
                double evenInt = sum(steps / 2 - 1, 1, n => fn(lwb + (2 * n) * dx));

                return (dx / 3.0) * (fnlwb + fnupb + 4.0 * oddInt + 2.0 * evenInt);
            }

            public static double gamma(double z)
            {
                return Integrate(0.0, 100.0, x => Math.Pow(x, z - 1.0) * Math.Pow(jera.e, -x));
            }

            public static double fact(double x)
            {
                return gamma(x + 1.0);
            }

            public static double nthroot(double n, double x)
            {
                return Math.Pow(x, 1.0 / n);
            }

            public static double log(double n, double x)
            {
                return Math.Log10(x) / Math.Log10(n);
            }

            public static double ln(double x)
            {
                return log(jera.e, x);
            }

            public static double sin(double x)   => Math.Sin(x);
            public static double cos(double x)   => Math.Cos(x);
            public static double tan(double x)   => Math.Tan(x);
            public static double sec(double x)   => 1.0 / Math.Cos(x);
            public static double csc(double x)   => 1.0 / Math.Sin(x);
            public static double cot(double x)   => 1.0 / Math.Tan(x);

            public static double sinh(double x)  => Math.Sinh(x);
            public static double cosh(double x)  => Math.Cosh(x);
            public static double tanh(double x)  => Math.Tanh(x);
            public static double sech(double x)  => 1.0 / Math.Cosh(x);
            public static double csch(double x)  => 1.0 / Math.Sinh(x);
            public static double coth(double x)  => 1.0 / Math.Tanh(x);

            public static double asin(double x)  => Math.Asin(x);
            public static double acos(double x)  => Math.Acos(x);
            public static double atan(double x)  => Math.Atan(x);
            public static double asec(double x)  => Math.Acos(1.0 / x);
            public static double acsc(double x)  => Math.Asin(1.0 / x);
            public static double acot(double x)  => Math.Atan(1.0 / x);

            public static double asinh(double x) => Math.Asinh(x);
            public static double acosh(double x) => Math.Acosh(x);
            public static double atanh(double x) => Math.Atanh(x);
            public static double asech(double x) => Math.Acosh(1.0 / x);
            public static double acsch(double x) => Math.Asinh(1.0 / x);
            public static double acoth(double x) => Math.Atanh(1.0 / x);

            public static class nabla
            {
                public static double pder(Func<Dictionary<string, double>, double> fn, string tvar, Dictionary<string, double> P)
                {
                    const double h = 1e-7;
                    var plus = new Dictionary<string, double>(P);
                    var minus = new Dictionary<string, double>(P);
                    plus[tvar] += h;
                    minus[tvar] -= h;
                    return (fn(plus) - fn(minus)) / (2.0 * h);
                }

                public static double[] grad(Func<Dictionary<string, double>, double> fn, Dictionary<string, double> P)
                {
                    var res = new List<double>();
                    foreach (var key in P.Keys)
                    {
                        res.Add(pder(fn, key, P));
                    }
                    return res.ToArray();
                }

                public static double div(Func<Dictionary<string, double>, double>[] field, Dictionary<string, double> P)
                {
                    double total = 0.0;
                    int i = 0;
                    foreach (var key in P.Keys)
                    {
                        if (i < field.Length)
                        {
                            total += pder(field[i], key, P);
                            i++;
                        }
                    }
                    return total;
                }

                public static double[] curl(Func<Dictionary<string, double>, double>[] field, Dictionary<string, double> P)
                {
                    double cx = pder(field[2], "y", P) - pder(field[1], "z", P);
                    double cy = pder(field[0], "z", P) - pder(field[2], "x", P);
                    double cz = pder(field[1], "x", P) - pder(field[0], "y", P);
                    return new double[] { cx, cy, cz };
                }

                public static double lapl(Func<Dictionary<string, double>, double> fn, Dictionary<string, double> P)
                {
                    const double h = 1e-5;
                    double center = fn(P);
                    double laplt = 0.0;
                    foreach (var key in P.Keys)
                    {
                        var plus = new Dictionary<string, double>(P);
                        var minus = new Dictionary<string, double>(P);
                        plus[key] += h;
                        minus[key] -= h;
                        laplt += (fn(plus) - 2.0 * center + fn(minus)) / (h * h);
                    }
                    return laplt;
                }
            }
        }
    }
}
