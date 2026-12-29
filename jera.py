import math

class jera:
    rho = 1.324717957244746
    phi = 1.618033988749895
    e = 2.718281828459045
    pi = 3.141592653589793
    tau = 2 * 3.141592653589793

    class JERA:
        @staticmethod
        def sum(upb, lwb, fn):
            rsum = 0
            for n in range(lwb, upb + 1):
                rsum += eval(fn, {"jera": jera, "math": math, "n": n})
            return rsum

        @staticmethod
        def prod(upb, lwb, fn):
            rprod = 1
            for n in range(lwb, upb + 1):
                rprod *= eval(fn, {"jera": jera, "math": math, "n": n})
            return rprod

        @staticmethod
        def gamma(z):
            return jera.JERA.int(0, 100, f"x ** ({z - 1}) * jera.e ** (0 - x)")

        @staticmethod
        def fact(x):
            return jera.JERA.gamma(x + 1)

        @staticmethod
        def nthroot(n, x):
            return x ** (1 / n)

        @staticmethod
        def log(n, x):
            return math.log10(x) / math.log10(n)

        @staticmethod
        def ln(x):
            return jera.JERA.log(jera.e, x)

        @staticmethod
        def int(lwb, upb, fn):
            dx = (upb - lwb) / 10000
            fnlwb = eval(fn, {"jera": jera, "math": math, "x": lwb})
            fnupb = eval(fn, {"jera": jera, "math": math, "x": upb})

            oddInt = jera.JERA.sum(5000, 1, f"eval({repr(fn)}, {{'jera': jera, 'math': math, 'x': {lwb} + (2 * n - 1) * {dx}}})")
            evenInt = jera.JERA.sum(4999, 1, f"eval({repr(fn)}, {{'jera': jera, 'math': math, 'x': {lwb} + (2 * n) * {dx}}})")

            return (dx / 3) * (fnlwb + fnupb + 4 * oddInt + 2 * evenInt)

        @staticmethod
        def sin(x):
            return math.sin(x)

        @staticmethod
        def cos(x):
            return math.cos(x)

        @staticmethod
        def tan(x):
            return math.tan(x)

        @staticmethod
        def sec(x):
            return 1 / math.cos(x)

        @staticmethod
        def csc(x):
            return 1 / math.sin(x)

        @staticmethod
        def cot(x):
            return 1 / math.tan(x)

        @staticmethod
        def sinh(x):
            return math.sinh(x)

        @staticmethod
        def cosh(x):
            return math.cosh(x)

        @staticmethod
        def tanh(x):
            return math.tanh(x)

        @staticmethod
        def sech(x):
            return 1 / math.cosh(x)

        @staticmethod
        def csch(x):
            return 1 / math.sinh(x)

        @staticmethod
        def coth(x):
            return 1 / math.tanh(x)

        @staticmethod
        def asin(x):
            return math.asin(x)

        @staticmethod
        def acos(x):
            return math.acos(x)

        @staticmethod
        def atan(x):
            return math.atan(x)

        @staticmethod
        def asec(x):
            return math.acos(1 / x)

        @staticmethod
        def acsc(x):
            return math.asin(1 / x)

        @staticmethod
        def acot(x):
            return math.atan(1 / x)

        @staticmethod
        def asinh(x):
            return math.asinh(x)

        @staticmethod
        def acosh(x):
            return math.acosh(x)

        @staticmethod
        def atanh(x):
            return math.atanh(x)

        @staticmethod
        def asech(x):
            return math.acosh(1 / x)

        @staticmethod
        def acsch(x):
            return math.asinh(1 / x)

        @staticmethod
        def acoth(x):
            return math.atanh(1 / x)

        class nabla:
            @staticmethod
            def _evalAt(fn, P):
                env = {"jera": jera, "math": math, **P}
                return eval(fn, env)

            @staticmethod
            def pder(fn, tvar, P):
                h = 1e-7
                plus = {**P, tvar: P[tvar] + h}
                minus = {**P, tvar: P[tvar] - h}
                return (jera.JERA.nabla._evalAt(fn, plus) - jera.JERA.nabla._evalAt(fn, minus)) / (2 * h)

            @staticmethod
            def grad(fn, P):
                return [jera.JERA.nabla.pder(fn, v, P) for v in P.keys()]

            @staticmethod
            def div(field, P):
                vars_list = list(P.keys())
                return sum(jera.JERA.nabla.pder(field[i], vars_list[i], P) for i in range(len(field)))

            @staticmethod
            def curl(field, P):
                Fx, Fy, Fz = field
                cx = jera.JERA.nabla.pder(Fz, "y", P) - jera.JERA.nabla.pder(Fy, "z", P)
                cy = jera.JERA.nabla.pder(Fx, "z", P) - jera.JERA.nabla.pder(Fz, "x", P)
                cz = jera.JERA.nabla.pder(Fy, "x", P) - jera.JERA.nabla.pder(Fx, "y", P)
                return [cx, cy, cz]

            @staticmethod
            def lapl(fn, P):
                h = 1e-5
                center = jera.JERA.nabla._evalAt(fn, P)
                laplt = 0
                for tvar in P.keys():
                    plus = {**P, tvar: P[tvar] + h}
                    minus = {**P, tvar: P[tvar] - h}
                    laplt += (jera.JERA.nabla._evalAt(fn, plus) - 2 * center + jera.JERA.nabla._evalAt(fn, minus)) / (h ** 2)
                return laplt
