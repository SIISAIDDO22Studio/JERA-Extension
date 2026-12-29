const jera = {
    rho: 1.324717957244746,
    phi: 1.618033988749895,
    e: 2.718281828459045,
    pi: 3.141592653589793,
    tau: 2 * 3.141592653589793,
    JERA: {
        sum(upb, lwb, fn) {
            let rsum = 0;
            for (let n = lwb; n <= upb; n++) {
                rsum += eval(fn);
            }
          return rsum;
       },
        prod(upb, lwb, fn) {
            let rprod = 1;
            for (let n = lwb; n <= upb; n++) {
            rprod *= eval(fn);
            }
            return rprod;
        },
        gamma(z) {
            return jera.JERA.int(0, 100, "x ** (" + (z - 1) + ") * jera.e ** (0 - x)");
        },
        fact(x) {
            return jera.JERA.gamma(x + 1);
        },
        nthroot(n, x) {
            return (x ** (1 / n));
        },
        log(n, x) {
            return (Math.log10(x) / Math.log10(n))
        },
        ln(x) {
            return jera.log(jera.e, x)
        },
        int(lwb, upb, fn) {
            const dx = (upb - lwb) / 10000

            let x = lwb;
            const fnlwb = eval(fn);

            x = upb;
            const fnupb = eval(fn);

            const oddInt = jera.JERA.sum(10000 / 2, 1, "(() => { let x = " + lwb + " + (2 * n - 1) * " + dx + "; return " + fn + "; })()");
            const evenInt = jera.JERA.sum(10000 / 2 - 1, 1, "(() => { let x = " + lwb + " + (2 * n) * " + dx + "; return " + fn + "; })()");

            return (dx / 3) * (fnlwb + fnupb + 4 * oddInt + 2 * evenInt)
        },
        sin(x) {
            return Math.sin(x);
        },
        cos(x) {
            return Math.cos(x);
        },
        tan(x) {
            return Math.tan(x)
        },
        sec(x) {
            return 1 / Math.cos(x);
        },
        csc(x) {
            return 1 / Math.sin(x);
        },
        cot(x) {
            return 1 / Math.tan(x);
        },
        sinh(x) {
            return Math.sinh(x);
        },
        cosh(x) {
            return Math.cosh(x);
        },
        tanh(x) {
            return Math.tanh(x);
        },
        sech(x) {
            return 1 / Math.cosh(x);
        },
        csch(x) {
            return 1 / Math.sinh(x);
        },
        coth(x) {
            return 1 / Math.tanh(x);
        },
        asin(x) {
            return Math.asin(x);
        },
        acos(x) {
            return Math.acos(x);
        },
        atan(x) {
            return Math.atan(x);
        },
        asec(x) {
            return Math.acos(1 / x);
        },
        acsc(x) {
            return Math.asin(1 / x);
        },
        acot(x) {
            return Math.atan(1 / x);
        },
        asinh(x) {
            return Math.asinh(x);
        },
        acosh(x) {
            return Math.acosh(x);
        },
        atanh(x) {
            return Math.atanh(x);
        },
        asech(x) {
            return Math.acosh(1 / x);
        },
        acsch(x) {
            return Math.asinh(1 / x);
        },
        acoth(x) {
            return Math.atanh(1 / x);
        },
        nabla: {
            _evalAt(fn, P) {
                const names = Object.keys(P);
                const values = Object.values(P);
                return new Function("jera", ...names, `return ${fn};`)(jera, ...values);
            },
            pder(fn, tvar, P) {
                const h = 1e-7;
                const plus = { ...P, [tvar]: P[tvar] + h };
                const minus = { ...P, [tvar]: P[tvar] - h };
                return (this._evalAt(fn, plus) - this._evalAt(fn, minus)) / (2 * h);
            },
            grad(fn, P) {
                return Object.keys(P).map(v => this.pder(fn, v, P));
            },
            div(field, P) {
                const vars = Object.keys(P);
                let total = 0;
                for (let i = 0; i < field.length; i++) {
                    total += this.pder(field[i], vars[i], P);
                }
                return total;
            },
            curl(field, P) {
                const [Fx, Fy, Fz] = field;
                const cx = this.pder(Fz, "y", P) - this.pder(Fy, "z", P);
                const cy = this.pder(Fx, "z", P) - this.pder(Fz, "x", P);
                const cz = this.pder(Fy, "x", P) - this.pder(Fx, "y", P);
                return [cx, cy, cz];
            },
            lapl(fn, P) {
                const h = 1e-5;
                const center = this._evalAt(fn, P);
                let laplt = 0;

                for (let tvar of Object.keys(P)) {
                    const plus = { ...P, [tvar]: P[tvar] + h };
                    const minus = { ...P, [tvar]: P[tvar] - h };
                    laplt += (this._evalAt(fn, plus) - 2 * center + this._evalAt(fn, minus)) / (h ** 2);
                }

                return laplt;
            }
        },
    },
}
