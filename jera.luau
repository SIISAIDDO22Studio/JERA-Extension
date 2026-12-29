--!strict
export type Point = { [string]: number }

local jera = {
    rho = 1.324717957244746,
    phi = 1.618033988749895,
    e   = 2.718281828459045,
    pi  = 3.141592653589793,
    tau = 2 * 3.141592653589793,
    JERA = {
        nabla = {}
    }
}

function jera.JERA.sum(upb: number, lwb: number, fn: (number) -> number): number
    local rsum = 0
    for n = lwb, upb do
        rsum += fn(n)
    end
    return rsum
end

function jera.JERA.prod(upb: number, lwb: number, fn: (number) -> number): number
    local rprod = 1
    for n = lwb, upb do
        rprod *= fn(n)
    end
    return rprod
end

function jera.JERA.int(lwb: number, upb: number, fn: (number) -> number): number
    local steps = 10000
    local dx = (upb - lwb) / steps

    local fnlwb = fn(lwb)
    local fnupb = fn(upb)

    local oddInt = jera.JERA.sum(steps / 2, 1, function(n: number): number
        return fn(lwb + (2 * n - 1) * dx)
    end)
    local evenInt = jera.JERA.sum(steps / 2 - 1, 1, function(n: number): number
        return fn(lwb + (2 * n) * dx)
    end)

    return (dx / 3) * (fnlwb + fnupb + 4 * oddInt + 2 * evenInt)
end

function jera.JERA.gamma(z: number): number
    return jera.JERA.int(0, 100, function(x: number): number
        return (x ^ (z - 1)) * (jera.e ^ (-x))
    end)
end

function jera.JERA.fact(x: number): number
    return jera.JERA.gamma(x + 1)
end

function jera.JERA.nthroot(n: number, x: number): number
    return x ^ (1 / n)
end

function jera.JERA.log(n: number, x: number): number
    return math.log(x, n)
end

function jera.JERA.ln(x: number): number
    return math.log(x)
end

function jera.JERA.sin(x: number): number   return math.sin(x) end
function jera.JERA.cos(x: number): number   return math.cos(x) end
function jera.JERA.tan(x: number): number   return math.tan(x) end
function jera.JERA.sec(x: number): number   return 1 / math.cos(x) end
function jera.JERA.csc(x: number): number   return 1 / math.sin(x) end
function jera.JERA.cot(x: number): number   return 1 / math.tan(x) end

function jera.JERA.sinh(x: number): number  return math.sinh(x) end
function jera.JERA.cosh(x: number): number  return math.cosh(x) end
function jera.JERA.tanh(x: number): number  return math.tanh(x) end
function jera.JERA.sech(x: number): number  return 1 / math.cosh(x) end
function jera.JERA.csch(x: number): number  return 1 / math.sinh(x) end
function jera.JERA.coth(x: number): number  return 1 / math.tanh(x) end

function jera.JERA.asin(x: number): number  return math.asin(x) end
function jera.JERA.acos(x: number): number  return math.acos(x) end
function jera.JERA.atan(x: number): number  return math.atan(x) end
function jera.JERA.asec(x: number): number  return math.acos(1 / x) end
function jera.JERA.acsc(x: number): number  return math.asin(1 / x) end
function jera.JERA.acot(x: number): number  return math.atan(1 / x) end

function jera.JERA.asinh(x: number): number return jera.JERA.ln(x + math.sqrt(x ^ 2 + 1)) end
function jera.JERA.acosh(x: number): number return jera.JERA.ln(x + math.sqrt(x ^ 2 - 1)) end
function jera.JERA.atanh(x: number): number return 0.5 * jera.JERA.ln((1 + x) / (1 - x)) end
function jera.JERA.asech(x: number): number return jera.JERA.acosh(1 / x) end
function jera.JERA.acsch(x: number): number return jera.JERA.asinh(1 / x) end
function jera.JERA.acoth(x: number): number return jera.JERA.atanh(1 / x) end

function jera.JERA.nabla.pder(fn: (Point) -> number, tvar: string, P: Point): number
    local h = 1e-7
    local plus = table.clone(P)
    local minus = table.clone(P)
    plus[tvar] += h
    minus[tvar] -= h
    return (fn(plus) - fn(minus)) / (2 * h)
end

function jera.JERA.nabla.grad(fn: (Point) -> number, P: Point): { number }
    local res: { number } = {}
    for k in P do
        table.insert(res, jera.JERA.nabla.pder(fn, k, P))
    end
    return res
end

function jera.JERA.nabla.div(field: { (Point) -> number }, P: Point): number
    local vars: { string } = {}
    for k in P do
        table.insert(vars, k)
    end
    local total = 0
    for i = 1, #field do
        total += jera.JERA.nabla.pder(field[i], vars[i], P)
    end
    return total
end

function jera.JERA.nabla.curl(field: { (Point) -> number }, P: Point): { number }
    local Fx, Fy, Fz = field[1], field[2], field[3]
    local cx = jera.JERA.nabla.pder(Fz, "y", P) - jera.JERA.nabla.pder(Fy, "z", P)
    local cy = jera.JERA.nabla.pder(Fx, "z", P) - jera.JERA.nabla.pder(Fz, "x", P)
    local cz = jera.JERA.nabla.pder(Fy, "x", P) - jera.JERA.nabla.pder(Fx, "y", P)
    return { cx, cy, cz }
end

function jera.JERA.nabla.lapl(fn: (Point) -> number, P: Point): number
    local h = 1e-5
    local center = fn(P)
    local laplt = 0
    for tvar in P do
        local plus = table.clone(P)
        local minus = table.clone(P)
        plus[tvar] += h
        minus[tvar] -= h
        laplt += (fn(plus) - 2 * center + fn(minus)) / (h ^ 2)
    end
    return laplt
end

return jera
