local jera = {
    rho = 1.324717957244746,
    phi = 1.618033988749895,
    e   = 2.718281828459045,
    pi  = 3.141592653589793,
    tau = 2 * 3.141592653589793,
    JERA = {}
}

local function compile_expr(fn, var_name)
    if type(fn) == "function" then
        return fn
    end
    local loader = loadstring or load
    local code = "return function(" .. var_name .. ") return " .. fn .. " end"
    local chunk, err = loader(code)
    if not chunk then error(err) end
    return chunk()
end

function jera.JERA.sum(upb, lwb, fn)
    local f = compile_expr(fn, "n")
    local rsum = 0
    for n = lwb, upb do
        rsum = rsum + f(n)
    end
    return rsum
end

function jera.JERA.prod(upb, lwb, fn)
    local f = compile_expr(fn, "n")
    local rprod = 1
    for n = lwb, upb do
        rprod = rprod * f(n)
    end
    return rprod
end

function jera.JERA.int(lwb, upb, fn)
    local f = compile_expr(fn, "x")
    local steps = 10000
    local dx = (upb - lwb) / steps

    local fnlwb = f(lwb)
    local fnupb = f(upb)

    local oddInt = jera.JERA.sum(steps / 2, 1, function(n)
        return f(lwb + (2 * n - 1) * dx)
    end)
    local evenInt = jera.JERA.sum(steps / 2 - 1, 1, function(n)
        return f(lwb + (2 * n) * dx)
    end)

    return (dx / 3) * (fnlwb + fnupb + 4 * oddInt + 2 * evenInt)
end

function jera.JERA.gamma(z)
    return jera.JERA.int(0, 100, function(x)
        return (x ^ (z - 1)) * (jera.e ^ (-x))
    end)
end

function jera.JERA.fact(x)
    return jera.JERA.gamma(x + 1)
end

function jera.JERA.nthroot(n, x)
    return x ^ (1 / n)
end

function jera.JERA.log(n, x)
    return math.log(x) / math.log(n)
end

function jera.JERA.ln(x)
    return jera.JERA.log(jera.e, x)
end

function jera.JERA.sin(x)   return math.sin(x) end
function jera.JERA.cos(x)   return math.cos(x) end
function jera.JERA.tan(x)   return math.tan(x) end
function jera.JERA.sec(x)   return 1 / math.cos(x) end
function jera.JERA.csc(x)   return 1 / math.sin(x) end
function jera.JERA.cot(x)   return 1 / math.tan(x) end

function jera.JERA.sinh(x)
    return (jera.e ^ x - jera.e ^ (-x)) / 2
end
function jera.JERA.cosh(x)
    return (jera.e ^ x + jera.e ^ (-x)) / 2
end
function jera.JERA.tanh(x)
    return jera.JERA.sinh(x) / jera.JERA.cosh(x)
end
function jera.JERA.sech(x)  return 1 / jera.JERA.cosh(x) end
function jera.JERA.csch(x)  return 1 / jera.JERA.sinh(x) end
function jera.JERA.coth(x)  return jera.JERA.cosh(x) / jera.JERA.sinh(x) end

function jera.JERA.asin(x)  return math.asin(x) end
function jera.JERA.acos(x)  return math.acos(x) end
function jera.JERA.atan(x)  return math.atan(x) end
function jera.JERA.asec(x)  return math.acos(1 / x) end
function jera.JERA.acsc(x)  return math.asin(1 / x) end
function jera.JERA.acot(x)  return math.atan(1 / x) end

function jera.JERA.asinh(x) return jera.JERA.ln(x + math.sqrt(x ^ 2 + 1)) end
function jera.JERA.acosh(x) return jera.JERA.ln(x + math.sqrt(x ^ 2 - 1)) end
function jera.JERA.atanh(x) return 0.5 * jera.JERA.ln((1 + x) / (1 - x)) end
function jera.JERA.asech(x) return jera.JERA.acosh(1 / x) end
function jera.JERA.acsch(x) return jera.JERA.asinh(1 / x) end
function jera.JERA.acoth(x) return jera.JERA.atanh(1 / x) end

jera.JERA.nabla = {}

local function copy_point(P)
    local copy = {}
    for k, v in pairs(P) do copy[k] = v end
    return copy
end

function jera.JERA.nabla._evalAt(fn, P)
    if type(fn) == "function" then
        return fn(P)
    end
    local keys = {}
    for k in pairs(P) do table.insert(keys, k) end
    local loader = loadstring or load
    local code = "return function(" .. table.concat(keys, ",") .. ") return " .. fn .. " end"
    local f = assert(loader(code))()
    local vals = {}
    for _, k in ipairs(keys) do table.insert(vals, P[k]) end
    local unpack_fn = table.unpack or unpack
    return f(unpack_fn(vals))
end

function jera.JERA.nabla.pder(fn, tvar, P)
    local h = 1e-7
    local plus = copy_point(P)
    local minus = copy_point(P)
    plus[tvar] = plus[tvar] + h
    minus[tvar] = minus[tvar] - h
    return (jera.JERA.nabla._evalAt(fn, plus) - jera.JERA.nabla._evalAt(fn, minus)) / (2 * h)
end

function jera.JERA.nabla.grad(fn, P)
    local res = {}
    for k in pairs(P) do
        table.insert(res, jera.JERA.nabla.pder(fn, k, P))
    end
    return res
end

function jera.JERA.nabla.div(field, P)
    local vars = {}
    for k in pairs(P) do table.insert(vars, k) end
    local total = 0
    for i = 1, #field do
        total = total + jera.JERA.nabla.pder(field[i], vars[i], P)
    end
    return total
end

function jera.JERA.nabla.curl(field, P)
    local Fx, Fy, Fz = field[1], field[2], field[3]
    local cx = jera.JERA.nabla.pder(Fz, "y", P) - jera.JERA.nabla.pder(Fy, "z", P)
    local cy = jera.JERA.nabla.pder(Fx, "z", P) - jera.JERA.nabla.pder(Fz, "x", P)
    local cz = jera.JERA.nabla.pder(Fy, "x", P) - jera.JERA.nabla.pder(Fx, "y", P)
    return { cx, cy, cz }
end

function jera.JERA.nabla.lapl(fn, P)
    local h = 1e-5
    local center = jera.JERA.nabla._evalAt(fn, P)
    local laplt = 0
    for tvar in pairs(P) do
        local plus = copy_point(P)
        local minus = copy_point(P)
        plus[tvar] = plus[tvar] + h
        minus[tvar] = minus[tvar] - h
        laplt = laplt + (jera.JERA.nabla._evalAt(fn, plus) - 2 * center + jera.JERA.nabla._evalAt(fn, minus)) / (h ^ 2)
    end
    return laplt
end

return jera
