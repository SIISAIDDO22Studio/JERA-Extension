# JERA Math Library

A lightweight, multi-language mathematical and calculus toolkit available in **JavaScript**, **Python**, and **C++**.

## Features
- **Mathematical Constants:** `rho` (Plastic number), `phi` (Golden ratio), `e`, `pi`, and `tau`.
- **Algebra & Logarithms:** Arbitrary-base logarithms (`log`), natural logarithms (`ln`), and n-th roots (`nthroot`).
- **Calculus & Special Functions:** Summations (`sum`), products (`prod`), definite integrals via Simpson's Rule (`int` / `integrate`), the Gamma function (`gamma`), and continuous factorials (`fact`).
- **Trigonometry & Hyperbolics:** Full suite of standard, reciprocal, inverse (`arc`), and hyperbolic functions.
- **Vector Calculus (`nabla`):** Partial derivatives (`pder`), gradients (`grad`), divergence (`div`), curl (`curl`), and the Laplacian (`lapl`).

---

## Quick Start

### JavaScript
```html
<script src="js/jera.js"></script>
<script>
    console.log(jera.JERA.fact(5)); // 120
</script>
```

### Python
```python
from jera import jera

print(jera.JERA.fact(5))  # 120
```

### C++
*(Header-only — requires C++17 or newer)*
```cpp
#include <iostream>
#include "cpp/jera.hpp"

int main() {
    std::cout << jera::JERA::fact(5) << "\n"; // 120
    return 0;
}
```

---

## Constants

| Constant | Description | Approximate Value | JS / Python | C++ |
| :--- | :--- | :--- | :--- | :--- |
| **`rho`** | Plastic number | `1.324717957244746` | `jera.rho` | `jera::rho` |
| **`phi`** | Golden ratio | `1.618033988749895` | `jera.phi` | `jera::phi` |
| **`e`** | Euler's number | `2.718281828459045` | `jera.e` | `jera::e` |
| **`pi`** | Pi (π) | `3.141592653589793` | `jera.pi` | `jera::pi` |
| **`tau`** | Tau (2π) | `6.283185307179586` | `jera.tau` | `jera::tau` |

---

## Core Functions (`JERA`)

### 1. Summations & Products
Computes \(\sum_{n=\text{lwb}}^{\text{upb}} f(n)\) and \(\prod_{n=\text{lwb}}^{\text{upb}} f(n)\).

* **JavaScript:** `jera.JERA.sum(upb, lwb, fn)` / `jera.JERA.prod(upb, lwb, fn)`
  ```javascript
  jera.JERA.sum(5, 0, "2 * n + 5"); // 60
  jera.JERA.prod(5, 1, "n");        // 120
  ```
* **Python:** `jera.JERA.sum(upb, lwb, fn)` / `jera.JERA.prod(upb, lwb, fn)`
  ```python
  jera.JERA.sum(5, 0, "2 * n + 5")  # 60
  jera.JERA.prod(5, 1, "n")         # 120
  ```
* **C++:** `jera::JERA::sum(upb, lwb, fn)` / `jera::JERA::prod(upb, lwb, fn)`
  ```cpp
  jera::JERA::sum(5, 0, [](int n) { return 2 * n + 5; }); // 60
  jera::JERA::prod(5, 1, [](int n) { return n; });        // 120
  ```

---

### 2. Definite Integrals, Gamma & Factorials
Computes \(\int_{\text{lwb}}^{\text{upb}} f(x)\,dx\) using Simpson's Rule (10,000 subdivisions), Γ(z), and x! = Γ(x+1).

* **JavaScript:**
  ```javascript
  jera.JERA.int(0, 3, "x ** 2"); // 9
  jera.JERA.gamma(5);            // 24
  jera.JERA.fact(5);             // 120
  ```
* **Python:**
  ```python
  jera.JERA.int(0, 3, "x ** 2")  # 9
  jera.JERA.gamma(5)             # 24
  jera.JERA.fact(5)              # 120
  ```
* **C++:** *(Note: Named `integrate` in C++ to avoid conflict with the `int` keyword)*
  ```cpp
  jera::JERA::integrate(0, 3, [](double x) { return x * x; }); // 9
  jera::JERA::gamma(5);                                        // 24
  jera::JERA::fact(5);                                         // 120
  ```

---

### 3. Roots & Logarithms

| Function | Math Equivalent | JS / Python | C++ |
| :--- | :--- | :--- | :--- |
| **`nthroot(n, x)`** | $\sqrt[n]{x}$ | `jera.JERA.nthroot(3, 27)` $\rightarrow$ `3` | `jera::JERA::nthroot(3, 27)` |
| **`log(n, x)`** | $\log_n(x)$ | `jera.JERA.log(2, 8)` $\rightarrow$ `3` | `jera::JERA::log(2, 8)` |
| **`ln(x)`** | $\ln(x)$ | `jera.JERA.ln(jera.e)` $\rightarrow$ `1` | `jera::JERA::ln(jera::e)` |

---

### 4. Trigonometry & Hyperbolic Functions
All standard functions accept inputs in **radians**.

- **Standard:** `sin(x)`, `cos(x)`, `tan(x)`
- **Reciprocal:** `sec(x)`, `csc(x)`, `cot(x)`
- **Inverse (Arc):** `asin(x)`, `acos(x)`, `atan(x)`, `asec(x)`, `acsc(x)`, `acot(x)`
- **Hyperbolic:** `sinh(x)`, `cosh(x)`, `tanh(x)`, `sech(x)`, `csch(x)`, `coth(x)`
- **Inverse Hyperbolic:** `asinh(x)`, `acosh(x)`, `atanh(x)`, `asech(x)`, `acsch(x)`, `acoth(x)`

```javascript
// Example (JS)
jera.JERA.sin(jera.pi / 2); // 1
jera.JERA.sech(0);          // 1
```

---

## Vector Calculus (`jera.JERA.nabla`)

Evaluates multivariable scalar and vector fields at a coordinate point `P`.

### 1. Partial Derivative (`pder`)
Computes $\frac{\partial f}{\partial \text{tvar}}$ at point $P$.
- **JS:** `jera.JERA.nabla.pder("x * y ** 3", "y", { x: 2, y: 3 })` $\rightarrow$ `54`
- **Python:** `jera.JERA.nabla.pder("x * y ** 3", "y", {"x": 2, "y": 3})` $\rightarrow$ `54`
- **C++:**
  ```cpp
  auto f = [](jera::JERA::nabla::Point P) { return P["x"] * std::pow(P["y"], 3); };
  jera::JERA::nabla::pder(f, "y", {{"x", 2.0}, {"y", 3.0}}); // 54
  ```

### 2. Gradient ($\nabla f$ — `grad`)
Returns the gradient vector $\left[\frac{\partial f}{\partial x}, \frac{\partial f}{\partial y}, \dots\right]$ at point $P$.
- **JS:** `jera.JERA.nabla.grad("x ** 2 + y ** 2", { x: 3, y: 4 })` $\rightarrow$ `[6, 8]`
- **Python:** `jera.JERA.nabla.grad("x ** 2 + y ** 2", {"x": 3, "y": 4})` $\rightarrow$ `[6, 8]`
- **C++:**
  ```cpp
  auto f = [](jera::JERA::nabla::Point P) { return P["x"] * P["x"] + P["y"] * P["y"]; };
  auto g = jera::JERA::nabla::grad(f, {{"x", 3.0}, {"y", 4.0}}); // {6, 8}
  ```

### 3. Divergence ($\nabla \cdot \mathbf{F}$ — `div`)
Computes the scalar divergence of a vector field $\mathbf{F} = [F_x, F_y, F_z]$ at point $P$.
- **JS:** `jera.JERA.nabla.div(["x ** 2", "y ** 2", "z ** 2"], { x: 1, y: 2, z: 3 })` $\rightarrow$ `12`
- **Python:** `jera.JERA.nabla.div(["x ** 2", "y ** 2", "z ** 2"], {"x": 1, "y": 2, "z": 3})` $\rightarrow$ `12`

### 4. Curl ($\nabla \times \mathbf{F}$ — `curl`)
Computes the 3D curl vector of a vector field $\mathbf{F} = [F_x, F_y, F_z]$ at point $P = \{x, y, z\}$.
- **JS:** `jera.JERA.nabla.curl(["-y", "x", "0"], { x: 1, y: 1, z: 0 })` $\rightarrow$ `[0, 0, 2]`
- **Python:** `jera.JERA.nabla.curl(["-y", "x", "0"], {"x": 1, "y": 1, "z": 0})` $\rightarrow$ `[0, 0, 2]`

### 5. Laplacian ($\nabla^2 f$ — `lapl`)
Computes the sum of second partial derivatives $\sum \frac{\partial^2 f}{\partial x_i^2}$ at point $P$.
- **JS:** `jera.JERA.nabla.lapl("x ** 3 + y ** 2 + z ** 4", { x: 1, y: 2, z: 3 })` $\rightarrow$ `116`
- **Python:** `jera.JERA.nabla.lapl("x ** 3 + y ** 2 + z ** 4", {"x": 1, "y": 2, "z": 3})` $\rightarrow$ `116`
