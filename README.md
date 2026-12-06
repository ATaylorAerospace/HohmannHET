![hohmanhet](docs/hetopt.png)

### 🚀 Hohmann Transfer with Hall Effect Thrusters (HohmannHET)

[![License](https://img.shields.io/badge/License-Apache%202.0-blue.svg)](https://opensource.org/licenses/Apache-2.0)
[![CI](https://github.com/ATaylorAerospace/HohmannHET/actions/workflows/ci.yml/badge.svg)](https://github.com/ATaylorAerospace/HohmannHET/actions/workflows/ci.yml)
[![Stars](https://img.shields.io/github/stars/ATaylorAerospace/HohmannHET?style=social)](https://github.com/ATaylorAerospace/HohmannHET)
[![Language](https://img.shields.io/badge/Languages-Python%20%7C%20C%2B%2B%20%7C%20MATLAB-brightgreen)](https://github.com/ATaylorAerospace/HohmannHET)
[![Contact](https://img.shields.io/badge/Contact-A%20Taylor-brightgreen.svg?logo=mail.ru&logoColor=white)](https://ataylor.getform.com/5w8wz)

## 📋 Overview

**HohmannHET** is a library for low-thrust orbital transfers combining Keplerian Hohmann mechanics, high fidelity Hall Effect Thruster (HET) propulsion models, and mission optimization solvers.

The library delivers identical numerical results across **Python**, **C++20**, and **MATLAB** to within a floating point tolerance of `1e-6`, making it suitable for cross environment verification, flight software prototyping, and academic research.

**Author:** A Taylor | **Reference:** Vallado / Curtis

---

## ✨ Key Features

### 🎯 **Tri-Language Core Parity**
- Identical `dynamics`, `propulsion`, and `optimization` modules in Python, C++, and MATLAB
- Cross-language delta-V and TOF agreement to `1e-6` (km/s / s)
- Shared physical constants: `mu = 398600.4418 km^3/s^2`, `R_E = 6378.137 km`
- One shared units convention: all delta-V arguments to `propulsion` and `optimization` are m/s in every language
- Parity enforced by golden reference tests: identical hardcoded numeric literals pinned verbatim in all three test suites

### 🔧 **Three Physics Modules**
- **dynamics**: Keplerian Hohmann logic, impulsive maneuvers with optional apogee plane change, low-thrust spiral delta-V (Edelbaum), circular velocity, orbital period
- **propulsion**: High-fidelity HET models: anode efficiency, beam voltage, exhaust velocity, voltage for a target Isp, Tsiolkovsky mass budget
- **optimization**: Golden-section solver for the propellant-mass / burn-time trade-off over specific impulse

### 🧮 **Mathematical Transparency**
- Every physics equation documented in LaTeX (Python docstrings / C++ Doxygen / MATLAB help blocks)
- References: Vallado "Fundamentals of Astrodynamics and Applications," Curtis "Orbital Mechanics for Engineering Students," Goebel & Katz "Fundamentals of Electric Propulsion"

### 🧪 **Comprehensive Testing & CI**
- **Python:** `pytest` suite (143 tests) with `astropy.units` quantity checks and PEP 561 inline type support (`py.typed`)
- **MATLAB:** `matlab.unittest` class-based tests with `arguments` validation
- **C++:** GoogleTest (gtest/gmock) with parameterized scenarios
- All suites validate against LEO-to-GEO benchmark values (Vallado Table 6-1)
- **Golden reference tests:** the same hardcoded literals appear in the Python, C++, and MATLAB suites, so a unit regression or formula drift in any single language fails its tests
- **Consistent input validation:** invalid mass, Isp, efficiency, and delta-V inputs are rejected identically in every language (including zero delta-V in `optimize_isp`)
- **CI:** GitHub Actions runs Python (3.10 / 3.11 / 3.12) and C++ test suites on every push and PR

---

## 🏗️ Repository Structure

```
HohmannHET/
├── .github/
│   └── workflows/
│       └── ci.yml                  # GitHub Actions CI for Python + C++
├── docs/
│   ├── hetopt.png                  # Repository banner
│   └── PULL_REQUEST.md             # Version-controlled PR summary
├── python/
│   ├── pyproject.toml              # Hatch build config, astropy dependency
│   ├── README.md                   # Package-level readme (used by the build)
│   ├── src/
│   │   └── hohmann_het/
│   │       ├── __init__.py
│   │       ├── dynamics.py         # Hohmann transfer, plane change, spiral delta-V, TOF
│   │       ├── propulsion.py       # HET operating point, voltage for Isp, Tsiolkovsky
│   │       ├── optimization.py     # Golden-section Isp optimizer
│   │       └── py.typed            # PEP 561 marker for inline type support
│   └── tests/
│       ├── __init__.py
│       ├── test_dynamics.py
│       ├── test_propulsion.py
│       └── test_optimization.py
│
├── matlab/
│   ├── +hohmann_het/
│   │   ├── Dynamics.m              # Hohmann transfer, plane change, spiral delta-V
│   │   ├── Propulsion.m            # HET operating point, voltage for Isp, burn time
│   │   └── Optimization.m          # Golden-section Isp optimizer
│   └── tests/
│       ├── TestDynamics.m          # matlab.unittest TestCase
│       ├── TestPropulsion.m
│       └── TestOptimization.m
│
├── cpp/
│   ├── CMakeLists.txt              # C++20, header-only library + GTest suite
│   ├── include/
│   │   └── hohmann_het/
│   │       ├── dynamics.hpp        # Hohmann transfer, plane change, spiral delta-V
│   │       ├── propulsion.hpp      # HET operating point, voltage for Isp, burn time
│   │       └── optimization.hpp    # Golden-section Isp optimizer
│   └── tests/
│       ├── CMakeLists.txt
│       ├── test_dynamics.cpp
│       ├── test_propulsion.cpp
│       └── test_optimization.cpp
│
├── .gitignore                      # Python / C++ / MATLAB / IDE ignore rules
├── CONTRIBUTING.md                 # Contribution guidelines and parity rules
├── LICENSE                         # Apache 2.0
└── README.md
```

---

## 🛠️ Technical Specifications

### **Physical Constants**
| Parameter | Value | Unit |
|-----------|-------|------|
| Earth's Gravitational Parameter (mu) | 398,600.4418 | km^3/s^2 |
| Earth's Equatorial Radius | 6,378.137 | km |
| Standard Gravity (g0) | 9.80665 | m/s^2 |
| Elementary Charge | 1.602176634e-19 | C |
| Xenon Atom Mass (131.293 u, CODATA 2022 atomic mass constant) | 2.1801716e-25 | kg |
| Cross-language Precision | 1e-6 | - |

### **Units Convention**
The three implementations share one unit convention so identical calls give identical results:

| Quantity | Unit |
|----------|------|
| Altitudes, radii, semi-major axis | km |
| Orbit / transfer velocities (delta-V from `dynamics`) | km/s |
| delta-V arguments to `propulsion` and `optimization` (`propellant_mass`, `burn_time`, `optimize_isp`) | m/s |
| Plane change | degrees |
| Specific impulse | s |
| Thrust | N |
| Mass, mass flow | kg, kg/s |

In Python, any `astropy.units.Quantity` is accepted and auto-converted; a plain `float` is interpreted in the unit above.

### **Supported Transfer Scenarios**
- ✅ Low Earth Orbit (LEO) to Geostationary Orbit (GEO)
- ✅ Reverse transfers (GEO to LEO)
- ✅ Custom altitude transfers
- ✅ Same-altitude validation (zero delta-V)
- ✅ Plane change combined with the apogee burn (two-burn transfers)
- ✅ Continuous low-thrust spiral delta-V with optional plane change (Edelbaum)
- ✅ Extreme altitude differences (up to 100,000 km)
- ✅ HET propellant budget via Tsiolkovsky rocket equation
- ✅ Isp optimization: minimum-propellant / minimum-burn-time trade-off

---

## 🚀 Quick Start

### Python

**Install (development mode):**

```bash
cd python
pip install -e ".[dev]"
```

**Run the test suite:**

```bash
pytest tests/ -v
```

**Usage example:**

```python
import astropy.units as u
from hohmann_het import compute_hohmann, compute_het_state, optimize_isp

# Hohmann transfer: LEO 400 km -> GEO 35786 km
transfer = compute_hohmann(400.0 * u.km, 35786.0 * u.km)
print(f"Total dv  : {transfer.total_dv:.4f}")
print(f"TOF       : {transfer.tof_hours:.3f}")

# HET operating point (SPT-100 class)
het = compute_het_state(300.0, 1350.0, 0.50)
print(f"Isp       : {het.isp:.1f}")
print(f"Thrust    : {het.thrust:.4f}")

# Optimize Isp for 1000 kg spacecraft, 5 kW thruster
# (astropy Quantities auto-convert; a bare-float delta-V is interpreted as m/s)
result = optimize_isp(1000.0 * u.kg, transfer.total_dv, 5000.0 * u.W, 0.55)
print(f"Optimal Isp : {result.optimal_isp:.1f}")
print(f"Propellant  : {result.propellant_mass:.2f}")

# Low-thrust spiral delta-V (Edelbaum), with and without a plane change
from hohmann_het import spiral_delta_v, discharge_voltage_for_isp
print(f"Spiral dv        : {spiral_delta_v(400.0, 35786.0):.4f}")
print(f"Spiral dv, 28.5 deg : {spiral_delta_v(400.0, 35786.0, 28.5):.4f}")

# Two-burn transfer with a 28.5 deg plane change at apogee
print(f"Two-burn dv, 28.5 deg : {compute_hohmann(400.0, 35786.0, 28.5).total_dv:.4f}")

# Discharge voltage needed for a target Isp
print(f"Voltage for 2000 s : {discharge_voltage_for_isp(2000.0, 0.55):.1f}")
```

---

### MATLAB

Add the `matlab/` directory to your MATLAB path, then call:

```matlab
addpath(genpath('matlab'))

% Hohmann transfer
result = hohmann_het.Dynamics.compute_hohmann(400, 35786);
fprintf('Total dv = %.4f km/s\n', result.total_dv);
fprintf('TOF      = %.3f h\n',    result.tof_hours);

% HET operating point
state = hohmann_het.Propulsion.compute_het_state(300, 1350, 0.50);
fprintf('Isp      = %.1f s\n', state.isp);

% Optimize Isp
opt = hohmann_het.Optimization.min_propellant_transfer(400, 35786, 1000, 5000, 0.55);
fprintf('Opt Isp  = %.1f s\n', opt.optimal_isp);

% Low-thrust spiral delta-V (Edelbaum), with and without a plane change
fprintf('Spiral dv           = %.4f km/s\n', hohmann_het.Dynamics.spiral_delta_v(400, 35786));
fprintf('Spiral dv, 28.5 deg = %.4f km/s\n', hohmann_het.Dynamics.spiral_delta_v(400, 35786, 28.5));

% Two-burn transfer with a 28.5 deg plane change at apogee
pc = hohmann_het.Dynamics.compute_hohmann(400, 35786, 28.5);
fprintf('Two-burn dv, 28.5 deg = %.4f km/s\n', pc.total_dv);

% Discharge voltage needed for a target Isp
fprintf('Voltage for 2000 s  = %.1f V\n', hohmann_het.Propulsion.discharge_voltage_for_isp(2000, 0.55));
```

**Run MATLAB tests:**

```matlab
cd matlab/tests
results = runtests({'TestDynamics','TestPropulsion','TestOptimization'});
table(results)
```

---

### C++ (CMake)

**Requirements:** CMake >= 3.20 and a C++20-capable compiler. The build uses a system GoogleTest when one is installed (`find_package(GTest)`, e.g. `libgtest-dev`/`libgmock-dev` on Debian/Ubuntu) and otherwise fetches it automatically via `FetchContent` (which needs internet access).

**Build:**

```bash
cd cpp
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

**Run tests:**

```bash
cd build
ctest --output-on-failure
```

Or run individual test binaries:

```bash
./build/tests/test_dynamics
./build/tests/test_propulsion
./build/tests/test_optimization
```

**Use as a CMake dependency:**

```cmake
# In your CMakeLists.txt
add_subdirectory(path/to/hohmann_het/cpp)
target_link_libraries(my_target PRIVATE hohmann_het)
```

**Usage example:**

```cpp
#include "hohmann_het/dynamics.hpp"
#include "hohmann_het/propulsion.hpp"
#include "hohmann_het/optimization.hpp"

using namespace hohmann_het;

auto transfer = compute_hohmann(400.0, 35786.0);
auto het      = compute_het_state(300.0, 1350.0, 0.50);
auto opt      = min_propellant_transfer(400.0, 35786.0, 1000.0, 5000.0, 0.55);

// Low-thrust spiral delta-V (Edelbaum), with and without a plane change [km/s]
double dv_spiral    = spiral_delta_v(400.0, 35786.0);
double dv_spiral_pc = spiral_delta_v(400.0, 35786.0, 28.5);

// Two-burn transfer with a 28.5 deg plane change at apogee
auto transfer_pc = compute_hohmann(400.0, 35786.0, 28.5);

// Discharge voltage needed for a target Isp [V]
double v_d = discharge_voltage_for_isp(2000.0, 0.55);
```

---

## 📊 LEO-to-GEO Benchmark

Reference values (Vallado Table 6-1), verified across all three languages:

| Quantity | Value | Unit |
|----------|-------|------|
| Departure burn (dv1) | ~2.40 | km/s |
| Arrival burn (dv2) | ~1.46 | km/s |
| Total delta-V | ~3.85 | km/s |
| Transfer time | ~5.29 | hours |

The exact golden literals pinned verbatim in all three test suites (`AbsTol 1e-6`):

| Quantity | Golden Value | Unit |
|----------|--------------|------|
| Departure burn (dv1) | 2.3974725168152418 | km/s |
| Arrival burn (dv2) | 1.4564866995935786 | km/s |
| Total delta-V | 3.8539592164088203 | km/s |
| Transfer time | 19048.562509797113 | s |
| HET exhaust velocity (300 V, eta 0.50) | 14848.086373028744 | m/s |
| HET specific impulse (300 V, eta 0.50) | 1514.0834406274053 | s |
| Arrival burn with 28.5 deg apogee plane change | 1.824062866543534 | km/s |
| Low-thrust spiral delta-V, coplanar | 4.593896886396704 | km/s |
| Low-thrust spiral delta-V, 28.5 deg plane change | 5.897522252616661 | km/s |

---

## ⚠️ Model Assumptions and Limits

- **Impulsive delta-V.** `dynamics` returns the two-impulse Hohmann delta-V, which assumes each burn is short compared with the orbital period. A Hall thruster on a typical spacecraft burns for months, so the real trajectory is a continuous spiral. For a coplanar circle-to-circle spiral the delta-V is approximately the difference of the circular speeds (Edelbaum): about 4.59 km/s for 400 km to GEO, versus 3.85 km/s impulsive (about 19% more). Propellant and burn-time results built on the Hohmann delta-V are therefore a lower bound for an actual HET transfer. Use `spiral_delta_v` and pass its result (converted to m/s) to `propellant_mass`, `burn_time`, or `optimize_isp` to size a spiral transfer; `min_propellant_transfer` uses the Hohmann delta-V.
- **Spiral model.** `spiral_delta_v` is Edelbaum's analytical solution: circular orbits, many revolutions, constant acceleration, no eclipses or perturbations, plane change up to about 114.59 degrees.
- **Plane change in two-burn transfers.** The whole plane change is combined with the burn at the higher orbit. Splitting it between the two burns can save a little more delta-V and is not modeled.
- **Transfer time.** The 5.29 h figure is the coast time on the impulsive transfer ellipse. The duration of a low-thrust transfer is the burn time returned by `optimize_isp` and `burn_time`.
- **Burn time.** Burn time is propellant mass divided by mass flow at constant thrust and constant power, `T_b = m_p * v_e^2 / (2 * eta_a * P_d)`. `optimize_isp` and `burn_time` use the same expression.
- **Idealized thruster.** `compute_het_state` is a single-equation model. It assumes the propellant flow equals the discharge current in mass units (`m_dot = I_d * m_Xe / e`), with singly charged xenon and all losses lumped into the anode efficiency. Use it as a first-order operating point, not as a prediction for a specific thruster.
- **Default weighting.** With the default `lambda_weight = 1e-4` the propellant term dominates and the optimum sits at `isp_max`. For the LEO-to-GEO example an interior optimum appears at a `lambda_weight` of roughly `1e-2` and above.

---

## 📋 Citations

```bibtex
@misc{ATaylor_HohmannHET_2026,
  author = {A. Taylor},
  title  = {HohmannHET: Low-Thrust Orbital Transfer Library},
  year   = {2026},
  url    = {https://github.com/ATaylorAerospace/HohmannHET}
}
```

---

## 🤝 Contributing

Contributions are welcome! Please read [CONTRIBUTING.md](CONTRIBUTING.md) before submitting a pull request. The most important rule: **every physics function must be implemented identically across all three languages** (Python, C++, MATLAB) with numerical agreement to `1e-6`.

---

## 📬 Contact

[![Contact A Taylor](https://img.shields.io/badge/Contact_A_Taylor-Get_In_Touch-brightgreen.svg?logo=mail.ru&logoColor=white)](https://ataylor.getform.com/5w8wz)

