# Chemistry Balancer

A native desktop application for balancing chemical equations and inspecting the mathematics behind each result.

Built with **Rust** and **Slint**, Chemistry Balancer combines a chemical-formula parser, a rational-arithmetic balancing engine, and an interactive graphical interface.

[![Latest Release](https://img.shields.io/github/v/release/nkhoi230109-source/chemistry-balancer-rs)](https://github.com/nkhoi230109-source/chemistry-balancer-rs/releases/latest)
[![Release workflow](https://img.shields.io/github/actions/workflow/status/nkhoi230109-source/chemistry-balancer-rs/release.yml?branch=main&label=release)](https://github.com/nkhoi230109-source/chemistry-balancer-rs/actions/workflows/release.yml)
![Rust Edition](https://img.shields.io/badge/Rust-2024-orange?logo=rust&logoColor=white)

## Screenshots

### Main Interface

![Main Interface](screenshots/Screenshot_20261219_123839.png)

### Equation Balancing

![Equation Balancing](screenshots/Screenshot_20261219_123930.png)

### Interactive Periodic Table

![Step-by-Step Explanation](screenshots/Screenshot_20261219_124016.png)

### Step-by-Step Explanation

![Periodic Table](screenshots/Screenshot_20261219_124043.png)

## Features

### Chemical equation balancing

- Balances molecular and ionic equations.
- Accounts for both elemental composition and net electrical charge.
- Supports electron-containing equations, including common redox half-reactions when all species are provided.
- Handles underdetermined systems with more than one free variable.
- Reports infeasible positive-coefficient systems and computational limits separately.
- Displays an element-by-element conservation table and a charge row for ionic equations.

### Formula input and live preview

- Live preview with Unicode subscripts and superscripts, such as `H₂O`, `Fe³⁺`, and `SO₄²⁻`.
- Nested formula groups using parentheses, square brackets, and braces.
- Hydrates and adducts, such as `CuSO₄·5H₂O`.
- ASCII and Unicode notation for subscripts and ionic charges.
- Physical-state labels: solid, liquid, gas, and aqueous.
- Actionable parser and balancing error messages.

### Step-by-step mathematical explanation

For a successfully balanced equation, the application can show the intermediate data used by the balancing engine:

- The symbolic equation and conservation equations.
- The initial stoichiometric matrix.
- Row operations performed during Gauss–Jordan elimination.
- The reduced row-echelon form (RREF).
- Pivot variables and free variables.
- Nullspace basis vectors and parametric expressions.
- The selected basis combination, denominator clearing, and final coefficients.

The explanation is generated from the same calculation performed by the chemistry engine; it is not a separately written worked example.

### Interactive periodic table

The application includes records for all 118 elements, with information such as:

- Atomic number and chemical symbol.
- Vietnamese and IUPAC names.
- Atomic mass, period, and group.
- Element category and physical state.
- Electron configuration and electronegativity.
- A short descriptive summary.

The table includes search and can highlight elements present in the current equation.

### Desktop interface

- Quick-example buttons for common equations.
- One-click copying of the balanced equation.
- Light and dark appearance synchronized with the operating-system theme.
- OpenGL rendering with a software-renderer fallback during startup.
- Scrollable content for long equations and explanations.

## Input syntax

The parser accepts the following notation:

| Meaning | Accepted syntax | Example |
| --- | --- | --- |
| Forward reaction arrow | `->`, `→`, `=`, `-->`, `==>`, `=>`, `⇒`, `⟶`, `⟹` | `H2 + O2 -> H2O` |
| Reversible reaction arrow | `<=>`, `<->`, `⇌`, `⇄`, `↔`, `⟷` | `N2 + H2 ⇌ NH3` |
| Grouped formulas | `(...)`, `[...]`, `{...}` | `Ca(OH)2`, `[Fe(CN)6]` |
| ASCII subscripts | Digits after an element or group | `H2O`, `Fe2(SO4)3` |
| Unicode subscripts | Unicode subscript digits | `H₂O`, `Fe₂(SO₄)₃` |
| ASCII ionic charges | `+`, `-`, `^n+`, `^n-` | `Na+`, `Cl-`, `Fe^3+`, `SO4^2-` |
| Unicode ionic charges | Superscript digits and signs | `Fe³⁺`, `SO₄²⁻` |
| Electron | `e^-`, `e⁻` | `Fe^3+ + e^- -> Fe^2+` |
| Hydrate / adduct separator | `·`, `*`, `.` | `CuSO4·5H2O` |
| Physical state | `(s)`, `(l)`, `(g)`, `(aq)` | `NaCl(s) -> NaCl(aq)` |

A leading coefficient may be included in the input. It is parsed, but it is **not treated as a constraint**: the balancing engine calculates the coefficients again.

For example, entering:

```text
7H2 + 2O2 -> 9H2O
```

produces:

```text
2H2 + O2 -> 2H2O
```

## Examples

### Molecular equation

Input:

```text
Fe + O2 -> Fe2O3
```

Balanced result:

```text
4Fe + 3O2 -> 2Fe2O3
```

### Ionic redox equation

Input:

```text
MnO4^- + Fe^2+ + H^+ -> Mn^2+ + Fe^3+ + H2O
```

Balanced result:

```text
MnO4^- + 5Fe^2+ + 8H^+ -> Mn^2+ + 5Fe^3+ + 4H2O
```

The solver includes net charge in the conservation system, not only atom counts.

### Hydrate

Input:

```text
CuSO4·5H2O -> CuSO4 + H2O
```

Balanced result:

```text
CuSO4·5H2O -> CuSO4 + 5H2O
```

## How the solver works

Each chemical species is assigned an unknown coefficient. The application builds a stoichiometric matrix in which each row represents an element (and, when needed, one additional row represents electrical charge). Reactant and product columns use opposite signs.

The balancing constraints are `A · x = 0`, where every coefficient must be a positive integer: `xᵢ ∈ ℤ` and `xᵢ ≥ 1`.

The solver follows this general process:

1. Parse each species and calculate its elemental composition and charge.
2. Construct the conservation matrix.
3. Apply Gauss–Jordan elimination using rational arithmetic and derive the nullspace basis.
4. If the nullspace is one-dimensional, normalize a positive rational basis vector to primitive positive integer coefficients.
5. If the nullspace has multiple dimensions, use an exact-rational Phase I simplex procedure to test positive feasibility and obtain a candidate solution.
6. Search positive integer combinations of the nullspace basis, using pruning and a finite computation budget, to improve the candidate.
7. Normalize the resulting coefficient vector and calculate the atom and charge conservation totals shown in the result.

Candidate solutions are ranked by:

1. Lowest sum of coefficients.
2. Lowest maximum coefficient when sums are equal.
3. Lexicographically smallest coefficient vector when the previous criteria are equal.

The primary optimization objective is to minimize the coefficient sum: `min Σxᵢ`.

### Arithmetic and search limits

The solver uses a custom `Rational` type backed by **`i128`**. This avoids floating-point rounding during the rational matrix operations, but it is not arbitrary-precision arithmetic. Intermediate values can exceed the supported integer range, and final coefficients must fit in `u32`.

The multidimensional search also has finite internal limits. If the required search cannot be completed within those limits, the solver returns `TooComplex` instead of presenting an unverified candidate as an optimal result.

The current implementation uses these limits:

| Stage | Limit |
| --- | ---: |
| Heuristic candidate search | 250,000 nodes |
| Integer-combination search | 1,000,000 nodes |
| Phase I simplex | 100,000 iterations |

These are implementation limits, not chemical limits; a valid equation may still be too computationally expensive or exceed the supported numeric range.

## Download

The latest published build is available from [GitHub Releases](https://github.com/nkhoi230109-source/chemistry-balancer-rs/releases/latest).

The current release workflow packages a **Linux x86_64 AppImage**. It does not currently publish native Windows or macOS release artifacts.

After downloading the AppImage, make it executable and launch it:

```bash
chmod +x ./Chemistry_Balancer-*-x86_64.AppImage
./Chemistry_Balancer-*-x86_64.AppImage
```

If more than one matching AppImage is present in the current directory, replace the wildcard with the exact downloaded filename.

## Build from source

### Requirements

- A stable Rust toolchain with Rust 2024 edition support.
- A graphical desktop environment.
- The platform development libraries required by Slint, Winit, and the selected rendering backend.

Clone the repository and run the application:

```bash
git clone https://github.com/nkhoi230109-source/chemistry-balancer-rs.git
cd chemistry-balancer-rs
cargo run --release
```

Run the test suite with:

```bash
cargo test
```

The published release workflow currently targets Linux x86_64. Building on other operating systems may require platform-specific dependencies and is not covered by that release workflow.

## Rendering backend

At startup, the application first tries Slint's OpenGL renderer (`winit-femtovg`). If the initial GPU-backed launch fails during the startup window, the application retries with Slint's software renderer (`winit-software`).

You can explicitly select a backend with `SLINT_BACKEND`:

```bash
# Force the software renderer
SLINT_BACKEND=winit-software cargo run --release

# Force the OpenGL renderer
SLINT_BACKEND=winit-femtovg cargo run --release
```

Setting `SLINT_BACKEND` bypasses the automatic renderer-selection and fallback logic.

The application's light/dark palette follows the operating-system color scheme through Slint's `Palette.color-scheme`.

## Project structure

```text
.
├── src/
│   ├── main.rs                 Application startup and renderer fallback
│   ├── lib.rs                  Library module declarations
│   ├── chemistry/
│   │   ├── balance.rs          Stoichiometric matrix, elimination, nullspace, and balancing
│   │   ├── rational.rs         Rational arithmetic based on i128
│   │   ├── parser.rs           Equation and formula parser
│   │   ├── formula.rs          Formula structure, groups, states, and composition
│   │   ├── equation.rs         Equation and species data structures
│   │   ├── elements.rs         Data for 118 chemical elements
│   │   ├── steps.rs            Step-by-step solution and explanation data
│   │   ├── display.rs          Formula and equation formatting
│   │   └── error.rs            Parser error types and diagnostics
│   └── ui/
│       └── mod.rs              Rust-to-Slint application bridge
├── ui/
│   ├── app.slint               Main application window
│   ├── theme.slint             Shared theme and bundled fonts
│   ├── types.slint             Data structures shared with Slint
│   └── components/             Reusable interface components
├── assets/
│   └── fonts/                  Bundled Inter font files
├── .github/
│   └── workflows/
│       └── release.yml         Linux AppImage release workflow
├── build.rs                    Slint UI compilation
├── Cargo.toml
└── Cargo.lock
```

The chemistry engine is kept separate from the UI layer. The Slint interface handles presentation and user interaction, while the Rust code parses equations, performs the balancing calculations, prepares explanations, and supplies result data to the interface.

## Tests

Run all tests with:

```bash
cargo test
```

The repository includes tests for:

- Formula and equation parsing.
- ASCII and Unicode subscripts and charges.
- Nested groups, hydrates, and physical-state labels.
- Forward and reversible arrow notation.
- Molecular, ionic, and electron-containing equations.
- Element and net-charge conservation.
- Underdetermined systems and cases without a positive-coefficient solution.
- Step-by-step explanation data and UI formatting.
- Periodic-table data and long-content scrolling.

## Scope and limitations

Chemistry Balancer balances the species that the user enters. It does **not** determine whether a reaction is chemically possible and does not predict missing products or reactants.

The application is focused on equation parsing, stoichiometric balancing, conservation checks, and mathematical explanations. It does not currently provide reaction prediction, thermodynamic or kinetic calculations, reaction-condition prediction, limiting-reagent calculations, or yield calculations.

The solver is also subject to the `i128` arithmetic range, `u32` output-coefficient range, and the finite search limits described above.

## Feedback and bug reports

Bug reports and reproducible test cases are welcome through [GitHub Issues](https://github.com/nkhoi230109-source/chemistry-balancer-rs/issues).

When reporting a balancing issue, include the input equation, the result you expected, the result or error you received, and the application version. For display or startup issues, include your operating system and rendering backend when known.
