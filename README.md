# Chemical Equation Balancer

A desktop GUI application built with **Rust + Slint** for entering chemical
equations, previewing richly formatted formulas as you type, and computing exact
stoichiometric balances with full atom and charge conservation verification.

## Features

* **Live Formula Preview**: Formats formulas into clean Unicode (`H₂O`, `Fe³⁺`,
  `SO₄²⁻`, `CuSO₄·5H₂O`) character by character while typing, rendering styled
  arrows and status cues once the equation is valid.

* **Exact Stoichiometric Solver**: Uses rational arithmetic (`Rational`) with
  Gauss–Jordan elimination over the null space to produce the smallest positive
  integer coefficients every time.

* **Ions, Electrons & Redox Support**: Balances both element counts and net
  electrical charge across both sides (`Fe^3+ + e^- -> Fe^2+`,
  `MnO4^- + Fe^2+ + H^+ -> Mn^2+ + Fe^3+ + H2O`).

* **Reversible Reactions**: Supports equilibrium arrows via `⇌` or `<=>`.

* **Quick Example Chips**: Click an example chip to populate and solve a reaction
  in one tap.

* **Conservation Breakdown**: Displays a per-element verification table along with
  a net-charge row when applicable.

* **One-Click Copy**: Copies the balanced equation to the clipboard with a single
  click.

* **Actionable Error Feedback**: Clear diagnostic error messages with practical
  fix hints.

* **GPU Acceleration with Automatic CPU Fallback**: Tries the OpenGL
  (`femtovg`) renderer first; if OpenGL context creation fails (e.g., virtual
  machines or missing graphics drivers), it automatically relaunches with Slint's
  software renderer without manual configuration.

* **OS Light/Dark Theme Sync**: Adapts color palettes—including coefficient and
  arrow colors inside formatted equations—to the system theme and updates live
  when the OS theme changes.

## Input Syntax

| Meaning | Syntax | 
| ----- | ----- | 
| Reaction arrow | `->`, `→`, `=` | 
| Reversible reaction | `⇌`, `<=>` | 
| Grouped polyatomic units | `Ca(OH)2`, `[Fe(CN)6]^3-`, `{...}` | 
| Phase labels | `(s)`, `(l)`, `(g)`, `(aq)` placed after a formula | 
| Charges | `Fe^3+`, `SO4^2-`, `Fe³⁺`, `SO₄²⁻` | 
| Electrons | `e^-` or `e⁻` | 
| Hydrates / adducts | `CuSO4·5H2O` (or `*`, `.`) | 
| Subscripts | `H2O` or `H₂O` | 

Any user-entered coefficients (such as `2H2 + O2`) are ignored and recomputed;
output coefficients are always reduced to the smallest positive integers.

## Running the App

```
cargo run --release

```

Requirements: Rust (edition 2024) and a graphical desktop environment on Linux
(X11/Wayland), macOS, or Windows. The app attempts to initialize the **GPU
renderer (`femtovg`/OpenGL)** first; if no OpenGL context can be created, a child
process relaunches using Slint's **software (CPU) renderer**, keeping it usable
in VMs, containers, or driver-constrained environments.

You can force a specific renderer with `SLINT_BACKEND` (bypassing automatic
fallback), for example:

```
SLINT_BACKEND=winit-software cargo run --release   # force CPU renderer
SLINT_BACKEND=winit-femtovg cargo run --release    # force OpenGL renderer

```

Light and dark appearance follows the OS setting automatically via Slint's
`Palette.color-scheme`.

## Architecture

```
src/
  main.rs                 Launches GPU first, falls back to CPU when OpenGL fails
  lib.rs                  Declares `chemistry` and `ui` modules
  chemistry/
    mod.rs                Public re-exports for shared types
    elements.rs           118-element table and atomic numbers
    rational.rs           Exact rational arithmetic and LCM helpers
    formula.rs            Formulas, phases, charges, and element composition
    equation.rs           Equations, species, arrow direction, and element set
    parser.rs             Parser (ASCII/Unicode, groups, ions, electrons, etc.)
    balance.rs            Gauss–Jordan elimination, null space, and verification
    display.rs            Unicode and theme-aware Slint Markdown formatting
    error.rs              Parser error types and messages
  ui/
    mod.rs                Rust <-> Slint bridge: state, events, and clipboard
ui/
  app.slint               Main `AppWindow` (view state only)
  theme.slint             OS light/dark palette and bundled Inter fonts
  types.slint             Shared UI structs (`BalanceRow`)
  components/             Modular, self-contained UI components
    header.slint          Title and feature badges
    input-card.slint      Input field, live preview, and example chips
    error-banner.slint    Error callout banner
    result-card.slint     Balanced equation and conservation table
    tips-card.slint       Syntax quick tips
    primary-button.slint, ghost-button.slint, copy-button.slint,
    example-chip.slint, check-icon.slint
assets/fonts/             Inter font family (OFL licensed)
build.rs                  Compiles `ui/app.slint` at build time

```

Data flow: the Slint view layer holds display state only (`input-text`,
`preview`, `has-result`, `balanced-equation`, `balance-rows`, etc.) and emits
events (`input-edited`, `submit-requested`, `example-requested`,
`copy-requested`, etc.). All domain logic lives in Rust: `src/ui/mod.rs` invokes
the `chemistry` core and pushes formatted state back to the UI.

## Testing

```
cargo test

```

The test suite covers formula and equation parsing, balancing (including ions,
electrons, underdetermined systems, and infeasible positive-coefficient cases),
display formatting, Slint Markdown validity, and UI quick examples.