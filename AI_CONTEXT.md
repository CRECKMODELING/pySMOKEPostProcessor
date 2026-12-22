# AI_CONTEXT.md

Context for AI assistants and developers working on `pySMOKEPostProcessor`: what the library
does, how the C++ and Python sides are organized, why they are organized this way, and the
conventions and pitfalls that are not obvious from the code.

It describes the structure on the `speciesclass-processing` branch (December 2026). If this
file and the code disagree, trust the code and fix this file.

**Contents**

1. [Overview](#1-overview)
2. [Repository layout](#2-repository-layout)
3. [Build, run, check](#3-build-run-check)
4. [C++ core](#4-c-core)
5. [Python layer](#5-python-layer)
6. [Why the code was restructured](#6-why-the-code-was-restructured)
7. [Analyses: definitions and choices](#7-analyses-definitions-and-choices)
8. [Output.xml layouts](#8-outputxml-layouts)
9. [Conventions](#9-conventions)
10. [Known limitations and open points](#10-known-limitations-and-open-points)
11. [How to extend the library](#11-how-to-extend-the-library)

---

## 1. Overview

`pySMOKEPostProcessor` post-processes the results of OpenSMOKE++ reactor and flame simulations.
It started as a Python wrapper of the computational core of the OpenSMOKE++ Graphical
Post Processor (a Qt5 C++ application) and now covers more than the original did.

| Analysis | Gas | Surface | Liquid | Solid |
|---|---|---|---|---|
| Profiles from `Output.xml` | yes | yes | yes | yes |
| Rate of production (ROPA) | yes (also 2D) | yes | yes | no |
| Reaction and formation rates | yes | yes | yes | yes |
| Sensitivity (single reaction) | yes | yes | yes | yes |
| Sensitivity by reaction class | yes | yes | own groups only | own groups only |
| Element flux graph between species | yes | yes | no | no |
| Species classes: element distribution, flux between classes | yes | yes | no | no |
| ROPA of a species, grouped by reaction class | yes | yes | no | no |
| ROPA of a species class, grouped by reaction class | yes | no | no | no |
| Soot: fv, PSD, PPSD, SSA, dpp, H/C, budgets by class | yes | - | - | - |

Inputs:

- **Kinetics folder**: `kinetics.xml` + `reaction_names.xml` (gas, always present) and at most one
  of `kinetics.surface.xml`, `kinetics.liquid.xml`, `kinetics.solid.xml`.
- **Output folder**: `Output.xml`, plus `Sensitivities*.xml` if the solver computed sensitivities.

**The central idea**: `Output.xml` stores the thermodynamic state (T, P, composition) at each
point, not the reaction rates. The library loads the mechanism into the real OpenSMOKE++
thermodynamics and kinetics maps, sets the state of a point and *recomputes* the rates. ROPA, flux
analysis, rates and class budgets are all built on this. Sensitivities are the exception: the
solver computes them, and the library reads, normalizes and ranks them.

### The two layers

```
 user script / notebook
        |
 PostProcessor (Python facade)           pySMOKEPostProcessor/postprocessor.py
        |  indices <-> names, dicts, DataFrames, graphs, plots
        |
 pybind11 bindings                       cxx_wrapper/PostProcessorWrapper_py.cpp
        |
 PostProcessorCore + "widgets"           cxx_wrapper/source/
        |  XML parsing, kinetics evaluation, integration, reduction
        |
 OpenSMOKEpp headers                     external, header-only
```

Rule of thumb: **anything that parses mechanism/output XML or loops over reactions and points is
C++; anything that depends on how the user wants to group, filter, label or plot is Python.**

---

## 2. Repository layout

```
cxx_wrapper/
  PostProcessorWrapper_py.h      all standard / OpenSMOKEpp / Boost includes
  PostProcessorWrapper_py.cpp    the pybind11 module: the only compiled file of the extension
  source/
    core/          readers, PostProcessorCore, shared utilities
    ropa/          ROPA, rates, flux analysis (gas, surface, condensed phases)
    sensitivity/   sensitivity file reader + calculator
    classes/       SpeciesClasses, ReactionClasses, Soot
  testfiles/       standalone C++ drivers without pybind11 (optional CMake target)

pySMOKEPostProcessor/
  postprocessor.py               PostProcessor, the facade
  species_budget.py              shared maths of the species-set budgets
  ropa_by_class.py               ROPA of a species class
  sensitivity_by_class.py        sensitivity to a whole reaction class
  reaction_classes.py            assignclass, FluxByClass, FDI, merge_maps_byspecies
  reaction_classes_utilities/    grouping, filtering, class-groups file parser
  script_utils.py                orchestration over several species / simulations
  elements_balance.py            element speciation plots
  graph_writer.py                graphviz output
  soot_utilities/                PSD helper, soot budgets by reaction class
  surfacereactions_utilities/    cumulative deposition / soot production
  plotting_utilities/            bars, areas, heatmaps, distributions, styles
  amech_utils/                   parsing helpers vendored from autochem/mechanalyzer

cmake/external/    how Eigen, pybind11 and OpenSMOKEpp are found
examples/          python/, surfacereactions/, liquid/, solid/, notebooks/, data/ (fixtures)
guide/             user guide (LaTeX + PDF)
doc/               INSTALL.md, RELEASE.md
```

---

## 3. Build, run, check

### Build

The build backend is `scikit-build-core`, which drives CMake. C++23 is required because the current
OpenSMOKEpp headers use it.

```bash
conda env create -f environment.yml     # then activate the environment it names
pip install -e . -v                     # editable install, compiles the extension
```

- **After any change in `cxx_wrapper/`, run `pip install -e .` again.** Python changes need nothing.
- Do not copy a `.so` built elsewhere into `pySMOKEPostProcessor/`: it can silently shadow the
  installed one.
- Boost (>= 1.70) comes from the environment. Eigen and pybind11 are fetched if missing.

**OpenSMOKEpp headers** are the usual build blocker. `cmake/external/OpenSMOKEpp.cmake` looks in:

1. `$OpenSMOKEpp_ROOT/source`, if the variable points to an existing folder;
2. `external/opensmoke/source` in this repository;
3. GitHub, branch `v0.25`. The repository is private, so this needs authentication.

The surface flux analysis needs `maps/FluxAnalysisMap_Surface.h`. If the compiler cannot find that
header, the OpenSMOKEpp checkout is too old.

### Check a change

There is no unit-test suite. CI only runs on macOS and only checks that the package imports. In
practice:

1. Before the change, dump the numbers the change could affect on the fixtures in `examples/data/`.
2. Rebuild, dump again, compare. A refactor should give bit-identical results; anything else
   needs an explanation.
3. Run the example scripts **from their own directory** (they use relative paths). Set
   `MPLBACKEND=Agg` to run without a display. `ComparativeROPA.py` has hardcoded paths and
   only runs where those exist.
4. For new numerics, compare with an independent reference, e.g. a numpy sum of local analyses.

`cmake -DPYSMOKE_BUILD_TESTFILES=ON` builds the C++ drivers in `cxx_wrapper/testfiles/`, which are
useful for debugging the core without Python.

---

## 4. C++ core

### 4.1 Idioms

- **Header pairs, one translation unit.** `Foo.h` declares the class and ends with
  `#include "Foo.hpp"`, which holds the implementation. Only `PostProcessorWrapper_py.cpp` is
  compiled. Many functions in `.hpp` files are not `inline`: that is fine with one translation
  unit, but including these headers from a second `.cpp` would give duplicate symbols.
- **Widgets.** Every analysis is a small class: default construct, `SetResults(core)`, setters,
  run, read the results. Widgets hold a non-owning pointer to `PostProcessorCore`; they never load
  the mechanism themselves.
- **Errors** are C++ exceptions with a readable message (`std::invalid_argument` in most cases);
  pybind11 turns them into Python exceptions.
- Most bindings release the GIL. The exceptions are those that build numpy arrays.

### 4.2 Class map

```
OutputReader                 Output.xml: profiles and columns, no kinetics needed
   ^
   | inherits
PostProcessorCore            exposed to Python as `db`; owns the kinetics readers
   |-- KineticMapReader_Gas       always, once kinetics are loaded
   |-- KineticMapReader_Surface   \
   |-- KineticMapReader_Liquid     > at most one ("phase 2")
   |-- KineticMapReader_Solid     /

KineticMapReaderBase         common interface: names, indices, MW, classes, stoichiometry
   ^-- _Gas, _Surface
   ^-- KineticMapReaderCondensed  ^-- _Liquid, _Solid

Widgets: ROPA, SensitivityCalculator (-> SensitivityDataReader), SpeciesClass, ReactionClass, Soot
```

### 4.3 `core/`

**`OutputReader`** parses `Output.xml` into column vectors: `additional[column][point]`,
`omega[species][point]` and, depending on the phase, `Z` (site fractions), `massBulk`,
`mass_over_m0`. It never touches the kinetics, which is what makes output-only use and
`UpdateOutput` possible.

- `Phase2Kind { None, Surface, Liquid, Solid }` states which layout to expect. **The layout is never
  guessed from the file**: it comes from the kinetics folder or, without kinetics, from the
  constructor argument `heterogeneous_phase`. The `<Type>` tag cannot be used, since different
  solvers write the same value. `RequireTags` only turns a mismatch into a clear error.
- Optional column indices (`index_density`, `index_x_coord`, ...) are unsigned with `-1` meaning
  "absent". Check them before indexing.

**`PostProcessorCore`** joins output and kinetics. `LoadKinetics` and `ReadOutput` are independent
and either may be skipped. `HasKinetics()`, `HasOutput()` and `HasPhase2Kinetics()` say what is
loaded. `ValidateConsistency()` runs once both halves are present and checks the phase, the number
of species and, for surfaces, the number of site phases. A folder with more than one phase-2
kinetics file is an error, because one of them must be stale.

**`KineticMapReader_*`** each load one kinetics file into the matching OpenSMOKE++ maps. The base
class provides what every phase shares: name/index lookups, `<SpeciesClasses>`,
`<ReactionClasses>`, stoichiometric matrices. `MW()` and `Stoichiometry()` are the pure virtual
methods. Phase-specific points:

- *Gas* also reads `<SootProperties>` and the falloff/CABR indices, needed to name the `(inf)`
  sensitivity parameters.
- *Solid* has no reaction-names file, so names are rebuilt from the stoichiometry.

`KineticMapReaderUtils.h` holds the XML scanning shared by the readers.

**`Utilities`** contains the bar merging and ordering functions and two small functions worth knowing:

- `TrapezoidWeight(x, j, i_min, i_max)`: the integration weight used by every window average.
- `ReadDouble(stream)`: use it for every numeric XML block instead of `stream >> value`. With
  libc++ (macOS), `>>` fails on numbers below about 2e-308. The stream then stops, all later
  values stay 0, and T = 0 gives NaN rates.

### 4.4 `ropa/`

`ROPA` covers ROPA, reaction rates, formation rates and species flux analysis for all phases.

- Public methods take `heterogeneous_reactions = false`. When true they dispatch on
  `phase2Kind()`. The implementations are split by file only for readability: `ROPA.hpp` (gas and
  shared code), `ROPA_Surface.hpp`, `ROPA_Condensed.hpp` (liquid and solid).
- `RunROPA<EvaluatePoint>` is the shared driver. It handles the local point or the
  global/region window, the integration and the merging of production and destruction. Each phase
  only passes a lambda that sets the state of one point and fills `OpenSMOKE::ROPA_Data`.
- `PostProcessorFluxMapT<Base>` decorates the OpenSMOKE++ flux map (gas or surface) so that the
  graph is collected in vectors instead of being written to a `.dot` file.

How the state is rebuilt at a point:

| Phase | State passed to the kinetics map |
|---|---|
| Gas | `c_i = P/(RT) x_i` |
| Surface | gas concentrations, site fractions `Z`, bulk activities = 1, one site density per site phase, area/volume |
| Liquid, solid | gas `c_i = P/(RT) x_i` with `x_i` from the gas masses; condensed `c_k = rho w_k / MW_k`; passed as two separate arrays |

### 4.5 `sensitivity/`

- `SensitivityDataReader` reads the parent file (variables, parameters) and one child file per
  target, and normalizes the profiles.
- `SensitivityCalculator` (Python name: `Sensitivity`) reduces and orders them.
  `Sensitivity_Analysis(n)` is just `ReduceProfiles(NormalizedProfiles(), n)`. The two steps are
  exposed separately so that Python can sum profiles by class *between* them and still use the
  same reduction code.

### 4.6 `classes/`

- `SpeciesClass`: element distribution over species classes, and the class-to-class flux matrix.
- `ReactionClass`: reads the class labels and finds which reactions are the same physical reaction
  written more than once (explicit reverse or duplicate). `ComputeMergeGroups` does it once from
  the stoichiometric matrices; `MergeDuplicates` is the cheap call used on every ROPA result.
- `Soot`: BIN properties, size distributions, averaged profiles.

---

## 5. Python layer

### 5.1 `PostProcessor`

```python
from pySMOKEPostProcessor import PostProcessor

pp = PostProcessor("kinetics", "Output")                           # both
pp = PostProcessor("kinetics")                                     # kinetics only
pp = PostProcessor(None, "Output", heterogeneous_phase="surface")  # profiles only

pp.updateOutput("Output-1300")   # other simulation, same mechanism: no kinetics reload
                                 # (an output must already be loaded)
```

| Attribute | Meaning |
|---|---|
| `db` | the C++ `PostProcessorCore` |
| `km` | gas kinetics reader |
| `kmhet` | phase-2 kinetics reader, or `None` |
| `heterogeneous_phase` | `None`, `"surface"`, `"liquid"`, `"solid"` |
| `isSurface` | true for surface kinetics only |
| `soot` | `Soot` widget (check `sootAvailable()`), set when kinetics and output are both given |

Every analysis method follows the same steps: create a new widget, configure it, run it, read
indices and coefficients, map indices to names with `km` or `kmhet`. A missing input raises a
readable error (`_require_kinetics`, `_require_output`).

Return types: ROPA and sensitivity give
`{"coefficients", "reaction_names", "reaction_indices"}`, which `plot_bars` accepts directly.
`FluxAnalysis` gives a `graphviz.Digraph`. `GetReactionRates` gives a numpy array
(reactions x points).

### 5.2 Reaction classes

The mechanism must contain a `<ReactionClasses>` block (main class and subclass per reaction). A
plain-text *class-groups file* says how subclasses roll up into groups (e.g.
`examples/data/Surface_Data/surf_rxn_class.txt`).

`assignclass(pp, groups_file)` labels every reaction. `FluxByClass` then merges duplicates (in
C++), groups by any combination of `classtype`, `speciestype`, `reactiontype`, `bimoltype`, and
filters. `FDI()` compares simulations through Flux Diagnostic Indices. `script_utils.py` wraps
these steps for several species; its functions accept an existing `pp`, and
**loops must pass it** rather than let each call rebuild one.

### 5.3 Species-set budgets (`species_budget.py`)

`SootFluxByClass` and `ROPAByClass` are the same computation. A set of species with weights `g_i`
(MW, carbon, volume, or 1 for moles) changes through reaction `r` by

```
d_r * q_r ,   d_r = sum_i nu_ir g_i
```

with `q_r` the net rate. So one rate matrix plus one weight vector per budget is enough. Compute
`nu = P - R` *before* multiplying by `g`: evaluating `P@g - R@g` loses digits when the two sides
nearly cancel, as in BIN growth.

---

## 6. Why the code was restructured

### 6.1 Before

The original backend was a flat folder built around `ProfilesDatabase`, for gas mechanisms only.
Python had its own parsers (`maps/KineticMap.py`, `OpenSMOKEppXMLFile.py`, `StoichiometricMap.py`).
Surface support was first added next to it as parallel classes (`ROPA_Surface`,
`Sensitivities_Surface`, `Sensitivities_Database_Surface`). This led to concrete problems:

- **The mechanism was parsed twice**, once in C++ and once in Python, with two sets of rules
  that could drift apart. The Python side had its own atomic-weight table and silently used 0 for
  unknown elements.
- **Everything was rebuilt all the time.** A `PostProcessor` always needed kinetics and output
  together, so changing simulation meant reloading the mechanism.
- **Hot loops were in Python.** Duplicate-reaction detection ran again on every call, including
  once per time step in the deposition plots.
- **Each new phase meant copying classes**, so fixes had to be repeated in each copy.
- **Reactions were understood by parsing their printed names**, which breaks with stoichiometric
  coefficients, several products or `(+M)`.
- **Inheritance bug.** The surface classes used `public virtual` inheritance with no diamond.
  Combined with pybind11, calling an inherited method from Python corrupted memory.

### 6.2 What changed and what it gives

**One source of truth.** All mechanism and output XML goes through the C++ readers, which use the
OpenSMOKE++ maps. Molecular weights, stoichiometry and rates are those of the solver by
construction, not a reimplementation.

**Efficiency.**

| Change | Effect (measured during development, indicative) |
|---|---|
| Kinetics and output loaded independently (`updateOutput`) | reaction-class FDI notebook: about 8-10 min to 2 min |
| One `pp` reused in time-step loops | deposition plots: memory no longer grows (it had passed 8 GB) |
| Merge groups computed once from the stoichiometry | the per-call cost depends only on the reactions returned |
| ROPA of a species class from one rate matrix | 43-species soot class, 139 points: 17 s to 0.4 s |
| Soot budgets as `q` x `d` instead of a dense matrix per budget | 35k reactions x 1068 points: 8.5 s to 1.6 s per run; the old storage took about 1.5 GB per run |
| `GetReactionRates` returns the Eigen matrix as a numpy array | no conversion to nested lists |
| Unused bindings removed | lighter build |

**Generality.** Gas, surface, liquid and solid share one core, one ROPA class and one sensitivity
class. The phase is a runtime value (`Phase2Kind`), and a mechanism has at most one phase 2, so a
single flag `heterogeneous_reactions` is unambiguous. Adding a phase means adding a reader and a
state-evaluation function, not another family of classes.

**Correctness.** With the duplicated code gone, problems could be fixed once for all phases:

- Window averages skipped the last interval and used a left-point rule. They now use the
  trapezoid rule over the whole window. **Global and region results therefore differ from versions
  before December 2026**, usually slightly for global and more for short or coarse regions.
- The virtual-inheritance crash is gone, because the parallel classes are gone.
- Duplicate reactions are identified by stoichiometry, not by name.
- Partially loaded or inconsistent inputs give an error instead of a segmentation fault.

**Maintainability.** Sources are grouped by feature, and each piece of logic exists once: window
driver, integration weights, reduction, class labels.

### 6.3 What deliberately stayed in Python

Grouping by class, thresholds, weighing and plotting. They are cheap once duplicates are merged,
and they change with every user question. Moving them to C++ would add rigidity for no gain.

---

## 7. Analyses: definitions and choices

### ROPA and reaction rates

- `local`: first output point with `x >= local_value`. `global`: average over the whole abscissa.
  `region`: average between two values. Averages are the trapezoidal integral divided by the
  window width; a region that collapses to one point is widened to one interval.
- Coefficients are absolute (kmol/m3/s, or kmol/m2/s for surface reactions). `mass_ropa=True`
  multiplies by MW (gas only).
- A full-length ROPA result can list a reaction twice, once in production and once in destruction
  (one of the two is 0). **Sum repeated indices; never build `dict(zip(indices, coefficients))`.**
- The 2D ROPA weighs points by cell volume and needs the `x-coord`, `z-coord` and `volume` columns.

### Sensitivity

- The normalized coefficient is `S = (dy/dA) A / N`, with `N = y(x)` (`local`) or `max|y|`
  (`max-value`). Orderings: `peak-values`, `area`, `absolute-area`.
- Gas mechanisms may have extra parameters after the reactions: the high-pressure `(inf)` ones of
  falloff and CABR reactions.
- The target of a liquid or solid analysis is `m_i/m0`, not a mole fraction.
- Surface targets also include site species, bulk species, `Gamma-<phase>` (site density) and
  `massGas`. The last has no profile in `Output.xml`, so it is normalized by its largest
  single-parameter value: rankings are exact, absolute values have no meaning.
- **Steady-state files**: some solvers (SurfacePSR, gas reactions) write one final sensitivity
  repeated a few times. It is recognized and treated as a single value at the last output point.
  Any other length mismatch raises, as it usually means a stale file.

### Sensitivity by reaction class

`SensitivityAnalysisByClass` answers "what if I scale a whole rate rule?". Member profiles are
**summed first and reduced afterwards**. Summing per-reaction peaks would be wrong, because peaks
occur at different points and opposite signs must cancel. The `(inf)` parameters are excluded.

An unlabelled reverse or duplicate joins its labelled partner; a reaction with its own label never
moves, because in surface mechanisms forward and reverse are often two different rate rules. This
differs from the ROPA merge rule below on purpose.

Liquid and solid kinetics have no class labels here: pass your own grouping with
`reaction_groups={reaction_index: label}`.

### Merging duplicates in class ROPA

`MergeDuplicates` sums all members of a group onto one representative. Classified reactions are
preferred over `UNSORTED` ones, then the largest coefficient in the current query, then the
smallest index. The representative can therefore change with the conditions; the sum does not.

### Species flux analysis

- Works at one point. `heterogeneous_reactions=True` considers **surface reactions only**, so a
  gas species only shows its exchange with the surface.
- `threshold=0`, the default, gives an empty graph because of how the OpenSMOKE++ loop works.
  Pass a small positive value.
- `net_flux=True` draws one arrow per pair with the difference of the two directions; percentages
  then refer to the node's net total. The default is the raw graph, which can show both arrows.

### Species classes

- `ElementalDistributionByClass`: with `normalize=True` columns sum to 1 over *all* species, and
  unclassified ones appear as `UNCLASSIFIED`. Otherwise the values are per unit mass of mixture
  (gas) or per m2 of surface (surface).
- `FluxAnalysisByClass` builds the full directed class-to-class matrix from every reaction, then
  prunes only the graph. Pruning at species level first would lose or double count fluxes. The
  returned matrix is always gross; its diagonal is zeroed by default for readability.
- `carbon_weighted=True` reproduces the OpenSMOKE++ weighting `n_i n_j |R| / N`. With lumped BINs
  this grows as the square of the carbon number, so soot-to-soot terms dominate. `False` splits
  each reaction's own rate, which keeps BINs comparable with gas species.
- For surfaces, gas and surface classes with the same name are one class. A phase with no
  classified species becomes `GAS` or `BULK`.

### ROPA by class

`ROPAByClass` works on a mass basis by default: lumped BIN reactions conserve mass, not moles, so
a coalescence would appear as net consumption in moles.

### Soot

- BIN properties come from `<SootProperties>`, written when the mechanism is compiled with
  `@SootProperties`. Soot starts at section 5 by default; lower BINs are treated as heavy PAHs.
- `getFvProfileByClass` splits the volume fraction by species class. If the classes cover all soot
  BINs, they sum to `getFvSootProfile`.
- `SootFluxByClass` identifies reactions by sorted reactants *and* products. Using reactants only
  would merge different channels. Its default classes match recent CRECK soot mechanisms; older
  ones need their own dictionary.

---

## 8. Output.xml layouts

| Phase | Species blocks | Notes |
|---|---|---|
| Gas | `<mass-fractions>` | T, P, MW columns located through `<t-p-mw>` |
| Surface | `<gas-mass-fractions>`, `<surface-moles-fractions>`, `<bulk-masses>` | no `<t-p-mw>`: columns located by name |
| Liquid | `<mass-fractions>` + trailing `<mass>` | gas columns of the fractions are 0; `<mass>` is kg per species |
| Solid | `<mass>` only | columns are already `m_i/m0`, not fractions |

- `additional[0]` is the independent variable, used by every local value and region bound.
- **Surface**: it is always the time, also when the reactor writes a coordinate
  (`getCoordinateProfile()`). Bulk masses are per unit area (kg/m2). There is one
  `Surface-<phase>` site density column per site phase, in the order of the thermodynamics map.
  Only the current surface format (OpenSMOKEpp v0.25) is supported.
- Surface species are numbered gas, site, bulk. Liquid and solid ones are numbered gas, condensed.
- The `<points>` value of the sensitivity files is not reliable for all solvers, so the length of
  `Output.xml` is the reference.

---

## 9. Conventions

**Code style**

- C++: **no ternary operator**, write `if`/`else`. Python conditional expressions are fine.
- C++: format what you touch with `clang-format` (`.clang-format`, 90 columns).
- Python: `black` and `mypy` are available but not enforced.
- No multiprocessing in the package.
- Prefer the smallest change that solves the problem: a function in an existing file over a new
  class or file.

**Indices**

- Reaction and species indices exchanged with Python are **0-based**.
- `R<n>` in reaction names is OpenSMOKE++'s **1-based** number: `R42` is index 41.
- `OpenSMOKEVectorDouble` is 1-based in C++, hence the `[k + 1]` in the code.
- If two reactions have the same printed name, a lookup by name returns the first. Use indices
  when it matters.

**OpenSMOKE++ details**

- `GiveMeReactionRates(double*)` of the liquid and solid maps does not copy the values. Use the
  `const vector&` overload.
- The OpenSMOKE++ maps are held by raw pointers and never freed. Reuse a `PostProcessor`; do not
  build one per iteration.

---

## 10. Known limitations and open points

**In this repository**

- No automated numerical tests.
- `reactionrategroups` goes back from reaction names to indices, so among reactions with identical
  names only the first is counted.
- The surface element distribution was checked on synthetic data, not on a full real case.
- Version numbers are not aligned: `pyproject.toml` 0.3.0, `CMakeLists.txt` 1.0.0,
  `conda.recipe/meta.yaml` 0.2.0. `doc/RELEASE.md` asks for them to match.

**Missing in OpenSMOKE++**

- Solid ROPA: the solid kinetics map has no such function. It could be built from the
  stoichiometric map and the reaction rates.

**Depending on the solvers**

- *Bulk sensitivities.* The surface solvers write `d(m_bulk)/dk` for the total mass (kg), while
  `Output.xml` has mass per unit area. Values are too large by a factor `A(t)`. Rankings are exact
  with `max-value` normalization, but distorted with `local` if the area grows.
- *SurfacePSR steady state.* The final state is only appended to `Output.out`, so the last
  `Output.xml` point used for normalization can be earlier than the end of the run.
- *Sign of surface sensitivities.* When a lot of gas is consumed, a reaction that does not produce
  a species can have a positive coefficient on its *fraction*, because the total shrinks faster.
  This is correct, not a bug. Separating the direct and dilution parts needs the sensitivity of
  the total gas amount, which the solvers do not provide in general.

---

## 11. How to extend the library

**A new analysis on existing data**

1. If it only regroups rates or ROPA results, write it in Python on top of `GetReactionRates` and
   `species_budget.py`.
2. If it needs a new loop over points and reactions, add a method to the right widget, or a new
   header pair in the matching `source/` folder, and bind it in `PostProcessorWrapper_py.cpp`. No
   CMake change is needed.
3. Add the facade method in `postprocessor.py`, with units and index conventions in the docstring.
4. Add an example script on a fixture and update this file.

**A new phase**

1. Add the value to `Phase2Kind` and to the name conversions in `OutputReader.h`.
2. Write `KineticMapReader_<Phase>` (derive from `KineticMapReaderCondensed` if species are gas +
   condensed) and load it in `PostProcessorCore::LoadPhase2`.
3. Describe the layout in `OutputReader` (`RequireTags`, reading) and `ValidateConsistency`.
4. Provide the state evaluation at a point and dispatch to it in `ROPA`.
5. Check the formation rates against finite differences of the profiles.

**Reusing what exists**

- Window averages: `TrapezoidWeight` in C++, `ropa_window` and `ropa_average_weights` in Python.
- Numeric XML blocks: `ReadDouble`.
- Class labels: `subclass_to_class`.
- Stoichiometry: the matrices of the readers, never the reaction names.
