# 1D blast furnace model (after Muchi, 1967)

A steady-state, one-dimensional model of the blast furnace from the stock line to the
tuyere level, built from I. Muchi, *Mathematical Model of Blast Furnace*,
Trans. ISIJ 7 (1967) 223-237. All operating data and parameters live in editable
YAML files, and a local Streamlit app shows the height profiles with sliders.

## Quick start (VS Code)

```bash
python -m venv .venv
# Windows: .venv\Scripts\activate     macOS/Linux: source .venv/bin/activate
pip install -r requirements.txt

streamlit run app/streamlit_app.py      # interactive app in the browser
python scripts/run_case.py A            # CSV + PNG in results/, prints validation
python -m pytest -q tests               # checks
```

The first tab, **Figure 6 view** (Figure 7 for furnace D), shows all profiles in one plot laid out
like the paper's figure, with the paper's points as open circles.

In VS Code you can also use **Run and Debug** and pick *Streamlit app*,
*Run case A* or *Run case D* (`.vscode/launch.json`).

## What is modelled

Nine ODEs along depth z (Eqs. 66-74) for gas temperature T, solid temperature t,
fractional reduction f_s, limestone decomposition f_l, CO x, CO2 y, H2 w, bulk density
rho_b and pressure p, plus two algebraic equations for gas density and gas flow
(Eqs. 75-76). They are integrated downward from the top of the bed with the
Runge-Kutta-Gill method, as in the paper.

| # | Reaction | Paper equations | Where in code |
|---|----------|-----------------|---------------|
| R1 | (1/3)Fe2O3 + CO = (2/3)Fe + CO2 | 1-18 | `kinetics.rate_R1` |
| R2 | C + CO2 = 2CO (solution loss) | 19-28 | `kinetics.rate_R2` |
| R3 | FeO(l) + C = Fe(l) + CO (direct reduction, molten) | 29-35 | `kinetics.rate_R3` |
| R4 | CaCO3 = CaO + CO2 | 36-46 | `kinetics.rate_R4` |
| R5 | (1/3)Fe2O3 + H2 = (2/3)Fe + H2O | 47-54 | `kinetics.rate_R5` |
| R6 | C + H2O = CO + H2 | 55-61 | `kinetics.rate_R6` |
| R7 | CO + H2O = CO2 + H2 (held at equilibrium) | 62-65, 77 | `kinetics.shift_equilibrium` |

Above the ore melting point (1673 K) R1 is replaced by R3, as in the paper.

## Files

```
data/kinetics.yaml       rate constants, equilibria, diffusivities, heats of reaction
data/furnace_A.yaml      B.F.(A): geometry (Fig. 5), Tables 1-6, assumed values
data/furnace_D.yaml      B.F.(D)
bfmodel/kinetics.py      local rates R1..R7 (cell-local, reusable in 2D/3D)
bfmodel/properties.py    gas/solid properties (Eqs. 7, 74-81)
bfmodel/geometry.py      furnace profile; has radius(z) and mesh_rz() for 2D
bfmodel/model1d.py       1D balances, Runge-Kutta-Gill integrator, top-boundary closure
bfmodel/validation.py    comparison with points read from Figs. 6 and 7
validation/*.csv         those points, and the paper's Table 4/6 values
app/streamlit_app.py     interactive display
scripts/run_case.py      command-line run, CSV + PNG
tests/test_model.py      geometry, N2/H/C balances, shift equilibrium, paper agreement
```

To add a furnace, copy `data/furnace_A.yaml` to `data/furnace_<name>.yaml` and edit it;
it appears in the app automatically.

## Top boundary closure

The paper integrates from the top using top-gas values from an overall heat and material
balance, then adjusts conditions until the tuyere-level temperatures agree (Sec. III-1,
steps 1-3). Integrating a counter-current bed from one end is extremely sensitive to the
top gas temperature: a fraction of a kelvin decides whether the profile stalls in the
thermal reserve zone or runs away. So the default closure (`options.closure: shoot_T0`)
adjusts T0 by bisection until the gas reaches `operation.T_tuyere_gas` at tuyere level.
`fixed_T0` integrates with T0 exactly as given, which shows that sensitivity.

## Agreement with the paper (default data, dz = 0.02 m)

| | B.F.(A) | B.F.(D) |
|---|---|---|
| Top gas T0 found by shooting (paper Table 6) | 600 K (572 K) | 578 K (575 K) |
| CO2 y, mean abs. error vs. figure | 0.011 | 0.005 |
| CO x, mean abs. error | 0.021 | 0.014 |
| f_s, mean abs. error | (not read) | 0.05 |
| Gas T, mean abs. error | 27 K | 14 K |
| Pressure at tuyeres, kg/cm2 abs (paper) | 2.96 (2.96) | 2.76 (2.83) |
| Depth where CO2 reaches 0 (paper) | ~21 m (~22 m) | ~22 m (~22 m) |

These use the default D_CO exponent 1.78 above 848 K (see the investigation section below; with
the printed T^2 the gas T errors are 146 K and 201 K). Gas composition and the reduction degree
follow the paper closely, and both temperature profiles follow Figs. 6-7. Limestone decomposes at
about 19 m (A) and 17.7 m (D), as in the paper. The pressure follows the paper (A: mean error 0.03 kg/cm2
over the traced Fig. 6 curve) with the calibrated void fraction 0.30. The figure points were read by eye and are approximate.

## Assumptions, calibrated values and departures from the paper

This is the one list to keep up to date. Values are in `data/*.yaml` (marked `# ASSUMED`).

**1. Departures from the printed paper**

| Item | Paper | Model | Why |
|---|---|---|---|
| D_CO above 848 K (Eq. 12) | 2.592e-6 T^2 | 2.592e-6 T^1.78 | Likely misprint: T^2 jumps 4x at 848 K and leaves the shaft 100-300 K too cold. `n_high: 2.0` restores the printed value. |

**2. Values calibrated to Figs. 6-7 (not given in the paper)**

| Item | Value | How chosen |
|---|---|---|
| Bed void fraction e (A and D) | 0.30 | Tuyere pressure: A 2.96 (paper 2.96), D 2.76 (2.83) kg/cm2. With 0.40 the drop was ~2.3x too small. |
| Ore particles per m3 bed, B.F. D | 6.0e4 | Gas temperature of Fig. 7 (error 15 K; T0 580 vs 575 K). Scaling A by ore volume and size gives 6.6e4. |
| Fig. 2 test gas, refs. 23-24 (validation only) | 35% CO / 65% N2 | Not stated; pure CO is 2-3x too fast. Usual 900 C test gas is 30-40% CO. |

**3. Values assumed (not given in the paper, not fitted)**

| Item | Value | Reason |
|---|---|---|
| Tuyere-level gas temperature T_m | 2200 K | Read from Figs. 6-7; shooting target and Eq. 83 |
| Ore porosity e_p | 0.30 | Within the range of Eqs. 10-11 |
| Shape factors (ore, coke, limestone) | 1.0 | Spheres |
| Coke apparent density | 1000 kg/m3 | Typical coke |
| Slag / molten FeO density | 2600 / 4700 kg/m3 | Typical values |
| Gas Prandtl number | 0.72 | For gas conductivity in Eq. 81 |
| Coke and limestone particle numbers | from Table 1 volumes | N = 6(1-e)·vol. fraction/(pi d^3) |
| Top H2O fraction v0 | shift equilibrium at T0 | Not in Table 4 |
| Fig. 3 test gas; mineral densities (validation only) | no CO2; hematite 5240, calcite 2710 kg/m3 | Not stated |

**4. Additions and interpretations of the paper's equations**

| Item | What the model does | Why |
|---|---|---|
| CO2 closure | R2 >= R1 + R4 where CO2 is used up | Printed k2 (Eq. 25, kept) is too slow at shaft temperatures; keeps CO2 >= 0 and C/O balances closed |
| H2O closure | R6 >= R5 where H2O is used up; w <= psi/F | Same for hydrogen |
| No re-oxidation | R1, R5, R4 >= 0 | Negative rates are not physical here |
| Water-gas shift R7 | applied to CO, CO2, H2, H2O (`shift_mode: consistent`) | Keeps balances closed; `paper` mode uses Eq. 77 (H2 only) |
| Top boundary | T0 adjusted so gas reaches T_m at the tuyeres | Top-down integration is knife-edge sensitive to T0 |
| Equilibrium fractions | x_e = (x+y)/(1+K1), w_e = (w+v)/(1+K5) | Not written out in the paper |
| Heat of R1/R5 | chosen by f_s stage (0.111, 0.333) | As in the paper |
| Melting | R1 -> R3 at t = 1673 K; R5 off in the melt | As in the paper |
| Concentrations | 273/(22.4 t), 1 atm | As printed (`pressure_in_concentration` option) |

**5. Data read from the paper's figures**

Points in `validation/*.csv` were read by eye (about +/-0.5 m and +/-3% of axis span). CO below
16 m and the Fig. 6 pressure curve were traced from the curve pixels. An earlier hand reading of
CO = 0.34 at 22 m in Fig. 7 came from a neighbouring curve (traced value 0.41).

## Extending to 2D / 3D

The physics is split from the transport: `kinetics.py` and `Furnace1D.sources()` give
local rates and heat/mass sources for one state; `model1d.py` only does the 1D plug-flow
integration. A 2D axisymmetric model can reuse the rates per cell and the geometry's
`radius(z)` / `mesh_rz()`, adding radial gas distribution (e.g. Ergun vector form) and
solid descent profiles.

## Checking R1 (indirect reduction by CO) on its own

`python scripts/validate_R1.py` checks the rate constant k1 against Fig. 1, then integrates
single hematite particles in CO with the same `rate_R1` the furnace uses and compares them
with the measured points of Fig. 2 (`validation/paper_fig2_R1.csv`). The paper does not give the
test gas. Refs. 21-22 are taken as pure CO; refs. 23-24 (1173 K = 900 C, 2 cm particles) as
35% CO / 65% N2 (assumed: the usual reducibility-test gas at 900 C, column `x_CO`). With pure
CO those two come out 2-3 times too fast. None of the paper's constants are changed for this.

## Validation of each reaction (R1-R7)

`python scripts/validate_reactions.py` (and the **Reaction validation (R1-R7)** tab of the app)
checks every reaction against what the paper offers:

| Reaction | Lab data in the paper | What is checked | Result |
|---|---|---|---|
| R1 CO reduction | Figs. 1, 2 | k1 line, single particles, f_s/CO/CO2 profiles | k1 exact; Fig. 2 matches at all four conditions (error 0.01-0.07), with 35% CO assumed for the 1173 K tests |
| R2 solution loss | none | k2(T), rate vs closure, CO/CO2 profiles | printed k2 is tiny; CO2 profile still matches via the closure |
| R3 direct reduction | none | k3(T), f_s below melting | not testable against lab data |
| R4 limestone | Fig. 3 | single particles, K4, f_l profiles | Fig. 3 reproduced (error 0.03-0.04); in-furnace f_l too low because the shaft is too cool |
| R5 H2 reduction | none | K5, k5, H2 profile (D) | H2 within ~0.001 of Fig. 7 |
| R6 coke + steam | none | k6 vs k2, H2O profile (D) | H2O ~0.0014 below the curve read from Fig. 7 |
| R7 shift | (equilibrium) | model holds K7 at every height | exact |

## Documentation

`docs/BF_model_reactions_and_assumptions.docx` explains every reaction (paper equations, code,
assumptions, validation with plots). Figures are in `docs/figures/`; to rebuild the document
after changes: `python scripts/validate_reactions.py --out docs/figures --cols 2`, then
`node docs/build_doc.js docs/figures docs/BF_model_reactions_and_assumptions.docx` (needs `npm install docx`).

## Why the shaft temperature runs low (investigation, Dec 2026)

The heat-balance equations (Eqs. 66-67, q1-q5, heats of reaction, wall loss Eqs. 83/106) match the
paper. With the paper's own top-gas temperature (Table 6, fixed T0) the upper shaft matches Figs. 6-7
within about 40 K. The gap comes from R1 being too fast above 848 K:

1. Above 848 K Eq. 12 uses D_CO = 2.592e-6 T^2, while Eq. 8 below 848 K uses T^1.78. At 848 K this
   is a jump of about 4x in diffusivity, so indirect reduction speeds up sharply.
2. Reduction finishes early (furnace D: fs = 0.61 at 16 m vs 0.36 in the paper), so little FeO is left
   for direct reduction / solution loss, which is the main heat sink in the lower shaft.
3. The shooting closure (gas must reach 2200 K at the tuyere) then lowers T0 to balance the heat,
   which shifts the whole profile 100-300 K down.

Sensitivity (shooting closure, mean absolute T error vs. paper points, A | D):

| Change | T0 A / D [K] | T error A / D [K] |
|---|---|---|
| base (as printed) | 567 / 531 | 146 / 201 |
| **D_CO exponent 1.78 above 848 K** | 603 / 556 | **24 / 110** |
| ore porosity 0.15 | | 111 / 175 |
| Pr = 1.0 | | 133 / 195 |
| void 0.33 | | 152 / 205 |
| T_tuyere 2000 K | | 181 / 223 |
| k2 x 1e8 | | 146 / 201 |
| wall U x 3 | | 179 / 272 |

**Decision (Dec 13 2026): the default is now T^1.78 above 848 K.** The PDF prints T^2 in Eq. 12
(checked by yann), but T^1.78 is consistent with Eq. 8 and with the paper's own furnace profiles, so
we treat T^2 as a likely misprint. This is a departure from the printed paper. To use the printed
value, pick 2.0 in the sidebar ("CO diffusivity exponent above 848 K") or pass
`kinetics_overrides={"R1": {"D_CO": {"n_high": 2.0}}}`. Fig. 2 at 1173 K cannot decide between the two,
because the gas composition of refs 23-24 is not given.

## The "CO overshoot" in furnace D (Dec 2026)

The earlier gap (model CO 0.42 vs. paper 0.34 at 22 m in B.F. D) was a reading error: the point had
been read from a neighbouring curve. Tracing the curve pixels in Fig. 7 gives CO = 0.41 at 22 m,
peaking where CO2 disappears, which the model reproduces (same shape in Fig. 6). The x points below
16 m in `validation/paper_fig*_*.csv` were re-read this way.

Checks made before finding that:
* Raising k2 (Eq. 25) by up to 1e15 lowers CO in the shaft but cools the furnace by 50-150 K and
  leaves CO2 and unreduced FeO at the tuyeres. With k2 as printed, the gas at the tuyeres is
  CO 0.35 / H2 0.03 for B.F. D, which matches what the blast gives (2962 Nm3/min with 35.5 g/Nm3
  humidity gives about CO 0.36, H2 0.034). So k2 stays as printed.
* The temperature gap of B.F. D came from the assumed ore particle number (see above).

## Pressure drop (Dec 2026)

Eq. (74) (modified Ergun, f_k = 1.75 + 150(1-e)/Re, mu = 4.960e-3 T^1.5/(T+103)) and its units
match the paper. The paper says the void fraction is constant but gives no value. With e = 0.40
the pressure at the tuyeres was 2.1 kg/cm2 (paper 2.8-3.0); the shape of the curve was already
right, only its size was off. Pressure drop scales with (1-e)/e^3, so e is calibrated: one value
e = 0.30 for both furnaces gives 2.96 (A, paper 2.96) and 2.76 (D, paper 2.83) kg/cm2, and the
traced Fig. 6 curve within 0.03 kg/cm2. Temperatures and gas composition barely change. 0.30 is
within the usual range for a blast furnace burden (about 0.3-0.45).
