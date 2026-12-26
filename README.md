# 1D and 2D blast furnace model (after Muchi, 1967)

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
python scripts/run_case_2d.py A         # 2D model: CSV per cell + maps in results/
python scripts/run_combined.py            # combined panels for A and D (temperature, m, gas, iron phases) in results/
python scripts/run_mass_balance.py A     # mass balance: tables (CSV) + Sankey/pies (HTML) in results/
python scripts/validate_yagi1970.py      # stage-by-stage check against Yagi & Muchi (1970)
python scripts/validate_yagi1982.py      # 2D gas flow and heat transfer against Yagi et al. (1982)
python scripts/validate_shen2015.py      # 2D model against the maps of Shen et al. (2015)
python scripts/validate_heat.py          # corrected heat data against those of Muchi (1967) and measured values
python -m pytest -q tests               # checks
```

**The app has four pages.** *Model* is one screen in three parts: left the inputs (t/h of sinter, lump ore,
pellet, coke and limestone, blast with its temperature, added oxygen, PCI and oil, furnace size, radial burden), middle the 2D furnace in the layout of Shen et al. (2015) (solid and
gas temperature, CO, gas utilisation, reduction; also layers and zones), right the results (key figures, height profiles, mass and heat
balance). It starts from the *Base case*, with less ore in the centre after Shen et al. (2015) (list 3e), which you change freely. *Ores: Separate ores* gives sinter, lump ore and pellet their own analysis and reduction (list 3i). *Moisture of the charge: Wet* adds free water (list 3j). *Heat data* starts with *Corrected*: corrected heat contents and a heat balance of the whole furnace (list 3l). *Coke and blast: Calculated* lets the 2D model find the coke rate (list 3n). *Validation* compares the model with Muchi (1967), Yagi & Muchi (1970), Yagi et al. (1982) and Shen et al. (2015),
variable by variable, with the error (see below). *Design* calculates burden, blast, gas, slag and coke rate for a hot metal
you ask for (list 3r). *Details* has every slider and model option and the
reaction checks; it has its own inputs.

Names: the simulator shows `display_name` from the furnace file (*Base case* = `furnace_A.yaml`). The names Furnace A and
Furnace D (Muchi 1967) appear only on the page Validation. `simulator: false` in a furnace file keeps it off the page Model.

In VS Code you can also use **Run and Debug** and pick *Streamlit app*,
*Run case A* or *Run case D* (`.vscode/launch.json`).

![Page Model](docs/figures/app_model_page.png)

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
bfmodel/model2d.py       2D axisymmetric (r, z) model: Ergun gas flow, species march, coupled energy
bfmodel/plot2d.py        maps and profiles of a 2D result (matplotlib)
bfmodel/validation.py    comparison with points read from Figs. 6 and 7
validation/*.csv         those points, and the paper's Table 4/6 values
app/streamlit_app.py     interactive app: menu with the four pages
app/simple.py            page Model: inputs, 2D furnace and results on one screen; app/furnacefig.py its figures
app/validation.py        page Validation: model against the journals, error per variable (data/validation.yaml, data/yagi1970.yaml, data/yagi1970b.yaml, data/yagi1982.yaml)
app/details.py           page Details: all sliders and options (app/tab2d.py: the 2D tab)
bfmodel/operating.py     plant inputs (t/h, blast) -> model parameters
data/moisture.yaml       typical free water of each charge material
bfmodel/moisture.py      free water of the charge: amount, heat of drying, steam
scripts/compare_moisture.py  effect of the moisture of the charge, CSV
data/ores.yaml           sinter, lump ore and pellet: analysis, reducibility, porosity, size
bfmodel/ores.py          separate ores: rate factor from the reducibility test, one reduction degree per ore
scripts/check_ores_literature.py  separate ores against Deng et al. (2021) and Heikkila et al. (2020)
scripts/compare_ores.py  one ore against separate ores, 0 to 60 % pellet, CSV + PNG
bfmodel/heatbalance.py   heat balance of a 2D result, and of the whole furnace with the corrected heat data
bfmodel/energy.py        energy use and CO2 of the furnace per t hot metal
scripts/validate_co2.py  CO2 against Muchi (1967), Table 4, and the effect of the inputs
bfmodel/cokerate.py      coke and blast the ore needs, from carbon and heat balance of the 2D model
bfmodel/directreduction.py  iron reduced directly by carbon or indirectly by gas: share, heat, carbon
bfmodel/production.py    elements, blast that really enters, use of heat and carbon from the measured top gas
scripts/validate_production.py  the same for the furnaces of Muchi (1967), effect of measurement errors
bfmodel/cokefactors.py   effect of one factor at a time on the calculated coke rate; data/coke_factors.yaml rules of thumb
scripts/compare_coke_factors.py  the same for furnaces A and D, CSV
bfmodel/design.py        burden, flux, blast, gas, slag and coke rate for a given hot metal; data/design.yaml start values
app/design.py            page Design
bfmodel/flows.py         material balance table and the way of each raw material into the products, page Design
scripts/validate_design.py  design against the measured furnaces A and D, CSV
scripts/validate_coke_rate.py  calculated against measured coke rate, effect of the inputs
bfmodel/enthalpy.py      corrected heat contents of gas, burden, metal and slag
bfmodel/raceway.py       tuyere zone: hot blast, oxygen, coal -> flame temperature and gas
scripts/run_case_2d.py   2D run from the command line, CSV + PNG
scripts/run_mass_balance.py  overall mass balance (Tables 1, 3, 4, 5), CSV + HTML
bfmodel/composition.py   hot metal (C, Si, Mn, P, S) and slag composition, temperature, basicity
bfmodel/compounds.py     balance of Fe2O3, Fe3O4, FeO, Fe, SiO2, Al2O3, CaO, MgO, MnO, in and out
bfmodel/massbalance.py   mass and element balance; bfmodel/plotmass.py Sankey + pies
app/tabmass.py           app tab Mass balance
bfmodel/layers.py        layer view of ore and coke (display only); page template in bfmodel/assets/
app/tablayers.py         app tab Ore and coke layers
scripts/run_layers.py    the same view as an HTML page
bfmodel/combined.py      combined panels in the layout of Spirin et al. (2016), Fig. 5: derived quantities + figure
app/tabcombined.py       the same in the app (first tab, Layout); scripts/run_combined.py from the command line
scripts/run_case.py      command-line run, CSV + PNG
tests/test_model.py      geometry, N2/H/C balances, shift equilibrium, paper agreement
tests/test_model2d.py    2D: one column = 1D, conservation, paper agreement, radial effects
```

## Furnace geometry

The inner profile is built from sections, from the stock line down: **throat** (`D0`, height `Lt`
below the stock line), **shaft** (`Ls`, cone from `D0` to `Db`), **belly** (`Db`, `Lb`), **bosh**
(`Lbosh`, cone from `Db` to `D1`) down to the tuyere level, and the **hearth** (`D1`, `Lh`) below.
The models cover stock line to tuyere level; the hearth and the throat above the stock line
(`Lt_above`) only count in the inner volume. Any other shape can be given point by point:
`profile: {z: [...], D: [...]}` (depth below stock line, diameter; straight lines in between).
Both the 1D and the 2D model take every shape. Change it in the app (sidebar *Furnace geometry*,
drawing in the tab **Geometry**), in the YAML file, or on the command line:

```bash
python scripts/run_case.py A --geo Lt=1.5 Ls=20 Db=10.5
python scripts/run_case_2d.py A --geo profile=0:6.7,1.5:6.7,20:10.6,22.5:10.6,26:9.2
```

**Shaft and bosh angles.** The shaft angle omega1 (tan omega1 = Ls / ((Db - D0)/2)) and the bosh angle
omega2 (tan omega2 = Lbosh / ((Db - D1)/2)), both from the horizontal as in the paper, can be set
directly in the sidebar ("Shaft set by" / "Bosh set by"). With an angle, either the height or the
diameter is computed (the app shows which value was computed); `bfmodel.geometry.apply_angles` does
the same in code.

The default way to vary the shaft angle follows **Yu, Li, Xu, Shen, "Effects of shaft angle on the
performance of an ironmaking blast furnace: A CFD study", Powder Technology 407 (2022) 117646**:
the angle is varied (they study 77-83 deg) while belly, bosh, hearth and shaft height stay fixed, so
the shaft wall pivots about the belly and the **throat diameter follows** (their Fig. 1; inner volume
4307 m3 at 77 deg to 5046 m3 at 83 deg, Table 2). The Geometry tab shows the same 77-83 deg sweep for
the selected furnace. Their furnace is a 4300-5000 m3 commercial BF; Muchi's furnaces are much
smaller, so at 77 deg furnace A would get a throat of only 1.4 m (6.7 m at its own 85.0 deg): use the
journal range with a geometry of that size. Yu et al. keep the productivity (t/m3/d) fixed, so the
production rises with the volume; here the operating data are not scaled (list 6, item 3). The paper's furnaces: A 85.0 / 81.9 deg, D 84.6 / 81.5 deg.

The operating data (blast, solids flow, burden) are not scaled with the geometry: for another furnace,
change them as well or make a new data file.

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

## Validation against the journal (page Validation, 1D model, dz = 0.02 m)

`data/validation.yaml` holds the cases and the tolerance, `bfmodel/validation.py` the calculation (`assess`).
Error % = RMSE / mean of the journal's values; % of range = RMSE / span of the journal's curve.

| Variable | Furnace A: error % | Grade | Furnace D: error % | Grade |
|---|---|---|---|---|
| Gas / solid temperature | 2.8 / 2.6 (mean abs. error 20 K) | excellent | 5.1 / 5.2 (34 K) | excellent |
| CO | 2.8 | excellent | 1.5 | excellent |
| CO2 | 6.9 | excellent | 4.1 | excellent |
| H2 | 3.3 | excellent | 12.9 | good |
| H2O | not drawn | | 18.8 | good |
| Ore reduced f_s | 5.3 | excellent | **23.7** | fair, outside |
| Limestone f_l | 12.0 | good | **20.2** | fair, outside |
| Pressure p | 1.2 | excellent | 2.6 | excellent |
| Bulk density / gas density / gas flow | 0.4 / 0.3 / 0.7 | excellent | 1.0 / 0.3 / 0.6 | excellent |

Within the tolerance: furnace A 11 of 11 (2D 8 of 9), furnace D 10 of 12 (2D 8 of 10).

### Ore size and CO diffusivity in R1 (changed Dec 22, 2026, chosen by yann)

Until Dec 22 the model reduced the ore too early (furnace A: f_s error 25 %, CO2 19 %, limestone 20 %; 9 of 11). Single changes of k1 (x0.5 to x2),
k2 (up to x1e4), k4, ore porosity, shape factor, particle number, wall loss, tuyere temperature and pressure in the concentrations did not
bring reduction and temperature in line together. Two inputs of R1 did:

1. **Ore size.** R1 and R5 used the mean diameter of the whole burden including coke, 2.97 cm (Table 2, Eq. 82). In Eq. 6 it belongs to the ore
   particle. Table 1 gives 1.85 cm (sinter) and 2.18 cm (lump ore), 1.94 cm together. With 2.97 cm and the paper's N = 4.49e4 per m3 the
   particles would weigh about 1380 kg/m3, impossible for ore; 1.94 cm gives about 5000. Now `burden.d_ore`: A 2.1 cm (fitted to Fig. 6), D 1.77 cm
   (Table 1) with N scaled from A (6.62e4) instead of fitted (6.0e4). Heat transfer and pressure drop keep the mean diameter.
2. **CO diffusivity above 848 K.** T^2 as printed in Eq. 12 had been replaced by T^1.78 on Dec 13 as a likely misprint. With the right ore size the
   printed T^2 fits better: T^1.78 had compensated for the too large ore.

| Error % | T | CO | CO2 | f_s | f_l | within |
|---|---|---|---|---|---|---|
| A 1D, before | 5.0 | 7.5 | 18.9 | 25.4 | 20.1 | 9 of 11 |
| A 1D, T^2 and 1.94 cm (Table 1, not fitted) | 7.6 | 3.5 | 9.3 | 8.3 | 50.1 | 10 of 11 |
| **A 1D, T^2 and 2.1 cm (now)** | 2.8 | 2.8 | 6.9 | 5.3 | 12.0 | 11 of 11 |
| A 2D, before / now | 4.0 / 3.7 | 12.2 / 9.7 | 27.1 / 17.6 | 40.3 / 13.5 | 50.1 / 25.4 | 6 / 8 of 9 |
| D 1D, before / now | 2.9 / 5.1 | 5.8 / 1.5 | 12.6 / 4.1 | 17.3 / 23.7 | 18.8 / 20.2 | 11 / 10 of 12 |
| D 2D, before / now | 6.6 / 3.1 | 14.2 / 10.5 | 25.0 / 13.1 | 25.5 / 10.4 | 41.8 / 24.2 | 6 / 8 of 10 |

- **No independent decision from the 1970 paper.** R1 calculated on the profiles of Yagi & Muchi (Figs. 4-5, at actual pressure) has a mean
  error of 0.39 kgmol/m3 hr with T^2 and 2.1 cm and 0.38 with the previous settings (T^1.78, mean size); T^2 with the mean size gives 1.83. On Dec 22 this was
  reported as support (0.29 against 0.44); that came from points read by eye and is withdrawn after tracing the curves (Dec 23, 2026).
- Open: in furnace D (1D) f_s lags in the lower part (0.69 instead of 0.84 at 24 m).
- Limestone reacts strongly to 20-40 K of shaft temperature, so its error swings with any change.
- Fig. 2 (single particles, 1173 K) fits as well with T^2, with a test gas of 26 % CO instead of 35 % (`x_CO`). The paper does not state the gas.
- Reading check: the oxygen balance of the journal's own CO2 and gas flow curves gives its f_s curve within 0.02 (A, down to 15 m).
- The 1970 validation keeps the earlier R1 settings (`reduction_settings` in `data/yagi1970.yaml`): the whole-furnace runs fit that paper better
  with them (A, utilisation 0.30: f_s 18 % off instead of 34 %).
- The earlier settings can be compared on the page Validation, *Settings*.

### Notes on the comparison

- **H2 at the top (furnace A).** The journal's figure starts at w = 0.044, the *observed* value of Table 4, not the calculated 0.056. Its
  gas density at the top (1.333 kg/Nm3) and gas flow (2.60e5 Nm3/h) also fit 0.044, by the N2 balance. The validation run therefore uses
  0.044. The base case keeps 0.056; with that value 9 of 11 are within the tolerance (H2 31 % and limestone 20.0 % fall outside).
- **New reading (Dec 22, 2026).** All 11 curves of furnace A and 12 of furnace D were traced from the 300 dpi scan, one point per metre. For A the earlier
  reading by eye had 41 points and was wrong in places (CO2 at 12 m 0.115, traced 0.135; gas 2200 K placed at 24.7 m). The errors
  published here before (T 27 K, CO2 0.011) were too favourable: with the same model and inputs the mean absolute errors are 39 K and 0.024.
- **Tuyere level.** Fig. 5 puts the tuyeres at 25.25 m (A) and 26.05 m (D) below the stock line; the model ends at the bottom of the bosh,
  24.7 and 25.19 m. Points below that are not compared. Extending furnace A to 25.25 m improves the gas and limestone curves but makes the
  temperatures worse (gas RMSE 54 K instead of 29 K; still 11 of 11 within the tolerance), so the geometry was left as it is (future work 16).
- The journal's figure is Muchi's own calculation, not a measurement. The void fraction (A, D) and the ore size (A) were calibrated to
  these figures, so furnace A is not a fully independent check; furnace D is, except for the pressure.
- The page can also compare the 2D model of the simulator (mean over the radius, same top gas H2). For furnace A 8 of 9 are within the
  tolerance; outside is limestone (25 %), which starts to decompose higher up than in the journal.

![Page Validation](docs/figures/app_validation_page.png)

## Assumptions, calibrated values and departures from the paper

This is the one list to keep up to date. Values are in `data/*.yaml` (marked `# ASSUMED`).

**1. Departures from the printed paper**

| Item | Paper | Model | Why |
|---|---|---|---|
| none for R1 since Dec 22, 2026 | | | D_CO above 848 K is T^2 as printed (Eq. 12); T^1.78 was used from Dec 13 to 22. |

**2. Values calibrated to Figs. 6-7 (not given in the paper)**

| Item | Value | How chosen |
|---|---|---|
| Bed void fraction e (A and D) | 0.30 | Tuyere pressure: A 2.96 (paper 2.96), D 2.76 (2.83) kg/cm2. With 0.40 the drop was ~2.3x too small. |
| Ore size for R1 and R5, B.F. A | 2.1 cm | Fig. 6 (all curves). Table 1: sinter 1.85, lump ore 2.18, together 1.94 cm. |
| Fig. 2 test gas, refs. 23-24 (validation only) | 26% CO / 74% N2 | Not stated; fitted (24-28 %). Usual 900 C test gas is 30-40% CO. |

**3. Values assumed (not given in the paper, not fitted)**

| Item | Value | Reason |
|---|---|---|
| Ore size and number, B.F. D | 1.77 cm, 6.62e4 per m3 | Size from Table 1; number scaled from A by ore volume / size^3 |
| Tuyere-level gas temperature T_m | 2200 K | Read from Figs. 6-7; shooting target and Eq. 83 |
| Ore porosity e_p | 0.30 | Within the range of Eqs. 10-11 |
| Shape factors (ore, coke, limestone) | 1.0 | Spheres |
| Coke apparent density | 1000 kg/m3 | Typical coke |
| Slag / molten FeO density | 2600 / 4700 kg/m3 | Typical values |
| Gas Prandtl number | 0.72 | For gas conductivity in Eq. 81 |
| Coke and limestone particle numbers | from Table 1 volumes | N = 6(1-e)·vol. fraction/(pi d^3) |
| Top H2O fraction v0 | shift equilibrium at T0 | Not in Table 4 |
| Throat below the stock line (A, D) | none (`Lt = 0`) | Fig. 5 starts the shaft at the stock line |
| Hearth, throat above the stock line | not modelled; volume only | The paper's model ends at the tuyere level |
| Wall loss (Eq. 83) for other shapes | `Db` = largest diameter, `D1` = diameter at the tuyeres | Eq. 83 is written for the paper's shape |
| Operating data when the geometry changes | not scaled | Blast, solids flow and burden are separate inputs |
| Fig. 3 test gas; mineral densities (validation only) | no CO2; hematite 5240, calcite 2710 kg/m3 | Not stated |

**3b. Assumptions of the 2D model only** (`model2d:` block in `data/furnace_*.yaml`; the 1D model does not use them)

| Item | Value | Reason |
|---|---|---|
| Gas at tuyere level | from the blast: O2 -> CO, moisture -> CO + H2, all hydrogen (psi, as in 1D) as H2; T = T_m = 2200 K, uniform pressure over the section | Raceway not modelled. Moisture from Table 2 humidity (A 22.5, D 35.5 g/Nm3) |
| Solution loss / steam closure | above t = 1273 K (1000 C) coke gasifies all CO2 and H2O in the cell; switch spread over 20 K | In 1D the closure zone starts where CO2 runs out (t = 1372 K A, 1422 K D since Dec 22, 2026; before 1220 / 1323 K); a 2D model needs a local rule |
| Melting (R1 -> R3) | spread over t_melt +/- 10 K | Sharp switch makes the iteration oscillate on a 0.2 m grid |
| Burden descent | plug flow along r/R = const, uniform velocity (`descent_profile`) | No solid-flow model yet |
| Radial burden distribution | `ore_profile`: ore share vs r/R (total ore kept); coke fills the rest; N_ore, cH0 scale with ore share, N_coke with coke share; dp from the Sauter mean; limestone and void (0.30) uniform | Simplest link between charging pattern and the paper's parameters |
| Wall heat loss | U from Eq. 83 (as 1D), applied to the gas of the outer ring only | Heat leaves through the wall |
| Radial heat dispersion | gas: Pe_r = 10 (k = C G dp/10); burden: 5 kcal/m hr K | Typical packed-bed values |
| Gas flow | Eq. 74 (Ergun) in vector form, total moles conserved; small grid non-orthogonality ignored | Gas chooses its path by permeability |
| Heat of R1/R5 when a cell crosses fs = 0.111 or 0.333 | conversion-weighted mean of the stage heats | Avoids a jump between iterations |
| Numerics | 0.2 m x R/8 cells, first-order upwind, Picard iteration with under-relaxation | Converges in ~250 iterations, about 6 s (was 15 s before the numpy version, Dec 20; same result to round-off) |
| Warm start (app option, on by default) | the iteration starts from the previous converged 2D result of the same furnace and grid, continuing with the relaxation factors it ended with | Moving one slider: 7-170 iterations (0.2-4 s) instead of ~270. Converges to the same solution within the iteration tolerance (tol_T 1 K, tol_f 5e-4 per iteration): top gas within 0.1 K and 0.0001 in CO, single cells within about 4 K. Scripts, tests and the validation always start from the 1D solution |
| Cohesive zone (display) | solid t between 1473 K and 1673 K; three layers by the normalised shrinkage Sh*: softening (<= 0.5), softening + melting (0.5-0.7), molten (0.7-1.0) | Dong, Yu, Chew et al., Metall. Mater. Trans. B 41 (2010) 330-349 ("the CZ was defined to start and finish within the temperature range 1473-1673 K"; shrinkage states 0.5 / 0.7); same window in Yu, Li, Xu, Shen, Powder Technol. 407 (2022) 117646; 1673 K = Muchi's melting point. Shown from temperature only: no softening physics or extra pressure drop |
| Raceway (option, off by default) | gas enters at tuyere level only through the annulus R1 - d_R .. R1, d_R = 1.35 m; same composition and 2200 K | d_R measured 1.35 m (1.05-1.65 m) with a blowpipe antenna at Baosteel No. 3 BF: Wei & Chen, ISIJ Int. 55 (2015) 586-591; model values 1.66-1.69 m for a 2500 m3 BF: Tang et al., ISIJ Int. 62 (2022) 477-486. Raceway shape, flame temperature (Muchi Eq. 91) and deadman are not modelled |
| Ore and coke layers (option `layered_voids`, off by default) | layer voids from Dong, Yu, Chew, Zulli, Metall. Mater. Trans. B 41 (2010) 330, Table V: ore 0.403(100 d_ore)^0.14 = 0.45, coke 0.153 log10(d_coke) + 0.724 = 0.53 (A); layers in series for vertical flow, in parallel for radial flow | Only the radial distribution comes from the layers: factors are normalised by the uniform burden, so the calibrated void 0.30 and the A/D validation stay. log taken as log10 (ln gives an impossible 0.25 for coke) |
| Cohesive-zone softening (option `cz_softening`, experimental) | in the CZ the ore-layer void falls to 20 % and size to 40 % (Dong et al. 2010), linear in Sh* (assumed); molten ore leaves coke only; layer temperature relaxed (0.1 per iteration) | Strong feedback: for A uniform it converges in ~400 iterations but the tuyere pressure becomes 6.3 kg/cm2 (paper 2.96) and the zone is not lifted (settings of Dec 22, 2026), so the calibrated void would have to change; with a radial burden it may not converge |
| Layered gas flow (option `gas_flow="layers"`, off by default) | Ergun equation in each layer with the particle sizes of the case. Void / shape factor: ore layer 0.28 / 0.84, coke layer 0.42 / 0.785, cohesive void 0.10. Resistances add up across the layers, permeabilities along them; the result is one bed whose easy direction follows the slope. Replaces the calibrated void 0.30 | Yagi et al. calculate every layer with finite elements. The simplification was checked against that model: see *Layered gas flow with the reactions*. Voids 0.28 (measured, burden without mixed coke) and 0.42 with 0.785: Ichikawa et al., ISIJ Int. 57 (2017) 254-261, Sec. 4.1.2; the rest: Yagi et al., Table 2 (their 0.36 and 0.45 / 0.90 give half the pressure drop in the shaft). The 0.28 was measured on a 10 mm burden and is **assumed** to hold for the 18-21 mm ore of these furnaces. Nothing fitted |
| Layer slope and radial ore share (option `layer_angles`) | ore 35 deg, coke 30 deg at the stock line (Yagi et al. 1982, Table 3); equal slopes from 50 % of the height, flat from 83 % (their 18 and 10 m). Layer thickness at the stock line gives the ore share: A 0.53 of the mean on the axis, 1.21 at the wall | Muchi (1967) gives no angles. Each column keeps its ore share on the way down (plug flow); in Yagi et al. the thickness evens out where the slopes become equal, so the simulator sends up to 15 % more gas to the axis of the lower shaft |
| Cohesive zone in the layered flow | void of the ore layers falls linearly from 0.28 at 1473 K to 0.10 at the melting point, then coke only | 0.10: Yagi et al. (1982); for ore without mixed coke Ichikawa et al. (2017) measured 0.043; temperatures: Dong et al. (2010). Yagi et al. prescribe the place of the cohesive layers, here it follows from the temperature. The linear course is assumed |
| Permeability of the layered flow | 5 % of the change taken over per iteration | the cohesive zone and the temperature feed back on each other (numerical) |
| Ore share floor | at least 1 % of the mean ore share in every column | a column with no ore divides by zero in the conversion (numerical) |
| Sh* versus temperature | linear, Sh* = 0 at 1473 K and 1 at 1673 K | Dong et al. state a linear relation (their Fig. 9a) but print no equation: the end points are assumed |
| Indirect / mixed / direct reduction zones | mixed from the solid temperature where carbon removes 10 % of the ore oxygen until it removes 90 % (`reduction_limits`); indirect above it, direct below it and in the dripping zone. Calculated from each result, not set | The two shares are ours; no journal we could read prints limits for a mixed zone. The start agrees with coke gasification from about 950 C, Nicolle (2023) |
| Split of reduction per cell | direct = R3 + min(R1 + R5, max(R2 + R6 - R4, 0)); indirect = the rest of R1 + R5; rd = direct / all over the furnace | CO2/H2O from ore reduction regasified by coke = FeO + C -> Fe + CO overall; limestone CO2 (R4) is not ore oxygen |

**3c. Layer view (drawing only, `bfmodel/layers.py`; no model result uses it)**

| Item | Value | Reason |
|---|---|---|
| Ore and coke as separate layers | one coke layer and one ore layer per charge | Muchi (1967) and Yagi & Muchi (1970) calculate with a uniform mixture (mean dp, N per m3 of bed). Table 1 gives the amounts per charge, not the charging order |
| Layer height | volume in Table 1 / section area at that depth | Fs is constant in the paper, so a charge keeps its volume |
| Order inside the ore layer | sinter, lump ore, pellet; limestone, Mn ore and silica mixed in | Not given |
| Layer shape | flat; with a radial burden in 2D only the ore share changes | Plug flow; no angle of repose in the papers |
| Pellet diameter | 1.2 cm | Not given in Table 1; sets the drawn particle size only |
| Own ore mix (app, `--mix`) | changes the drawing, not dp, N, cH0 or the ore analysis | Ore volume of the charge kept |
| Cohesive stages | 1473 K to the melting point, Sh* limits 0.5 and 0.7 | Dong et al. (2010), as in list 3b |
| Below the melting level | coke only, with dripping iron and slag | Drawing convention |
| Bell, tuyeres, raceway, hearth | schematic | Outside the model |
**3d. Combined panels (derived from the 1D result, `bfmodel/combined.py`; no model result uses them)**

| Item | Value | Reason |
|---|---|---|
| Iron phases Fe2O3, Fe3O4, FeO, Fe | from f_s alone, one stage at a time (f_s = 1/9 all Fe3O4, 1/3 all FeO), mass % of the iron phases without gangue | The model has one conversion f_s, not separate phases; same stages as its heats of reaction. In a real furnace the phases overlap. The charge is taken as pure hematite (f_s = 0 at the top) although the ore contains FeO |
| FeO below 848 K (575 C) | still shown | Wustite is unstable there, but the model's stage heats use it too |
| phi | f_s | "Degree of materials reduction" (Spirin et al., Fig. 4) |
| m = W_m / W_g | W_m = rho_b Fs (Cs + t dCs/dt), W_g = rho F (C + T dC/dT): the denominators of Eqs. 66-67 | Spirin et al. Eq. 1: W = flow x heat capacity, without heat of reaction |
| m_app | W_m - A q_chem / (dt/dz) in place of W_m; not shown where dt/dz < 10 K/m | Apparent ("seeming") heat capacity, which includes the heat of reaction. Goes to infinity where the burden is not heated. Which of the two Fig. 5 of Spirin et al. plots is not stated in the text we could read |
| Q_chem | heat of R1-R7 per m of height, positive = released; axis cut at -100 x 10^2 kW/m | The R3 peak at the melting level (A -739, D -633) would flatten the rest |
| q_g | carbon of coke gasified by R2, R3 and R6, summed from the stock line down | Spirin et al.: "consumption of the gasified coke carbon"; local or summed is not stated |
| Boundary between the thermal zones | first depth where R2 + R3 + R6 >= 10 % of the oxygen removal R1 + R3 + R5 (A 21.9 m, D 23.1 m) | Spirin et al. put it between the start of coke gasification and the start of direct reduction; in the 1D model both are where CO2 runs out. The 10 % is ours |

**3e. Inputs in t/h on the page Model (`bfmodel/operating.py`) and heat balance (`bfmodel/heatbalance.py`)**

With the furnace file's own inputs nothing is scaled: the page shows the 2D case of list 3b with one difference, the ore share across the radius (first row).

| Item | Value | Reason |
|---|---|---|
| Ore share across the radius, start setting since Dec 25, 2026 | 0.6 / 0.9 / 1.2 of the mean at the centre, half radius and wall (`operating.START_ORE_SHARE`); 1 / 1 / 1 with *Sloping layers*, where the layer angles set it | **ASSUMED** for this furnace, chosen by yann. Straight line of Shen et al. (2015), Fig. 4: ore 40 % of the bed at the centre, 80 % at the wall. Only the shape is used; the total ore stays that of Muchi (1967), who gives no distribution. See below |
| Bed volume flow Fs, bulk density, cH0, cL0, FmH, coke share | paper's value x (new inputs / file's inputs), volumes from the t and m3 per charge of Table 1 | Tables 1 and 3 give slightly different totals (A 269 against Fs 271.7 m3/h); scaling keeps the validated point exact |
| Pellet bulk density, setting *One ore (1967)* | 2.0 t/m3 (Table 1, A: 0.20 t / 0.10 m3), also for D | D charges no pellet. From a very small amount: replace with plant data |
| Sinter, lump ore and pellet, setting *One ore (1967)* (start setting) | same analysis and same mean particle size; a new mix changes only the bed volume | One ore analysis in Table 5. The setting *Separate ores* calculates each ore by itself: list 3i |
| Particle size dp, N | N follows the ore share of the bed; dp by the Sauter mean of ore, coke and limestone | As in the 2D model for a radial burden |
| Mn ore, silica, scrap, dust | as in the file | Not on the page |
| Hot metal analysis | file's analysis for the inputs of the 1D and 2D models; the results shown on the page use list 3g | Keeps the furnace calculation as validated; the effect on slag rate and top gas is small |
| Slag rate Ws, top gas x0, y0, w0 | file's value + change in the element balance (list 7, computed mode) | Starting values of the 1D run and hydrogen input of the 2D run |
| Limestone 0 | 0.1 % of the file's rate in the models | They divide by its concentration |
| Coke rate | the 2D model burns coke by blast and reactions, not by t/h charged; the page warns when the two differ by more than 5 % from the ratio of the paper's case (A 1.00, D 1.05) | No feedback of the carbon balance on the furnace. Since Dec 25, 2026 the setting *Coke and blast: Calculated* finds the coke and blast that fit: list 3n |
| Hot blast temperature, O2 enrichment, coal, oil | inputs since Dec 23, 2026: list 3f | They set the gas temperature and composition at the tuyeres |
| Heat balance | stock line to tuyere level, above 298 K, the model's own Cs, C, heats of reaction and wall loss; closes within 0.3 %. Drawn as a Sankey diagram; percentages are shares of the total heat input | Combustion, hearth and heat of fusion are outside the model |

**Effect of the ore share across the radius** (2D, everything else as before; even burden -> start setting):

| | Furnace A (page Model) | Furnace D (not on the page Model) |
|---|---|---|
| Cohesive zone starts, axis / wall [m] | 22.4 / 23.4 -> 18.5 / 23.7 | 22.8 / 23.9 -> 16.6 / 24.2 |
| Cohesive zone ends, axis / wall [m] | 23.8 / 24.2 -> 20.8 / 24.4 | 24.0 / 24.7 -> 18.5 / 24.9 |
| Gas temperature, mean abs. error against Figs. 6-7 [K] | 28 -> 30 | 26 -> 42 |
| Top gas [C] | 343 -> 344 | 326 -> 330 |
| Ore reduced at the tuyeres [%] | 94.7 -> 92.3 | 97.3 -> 95.2 |

- The cohesive zone gets the inverted V of Shen et al. (2015) instead of lying flat. The mean temperatures and the top gas hardly change, so the top gas is still too hot (measured 209 C).
- With *Gas enters only near the wall* most of the V goes away again: the zone starts at 22.8 m on the axis and 23.2 m at the wall.
- All options of the page settle with the new start values. The pages *Validation* and *Details*, the scripts and `simulate2d` keep the even burden of Muchi (1967), and so do the results of the options in lists 3f, 3i, 3j and 3l.

**3f. Tuyere zone: hot blast, oxygen, PCI (`bfmodel/raceway.py`, page Model only)**

Muchi (1967) Eqs. 91-92: blast, moisture, oil, coal and coke burn to CO, H2 and N2 in a closed zone, which gives the flame temperature T_t; the mean gas
temperature at tuyere level is T_m = (1 - eta) T_t + eta t_c. The 1D and 2D models start from T_m. Validation runs do not use this: they keep 2200 K.

| Item | Value | Reason |
|---|---|---|
| Hot-blast temperature | A 1093 C, D 922 C | Tables 1 and 5 |
| Departure from the printed Eq. 91 | coke sensible heat with 2 C per O2 instead of 1 (terms c' in C and J) | O2 + 2C = 2CO; the same equation has 2 C per O2 for oil. As printed, furnace D gets a flame colder than its 2200 K gas, which is impossible |
| Coke temperature t_c | fixed: burden at tuyere level in the 2D run of the file (A 1929 K, D 2022 K) | Letting it follow the run was tried and dropped: when the ore is fully reduced, burden and gas heat each other without limit |
| eta of Eq. 92 | fixed per furnace so that the file's own inputs give 2200 K: A 0.37, D 0.40 | Needs raceway depth and coke size at the tuyeres, not given. The two furnaces agree although each is calculated alone |
| Coal analysis (dry) | C 80.6, H 4.1, O 4.6, N 2.2, ash 8.2 %, HHV 32.3 MJ/kg | SSAB BF 4: Kesavan et al., *Materials* 18 (2025) 3061. **Replace with plant data** (`raceway: coal:`). Taken as dry |
| Heat to break down the coal | from analysis and HHV (Hess), no separate assumption | |
| Coal and oil | burn completely at the tuyeres, enter at 298 K; ash and its heat neglected in the flame temperature | Real burnout is lower (73-79 % at the raceway outlet: Zhou et al., *ISIJ Int.* 57 (2017) 279), so high coal rates are too favourable |
| Coal ash | in the slag shown on the page: SiO2 and Al2O3 by list 3g, the rest "not analysed" | No ash analysis of this coal |
| Added oxygen | percentage points above 21 %; the dry blast includes it | Total blast stays the same, nitrogen falls |

Effect on the flame temperature of the base case: +100 C blast +70 K, +1 % O2 about +44 K, +10 g/Nm3 moisture -48 K, +10 kg/t coal about -13 K. Check with a
published case with 200 kg/t coal (Bailera et al., *ISIJ Int.* 62 (2022) 2454, Table 4): 2214 C here, 2117 C in the reference data, 2405 C in their own model
(coke at 1200 C). The page warns outside 2000-2300 C, the usual range (Bailera et al., *Open Research Europe* (2021), doi:10.12688/openreseurope.14275.1).

**3g. Hot metal and slag composition (`bfmodel/composition.py`, page Model only, Dec 23, 2026; Si and S improved Dec 24, 2026)**

The hot metal analysis now follows from the inputs (before: fixed). A published relation gives the *change* of each element from the measured operating
point of the furnace file, so the start values return exactly the hot metal of Muchi (1967), Table 1. **That agreement is by construction, not a validation.**
The slag is not fitted: it is what remains of the charge. The 1D and 2D models and all validation results do not use this and are unchanged.

| Item | Method | Source or reason |
|---|---|---|
| Hot metal temperature | Table 1 (A 1450 C, D 1377 C) + change of the mean gas temperature at the tuyeres (list 3f), or a value typed by the user | **ASSUMED** that both change by the same number of degrees. A change of ore or coke alone does not change it |
| Si | Si of the start point x (SiO2 brought by coke and coal ash per t hot metal, against the start) x k8(flame temperature) / k8(start flame temperature); k8 ~ exp(-62870/(R T)) | In steelmaking iron most SiO gas comes from the coke ash, slag silica matters only above about 2 % Si: Taguchi et al., *Tetsu-to-Hagane* 68 (1982) 2311. k8: Yagi & Muchi (1970), Eq. (4), a rate for silica in slag, **ASSUMED** to hold for the ash. **ASSUMED**: coal ash counts like coke ash; no effect of slag basicity or pressure |
| Flame temperature for Si | heat balance of the burning zone (list 3f). If a hot metal temperature is typed in: + (typed - calculated) / (1 - eta), eta 0.367 (A), 0.399 (D) | **ASSUMED**: a hotter metal means a hotter flame, through Eq. (92) of Muchi (1967) |
| C | Table 1 + change of the saturation: 1.34 + 2.54e-3 T(C) - 0.30 Si + 0.04 Mn - 0.35 P - 0.54 S | Gao et al., *Processes* 14 (2026) 1754, Eq. (6). At Table 1 the formula gives 4.79 % (A, measured 4.59) and 4.59 % (D, measured 4.78) |
| S | charged S shared by L_S = (%S)/[%S]; log L_S = log C_S - 935/T + 1.375 + log f_S - log a_O + constant. Journal (1967): constant from Table 1 (L_S A 26, D 28). Modern (assumed): constant -0.138, the slag takes up 73 % of the equilibrium L_S | Andersson et al., *ISIJ Int.* 39 (1999) 1140, Eq. (13). -0.138 is **CALIBRATED**: the mean of the five furnaces below |
| Oxygen in the metal a_O | log a_O = -2.122 - 1029/T - log [%C] - (0.14 C + 0.08 Si - 0.012 Mn + 0.051 P + 0.046 S) | Carbon of the metal with CO: Kim et al., *ISIJ Int.* 58 (2018) 408, Eq. (7); Xie et al., *Metals* 12 (2022) 1608, Eq. (3) and Table 5 (coefficients used without their temperature correction); Condo, thesis KTH (2018), Eq. (27), its misprinted sign read as +6126/T. CO at 1 atm **ASSUMED** |
| Sulphide capacity | log C_S = -6.08 + 4.49/L + (15893 - 15864/L)/T, L = optical basicity | Zhang, Chou & Pal, *ISIJ Int.* 53 (2013) 761, Eq. (10), Table 2 |
| f_S | 0.113 C + 0.063 Si - 0.026 Mn | Slovic et al., *Mater. Tehnol.* 46 (2012) 683 |
| Mn | constant share of the charged Mn goes to the metal: A 73 %, D 83 % | From Table 1. **ASSUMED** independent of temperature and basicity |
| P | all of the charged P goes to the metal | **ASSUMED**; usual for blast furnaces, the slag analysis lists no P |
| S and P in the charge | all S assigned to the coke (A 0.80 %, D 0.60 %), all P to the ore (A 0.116 %, D 0.077 %), so that hot metal and slag of Table 1 are met | Not analysed in the paper. For A the oil's sulphur is therefore counted as coke sulphur. S in the top gas and dust neglected |
| Al2O3 of the coke ash | 0.479 x SiO2 of the coke | Table 5 gives no Al2O3 of coke. Mean of three cokes: Xing et al., *ISIJ Int.* 56 (2016) 786, Table 1 |
| Coal ash (PCI) | SiO2 54.5 %, Al2O3 26.2 % of the ash; S as in the coke | **ASSUMED**, the coke ash of Xing et al.: replace with plant data (`hearth:` block) |
| Fe in the slag | none | as in list 7, no. 8 |

Slag of the start values against Table 1 (CaO + MgO + SiO2 + Al2O3 = 100 %; nothing fitted):

| | CaO | MgO | SiO2 | Al2O3 | CaO/SiO2 |
|---|---|---|---|---|---|
| A, model / measured | 43.3 / 42.4 | 5.6 / 4.6 | 34.9 / 36.0 | 16.3 / 17.1 | 1.24 / 1.18 |
| D, model / measured | 40.8 / 43.9 | 7.3 / 6.4 | 38.8 / 35.2 | 13.2 / 14.6 | 1.05 / 1.25 |

**Test of S on five furnaces.** L_S from the measured slag, temperature and total sulphur. The constant is the mean of the other four furnaces, so no furnace sees its own data:

| Furnace | L_S measured | L_S calculated | S measured [%] | S calculated [%] |
|---|---|---|---|---|
| A (Muchi 1967) | 25.8 | 26.8 | 0.038 | 0.037 |
| D (Muchi 1967) | 27.5 | 25.1 | 0.028 | 0.030 |
| Cardoso et al. 2022 | 50.0 | 42.6 | 0.023 | 0.027 |
| SSAB Oxelosund BF 4 (Condo 2018) | 28.6 | 32.1 | 0.049 | no slag rate given |
| Ma et al. 2022 | 39.0 | 42.9 | 0.021 | 0.019 |

L_S is met within 15 % and S within 16 %. Without the oxygen term (the relation used before) the largest error is 25 %. Of the four published sulphide capacities tried, that of Zhang et al. scatters least (standard deviation of log L_S 0.04; Young 0.09, Sosinsky & Sommerville 0.13, Taniguchi 0.29). Cardoso, di Felice & Baptista, *Mater. Res.* 25 (2022) e20210439; Condo, doctoral thesis KTH (2018), Table 8; Ma et al., *ISIJ Int.* 62 (2022) 2236 (C and Mn not given there, 4.65 and 0.29 % **ASSUMED**). Data: `validation/hot_metal_furnaces.csv`.

**Test of the whole chain.** Furnace D predicted from the measured point of A (own temperature, own S and P input, slag calculated from the charge), mass %:

| | C | Si | Mn | P | S |
|---|---|---|---|---|---|
| D, predicted from A | 4.37 | 0.74 | 0.89 | 0.12 | 0.061 |
| the same before Dec 24, 2026 | 4.43 | 0.55 | 0.89 | 0.12 | 0.063 |
| D, measured | 4.78 | 0.76 | 1.00 | 0.12 | 0.028 |

Si is now 3 % too low (before 27 %). S stays about twice too high here, although it is right (0.030 %) with the measured slag: the calculated slag of D has CaO/SiO2 1.05, the measured one 1.25 (gap known, future work 13). **S is only as good as the basicity of the calculated slag.** C and Mn are within about 11 %. P agrees because its input is derived from the same measurement. Si rests on one furnace pair only.

Change of Si with temperature: +50 C hot metal gives x 1.55. Two furnaces of ArcelorMittal Poland gave x 1.44 to 2.08 for 50 C (Klimczyk et al., METAL 2014, 7 % MgO); the relation used before gave x 1.37.

**The level of Si cannot be predicted from one furnace to another.** In 21 large furnaces (Jiao et al., *ISIJ Int.* 57 (2017) 983, `validation/jiao2017_furnaces.csv`) Si and temperature are not related (correlation 0.09), and no simple relation tried does better than the mean (0.43 %, scatter 0.09 %). Starting from the 1967 point, a modern furnace would come out above 1 % Si against 0.34 % measured. The level is therefore always the typical value of the era, and only its change is calculated. Basicity does lower Si in practice (about 0.15 to 0.2 % less when CaO/SiO2 goes from 1.1 to 1.2, Klimczyk et al.); this is not in the model.

Effect in the start case (A): +100 C hot blast raises the hot metal by 44 C, Si 0.58 -> 0.85 %, S 0.038 -> 0.025 %, CaO/SiO2 1.24 -> 1.32. +1 % oxygen: Si 0.74 %. Without limestone: CaO/SiO2 0.80, S 0.092 %.

**Assumed data for a modern furnace (Dec 23, 2026, yann: use assumptions).** No Indonesian plant data are public. On the page Model, *Hot metal and sulphur*,
the choice **Modern (assumed)** replaces the 1967 start point by typical literature values (`data/modern_assumed.yaml`). The start setting stays *Journal (1967)*. The furnace
calculation (1D, 2D) and all validation results are the same with both. **Every value is an assumption**, and the values come from different furnaces:

| Item | Value | Source |
|---|---|---|
| Hot metal temperature; Si, S | 1504.5 C; 0.44, 0.029 % | Zhou et al., *ISIJ Int.* 55 (2015) 2519, mean of 19 large furnaces in China, 2011-2014. Same source for Si and temperature. S only for comparison |
| C, Mn, P in the hot metal | 4.635, 0.29, 0.074 % | Cardoso, di Felice & Baptista, *Mater. Res.* 25 (2022) e20210439 (plant means) |
| S partition L_S | calculated, 73 % of equilibrium | five furnaces above; no start value needed |
| Mn to the metal; P to the metal | 50 %; 100 % | Wang et al., *Metals* 14 (2024) 465, Table A5 |
| S in coke | 0.52 % | Gao et al., *High Temp. Mater. Proc.* 43 (2024) 20240050, Table 3 |
| S in coal; coal ash SiO2, Al2O3, CaO, MgO | 0.36 %; 60.3, 37.4, 1.3, 1.0 % of the ash | Wang et al. (2024), Table A3 |
| P in ore | 0.047 % | 0.074 % P x 1000 / 1565 kg ore per t, Song et al., *High Temp. Mater. Proc.* 39 (2020) 10, Table 2 |
| Slag, for comparison only | CaO 40.4, SiO2 34.1, Al2O3 14.1, MgO 7.6 % | mean of 21 furnaces, Jiao et al. (2017), Table 2 |

The materials analyses of ore, limestone and coke ash, and the coal's C, H, O, N and ash content, stay as before. The start inputs are **ASSUMED** to be the operating point where Si is 0.44 %. With them: 1504 C, C 4.65, Si 0.44, Mn 0.52, P 0.075, S 0.014 %, CaO/SiO2 1.20. S is below the typical 0.029 %, because this charge brings only 2.4 kg S per t hot metal; the furnace of Cardoso et al. has 3.1.

**3i. Sinter, lump ore and pellet as separate ores (`bfmodel/ores.py`, `data/ores.yaml`, page Model, setting *Separate ores*, Dec 24, 2026)**

(3h is kept free for the Indonesian materials, which are not in this version.) Optional: the start setting stays the one ore of Muchi (1967), and the validations do not use this list.
Each ore has its own analysis, size, porosity and rate constant, and its own reduction degree on the way down.

| | Sinter | Lump ore | Pellet | Source |
|---|---|---|---|---|
| Total Fe [%] | 54.58 | 64.60 | 61.00 | sinter, lump ore: Zeng et al., *ISIJ Int.* 65 (2025) 1803, Table 1 (S-A, L-A); pellet: Deng et al., *Metalurgija* 60 (2021) 185, Table 1 (pellet 3) |
| FeO [%] | 9.13 | 1.01 | 1.00 | sinter, lump ore: Guo et al., *Metals* 16 (2026) 12, Table 2 (other samples); pellet: Deng et al. |
| SiO2 [%] | 5.75 | 5.40 | 4.50 | Zeng et al. (2025); pellet: Deng et al. (2021) |
| CaO [%] | 11.19 | 0.08 | 4.40 | Zeng et al. (2025); pellet: Deng et al. (2021) |
| MgO [%] | 2.29 | 0.01 | 1.80 | Zeng et al. (2025); pellet: Deng et al. (2021) |
| Al2O3 [%] | 2.57 | 1.34 | 0.79 | Zeng et al. (2025); pellet: Deng et al. (2021) |
| MnO, TiO2 [%] | 0.36, 0.56 | 0.36, 0.56 | 0.36, 0.70 | Muchi (1967), Table 5; TiO2 of the pellet: Deng et al. |
| CaO/SiO2 | 1.95 | 0.01 | 0.98 | from the lines above |
| Reducibility index RI [%] | 83.5 | 72.4 | 69.2 | Zeng et al. (2025), test GB/T 13241; the pellet value is that of their acid pellet P-A, because Deng et al. print none |
| Porosity [%] | 43.6 | 11.6 | 34.5 | Barustan et al., *ISIJ Int.* 64 (2024) 1517 (other samples) |
| Size [mm] | 18.5 | 21.8 | 12.0 | Muchi (1967), Table 1; pellet assumed (usual 10-16 mm) |
| Bulk density [t/m3] | Table 1 of Muchi | Table 1 of Muchi | 2.14 | pellet: de Medeiros & Castro, *ISIJ Int.* 65 (2025) no. 13, Table 3 |
| Factor on k1 and k5 (**calibrated**) | 0.70 | 1.31 | 0.67 | fitted so that the calculated test gives the RI |
| RI calculated without the factor [%] | 93.9 | 65.0 | 83.6 | Eq. (6) as printed |

All these values are **ASSUMED** for the furnace: they come from different samples, none Indonesian. Each can be changed on the page. The pellet composition was changed on Dec 25, 2026 (yann) from the acid pellet P-A of Zeng et al. (Fe 62.25, SiO2 7.36, CaO 0.66 %) to pellet 3 of Deng et al., the pellet used most in their industrial test.

| Assumption | Choice | Reason |
|---|---|---|
| Rate | Eqs. (6) and (48) for each ore, porosity in Eqs. (10)-(11), one factor on k1 | the only thing a single RI number can fix |
| Test for the factor | 900 C, 30 % CO, 70 % N2, 10-12.5 mm, 15 NL/min, 180 min; the FeO in the ore counts as reduced | GB/T 13241 |
| H2 | same factor on k5 | no RI with H2 for these samples |
| Reduction at the top of the furnace | 0 for every ore; the FeO in the sinter is not counted as reduced | as Muchi (1967) |
| Size in the furnace | the ratio of the fitted ore size of the file (2.10 cm) to the mean of the charge table (1.94 cm) is kept for every ore | three equal ores then give the single ore again |
| Shared by all ores | gas, solid and gas temperature, melting point 1673 K, specific heat | no softening data for the separate ores in these sources |
| Molten FeO (R3) | divided over the ores in proportion to the oxygen left | one melt |
| Void of the bed | 0.30 for every mix | no data; the pressure drop changes only through the particle size |
| Limestone | optional: solved for a target CaO/SiO2 of the slag (start 1.24, the calculated value of the base case) | otherwise the mix changes the slag basicity |

**Result, furnace A, 2D** (`python scripts/compare_ores.py`, `results/ores_comparison.csv`). Pellet replaces sinter at the same iron input; coke, blast and lump ore stay the same. Pellet is in % of the ore mass.

| | One ore (1967) | Separate, same t/h and limestone | Separate, CaO/SiO2 1.24 | 30 % pellet | 60 % pellet |
|---|---|---|---|---|---|
| Hot metal [t/h] | 145.8 | 143.8 | 143.8 | 143.8 | 143.8 |
| Slag [kg/t] | 343 | 357 | 318 | 288 | 259 |
| CaO/SiO2 of the slag | 1.24 | 1.61 | 1.24 | 1.24 | 1.24 |
| Limestone [t/h] | 11.2 | 11.2 | 1.3 | 8.4 | 15.2 |
| Gas utilisation CO [%] | 40.3 | 37.5 | 38.6 | 39.4 | 40.2 |
| Top gas [C] | 343 | 342 | 373 | 361 | 354 |
| Ore reduced at 1000 C [%] | 56.8 | 53.7 | 57.5 | 57.2 | 56.8 |
| Ore reduced at the tuyeres [%] | 94.7 | 93.2 | 96.1 | 96.2 | 96.1 |
| Pressure drop [kg/cm2] | 1.56 | 1.56 | 1.62 | 1.68 | 1.75 |
| Carbon used [kg/t] | 415 | 423 | 422 | 422 | 423 |

The first three columns have 0.6 % pellet, as charged in 1967.

![Separate ores](docs/figures/ores_comparison.png)

- With one ore, 30 % pellet changes almost nothing (slag and limestone the same). With separate ores the slag falls by 30 kg/t and the limestone need rises by 7 t/h; reduction and carbon stay almost the same.
- At 1000 C and 30 % pellet: pellet 67 %, sinter 63 %, lump ore 46 % reduced. The pellet is ahead because it is small, although its reducibility is the lowest.
- What 30 % pellet does, one property at a time (57.5 % at 0.6 % pellet): size only 61.1 %, porosity and reducibility only 56.1 %, analysis with the limestone it needs only 55.8 %. The effects nearly cancel.
- The remaining limestone is needed because the lump ore (38 % of the ore) is acid and the basic sinter becomes less.
- The pellet analysis matters: with the acid pellet P-A of Zeng et al. (used until Dec 25, 2026) 30 % pellet needed 17.6 t/h limestone, slag was 314 kg/t and only 53.7 % was reduced at 1000 C.
- **Not validated**: no furnace data with the reduction of each ore apart were found. The comparison between mixes is more reliable than the level of one ore.

**Check against the literature** (`python scripts/check_ores_literature.py`, `results/ores_literature.csv`, Dec 25, 2026). Industrial test of Deng et al., *Metalurgija* 60 (2021) 185 (450 m3 furnace, pellet share raised in five phases), with their sinter and pellet analyses; their lump ore is left out and slag CaO/SiO2 1.24 is **ASSUMED**, because neither is printed:

| Pellet share of sinter + pellet [%] | 20 | 31 | 50 | 59 | 73 |
|---|---|---|---|---|---|
| Limestone, measured [kg/t] | 0 | 0 | 0 | 14 | 35 |
| Limestone, model [kg/t] | 0 | 0 | 0 | 0 | 29 |
| Coke, measured [kg/t] | 408 | 401 | 397 | 395 | 390 |
| Carbon used, model [kg/t] | 413 | 412 | 410 | 409 | 410 |
| Slag, model [kg/t] (not printed by Deng et al.) | 344 | 328 | 312 | 292 | 284 |
| Ore reduced at 1000 C, model [%] | 61.9 | 62.6 | 63.6 | 64.2 | 63.7 |

- With plant materials the limestone need agrees. It is mainly a mass balance, so it tests the analyses and not the kinetics.
- The coke saving has the right sign but is far too small (carbon -0.6 %, coke measured -4.4 %).
- The reduction rises a little with more pellet here, but not in the table above, where the acid lump ore stays and limestone has to be added.
- Order of the ores: Heikkila et al., *Steel Res. Int.* (2020) 2000047, found lump ore slowest at every temperature, and sinter ahead of pellet from 800 C. With the sizes of furnace A the model has pellet ahead of sinter (67 against 63 % at 1000 C); with their sizes it gives their order (sinter 73, pellet 69, lump ore 39 %). The order of sinter and pellet thus depends on the sizes, and 18.5 mm for the sinter decides it here.

**3j. Moisture of the charge (`bfmodel/moisture.py`, `data/moisture.yaml`, page Model, setting *Wet*, Dec 25, 2026)**

Optional: the start setting is a dry charge, as in Muchi (1967), and then all results are identical to before (checked number by number for A and D). The validations do not use this list.

| Material | Moisture [% of the wet mass] | Source |
|---|---|---|
| Lump ore | 5.4 | US EPA, AP-42, Sec. 13.2.4, Table 13.2.4-1, iron and steel plants: mean of 6 samples (1.6-8.0 %) |
| Coke | 3.5 | Shulga et al., *Coke and Chemistry* 62 (2019) 402: 3.0-4.0 % after wet quenching. After dry quenching 1-2 % |
| Pellet | 2.2 | the EPA table, iron and steel plants: mean of 11 samples (0.64-4.0 %) |
| Limestone | 0.7 | the EPA table, crushed limestone from quarries: mean of 2 samples (0.3-1.1 %); its 2 samples from steel plants have 0.2 % |
| Sinter | 0.5 | **no published value found**; assumed, because sinter leaves the plant hot and gets wet only by sprays and rain |

All five are **ASSUMED** for the furnace, none is Indonesian, and rain changes them. They can be changed on the page (data/moisture.yaml).

| Assumption | Choice | Reason |
|---|---|---|
| Free water only | crystal water of the ore and hydroxides are not included | no analysis of it in the sources; lump ore can hold several % |
| Amount | % of the wet mass; the t/h of the page stay dry, the water comes on top | the validated dry charge stays the same |
| Where it evaporates | share gone rises evenly with the burden temperature from 50 to 100 C (option drying_range); no condensation higher up | a drying rate needs pore and surface data of each material. With 90-110 C the top gas changes by less than 0.1 K |
| Heat | water enters at 25 C and leaves as steam at the burden temperature: 2442 kJ/kg (steam tables) + sensible heat of steam (Eq. 78, 12 % above the steam tables), all from the burden | also when the dry burden is charged hotter, as the 178 C of Muchi (1967) |
| Steam does not react | no water-gas shift, no reaction with ore or coke | the shift was seen from 400-450 C on (Kemppainen et al., *ISIJ Int.* 54 (2014) 801); equilibrium (Eq. 77) would turn nearly all steam into H2 at the cold top |
| Steam and gas flow | counts in gas volume, density, specific heat and pressure drop | mass balance |
| Radius | water follows the ore, coke and limestone of each column and sinks straight down, also with the setting Burden flow | it is gone within the first metre |
| Not included | moisture of coal (PCI is dry), Mn ore and silica; breakage of wet lump ore; wet fines | no data |
| Lower furnace | gas temperature and composition at the tuyeres stay as given | with coke and blast typed in the model has no feedback to the coke rate; plants do add coke (below). A calculated coke rate: list 3n |

**Result, furnace A, 2D** (python scripts/compare_moisture.py, results/moisture_comparison.csv). The temperature is that of the charge.

|  | Dry, 178 C (1967) | Typical, 178 C | Dry, 25 C | Typical, 25 C | 2 x typical, 25 C |
|---|---|---|---|---|---|
| Water charged [kg/t hot metal] | 0 | 56 | 0 | 56 | 117 |
| Top gas [C] | 343 | 291 | 250 | 200 | 148 |
| H2O in the top gas [vol %] | 0.2 | 3.7 | 0.1 | 3.6 | 7.3 |
| Heat for drying [GJ/h] | 0 | 19.9 | 0 | 19.9 | 41.8 |
| Heat left in the top gas [GJ/h] | 140.3 | 121.3 | 98.4 | 79.0 | 57.5 |
| Burden 1 m below the stock line [C] | 439 | 405 | 372 | 327 | 238 |
| Burden 5 m below [C] | 627 | 627 | 628 | 628 | 627 |
| Gas utilisation CO [%] | 40.3 | 40.4 | 40.4 | 40.4 | 40.3 |
| Ore reduced at the tuyeres [%] | 94.7 | 94.7 | 94.6 | 94.6 | 94.5 |
| Pressure drop [kg/cm2] | 1.56 | 1.55 | 1.55 | 1.54 | 1.53 |

![Moisture of the charge](docs/figures/app_moisture.png)

- The effect stays in the top 5 m. The top gas gets about 50 C colder; reduction, gas utilisation and the lower furnace hardly change.
- Share of each material in the 53 C (charge at 178 C): lump ore 32, coke 16, sinter 4, limestone and pellet together 0.2 C (furnace A charges almost no pellet).
- A charge at 25 instead of 178 C cools the top gas by another 91 C. The 178 C of the journal cannot be a wet charge, so set the charge temperature too.
- **Check with a plant**: Tata Steel saw about 0.7 C colder top gas per kg of coke moisture per t hot metal (Rustagi et al., Impact of transition from dry to wet quenching; no journal named). The model gives 0.9 C. Furnace and gas volume differ, so only the size of the effect is confirmed.
- The same plant raised the coke rate to keep the top gas warm. The model does not do this by itself, so **the calculated carbon does not show the cost of moisture**. The calculated coke rate (list 3n) includes the heat of the water, but does not hold the top gas at a temperature.
- Below about 100 C top gas the page warns: plants keep it above 100-150 C (Rustagi et al.).

**3k. Balance of each compound, in and out (`bfmodel/compounds.py`, page Model, tab *Mass balance*, Dec 25, 2026)**

Fe2O3, Fe3O4, FeO, Fe, total Fe, SiO2, Al2O3, CaO, MgO and MnO in t/h: in with every material (ores, coke ash, coal ash, limestone, Mn ore, silica, scrap), out with hot metal, slag and
top gas dust. It is another view of the mass balance that was already there, so no result of the models changes. K2O and Na2O are left out (yann, Dec 25, 2026).

| Assumption | Choice | Reason |
|---|---|---|
| FeO of the analyses | counted as magnetite, Fe3O4 = FeO + Fe2O3 (one to one), FeO left over stays FeO; the page can show the FeO of the laboratory instead | analyses give total Fe and FeO, not Fe3O4. Magnetite rises with FeO in sinter, but calcium ferrite also holds some Fe2+ (Murakami et al., *ISIJ Int.* 60 (2020) 2678), so Fe3O4 is **an upper estimate**. Total iron is the same |
| Iron oxides | each has no closure of its own; the table shows what is used up and formed (out - in) | they are reduced; only total iron must balance |
| FeO inside the furnace | not in the table: it forms and is reduced again before the outlet | the stages along the height are in the tab Reduction. The 1D and 2D models charge all ore iron as Fe2O3 (Muchi 1967), so they do not start from the Fe3O4 of this table |
| Si and Mn of the hot metal | given as SiO2 and MnO | so that these rows balance |
| Iron in the slag | none (list 7, item 8) unless FeO in slag is typed in (list 3p) | not analysed in the journal. Harvey, *ISIJ Int.* 60 (2020) 1159 uses 0.3 % Fe in slag: about 0.15 t/h here, 0.1 % of the iron |
| CaO and MgO of the limestone | the oxide only; the CO2 goes to the gas | carbonates decompose (R4) |
| Top gas | carries these compounds only as dust; amount and analysis of the dust fixed (list 7, item 9) | no dust model |
| Coke and coal ash | Al2O3 of the coke and all coal ash borrowed from the literature (list 3g); iron in the ash not included | the journal gives no Al2O3 and no iron for the coke |

**The closure of 100 % is no proof**: the slag is calculated as what remains. The real test is the hot metal and slag measured in the journal (Table 4 observed, analysis of Table 1), out / in [%]; the page shows it with the start inputs:

| | Fe total | SiO2 | Al2O3 | CaO | MgO |
|---|---|---|---|---|---|
| Furnace A | 100.1 | 102.4 | 104.3 | 97.7 | 81.7 |
| Furnace D | 101.2 | 89.8 | 107.7 | 104.6 | 85.4 |

Total iron fits within about 1 %, the main slag oxides of A within 5 % and of D within about 10 %. MgO is 15 to 18 % short in both: the measured slag holds less MgO than the analyses of the charge bring in (see below). MnO cannot be tested (not analysed in the slag).

**Why MgO is short (checked Dec 25, 2026).** In tonnes the gap is small: 0.40 t/h in A, the same size as SiO2 (0.38) and CaO (0.39). MgO brings only 2.2 t/h, so the same tonnes are 18 %. In D it is 0.46 t/h, against 1.94 for SiO2 and 0.82 for CaO. Possible causes:

| Possible cause | Check |
|---|---|
| Copying error | none: all MgO values agree with the PDF, Tables 1 and 5 |
| Slag rate | no: the slag would have to be 51.2 t/h (A) and 50.3 t/h (D) instead of the measured 41.7 and 42.9, and CaO would then be 20 to 23 % too high |
| Limestone or dolomite | no: the journal gives no MgO for the limestone and charges no dolomite. MgO in the limestone would widen the gap (1 % MgO in it: A 77.8 %) |
| Coke ash | not enough: without any MgO from the coke the result is still 88.6 % (A) and 89.1 % (D) |
| Dust | no: it would have to be 12 times (A) and 25 times (D) as much |
| Ore or slag analysis | left over: ore with 0.71 instead of 0.88 % MgO (A) and 1.31 instead of 1.55 % (D) closes the balance, or slag with 5.2 instead of 4.24 % and 7.4 instead of 6.29 % |

So the ore and slag analyses of the journal do not agree with each other in MgO. They differ in the same direction in both furnaces, so it is probably not only chance; which of the two is off cannot be told from the journal. **No value was changed**, because any correction would be invented.

![Balance of each compound](docs/figures/app_compounds.png)

**3l. Corrected heat data (`bfmodel/enthalpy.py`, page Model, setting *Heat data: Corrected*, Dec 25 and 26, 2026)**

Start setting of the page *Model* since Dec 26, 2026; the pages *Validation* and *Details*, the 1D model and the scripts keep the heat data of Muchi (1967), so all earlier validations stay as they were. With the data of 1967 the heat balance closes too, but only from stock line to tuyere level, so it cannot show that the furnace gets about 19 % more heat with the tuyere gas than the burning zone gives.

| Item | Choice | Reason |
|---|---|---|
| Heat of the gas | integral of Eq. (78), from 25 C; CO with 0.10 x instead of the printed 0.60 x | The coefficients of Eq. (78) are those of the true specific heat, but the paper calls it a mean and uses C T in Eq. (66), so the part that grows with temperature counts twice. The integral is what its own Eq. (91) has, also with 6.60 (= 6.50 + 0.10) for CO. Result at 2200 K, furnace A: 654 GJ/h; Eq. (91) 653; as printed 778 |
| Heat of the burden | Fe2O3, Fe3O4, FeO, Fe, CaCO3, coke carbon and gangue each by itself, Yagi & Muchi (1970) Eqs. (18)-(38) | Eq. (79) is one mean for the whole burden. The gangue has the oxide shares of the ore in Table 5; ash and everything not analysed count as gangue |
| Melting | from solid to molten iron, FeO and slag evenly between 1473 and 1673 K; pig iron and slag expressions of 1970 taken as total heat above 0 C; FeO + 80 kcal/kg (NIST-JANAF) | They give 1.26 MJ/kg metal and 1.73 MJ/kg slag at 1500 C, the usual tapping values, so they contain the heat of fusion. 51 GJ/h for A; the sum of pure oxides of Eq. (103) gives 80 |
| Heats of reaction | at 25 C, from standard heats of formation (NIST-JANAF) | The heat contents start at 25 C. Muchi: R2, R4, R6, R7 within 1 %; R1 and R3 differ more |
| Heat of gas made or used | travels with it between burden and gas | needed for the balance to close |
| Coke mass | 479 kg/m3 of coke layer (Table 1), 89.4 % C | The assumed 1000 kg/m3 apparent density gives 101 t/h; charged are 68 t/h |
| Ore size and number | mean size of Table 1 (A 1.94, D 1.77 cm); number per m3 from ore volume, void 0.30 and that size (A 8.1e4, D 1.2e5) | **Departure**: the paper prints N = 4.49e4 (A). With it and 2.10 cm, which was fitted with the heat data of 1967, too little ore is reduced by gas (see the table). Nothing is fitted here |
| Ore as charged | degree of reduction from its FeO: A 0.049, D 0.045 | The FeO of Table 5 needs less oxygen removed; the 1967 case starts from pure Fe2O3 |
| Tuyere gas | 2200 K as before (list 3f) when the gas enters over the whole section. When it enters only from the raceway: the flame temperature of Eq. (91), A 2357 K, D 2318 K | 2200 K is the mean of Eq. (92) over the whole section, its colder middle included. A gas that enters only in front of the tuyeres has the temperature of the burning zone. The heat of the whole furnace does not change, only where it is given off |
| Burden flow and liquid | solids, melting ore and liquid each carry their own heat content; the ore takes its heat of fusion from the solids where it melts and carries it into the liquid; coke counts as carbon, its ash stays with the ore | same data as for the mixed bed, so the balance closes within 0.1 %. The setting `coke_heat` is not needed any more: every component has its own heat content |
| Hearth | metal at tapping temperature, slag 30 K hotter (Table 5: 30 K in both furnaces); FeO that is left is reduced by coke; Si, Mn, P and C of the metal; no oil cracking heat | gives the heat left for losses below the tuyeres: a result, not an input |
| Not with | the 1D model and the pages Validation and Details | these keep the data of 1967 |

**Result, *Burden flow and liquid* with the ore share of the page, the start setting** (`python scripts/validate_heat.py`, results/heat_comparison.csv). Nothing fitted.

|  | A 1967 | A corrected | A measured | D 1967 | D corrected | D measured |
|---|---|---|---|---|---|---|
| Heat of the tuyere gas [GJ/h] | 778 | 715 |  | 736 | 661 |  |
| Top gas, dry charge [C] | 347 | **267** | 209 | 333 | **259** | 209 |
| Top gas, typical moisture (assumed) [C] |  | **208** | 209 |  | **218** | 209 |
| CO2, dry [%] | 16.8 | **18.2** | 18.4 | 18.0 | 20.0 | 18.6 |
| CO, dry [%] | 25.7 | **22.5** | 23.6 | 25.7 | 21.8 | 23.6 |
| Gas utilisation CO [%] | 39.5 | **44.7** | 43.8 | 41.1 | 47.9 | 44.1 |
| Ore reduced at the tuyeres [%] | 92.5 | 90.7 |  | 95.2 | 93.7 |  |
| Left for the hearth [GJ/h] |  | -34 |  |  | -3 |  |
| All heat losses [GJ/h] |  | -4 | 11 (from the data) |  | 27 | 44 (from the data) |
| Cohesive zone on the axis [m] | 21.3-22.6 | 22.0-23.0 |  | 19.7-20.7 | 21.3-22.0 |  |
| Gas temperature against the curves of Figs. 6-7 [K] | 37 | 90 |  | 38 | 68 |  |

- **Better, against measured values**: top gas 50-58 C too hot instead of 124-138 C, and within 9 C with typical moisture; CO2 and gas utilisation of furnace A within 1 point; heat losses within 15-17 GJ/h (2 % of the heat in) of what the operating data of the journal leave.
- **Not better**: the gas utilisation of furnace D is 3.8 points too high, and the cohesive zone lies 0.8 (A) to 1.5 m (D) lower on the axis (corrected later that day, next paragraph).
- **Furnace A stays 34 GJ/h (5 % of the heat in) short below the tuyeres.** Most of it is in the data of the journal: they leave only 11 GJ/h for all losses, where Eq. (106) asks for 55. With calculated coke (list 3n) the balance closes completely.
- The flame temperature instead of 2200 K gives A 10 C more in the top gas, 7 GJ/h less missing and a cohesive zone 0.9 m higher.

**Coke gasification at its own speed: the cohesive zone (added Dec 26, 2026, start setting of the page *Model*).**

With the corrected heat data the cohesive zone lay about 1 m too low. Cause: above an assumed 1273 K coke gasified all CO2 and steam at once. That takes much heat in a thin layer and holds the burden near 1000 C. The switch was needed because Muchi (1967) prints k2 = 2.99x10^3; Yagi & Muchi (1970, p. 392) print 10^13 with the same other numbers. In Dec 23 tests 10^13 without the switch fitted the curves of 1967 worse, but that was with the heat data of 1967. With the corrected data it fits better. So with *Corrected* heat data gasification now follows the rate equations: R2 with 10^13, R6 as printed. Nothing is fitted.

|  | A switch | A rate equation | A reference | D switch | D rate equation | D reference |
|---|---|---|---|---|---|---|
| Cohesive zone on the axis [m] | 22.0-23.0 | **20.8-22.7** |  | 21.3-22.0 | **19.9-21.4** |  |
| Mean burden passes 1200 C at [m] | 23.7 | **23.1** | 22.8 (Muchi, calculated) | 23.9 | **23.1** | 23.6 (Muchi, calculated) |
| Gas temperature against Figs. 6-7 [K] | 90 | **53** |  | 68 | **47** |  |
| All heat losses [GJ/h] | -4 | **13** | 11 (operating data) | 27 | **38** | 44 (operating data) |
| Calculated coke rate, page settings [kg/t] | 510 | **490** | 467 (measured) | 604 | **590** | 556 (measured) |
| Top gas, dry charge [C] | 267 | 270 | 209 (measured) | 259 | 261 | 209 (measured) |
| Gas utilisation CO [%] | **44.7** | 47.5 | 43.8 (measured) | **47.9** | 49.9 | 44.1 (measured) |

- **Better**: position of the zone, gas temperature, heat losses and coke rate, in both furnaces. The heat missing below the tuyeres of furnace A falls from 34 to 19 GJ/h.
- **Worse** (improved later that day, next paragraph): the gas utilisation is 3.7 (A) and 5.8 points (D) too high, before 0.9 and 3.8; CO2 of furnace A 19.2 instead of 18.2 % (measured 18.4).
- The zone hardly depends on the uncertain constant: k2 = 10^12 to 10^14 moves its start by 0.6 m (A) and 0.8 m (D) in all. Rows of 0.1 m: 0.3 to 0.5 m lower; 16 columns: 0.2 (A) and 0.9 m (D) higher.
- **Shen et al. (2015)**: their case already used the rate equation, so nothing changes there. With corrected heat data its zone still starts at 19.3 m on the axis, journal 16.2 m; the reason is the heat that their map lacks (audit below). It is another furnace, so its depth is no target for A and D; its thickness, about 2.3 m, is closer to the new 1.9 and 1.5 m than to the old 1.0 and 0.8 m.
- The zone stays lower than the 18.5 m that the page showed for furnace A before Dec 26: that came with a gas that entered over the whole section and with about 19 % too much heat.
- The columns *corrected* of the other tables of this list are with the switch.

![Cohesive zone before and after](docs/figures/cohesive_zone_gasification.png)

Measured or calculated by the journal: see the column. Zones without the switch: `python scripts/validate_heat.py`, results/heat_comparison.csv, rows *rate equation*.

**Gas utilisation: the gas of the hearth and a slower water-gas shift (added Dec 26, 2026).** The next paragraph adds the shift on the ore; "now" is before it.

The gas utilisation was too high for two reasons. (1) 6 to 8 % of the ore oxygen reaches the hearth as FeO and is reduced by coke there. The balance charged heat and carbon for it, but its CO, and that from Si, Mn and P, never entered the gas: 471 (A) and 328 kmol/h (D), 5 to 10 % of all CO and CO2. (2) CO + H2O = CO2 + H2 was always at equilibrium (Muchi 1967). At the cold top that turns nearly all steam into H2 and makes CO2 from CO. Measured H2 in furnace A says otherwise. With *Corrected* heat data the CO of the hearth now joins the gas, and the shift follows the rate equation of Yagi & Muchi (1970, p. 181, Eqs. 6-8). Nothing is fitted.

|  | A before | A + hearth gas | A + slow shift (now) | A measured | D before | D + hearth gas | D + slow shift (now) | D measured |
|---|---|---|---|---|---|---|---|---|
| Gas utilisation CO [%] | 47.5 | 46.5 | **41.8** | 43.8 | 49.9 | 49.4 | **47.1** | 44.1 |
| CO, dry [%] | 21.2 | 22.5 | 25.0 | 23.6 | 20.8 | 21.6 | **22.8** | 23.6 |
| CO2, dry [%] | 19.2 | 19.6 | **17.9** | 18.4 | 20.7 | 21.1 | **20.3** | 18.6 |
| H2, dry [%] | 5.8 | 5.6 | **4.1** | 4.4 | 2.8 | 2.7 | 1.9 | 2.9 |
| All heat losses [GJ/h] | 13 | 25 | 17 | 11 (data) | 38 | 48 | **45** | 44 (data) |
| Calculated coke rate, page settings [kg/t] | 490 | 478 | **485** | 467 | 590 | 576 | **579** | 556 |
| Gas temperature against Figs. 6-7 [K] | 53 | 26 | **31** |  | 47 | 45 | 44 |  |
| Mean burden passes 1200 C at [m] | 23.1 | 22.6 | **22.7** | 22.8 (Muchi) | 23.1 | 22.5 | 22.6 | 23.6 (Muchi) |
| Cohesive zone on the axis [m] | 20.8-22.7 | 19.7-21.5 | 19.9-21.7 |  | 19.9-21.4 | 18.9-20.4 | 19.1-20.6 |  |
| Top gas, dry charge [C] | 270 | 287 | 272 | 209 | 261 | 273 | 266 | 209 |

- **Better**: the error of the gas utilisation falls from 3.7 to 2.0 points (A, now too low) and from 5.8 to 3.0 (D). Coke rate and, for furnace A, H2, gas temperature and depth of the zone also come closer. The oxygen of the whole furnace now closes with the top gas alone (within 1 %, `tests/test_heat.py`).
- **Not better**: H2 of furnace D is 1.0 point too low (before 0.1), CO of furnace A 1.4 points too high (before 2.4 too low), heat losses of A 17 instead of 13 GJ/h (data 11), top gas 2 to 5 C hotter, CO2 in the top gas of D 10.5 instead of 8.8 % above the measured value. The burden of furnace D reaches 1200 C 1.0 m higher than in the curve of Muchi, before 0.5 m.
- **Furnace D cannot reach 44.1 % with its own charge**: the element balance of the charge and blast in the journal (list 7) gives 47.3 % (A 44.0 %). So most of what is left there is in the data of the journal.
- **ASSUMED**: the CO of the hearth enters with the gas of the tuyeres, at tapping temperature; Si, Mn and P by the metal analysis of the furnace file. The rate equation of the shift was measured without ore; iron oxides speed the shift up (seen from 400-450 C on, list 3j), so the truth probably lies between the two settings.
- Results marked *rate equation* in results/heat_comparison.csv are before, *hearth gas* and *slow shift* after. The case of Shen et al. (2015), the heat data of 1967 and the pages *Validation*, *Design* and *Details* do not change.

**Water-gas shift on the ore (added Dec 26, 2026, start setting of the page *Model*).**

The rate equation of 1970 was measured without ore, but iron and its oxides speed CO + H2O = CO2 + H2 up. Two rates are now added to it (`shift="ore"`, `kinetics_vec.shift_on_ore`): on metallic iron k = 3.76e-4 exp(-52460/RT) mol/(m3 s Pa2) times the share of metal (Murayama et al., Tetsu-to-Hagane 78 (1992) 998, as cited by Kashiwaya & Ishii, ISIJ Int. 59 (2019) No. 4), and on the oxides 2.683e5 exp(-112000/RT) (magnetite) and 4.56e3 exp(-88000/RT) mol/(kg s bar2) (hematite) (Hamadeh et al., Materials 11 (2018) 1865, Table 3). Nothing is fitted.

|  | A before | A now | A measured | D before | D now | D measured |
|---|---|---|---|---|---|---|
| Gas utilisation CO [%] | 41.8 | **44.2** | 43.8 | 47.1 | 48.3 | 44.1 |
| CO, dry [%] | 25.0 | **23.8** | 23.6 | 22.8 | 22.2 | 23.6 |
| CO2, dry [%] | 17.9 | 18.8 | 18.4 | 20.3 | 20.7 | 18.6 |
| H2, dry [%] | 4.1 | 4.7 | 4.4 | 1.9 | **2.3** | 2.9 |
| Calculated coke rate, page settings [kg/t] | 485 | **479** | 467 | 579 | **577** | 556 |
| All heat losses [GJ/h] | 17 | 23 | 11 (data) | 45 | 47 | 44 (data) |
| Gas temperature against Figs. 6-7 [K] | 31 | **28** |  | 44 | 46 |  |
| Mean burden passes 1200 C at [m] | 22.7 | 22.6 | 22.8 (Muchi) | 22.6 | 22.5 | 23.6 (Muchi) |
| Top gas, dry charge [C] | 272 | 277 | 209 | 266 | 269 | 209 |

- **Better**: gas utilisation and CO of furnace A, H2 of furnace D (error 1.0 -> 0.6 points) and the coke rate of both.
- **Worse**: gas utilisation of furnace D (error 3.0 -> 4.2 points; the charge data of the journal give 47.3 %), its CO2 in kg/t (+10.5 -> +13.0 %) and heat losses of furnace A (6 -> 12 GJ/h above the data). H2 of A is now 0.3 points too high instead of 0.3 too low.
- **H2 of furnace D cannot reach 2.9 %**: equilibrium everywhere gives 2.7 %, which is nearly all hydrogen of its blast. The rest is hydrogen that the calculation does not have, such as volatile matter of the coke or moisture (not checked).
- **Test against a pellet bed** (`python scripts/shift_lab_check.py`): Kemppainen et al., ISIJ Int. 54 (2014) 801, 500 C, magnetite pellets. Measured: 4 to 6 % H2, nearly equilibrium (5.6 %) after 5 to 10 cm. The model gives 0.4 % after 5 cm and 1.2 % after 15 cm, the gas alone 0.0 %. The oxide rate would have to be 10 to 25 times faster. An empty tube also made 1 to 2 % H2 there, so its wall took part. It is kept as published.
- **If the oxides were 25 times faster** (`R7: ore: oxides: 25`): gas utilisation 45.2 % (A) and 48.8 % (D), H2 5.1 and 2.4 %. So the uncertain rate moves the gas utilisation by about 1 point.
- **ASSUMED**: the oxide rate of magnetite also holds for wustite; the pressures of Table 3 are in bar, as in the list of symbols there; all pellets, sinter and lump ore alike. Only the citing papers were read for the iron rate, not Murayama et al. itself.
- Rows *slow shift* (before) and *page* (now) in results/heat_comparison.csv. The case of Shen et al. (2015), the heat data of 1967 and the pages *Validation*, *Design* and *Details* do not change.

**Against Shen et al. (2015)** (`python scripts/validate_heat.py --shen`, results/heat_comparison_shen2015.csv). The data of 1967 fit the maps better; the furnace gets 228 K colder on average with the corrected data. The heat exchange of the liquid, the one fitted value, does not help: 0.005 and 1 give 17.3 and 19.6 %.

| Error, % of the journal's range | Flow and liquid, 1967 | Flow and liquid, corrected | Settings of the journal, 1967 | Settings of the journal, corrected |
|---|---|---|---|---|
| Solid temperature | 6.1 | 20.5 | 11.9 | 15.6 |
| CO | 21.0 | 13.4 | 26.6 | 18.1 |
| Gas utilisation | 8.8 | 10.3 | 14.3 | 9.7 |
| Reduction | 7.2 | 17.4 | 7.3 | 11.2 |
| Coke | 3.2 | 21.8 | 13.1 | 17.7 |
| Iron oxides | 6.8 | 18.9 | 13.4 | 15.6 |
| **Mean** | **8.9** | **17.1** | **14.4** | **14.7** |

**Why the curves of the journals fit worse.** The furnace states that agree with them need more heat than the gas brings. Audit of the states calculated with the data of 1967, with the corrected heat contents (`--audit`):

| Furnace | Heat the tuyere gas really brings [GJ/h] | Missing [GJ/h] |
|---|---|---|
| Muchi (1967), A | 654 | 142 |
| Muchi (1967), D | 617 | 124 |
| Shen et al. (2015) | 298 | 37 |

So no other setting can give both: right heat and these temperatures. The curves of both journals are calculated, not measured; for Shen et al. (2015) the audit is of our result, 99 K from their map, because their heat data are not printed. Only measured temperatures inside a furnace can settle it.

**Result, 2D, mixed bed, even burden** (`python scripts/validate_heat.py`, results/heat_comparison.csv). *Heat only*: corrected heat data with the ore particles of 1967. Measured: Table 1.

|  | A 1967 | A heat only | A corrected | A measured | D 1967 | D heat only | D corrected | D measured |
|---|---|---|---|---|---|---|---|---|
| Heat of the tuyere gas [GJ/h] | 778 | 654 | 654 |  | 736 | 617 | 617 |  |
| Top gas [C] | 343 | 242 | **252** | 209 | 326 | 241 | **249** | 209 |
| CO2, dry [%] | 17.2 | 15.4 | 18.4 | 18.4 | 18.6 | 16.8 | 20.2 | 18.6 |
| CO, dry [%] | 25.5 | 24.5 | 21.5 | 23.6 | 25.1 | 25.1 | 21.3 | 23.6 |
| Gas utilisation CO [%] | 40.3 | 38.6 | 46.1 | 43.8 | 42.5 | 40.1 | 48.8 | 44.1 |
| Ore reduced at the tuyeres [%] | 94.7 | 75.5 | 85.1 |  | 97.3 | 83.2 | 91.9 |  |
| Burden at the tuyeres [C] | 1656 | 1455 | 1499 |  | 1749 | 1503 | 1589 |  |
| All heat losses [GJ/h] |  | -52 | 3 | 11 (from the data) |  | -24 | 35 | 44 (from the data) |
| Gas temperature against Figs. 6-7 [K] | 28 | 122 | 108 |  | 26 | 106 | 95 |  |

![Corrected heat data](docs/figures/app_heat.png)

- **Better**: the top gas is 43 and 40 C too hot instead of 134 and 117 C. With typical moisture (list 3j, assumed values) it is 193 and 209 C. The CO2 of furnace A agrees with the measurement. The heat losses agree within about 10 GJ/h with those that the operating data of the journal leave without any model.
- **Not better**: gas utilisation of furnace D is 4.7 points too high (before 1.6 too low), and CO is about 2 points too low in both. The temperature curves of Figs. 6-7 fit worse, 108 and 95 K instead of 28 and 26 K; those curves were calculated with the heat data of 1967, not measured, so they cannot decide which data are right.
- **The heat data alone are not enough** (column heat only): the ore size fitted in 1967 mode had made up for the surplus heat.
- 6 to 15 % of the ore oxygen reaches the hearth as FeO. The balance of the whole furnace charges the heat and the carbon for it.
- Eq. (106) asks for heat losses of 55 (A) and 60 GJ/h (D), more than the operating data leave. So the balance of furnace A is about 30 GJ/h short below the tuyeres (4 % of the heat in), and a small negative rest on the page is within the accuracy of the data.

**3m. Energy use and CO2 (`bfmodel/energy.py`, page Model, tab *Energy and CO2*, Dec 25, 2026)**

For the blast furnace only (yann): no coke making, sintering, stove losses, oxygen making or electricity. Per t of hot metal. No result of the models changes.

| Item | Choice | Reason |
|---|---|---|
| Source of the numbers | element balance of the inputs (list 7, computed mode) | It counts the coke, coal and oil that are charged. The 2D model burns coke by blast and reactions, not by t/h charged (list 3e); its CO2 stands beside it for comparison |
| CO2 in top gas | the CO2 that leaves the furnace | direct result |
| CO2 if the CO is burnt too | carbon in - hot metal - dust, times 44/12 | Carbon balance as in IPCC (2006), Vol. 3, Ch. 4, Eq. (4.9). The CO becomes CO2 where the gas is burnt, also in the stoves, so their fuel is not counted a second time. **ASSUMED**: all of it is burnt; the carbon of hot metal and dust is not |
| Energy in | coke carbon x 32.8 MJ/kg (heat of C -> CO2), coal by its analysis, oil 40.4 MJ/kg, hot blast above 25 C | Coal: gross value of the furnace file less the evaporation of its water. Oil: IPCC (2006), Vol. 2, Table 1.2, residual fuel oil, **ASSUMED** for this oil; the journal gives only C and H |
| Left in top gas | CO 283.0 and H2 241.8 MJ/kmol | All hydrogen counts as H2 (list 7), so this is slightly too high. The sensible heat of the gas is not credited |
| Net energy use | energy in - left in top gas | the energy the furnace itself takes up: reduction, carbon of the metal, heat of metal and slag, losses |
| Measured CO2 of the journal | Table 4: gas analysis and hot metal observed; gas flow from the N2 of the blast | The observed column is given here without its own gas flow |

**CO2 against the journal** [kg/t hot metal] (`python scripts/validate_co2.py`; difference from the measured value in brackets)

| | A, in top gas | A, CO burnt too | D, in top gas | D, CO burnt too |
|---|---|---|---|---|
| Journal, measured | 646 | 1475 | 716 | 1624 |
| Journal, calculated | 667 (+3.2 %) | 1533 (+4.0 %) | 768 (+7.2 %) | 1636 (+0.7 %) |
| Element balance | 673 (+4.2 %) | 1529 (+3.7 %) | 780 (+8.9 %) | 1648 (+1.4 %) |
| 2D model | 604 (-6.4 %) | 1540 (+4.5 %) | 711 (-0.7 %) | 1737 (+6.9 %) |
| 2D model, corrected heat data | 673 (+4.3 %) | 1512 (+2.6 %) | 809 (+13.0 %) | 1671 (+2.9 %) |

- Energy A / D [GJ/t]: in 17.7 / 17.9, left in top gas 6.6 / 6.2, net 11.0 / 11.6.
- The element balance uses the same charge as the journal, so its agreement tests the arithmetic more than a prediction. The 2D rows are the test of the model.
- For A the measured charge alone gives 1531 kg/t and the measured gas 1475: the data of the journal differ by 4 % among themselves (D 1629 and 1624).
- Independent check: heat of reduction, carbon of metal and dust, limestone, Si, and heat of metal, slag and top gas add up to 95 to 101 % of the net energy (`tests/test_energy.py`). The rest is heat loss.
- The IPCC (2006) default for blast furnace iron, 1350 kg/t (Vol. 3, Table 4.1), is an average of plants and is shown only for orientation.
- **Limit**: the blast sets how much oxygen there is. More coke with the same blast makes more CO instead of CO2, so CO2 in the top gas and net energy *fall* (A, +5 t/h coke: 673 -> 560 kg/t, 11.0 -> 10.6 GJ/t) while energy in and total CO2 rise. The tab warns when coke, blast and ore do not fit together; then only energy in and total CO2 can be compared.
- With *One ore (1967)* sinter and pellet have the same analysis, so exchanging them changes nothing here. Use *Separate ores* for that.

![Energy and CO2](docs/figures/app_energy_co2.png)

**3n. Coke rate from the 2D model (`bfmodel/cokerate.py`, page Model, setting *Coke and blast: Calculated*, Dec 25, 2026)**

Optional; the start setting keeps the coke and blast that are typed in, and all earlier results stay as they were. Before, the 2D model burnt coke by blast and reactions, whatever t/h was typed in, so carbon and heat balance were not tied to each other. Now the ore, limestone, coal, oil and the condition of the blast are given, and the 2D model is run again with other coke and blast until **both** balances close:

- Carbon: coke + fuel - hot metal - dust = carbon burnt by the blast + carbon used by the reactions of the 2D run + carbon for the FeO left at the tuyeres + carbon for Si, Mn and P.
- Heat: the balance of the whole furnace (list 3l) leaves exactly the given heat losses.

| Item | Choice | Reason |
|---|---|---|
| Unknowns | coke [t/h] and dry blast [Nm3/min]; the ore stays | Two balances give two unknowns. The coke rate is per t of hot metal, and the ore sets the hot metal. The coke and blast typed in are not used, not even as a first guess |
| Heat losses, wall and hearth | input; start value Eq. (106) of Muchi (1967): A 55, D 60 GJ/h | **ASSUMED** for any other furnace: replace with cooling water data. 10 GJ/h more costs 6 kg/t |
| Coke gasification | rate equations (list 3l) | since Dec 26, 2026; before, all CO2 at once above 1273 K |
| Heat data | always *Corrected* (list 3l) | With the data of 1967 the tuyere gas brings about 19 % too much heat, so the furnace would seem to need too little coke |
| Water of the charge | its evaporation is in the heat balance (list 3j) | The coke for a wet charge is therefore included |
| Not included | cracking heat of oil, heat of slag formation, burnout of coal below 100 % | no data in the journal |
| Search | Newton steps, Jacobian corrected after every run (Broyden), each run starts from the one before; ends when both balances are within 0.05 % | 3 to 5 runs, about 30 s. A run from the beginning with the result gives the same balances (`tests/test_cokerate.py`), so the way there does not matter: about 0.3 kg/t |
| Not with | 1D model, pages Validation and Details | as list 3l |

**Against the measured coke rate** (`python scripts/validate_coke_rate.py`, results/coke_rate.csv). Nothing is fitted.

| | A coke [kg/t] | A blast [Nm3/t] | D coke [kg/t] | D blast [Nm3/t] |
|---|---|---|---|---|
| Measured, Muchi (1967) | 467 | 1212 | 556 | 1364 |
| Calculated, even burden, losses Eq. (106) | **466 (-0.2 %)** | 1256 (+3.6 %) | **567 (+1.9 %)** | 1387 (+1.7 %) |
| Calculated, even burden, losses that the operating data leave (A 11, D 44 GJ/h) | 445 (-4.7 %) | 1157 (-4.6 %) | 559 (+0.6 %) | 1348 (-1.2 %) |
| Calculated, ore share of the page Model, Eq. (106) | 476 (+2.0 %) | 1282 (+5.8 %) | 574 (+3.3 %) | 1406 (+3.1 %) |
| The same with *Burden flow and liquid*, the start setting | 479 (+2.6 %) | 1292 (+6.5 %) | 577 (+3.7 %) | 1414 (+3.6 %) |

**Effect of the inputs**, furnace A, ore share of the page Model:

| Change | Coke, model | Literature |
|---|---|---|
| Hot blast + 100 K | -5.3 kg/t (-1.1 %) | -2.8 % (Kornilov et al., J. Chem. Technol. Metall. 61 (2026) 887) |
| Blast moisture + 10 g/Nm3 | +5.0 kg/t | no value found that we could check |
| Heat losses + 10 GJ/h (2.8 MW) | +6.3 kg/t (+1.3 %) | +0.6 % (same paper, 0.21 % per MW; another furnace size) |
| Oil 52 kg/t instead of none | 1.68 kg coke per kg oil | 1.17 (Geerdes, cited by Suopajarvi et al., Resources 2 (2013) 58) |
| Coal 103 kg/t instead of nothing | 1.26 kg coke per kg coal | below 1.0 (Ariyama, cited in the same paper) |
| Typical moisture of the charge, 56 kg water/t | +0.6 kg/t, top gas 291 -> 236 C | no value found that we could check |

- **Good**: the level agrees within 2 % with an even burden, and the difference between them (D needs 22 % more than A, measured 19 %) is nearly met. With all CO2 gasified at once above 1273 K, as until Dec 26, 2026, it was 7 % in both.
- **Weak: oil and coal replace too much coke.** Without them the gas holds less hydrogen, and the gas use in the model falls from 44 to 41 %. The model seems to overrate how much hydrogen helps the reduction; the missing cracking heat of oil adds a little. Do not use the calculated coke rate to judge how much PCI pays.
- **Weak: the hot blast saves too little.** A hotter blast needs less blast, so less gas is left to reduce the ore, and that takes back much of the gain in the model.
- **A wet charge costs hardly any coke**, because the water evaporates at the top with heat that the top gas would carry away anyway. That holds while the top gas stays hot enough (it was 291 C); the calculation does not include the higher heat need of a furnace that dries too slowly.
- With the equations of Shen et al. (2015) furnace A comes to 469 kg/t, with sloping layers to 569 (that one still with the 1273 K switch): the choice of equations matters more than any of the inputs above. The close agreement of the first is not a proof; it was not tested on furnace D.
- Coke and CO2 of the element balance and of the 2D model now belong to the same furnace state (total CO2 within 3 %).

![Calculated coke rate](docs/figures/app_coke_rate.png)

**3o. Iron reduced directly by carbon (`bfmodel/directreduction.py`, page Model, tab *Heat balance*, Dec 25, 2026)**

How much of the iron is reduced directly by carbon, and what that does to the energy balance. Only a new way to read the results: no result of the models changes. Works with every setting of the page.

| Item | Choice | Reason |
|---|---|---|
| Basis | kmol of iron whose last oxygen (FeO to Fe) goes to carbon, per kmol of iron in the ore, hearth included | This is what the heat of the reaction follows. The rd of the zones counts ore oxygen, above the tuyeres only, and is therefore lower (A 0.42 against 68 % of the iron with the heat data of 1967) |
| Direct routes | CO2 or H2O of the reduction gasified again by coke (R2, R6, less the CO2 of the limestone); molten FeO on coke (R3); FeO left at tuyere level, reduced in the hearth | Same split as for the zones, plus the hearth. FeO left is assumed to be reduced by carbon completely: no FeO in the slag |
| One direct O = one Fe | carbon takes oxygen only from FeO | **ASSUMED**; at most 1 % of the direct oxygen comes from cells where the ore is still Fe2O3 or Fe3O4 (test) |
| Indirect, CO or H2 | the rest of the iron, shared as R1 and R5 share the reduction of FeO | result of the model |
| Heat | 25 C, standard heats of formation (list 3l): direct +161.5, by CO -11.0, by H2 +30.2 MJ/kmol Fe | The same in both settings of the heat data, so it differs from the reaction table of the page |

**Effect on heat and coke**, 2D model with calculated coke rate (list 3n), even burden, heat losses of Eq. (106) (`python scripts/validate_direct_reduction.py`, results/direct_reduction.csv):

| Furnace, ore | Iron reduced directly | Heat of direct reduction [GJ/t] | Burning + hot blast [GJ/t] | Top gas [GJ/t] | Coke [kg/t] |
|---|---|---|---|---|---|
| A, 2 x more reducible | 46 % | 1.25 | 4.43 | 0.61 | 457 |
| **A, base** | **54 %** | **1.46** | **4.77** | **0.69** | **500** |
| A, 2 x less reducible | 69 % | 1.86 | 5.45 | 0.87 | 585 |
| D, 2 x more reducible | 40 % | 1.14 | 4.62 | 0.61 | 561 |
| **D, base** | **45 %** | **1.29** | **4.86** | **0.67** | **595** |
| D, 2 x less reducible | 56 % | 1.60 | 5.39 | 0.81 | 666 |

- This table and the points below keep the 1273 K switch. With the rate equations of list 3l the base cases gave 50 % and 480 kg/t (A) and 43 % and 583 kg/t (D), before the gas of the hearth was added.
- **10 % more of the iron reduced directly costs 57 (A) to 66 (D) kg of coke and 0.45 to 0.48 GJ per t of hot metal.** The reaction itself is 0.27 to 0.28 GJ of that; most of the rest leaves with more and hotter top gas.
- The share is a result, not an input. It was moved here by the reducibility of the ore, so the gas utilisation moves with it (A 53 to 32 %): the slope is not the effect of the share alone.
- The assumed temperature above which coke gasifies all CO2 (1273 K) matters less: 1173 to 1373 K gives 55 to 52 % and 512 to 491 kg/t for A.
- With the heat data of 1967 the share is higher (68 and 59 % for A and D, 71 % for A with the ore share of the page) than with the corrected data and calculated coke (54 and 45 %).
- Literature: about 45 % typical in China with 399 kg of carbon per t, 35 to 40 % the practical minimum with 343 to 361 kg/t (Processes 13 (2025) 1702); 49.5 % for an all-coke furnace (High Temp. Mater. Processes 39 (2020), doi:10.1515/htmp-2020-0031). The slope is close to ours. We could not confirm whether these count iron or oxygen, so the level is no strict test. No measured share exists for furnaces A and D.

![Direct reduction, heat and coke rate](docs/figures/direct_reduction_vs_heat.png)

![Tab Heat balance](docs/figures/app_direct_reduction.png)

**3p. Figures of a running furnace (`bfmodel/production.py`, page Model, tab *Production*, Dec 25, 2026)**

What a plant works out from its weights, its blast and its top gas analysis: where every element goes, the blast that really enters, the use of heat, carbon and hydrogen. No result of the 1D and 2D
models changes. Two columns: the measured top gas (typed in; start values of Muchi (1967): Table 4 observed, 209 C from Table 1) and the top gas of the 2D model.

| Item | Choice | Reason |
|---|---|---|
| Top gas volume | carbon charged - hot metal - dust = CO + CO2 of the gas | nothing else holds carbon; CH4 is not counted |
| Blast that enters | N2 of that volume - N2 of the coal, divided by the N2 share of the blast; N2 of the gas = 100 - CO - CO2 - H2 | N2 does not react. Leakage = 1 - this blast / blast of the blower. No N2 in coke and no nitrogen blown elsewhere (**ASSUMED**: bell or hopper nitrogen would hide leakage) |
| Hydrogen use | H2 of blast moisture, oil and coal that is not in the dry gas has become H2O | hydrogen balance; H2 from coke is not counted |
| Heat used | (heat in - top gas - heat losses) / heat in | Definition of the Chinese heat balance, effective heat / heat in; about 90 % when all oxides count as split into their elements, as here (encyclopedia of the China Association for Science and Technology, kepuchina.cn, "高炉热量有效利用系数"; **no journal read for it**). Left empty if the heat in does not cover the needs |
| Heat of the carbon used | heat the oxidised carbon gave / heat if all of it became CO2 = 0.281 + 0.719 x CO2 share | heats of formation (list 3l); CO2 of the limestone left out. **No source read**: definition written out here |
| Heat balance | first and last state of every material, above 25 C. In: carbon to CO and CO2, hydrogen to H2O, hot blast, charge. Out: iron oxides, Si, Mn, P and C of the metal, limestone, steam, coal, metal, slag, drying, top gas; the rest is heat loss | the path inside the furnace does not matter, so the 2D model is not needed. Data of list 3l; ore FeO as Fe3O4 (list 3k); slag 30 K hotter than the metal (Muchi 1967, Table 5) |
| Left out | cracking heat of oil, heat of the dust, sulphur, heat of slag formation | small or no data; they end up in the heat losses |
| Iron in the slag | typed in as FeO in slag (page Model, *Hot metal and sulphur*), start value 0 | the journal does not analyse it. Example: 0.41 %, Song et al., *High Temp. Mater. Processes* 39 (2020) 10, Table 4. Changes hot metal and slag of the element balance only; the 2D model and the calculated coke rate still reduce all iron |
| Dust | fixed amount and analysis of the journal | list 7, item 9 |

**Result with the measured gas of the journal** (`python scripts/validate_production.py`, results/production.csv):

| | Blast given [Nm3/min] | Blast from the gas | Leakage | Heat used | Heat of the carbon used | Hydrogen use | Heat losses |
|---|---|---|---|---|---|---|---|
| Furnace A | 2942 | 3054 | -3.8 % | 90.0 % | 58.7 % | 22 % | 5.3 % of the heat in |
| Furnace D | 2837 | 2844 | -0.2 % | 92.1 % | 58.7 % | 5.5 % | 3.0 % |

- **The journal data show no leakage.** A negative value means the gas analysis, blast and coke do not fit exactly.
- **Good: the heat closes with 3 to 5 % losses** without any fitting, and the heat used is near the 90 % of the source.
- **How exact it is**: 0.5 points more CO or CO2 raise the leakage by 2 points, 1 % more coke lowers it by 1 point, 0.5 points H2 change it by 1 point. So a leakage below about 3 % cannot be told from zero.
- **Hydrogen use is weak**: 0.5 points H2 change it by 9 points (A) and about 16 (D). The 2D model gives only 1 to 3 %. For A that is too low against the 22 % of the measured gas; for D the measurement is too uncertain to tell.
- With the gas of the 2D model and the heat data of 1967, 77 GJ/h are missing in A: the heat from nowhere of list 3l, seen from outside.
- Charge at 25 C instead of 178 C (Table 6) raises the heat used to 92.3 % (A) and 94.7 % (D) and leaves 2.9 and 0.3 % for losses.

![Tab Production](docs/figures/app_production.png)

**3q. What moves the coke rate (`bfmodel/cokefactors.py`, page Model, tab *Coke rate*, Dec 25, 2026)**

One factor is changed at a time and coke and blast are solved again (list 3n). The page shows the start case of furnace A from results/coke_factors.csv; with *Coke and blast: Calculated* a button does the same for the inputs typed in (about 3 to 4 minutes). No other result changes.

| Factor | How it is changed | Reason |
|---|---|---|
| Fe of the ore | + 1 point Fe as Fe2O3, taken from SiO2 and Al2O3 in their ratio; limestone follows so that slag CaO/SiO2 stays | richer ore brings less acid gangue and needs less flux |
| Slag | + 100 kg/t with the CaO, SiO2, Al2O3 and MgO shares of the slag, mixed into the ore; limestone stays | only the slag itself, without extra raw stone |
| Raw limestone | + 50 kg/t instead of the same CaO (and SiO2) in the ore | only the carbonate, slag stays the same. With separate ores the CaO comes from each ore in proportion to what it holds |
| Ash of the coke | + 1 point instead of carbon, SiO2 and Al2O3; limestone follows | the coke rate counts kg of coke, so less carbon in it also counts |
| Si of the hot metal | + 0.1 point with everything else the same (**ASSUMED**; in the other rows Si follows from ash and flame temperature) | separates the effect of Si itself |
| All others | hot blast, blast moisture, oxygen, top pressure, heat losses and coal as on the page | |

**Result**, ore share of the page Model (`python scripts/compare_coke_factors.py`). Base case A 476, D 574 kg/t; change of the coke rate in kg/t:

| Factor | Furnace A | Furnace D | Rule of thumb |
|---|---|---|---|
| Coal (PCI) + 20 kg/t | -24.2 (-5.1 %) | -24.5 (-4.3 %) | -18 to -20 |
| Raw limestone + 50 kg/t | +16.5 (+3.5 %) | +14.8 (+2.6 %) | +12 to +16 |
| Fe of the ore + 1 point | -13.7 (-2.9 %) | -14.2 (-2.5 %) | -0.8 to -1.2 % |
| Ash of the coke + 1 point | +10.8 (+2.3 %) | +11.4 (+2.0 %) | +1 to +1.5 % |
| Slag + 100 kg/t | +9.1 (+1.9 %) | +9.5 (+1.6 %) | +20 |
| Added oxygen + 1 point | +7.1 (+1.5 %) | +8.4 (+1.5 %) | no number found |
| Hot blast + 100 C | -5.3 (-1.1 %) | -4.0 (-0.7 %) | -2 to -2.8 % |
| Heat losses + 10 GJ/h | +6.3 (+1.3 %) | +6.2 (+1.1 %) | +0.6 % |
| Blast moisture + 10 g/Nm3 | +5.0 (+1.1 %) | +3.5 (+0.6 %) | no number found |
| Si of the hot metal + 0.1 point | +2.9 (+0.6 %) | +2.0 (+0.3 %) | +0.5 to +1.5 % |
| Top pressure + 0.1 kg/cm2 | 0 | 0 | -0.1 % |

Rules of thumb (`data/coke_factors.yaml`): S. K. Sarna, IspatGuru, "Factors affecting coke rate in a blast furnace" (web article, not a journal); slag and limestone: Bhagat, Proc. EESI-2011, Ranchi (Astier: 100 kg slag about 20 kg coke, 100 kg CO2 of limestone about 75 kg; Bhilai: 4.6 % per 100 kg of limestone); hot blast 2.8 % and heat losses: Kornilov et al. (list 3n). They hold for other furnaces.

- **Good**: every factor with a published direction moves the coke rate that way, except the top pressure, which has no effect. Slag and Si come out lower than the rules, ash higher.
- **Fe of the ore looks 2 to 3 times too strong, mostly because of the limestone**: it falls by 38 kg/t in A, which alone explains about 13 of the 14 kg. With separate ores only 9 kg/t of raw limestone is charged, so there is hardly any to save (slag CaO/SiO2 then rises to 1.44), and 1 point Fe saves 1.1 %, as the rule says.
- **Weak: raw limestone counts up to 40 % too much, coal about 20 % too much, the hot blast half as much as it should or less** (list 3n).
- **Oxygen raises the coke rate by 7 to 8 kg/t.** Less blast brings less heat, and the hotter flame puts more Si into the metal. No number was found to check it; without more coal this direction is possible, but it is not proven.
- **Top pressure has no effect**, because the reaction rates of 1967 are written for 1 atm (future work 15).
- **Direct reduction** is a result of the model, not an input: 10 % more of the iron costs 57 (A) to 66 kg/t (D), list 3o.
- The factors do not simply add up: each was changed alone.

![Tab Coke rate](docs/figures/app_coke_factors.png)

**3r. Design for a given hot metal (`bfmodel/design.py`, page Design, Dec 25, 2026)**

The page Model goes from the charge to the hot metal. The page Design goes the other way, as in the design column of the USTB lecture table (basis 1 t of hot metal): hot metal, materials, blast and slag CaO/SiO2 are given, the amounts are calculated. Only element and heat balances, no 2D model, so a result takes about 0.1 s. The other pages are unchanged.

| Calculated | From | Assumption |
|---|---|---|
| Ore | iron of the hot metal, the slag (FeO) and the dust, less the scrap | scrap is given (0 at the start) and counted as pure iron **ASSUMED**; the shares of sinter, lump ore and pellet are given |
| Limestone | slag CaO/SiO2 | none if the ores are already more basic; the page says so |
| Blast | carbon burnt at the tuyeres = coke + coal + oil - hot metal - dust - direct reduction of FeO, Si, Mn and P | all carbon that is left burns to CO at the tuyeres |
| Slag | CaO, SiO2, MgO, Al2O3 and the other analysed oxides that are left, and sulphur; same as (CaO charged - CaO of the dust) / CaO share of the slag | the part of the charge without an analysis (loss on ignition and others, 16 kg/t at the start) is left out |
| Element distribution | given share of Fe, Mn, P, V, Ti and Nb to the hot metal, the rest to the slag | table below **ASSUMED** |
| Top gas | what remains of C, O, N and H | hydrogen use is given, 30 % at the start (Yagi & Muchi 1970 use 20, 30 and 42 %) **ASSUMED** |
| Coke rate | heat balance (list 3p): the coke rate that leaves exactly the given heat losses | start values: losses 400 MJ/t, top gas 200 C, hot metal 1500 C **ASSUMED** |
| Check of r_d | the gas made below 950 C must be enough for the indirect reduction of FeO (Rist's limit): FeO/Fe equilibrium of `data/kinetics.yaml`, 29.5 % | 950 C, and hydrogen counted as CO **ASSUMED** |

r_d is the share of the iron, without the scrap, whose last oxygen goes to carbon, hearth included (as list 3o), 45 % at the start (typical value of Processes 13 (2025) 1702; that text does not say if it counts iron or oxygen). With *Coke rate: Typed in* the heat that is left shows if coke rate and r_d fit. Start values: `data/design.yaml`; they are typical values from different sources, not one real furnace.

**Element distribution** (second USTB slide, "Material balance calculation", added Dec 26, 2026). Share of the charged element, less the dust, that goes to the hot metal; every number can be changed on the page, and the tab *Elements* shows kg/t in charge, hot metal, slag, gas and dust:

| Element | To the hot metal | Source |
|---|---|---|
| Fe | 99.75 % | Wang et al., *Metals* 14 (2024) 465, Table A5 (patent CN102722652B: 99.4 %) |
| Mn | 50 % | same table |
| P | 100 % | same table |
| V | 86.7 % | furnace with V-Ti-Cr magnetite, *Metall. Res. Technol.* (2016) metal150121, only the abstract was read |
| Ti | 6.5 % | same furnace |
| Nb | 86.7 % | no value found, taken as V **ASSUMED** |
| S | given in the hot metal analysis | 5 % of the charged S goes to the top gas (Wang et al., Table A5), the rest to the slag |

V and Nb are 0 in the start ores and count only when V2O5 and Nb2O5 are typed into the ore table; S of the ores can be typed there too. They are shown in the slag as V2O5 and Nb2O5. The heat and carbon for reducing Ti, V and Nb are counted.

**Material balance table and diagrams** (third USTB slide, "Blast furnace material balance table", `bfmodel/flows.py`, added Dec 26, 2026). The tab *Material balance* lists ore, flux, scrap, coke, coal, oil and blast against hot metal, slag, dry gas, moisture in the gas, dust and the part without an analysis, with the absolute and relative error. *Through the furnace* is the same diagram as on the page Model, in kg/t. *Material to product* shows which material ends in which product:

- An element that several materials bring is shared in proportion to what each brings **ASSUMED**. The carbon of the hot metal comes from coke, coal and oil in this way; the carbon of the limestone goes to the gas.
- Dust: its carbon comes from the coke, the rest from the ores **ASSUMED**. The FeO of the slag comes from the ores, all scrap goes to the hot metal.
- **The error is 0 % by construction**, because gas and slag are what remains of the elements. The slide asks for less than 0.1 % from software. It proves only that nothing was lost. The measured products of Muchi (1967) give -0.7 % (A) and -1.5 % (D).
- 100 kg/t of scrap saves about 170 kg ore and 26 kg coke per t at the start values. No plant data were found to check it.

**Result against the measured furnaces of Muchi (1967)** (`python scripts/validate_design.py`, results/design.csv). Nothing is fitted: r_d 45 % and hydrogen use 30 % as above, heat losses from Eq. (106), analyses and temperatures of the journal, no Fe and all Ti in the slag because the journal shows it so:

| Per t of hot metal | A calculated | A measured | D calculated | D measured |
|---|---|---|---|---|
| Coke rate (kg) | 424 (-9 %) | 467 | 571 (+3 %) | 556 |
| Dry blast (Nm3) | 1132 (-7 %) | 1212 | 1390 (+2 %) | 1364 |
| Ore (kg) | 1602 (-0.1 %) | 1604 | 1628 (+1 %) | 1612 |
| Limestone (kg) | 63 (-18 %) | 77 | 157 (+55 %) | 102 |
| Slag (kg) | 272 (-5 %) | 286 | 392 (+14 %) | 344 |
| CaO of the slag (%) | 39.6 | 39.5 | 44.2 | 43.4 |
| SiO2 of the slag (%) | 33.6 | 33.5 | 35.4 | 34.8 |

- **Good**: coke rate within 9 %, blast within 7 %. The measured coke rate needs r_d 54 % in A and 42 % in D; both are plausible.
- **Leaving out the part without an analysis is right for the slag**: its amount is off by 5 and 14 % instead of 11 and 27 %, and CaO, SiO2 and Al2O3 agree with the measured slag. The coke rate of A moved 1.5 points further away by this (it was 7 % too low), and 0.5 more by counting its scrap as metal. The page Model still counts that part as slag.
- **r_d decides most**: 5 points more or less change the coke rate by 24 kg/t (A) and 27 kg/t (D). Heat losses + 100 MJ/t cost 9 to 11 kg/t, top gas + 50 C 11 to 16 kg/t, hydrogen use 20 to 42 % under 4 kg/t.
- **Weak: slag and limestone of furnace D**. The slag of the design holds all SiO2 that is charged, and the limestone follows it. The journal's own analyses do not close for SiO2 in D (list 3k), so the measured slag is smaller.
- 150 instead of 100 kg/t of coal saves about 0.9 kg coke per kg coal.
- Hot metal Si and S are given, not calculated: the page does not check if this slag can remove the sulphur.
- Manganese ore and silica are not part of the design. For the comparison they are mixed into the ore.

![Page Design](docs/figures/app_design.png)

![Tab Material balance](docs/figures/app_design_balance.png)

![Material to product, with 50 kg/t of scrap](docs/figures/app_design_flows.png)

![Tab Elements](docs/figures/app_design_elements.png)

![Tab Coke rate and r_d](docs/figures/app_design_rd.png)

**4. Additions and interpretations of the paper's equations**

| Item | What the model does | Why |
|---|---|---|
| CO2 closure | R2 >= R1 + R4 where CO2 is used up | Printed k2 (Eq. 25, kept) is too slow at shaft temperatures; keeps CO2 >= 0 and C/O balances closed |
| H2O closure | R6 >= R5 where H2O is used up; w <= psi/F | Same for hydrogen |
| No re-oxidation | R1, R5, R4 >= 0 | Negative rates are not physical here |
| Water-gas shift R7 | with the corrected heat data of the page *Model* at its speed in the gas and on the ore (list 3l); else applied to CO, CO2, H2, H2O (`shift_mode: consistent`) | Keeps balances closed; `paper` mode uses Eq. 77 (H2 only) |
| Top boundary | T0 adjusted so gas reaches T_m at the tuyeres | Top-down integration is knife-edge sensitive to T0 |
| Equilibrium fractions | x_e = (x+y)/(1+K1), w_e = (w+v)/(1+K5) | Not written out in the paper |
| Heat of R1/R5 | chosen by f_s stage (0.111, 0.333) | As in the paper |
| Melting | R1 -> R3 at t = 1673 K; R5 off in the melt | As in the paper |
| Concentrations | 273/(22.4 t), 1 atm | As printed (`pressure_in_concentration` option) |

**5. Data read from the paper's figures**

Fig. 6 (furnace A): all curves traced from the pixels, one point per metre (about +/-0.1 m and +/-0.5% of axis span).
Fig. 7 (furnace D) likewise (about +/-0.15 m and +/-1%). The other points in `validation/*.csv` were read by eye. An earlier hand reading of
CO = 0.34 at 22 m in Fig. 7 came from a neighbouring curve (traced value 0.41).

**5b. Validation page (`data/validation.yaml`)**

| Item | Choice | Why |
|---|---|---|
| Grades | nRMSE < 10 % excellent, 10-20 % good, 20-30 % fair, > 30 % poor | Jamieson, Porter & Wilson, Field Crops Res. 27 (1991) 337-350: crop models, but the usual published classes for this error; the paper of Muchi gives no tolerance. The classes were taken from later papers that cite it. Used only for the counts in this README and the tests; since Dec 23, 2026 the page shows the errors without grade or limit (yann) |
| Within tolerance | good or better (< 20 %) | ASSUMED |
| Fewest points for a verdict | 4 | ASSUMED |
| Top gas H2, furnace A | 0.044 instead of 0.056, validation run only | Start of the journal's curve, observed value of Table 4 |

**6. Awaiting yann's approval (added Dec 18, 2026)**

| # | Assumption | Where |
|---|---|---|
| 1 | 2D: solution loss and coke + steam happen at once above solid t = 1273 K (`t_solution_loss`); with the corrected heat data of the page *Model* the rate equations are used instead (Dec 26, 2026) | lists 3b, 3l |
| 2 | Hearth and throat above the stock line are not modelled; they count only in the inner volume | list 3 |
| 3 | Operating data (blast, solids flow, burden) are not scaled when the geometry changes | list 3 |
| 4 | Wall loss Eq. 83 for other shapes uses Db = largest diameter and D1 = diameter at the tuyeres | list 3 |
| 5 | Shaft angle varied as in Yu et al. (2022): throat diameter follows, other sections fixed; operating data not scaled (they scale production with volume) | Furnace geometry |
| 6 | Tuyere zone: fixed coke temperature and eta, corrected Eq. 91, borrowed coal analysis, complete burnout | list 3f |
| 7 | Hot metal and slag: temperature follows the tuyere gas, Mn share constant, all P to the metal, all S from the coke, borrowed ash analyses; the optional modern data set; Si from the coke and coal ash at the flame temperature; S from equilibrium with carbon, 73 % reached | list 3g |
| 8 | Separate ores (optional): analyses, RI, porosity and size from different literature samples; one factor on k1 and k5 from the RI; same melting point and void for all ores | list 3i |
| 9 | Moisture of the charge (optional): typical values from the literature (sinter without a source), evaporation between 50 and 100 C burden temperature, steam does not react; coke for it only with a calculated coke rate (list 3n) | list 3j |
| 10 | Balance of each compound: FeO of the ores shown as Fe3O4, no iron in the slag, fixed dust | list 3k |
| 11 | Corrected heat data (start setting of the page Model since Dec 26, 2026): gas from the raceway at the flame temperature, ore number per m3 from volume and size instead of the printed N, FeO of the ore as charged, specific heats of 1970, melting evenly between 1473 and 1673 K, coke gasification by the rate equations with k2 of 1970, water-gas shift by its rate equations in the gas and on the ore, CO of the hearth enters with the gas of the tuyeres | list 3l |
| 12 | Energy and CO2: furnace only, all CO of the top gas counted as burnt in the total, heating value of the oil from IPCC, all hydrogen as H2 | list 3m |
| 13 | Calculated coke rate (optional): heat losses from Eq. (106) of Muchi (1967), ore given, coke and blast calculated, no cracking heat of oil | list 3n |
| 14 | Iron reduced directly (display only): carbon takes oxygen only from FeO; FeO left at the tuyeres is reduced completely by carbon in the hearth | list 3o |
| 15 | Production figures (display only): no nitrogen blown in besides the blast, FeO in slag 0 until typed in, definitions of heat and carbon use without a journal | list 3p |
| 16 | Factors on the coke rate (display only): how each factor is changed, Si raised with everything else the same, rules of thumb from a web article | list 3q |
| 17 | Page Design: start values from different sources (r_d 45 %, hydrogen use 30 %, heat losses 400 MJ/t), gas limit at 950 C with hydrogen counted as CO, element distribution (Nb as V), charge without an analysis left out of the slag, scrap as pure iron, elements shared in proportion in the diagram | list 3r |

Approved by yann on Dec 25, 2026: ore share across the radius of Shen et al. (2015) as start setting of the page *Model* (list 3e).

## Mass balance (neraca massa), Dec 2026

`bfmodel/massbalance.py` and the app tab **Mass balance** (Plotly Sankey + pies) build the overall
material balance of each furnace in t/h from the paper's own data: Muchi (1967) Table 3 (inputs and
W_P, W_S, W_D, alpha), Table 4 (top gas, hot metal, slag; calculated and observed), Table 5
(compositions of ore, coke, Mn ore, limestone, dust) and Table 1 (slag analysis, P and S in hot
metal, charge per day). All numbers are in the `mass_balance:` block of `data/furnace_*.yaml`, each
with its table. Elements are balanced too (Fe, C, O, N, H and the minor ones), with 22.4 Nm3/kmol.
Any gap is shown as its own node **Unaccounted (closure)**, so both sides read 100% and nothing is
hidden or forced.

| | B.F. (A) | B.F. (D) |
|---|---|---|
| Inputs / outputs [t/h], Table 4 calculated | 553.3 / 553.2 | 508.6 / 508.0 |
| Total closure | 99.97% | 99.89% |
| Closure with Table 4 observed outputs | 99.29% | 98.54% |
| Fe / C / N / O / H closure | 100.3 / 100.3 / 100.5 / 102.1 / 99.9% | 100.7 / 100.0 / 100.0 / 101.4 / 88.1% |

The minor elements (Si, Ca, Mg, Mn, Al, Ti) do not close (e.g. Al 153%, Ti 1%) because the paper
does not analyse the coke ash fully and the slag analysis of Table 1 covers only CaO, MgO, SiO2,
Al2O3 and S. They are shown in the element table for information; they carry little mass.

**Varying the inputs (computed outputs)**

In the app (tab Mass balance, panel *Vary the inputs*) or in the `mass_balance:` block you can change
the blast (rate, O2, moisture), coke, ore burden and its mix (sinter / lump ore / pellet, each with its
own analysis), limestone, Mn ore, silica, scrap, oil, **PCI** (coal analysis typed by the user) and the
hot metal analysis. Choose **Computed from the inputs**: the outputs then follow from element balances
(`compute(..., predicted=True)`, `scripts/run_mass_balance.py A --computed`):

- hot metal = (Fe in - Fe in dust) / Fe fraction of the hot metal analysis;
- slag = CaO, MgO, Al2O3, TiO2 from Ca, Mg, Al, Ti in (minus dust); SiO2 and MnO after the Si and Mn of the hot metal; plus the unanalysed part of the charge;
- top gas = remaining C, O and all N, H; CO and CO2 from the C and O balances; H2O = eta_H2 x H (default 0).

This closes at exactly 100 % for every element by construction. Check with the paper's inputs
(no fitting):

| | Hot metal [t/h] calc / Table 4 | Slag [t/h] | Top gas CO / CO2 / N2 | F0 [Nm3/h] |
|---|---|---|---|---|
| A | 145.8 / 145.8 | 50.1 / 49.0 | 0.237 / 0.186 / 0.520 vs 0.239 / 0.184 / 0.521 | 267,973 vs 268,900 |
| D | 123.6 / 124.3 | 49.5 / 48.8 | 0.222 / 0.200 / 0.548 vs 0.224 / 0.198 / 0.548 | 245,611 vs 245,300 |

**Slag basicity (basisitas)**

Basicity is not a free setting: it follows from the CaO, MgO, SiO2 and Al2O3 that are charged
(ore, coke ash, Mn ore, fluxes) minus the Si that goes into the hot metal. In practice it is
controlled with the flux rate. The tab shows B2 = CaO/SiO2, B3 = (CaO+MgO)/SiO2 and
B4 = (CaO+MgO)/(SiO2+Al2O3), and the panel *Target slag basicity* solves the limestone or dolomite
rate that gives a chosen B2 or B3 (`solve_flux`, root search on the computed balance; the Si in the
hot metal is taken into account through the fixed hot metal analysis).

| | Table 1 slag (paper) B2 / B3 / B4 | Computed from inputs B2 / B3 / B4 | Limestone for the Table 1 B2 (charged, Table 3) |
|---|---|---|---|
| A | 1.18 / 1.31 / 0.89 | 1.24 / 1.40 / 1.02 | 9.6 t/h (11.2) |
| D | 1.25 / 1.43 / 1.01 | 1.05 / 1.24 / 1.00 | 19.3 t/h (12.7) |

The computed basicity differs from the measured slag because the paper's analyses are incomplete
(the coke ash is not fully analysed; about 20 % of the computed slag is "not analysed"), and for D the
observed slag (42.9 t/h) is also well below the calculated one (48.8 t/h). The ratio itself is exact for
the analysed oxides. Typical ranges from the literature: B2 about 1.1 (Harvey, *ISIJ Int.* 60 (2020)
1159-1171, uses 1.10 for European practice); B2 1.10-1.15 with MgO >= 8 % found suitable for slag
fluidity (Chang, Jiao, Zhang, Ning, *ISIJ Int.* 59 (2019) 39-45).

**Values in Table 3 that were replaced (furnace D)**

| Item | Table 3 prints | Used | Why |
|---|---|---|---|
| Dry blast Fb | 1413 Nm3/min | 2837 Nm3/min (Table 2) | 1413 closes neither N2 (top gas N2 x F0 needs about 2840) nor the total |
| Blast moisture Vb | 15.3 g/Nm3 | 35.5 g/Nm3 (Tables 1, 2) | Table 1 and Table 2 both give 35.5; the 2D model uses the same value |
| Silica | not listed | 1311 kg/h (Table 1: 0.203 t/charge x 155 charges/day) | it is charged (Table 1) |

**7. Mass-balance assumptions** (part of the single assumptions list above)

| # | Assumption | Why |
|---|---|---|
| 1 | Ore W_o is split into sinter / lump ore / pellet in the Table 1 charge proportions | Table 3 gives only the total |
| 2 | All ore types carry the Table 5 ore analysis | the paper gives one ore analysis |
| 3 | Dry air is 21% O2, 79% N2 | standard air; paper Eq. 97 uses 0.79 N2 |
| 4 | Fe not present as FeO is taken as Fe2O3 (oxygen in the ore) | usual convention; TFe and FeO are given |
| 5 | Limestone CaO is charged as CaCO3 | Table 5 gives CaO; R4 decomposes CaCO3 |
| 6 | Top gas H2O is not in Table 4 (dry analysis); the H balance uses H2 only | paper gives dry gas; explains D H at 88% |
| 7 | Charge moisture is 0 unless given (list 3j); coke volatiles are not included | not given in the paper |
| 8 | Computed mode: no FeO in the slag (all Fe not in dust goes to the hot metal), unless typed in on page Model (list 3p) | Table 1 slag analysis has no FeO |
| 9 | Computed mode of the tab on page Details: hot metal analysis and dust (rate, analysis) stay as in Tables 1, 3, 5 when inputs change | the paper gives one operating point; change them in the panel if you have data |
| 10 | Computed mode: the unanalysed part of the charge (coke ash not analysed, LOI, ...) goes to the slag as "not analysed" | it is mostly ash; keeps the total at 100 % |
| 11 | Computed mode: H leaves as H2 unless eta_H2 > 0 | Table 4 is a dry analysis |
| 12 | PCI has no default analysis: the user types it (plant data) | no PCI in the paper |
| 13 | Dolomite default analysis is pure CaMg(CO3)2 (CaO 30.4 %, MgO 21.9 %); the paper charges no dolomite | stoichiometry; replace with plant analysis |
| 14 | Flux CaO and MgO are charged as CaCO3 and MgCO3 | as for limestone (R4) |
| 15 | Target basicity: Si in hot metal stays at the Table 3 analysis when the flux changes (no Si partition model) | the paper gives no Si partition; basicity affects Si in hot metal in reality |

## Validation against Yagi & Muchi (1970), stage by stage (Dec 22, 2026)

J. Yagi, I. Muchi, *Improved Mathematical Model for Estimating Process Variables in Blast Furnace*,
Trans. ISIJ 10 (1970) 181-187. Code `bfmodel/yagi1970.py`, `bfmodel/specific_heat.py`; data `data/yagi1970.yaml`;
figure readings `validation/yagi1970_points.csv`; run `python scripts/validate_yagi1970.py` or open the app page
**Validation**, *Yagi & Muchi (1970)* (stage checks 1 and 4: page *Details*, tab *Yagi 1970*). The new physics are options: the 1967 validation of furnaces A and D and the 2D model are unchanged.

| Stage (paper) | What is compared | Model | Paper | Verdict |
|---|---|---|---|---|
| 1. Silica in slag (Sec. II, Fig. 1) | f_Si at the tuyeres, melt 1822 / 1872 / 1922 K | 0.061 / 0.082 / 0.109 | 0.049 / 0.065 / 0.087 | same temperature effect, level 25% high (Si 0.32 vs 0.25%) |
| 2. Shift kinetics (Sec. III, Eqs. 6-8) | no figure of its own | H2 flat in the upper shaft | same (Fig. 2) | consistent, tested only through Fig. 2 |
| 3. H2 utilisation (Sec. IV, Fig. 3) | pig iron and carbon ratio from the top gas | W_p 148-156 t/hr, C_r 426-451 kg/t | 153-160, 419-443 | within 3.2% and 1.8% |
| 3. H2 utilisation (Fig. 2) | H2 along z, mean error | 0.2 (0.30), 0.4 (0.20), 0.7 mol% (0.42, z <= 18 m) | | trend right; for 0.20 H2 rises about 4 m too low |
| 4. Heat transfer (Sec. V, Table 1) | h_p by Eqs. 12, 13, 14, 16, 17 | 41, 116, 167, 148, 134 | 41, 116, 166, 148, 134 | match |
| 4. Table 1, Eq. 15 | h_p | 255 | 221 | Eq. 15 as printed does not give the table value; not used |
| 4. Table 2 | T0 with Eq. 12 / Eq. 13 | 570 / 557 K | 577 / 559 K | within 7 K (melting level matched) |
| 5. Specific heat (Sec. VI, Eqs. 18-38) | no figure to compare | C_s 0.20-0.26 | 1967 Eq. 79: 0.21-0.24 | implemented, not independently validated |
| 6. Rates (Sec. VII, Fig. 5, A) | R1 / f_s mean error | 0.57 kgmol/m3 hr / 0.041 (f_s from Fig. 2) | peaks 3-4.5 / 0-1 | good |
| 6. Rates (Fig. 6, D) | R1 / f_s mean error | 0.92 kgmol/m3 hr / 0.051 | peaks 2-4 / 0-1 | fair; limestone (R4) about 4 m too low |

**Main finding: gas concentrations at the actual pressure.** With T, t, CO, CO2, f_s and p read from Fig. 4, the R1 equation
gives the rates of Fig. 5 only when concentrations use the actual pressure (mean error 0.38 kgmol/m3 hr);
with the 1 atm form printed in 1967 the rate is 2-4 times too low (1.71). This check does not depend on the integration.
It does not decide between T^1.78 with the mean size and T^2 with 2.1 cm ore (0.38 and 0.39). The 1967 profiles are the
opposite: there the 1 atm form fits (gas T error 27 / 14 K) and actual pressure does not (250 / 264 K), so it is used for the 1970 cases only.

**The zone below the melting level (corrected Dec 23, 2026).** The model overheated there: matching the melting level gave 2870-2930 K at the
tuyeres instead of about 2290 K, and the runs for utilisation 0.42 stopped at 21-22 m.
- **Cause.** Eq. 81 was used with the surface of all burden particles, also where the ore is liquid. With the journal's own T and t (Fig. 2) this
  moves 110-130 Mkcal/hr at 20-23 m, while the gas gives off only 11-21 Mkcal/hr.
- **Change (1970 cases only, `melt_heat_area: coke`).** Below the melting level only the coke is still a solid particle, so Eq. 81 uses the coke
  size (5.3 cm) and its share of the bed volume. No fitted number. The heat transfer becomes about 4-5 times smaller. The profiles above the melting level do not change.
- **Support.** Muchi (1967, Eq. 35) also relates the reaction of the melt to the coke surface. Hashimoto et al., ISIJ Int. 59 (2019) 1534, use the Ranz
  equation for gas and liquid too and multiply it by 0.1 (empirical), because the metal became too hot. The papers of 1967 and 1970 do not say how they treat this zone.
- **Result, A with utilisation 0.30.** Gas / solid temperature error 22 / 30 % -> 10.5 / 11 %, tuyere gas 2580 K. When the tuyere temperature is matched instead,
  the ore melts at 21.0 m (22.4 m before, 20.0 m in the journal).
- **Still open.** The burden reaches the melting level with 19 % of its oxygen left (7 % in the journal), so R3 absorbs more heat and the gas below must be hotter.
  For D the tuyere gas is now too cold (1880 K instead of 2200 K) when the melting level is matched.
- **R3 cannot be judged from Fig. 5.** Its axis lists R1, R2 and R5, not R3, and the drawn R3 removes about 59 kgmol/hr of oxygen, while the journal's f_s
  curve needs about 280 kgmol/hr in the same zone.
- **1967 cases unchanged.** With the coke surface the profiles of furnace A fit Fig. 6 worse (gas T 2.8 -> 5.8 %), so they and the simulator keep Eq. 81 as printed.

**Page Validation, tab Yagi & Muchi (1970).** Error % = RMSE / mean of the journal's values, melting level matched:

| Variable | A, utilisation 0.30 (Figs. 2, 5) | A, 0.42 (Fig. 4) | D (Fig. 6) |
|---|---|---|---|
| Gas / solid temperature | 10.5 / 11 | 18 / 17 | |
| CO / CO2 / H2 | 2.5 / 8.6 / 5.8 | 21 / 13 / 38 | |
| Ore reduced / limestone | 18 / 37 | 15 / 112 | 15 / 110 |
| Gas flow / pressure | 0.9 / - | 3.9 / 1.7 | |
| R1 / R2 / R3 | 29 / 103 / 502 | | 52 / 109 / 125 |
| R4 / R5 / R6 | 90 / 105 / - | | 118 / 71 / 61 |

Narrow rate peaks give large errors when they lie 1-2 m (A) or up to 4 m (D) lower than in the journal.

![Page Validation, Yagi & Muchi (1970)](docs/figures/app_validation_1970.png)

**8. Assumptions of the 1970 validation** (part of the single assumptions list above)

| # | Assumption | Why |
|---|---|---|
| 1 | Stock line 1.7 m lower than in 1967 for A (tuyeres at z = 23.0 m) and 1.2 m for D (24.0 m), same shaft angle | z axes of Figs. 1-6; geometry not printed |
| 2 | Gas concentrations at the actual pressure (R1, R2, R4, R5, R6) | fits Fig. 5; Eqs. 6-7 of the paper use P explicitly |
| 3 | Shift kinetic below t = 1173 K, equilibrium above | the paper starts the coke reactions at 900 C and Fig. 2 shows H2 jumping there; a fast steam-consuming reaction cannot be integrated downward |
| 4 | T0 adjusted so melting starts at the level in the figure (A 19.0 / 20.0 / 20.7 m, D 22.0 m); this level is therefore not a prediction | see above; the tuyere closure is reported too |
| 5 | Limestone, Mn ore, slag and heat of fusion scale with the ore rate W_o; bed volume with coke and ore; oil as in 1967 | only W_o, W_c are printed |
| 6 | f_s at the top 0.049 (A), from the FeO in the ore analysis (Muchi Table 5) | Figs. 4-5 start at 0.04-0.05 |
| 7 | Utilisation 0.20 and 0.30: x0, y0, W_p, C_r read from Fig. 3, H2 + H2O = 0.0588 kept, W_o in proportion to W_p | not printed |
| 8 | t0 500 / 475 / 455 K and tuyere gas 2290 K read from Figs. 2 and 4 | not printed |
| 9 | D: operating data of 1967, H2O from utilisation 0.42, tuyere gas 2200 K | "practical operating conditions", not printed |
| 10 | R2 of Figs. 5-6 is in kgmol CO, i.e. 2 x the model's R2 | the nomenclature gives kgmol(CO); the peak then equals 2(R1 + R4) |
| 11 | R4 axis of Fig. 6 read as x10, not x10^3 as printed | x10^3 would decompose about 1% of the limestone |
| 12 | Silica: coke area as for R3 (1967 Eq. 35), slag flow W_s / 2600 kg/m3, no fitting | A / V_B not printed; it sets the 25% offset |
| 13 | Text on p. 182 gives f_Si 0.48; 0.048 used | Fig. 1 |
| 14 | C_s: Eqs. 18-38 are mean values from 0 C, so heat capacity is c + t dc/dt; slag and pig iron expressions used as heat capacities; carbon closes the mass | unanalysed charge counts as carbon |
| 15 | Solids held at 1673 K until the heat of fusion is absorbed | vertical step in t in Figs. 2 and 4 |
| 16 | Figs. 2 (0.30), 4 (Eq. 12), 5 and 6 traced from the 300 dpi scan on Dec 23, 2026, about +/-0.1 m and +/-0.5% of the axis; Fig. 1, the other H2 curves of Fig. 2, h_p and Eq. 13 still read by eye, about +/-0.3 m and +/-2% | |
| 17 | Case 0.30: profiles of Fig. 2 (dotted) and rates of Fig. 5 taken as one calculation | p. 185 says so |
| 18 | Below the melting level gas-solid heat transfer only through the coke surface (Eq. 81 with 5.3 cm and the coke share of the bed volume, 0.53 for A) | the ore is liquid there; with all particles the heat does not balance, see above |

## Validation against Yagi & Muchi (1970), productivity (Dec 23, 2026)

J. Yagi, I. Muchi, *Theoretical Estimations on the Longitudinal Distributions of Process Variables in Blast Furnace and on
Its Productivity*, Trans. ISIJ 10 (1970) 392-405. A different paper from the one above (p. 181), same furnace A. Its main
result is the pig iron rate W_p and the carbon ratio C_r when one operating variable changes. App: page *Validation*, third
tab. Data and settings: `data/yagi1970b.yaml`; code: `bfmodel/yagi1970b.py`; runs: `python scripts/validate_yagi1970b.py`
(about 4 minutes on 4 cores), stored in `results/yagi1970b_operation.csv`.

![Productivity](docs/figures/app_validation_1970b.png)

**Method.** The model gets the blast, top pressure and ore size. Ore and coke rates are unknown; they follow from (1) coke
charged = carbon used and (2) burden temperature at the tuyeres = that of the 1967 operating point with the same settings
(2003 K; simulator settings 1898 K). The 2D model is used with one radial column. Nothing is fitted to this paper.

Error = RMSE / mean of the journal's values; change = from the first to the last point of the curve, journal / model.

| Varied (figure) | W_p error | C_r error | W_p change | C_r change |
|---|---|---|---|---|
| Top pressure (Fig. 3) | 3.2 % | 2.3 % | 2942 Nm³/min: +11 / +5 %; 3500 Nm³/min: +11 / +6 % | 2942 Nm³/min: -12 / -5 %; 3500 Nm³/min: -12 / -6 % |
| Ore diameter (Fig. 4) | 5.3 % | 4.0 % | 2.03×10⁴ kg/m²: -12 / -17 %; 4.03×10⁴ kg/m²: -12 / -16 % | 2.03×10⁴ kg/m²: +12 / +22 %; 4.03×10⁴ kg/m²: +12 / +19 % |
| Blast volume (Fig. 5) | 3.6 % | 2.5 % | 2.03×10⁴ kg/m²: +157 / +160 %; 5.03×10⁴ kg/m²: +172 / +158 % | 2.03×10⁴ kg/m²: +11 / +6 %; 5.03×10⁴ kg/m²: +6 / +7 % |
| Blast temperature (Fig. 6) | 1.9 % | 2.9 % | +8 / +4 % | -6 / -2 % |
| Blast temperature with steam (Fig. 7) | 4.1 % | 2.7 % | +10 / +3 % | -7 / +0 % |
| Oxygen added (Fig. 9) | 3.2 % | 5.3 % | +33 / +39 % | +7 / +3 % |

- The level is right within about 2-5 %, and the direction of every effect except C_r in Fig. 7. **The size of several
  effects is not**: top pressure and blast temperature act about half as strongly as in the journal or less, with steam C_r stays
  flat where the journal falls 7 %, and ore size acts too strongly. The small error % must be read with these changes.
- Likely reason: at 1.43x10^4 kg/m2 the model already turns more CO into CO2 than the journal (top gas CO2 20.7 % against
  17.7 %), so pressure and heat have less left to improve. The cause of that is not found yet.
- Above 7 % oxygen the journal's W_p levels off; the model's does not.
- Along the furnace (Figs. 2 and 8): error of gas temperature 9-14 %, CO 7-16 %, CO2 10-32 %, ore reduction 36-40 %, limestone 17-79 %. The ore is reduced too slowly below about 11 m; only
  70-80 % is reduced at the melting level, against about 95 % in the journal.

**What the paper settles**
- Eq. (2) prints D_CO ~ t^2.0 above 848 K again, and uses the ore diameter d_p1 = 19.35 mm, not the mean burden size. This
  supports the choice of Dec 22, 2026 for R1 (T^2; the simulator's 21.0 mm is a fit, 19.35 mm is the journal's value).
- Eq. (4) prints k2 = 2.99x10^**13** exp(-80000/Rt). Muchi (1967) Eq. (25) prints 10^**3** with the same other numbers. With 10^3
  the reaction practically does not exist at furnace temperatures; 10^13 gives a working solution loss without the 1273 K
  switch. The 1967 value is therefore most likely a misprint. The simulator still uses 10^3 with the switch for the heat data of 1967; with the corrected ones 10^13 without it (list 3l, Dec 26, 2026).
- Concentrations are at the actual pressure P' and diffusivities are divided by P' (new option `pressure_in_diffusivity`).
  With the simulator's settings (neither) the top pressure has **no effect at all** on W_p and C_r.

Current settings of the simulator, same comparison (W_p / C_r error): top pressure 8.8 / 10.3 %, ore diameter 9.4 / 13.4 %, blast volume 12.1 / 14.1 %, blast temperature 3.0 / 3.4 %, blast temperature with steam 5.2 / 6.1 %, oxygen added 2.5 / 2.6 %.

**Should the simulator use these equations? Checked Dec 23, 2026 against Muchi (1967): defaults kept.** Errors (RMSE / mean)
of the 2D model on Figs. 6-7, and CO / CO2 in the dry top gas; the plant observed A 23.6 / 18.4 %, D 23.6 / 18.6 %.

| Settings, 2D | A: T, CO2, f_s, limestone | A: top gas | D: T, CO2, f_s, limestone | D: top gas |
|---|---|---|---|---|
| current | 3.7, 17.6, 13.5, 25.4 % | 26.1 / 17.3 % | 3.1, 13.1, 10.4, 24.2 % | 25.1 / 18.6 % |
| k2 = 10^13, 1273 K switch kept | 3.8, 17.7, 13.3, 24.7 % | 26.1 / 17.2 % | 3.1, 13.2, 10.5, 24.0 % | 25.2 / 18.6 % |
| k2 = 10^13, no switch | 8.7, 10.9, 17.7, 59.9 % | 23.9 / 18.8 % | 12.3, 10.0, 13.0, 43.0 % | 23.3 / 19.9 % |
| pressure terms | 4.0, 10.3, 42.7, 26.9 % | 21.2 / 21.0 % | 8.3, 9.1, 19.6, 24.8 % | 20.7 / 21.8 % |

- The pressure terms use up too much CO at the real operating point and spoil the ore reduction (1D: gas temperature error
  2.8 -> 18.8 % for A, 5.1 -> 19.5 % for D). The 1967 equations have no pressure in them, so this is no surprise.
- 10^13 without the switch brings the top gas of A close to the plant, but the temperature and limestone profiles get worse.
  In 1D it changes nothing for A and is slightly worse for D (T 5.1 -> 7.5 %). The 1967 curves therefore do not confirm
  that 10^3 is a misprint; that remains a reading of the two papers.

| # | Assumption or departure | Reason |
|---|---|---|
| 1 | Burden temperature at the tuyeres fixed at the model's 1967 value | the authors fix the hot metal temperature "on the basis of practical operations" and do not print it |
| 2 | Compositions, oil per Nm3 of blast, limestone per t ore, dust and slag chemistry as in Muchi (1967) | not printed |
| 3 | Oxygen is added on top of the blast: blast (1 + x) Nm3, O2 (0.21 + x)/(1 + x) | N2 in Fig. 8 stays near 0.79 F_b |
| 4 | Fig. 4: number of ore particles ~ 1/d^3 from N_ore 4.49x10^4 per m3 (1967), mean burden size for heat transfer and pressure drop unchanged | N not printed |
| 5 | Tuyeres at 23.0 m, shaft shortened as for the first 1970 paper | axis of Figs. 2 and 8 |
| 6 | Water-gas shift at equilibrium, heat of fusion and silica reduction left out, heat transfer over the whole burden surface below the melting level | as in the 2D model; the paper has shift and silica kinetics |
| 7 | Curves traced from the 300 dpi scan, about 1 % of the axis; where dashed curves cross others, up to about 3 % | |
| 8 | Not compared: pre-reduced ore (Figs. 10-11) and the parameter studies (Figs. 12-17) | the 2D model has no pre-reduction of the charge yet |

## Validation against Yagi, Takeda & Omori (1982), 2D gas flow and heat transfer (Dec 23, 2026)

J. Yagi, K. Takeda, Y. Omori, *Two-dimensional Simulation on the Gas Flow and Heat Transfer in the Blast Furnace*,
Trans. ISIJ 22 (1982) 884-892. A different furnace (hearth 13.4 m, 99.97 kg/s of pig iron) and a different kind of model: the gas flows
through every single ore and coke layer, solved with finite elements, together with the heat exchange with the burden. There are
**no reactions** in it. App: page *Validation*, fourth tab. Data and settings: `data/yagi1982.yaml`; code:
`bfmodel/yagi1982.py`; errors: `python scripts/validate_yagi1982.py` (seconds). The simulator uses its layers as an option, see
*Layered gas flow with the reactions*.

![Yagi et al. 1982, Fig. 9](docs/figures/app_validation_1982.png)

**Method.** The paper's model was rebuilt: multi-dimensional Ergun equation (Eqs. 1-12), potential flow of the burden (Eqs. 19-20), heat
balances of gas and burden (Eqs. 13-16), layers of constant volume whose slope flattens on the way down (Sec. III), the cohesive layers
and raceway of Figs. 2 and 8, and the size and voidage distributions of Figs. 6-7 (Eqs. 21-22).

Error = RMSE / mean of the journal's values at 805 points on its contour lines (plus Fig. 5); pressure: RMSE / mean drop from the top.

| Figure | Pressure | Gas flow | Gas temperature | Burden temperature | Role |
|---|---|---|---|---|---|
| 4 | 1.7 % | not printed | - | - | gas flow rate **fitted** here |
| 5, wall (case 4) | 1.8 % | - | - | - | same case as Fig. 4, not used in the fit |
| 8, size distribution A | 12.4 % | 6.0 % | 3.7 % (44 K) | 4.5 % (47 K) | two heat values **fitted** to its temperatures |
| 9, size distribution B | 24.4 % | 5.3 % | 6.8 % (80 K) | 8.0 % (85 K) | **independent check**, nothing fitted |

- Fig. 9 comes out about 60 K too hot on average.
- Confirmed without fitting: vector instead of component Ergun equation raises the pressure drop by 7 kPa (paper: about 10 kPa); steeper
  ore layers send more gas to the centre (case 3); cohesive layers that do not touch the wall lower the pressure (case 5); layer
  numbers of shaft, belly and bosh in Fig. 5.
- **Weak point: pressure in Figs. 8-9 is too high**, by 2.4 and 5.5 kPa on average. The flow rate that fits Fig. 4 is also right for the
  gas flow in Figs. 8-9, so the resistance or the gas density used there must differ. Not found in the paper.
- With all three values unfitted in the heat part (Ranz equation, Muchi's specific heat) the temperature errors are 36-56 %.

| # | Assumption or departure | Reason |
|---|---|---|
| 1 | Gas flow **205 kg/s, fitted to Fig. 4** | Table 1 prints a blast of 93.75 Nm³/s = 121 kg/s, which gives less than half the pressure drop of Fig. 4. Rough estimate of the real top gas (blast + carbon + oxygen of the ore): about 190 kg/s. +-5 % changes the error of Fig. 4 from 1.7 to 9-10 % |
| 2 | Gas-solid heat transfer **0.18 x Ranz, fitted to Fig. 8** | not printed. Moving beds are known to exchange less heat than Ranz: Akiyama, Takahashi & Yagi, ISIJ Int. 33 (1993) 703 measured 0.39 instead of 0.6 in front of Re^0.5; the fit is lower still, so it also covers other unknowns |
| 3 | Heat capacity of the burden **1.18 x Muchi (1967) Eq. (79), fitted to Fig. 8** | not printed. Only the ratio to the heat capacity of the gas matters |
| 4 | Gas at the tuyeres 1800 K | not printed; highest isotherm of Figs. 8-9 is 1795 K |
| 5 | Top pressure 0.167 MPa | printed in Figs. 4, 8, 9; Table 1 prints 0.275 MPa |
| 6 | Figs. 8-9 use the Ergun equation per component, as cases 3-6 | not stated; chosen because it fits better. With the vector form the pressure errors are 26.5 and 39.5 %, the rest is unchanged |
| 7 | Bosh ends at 6.8 m as drawn in Figs. 2 and 5 | Fig. 1 prints 6.07 m; its angles (73.4, 75.5 deg) do not agree with its own diameters and heights, so the latter are used |
| 8 | Layer volumes 62 + 62 m³ (Fig. 2) and 62 + 57 m³ (Fig. 8) | read from the element drawings; the charge of Table 1 with the bulk densities of Muchi (1967) gives 67 + 58 m³ |
| 9 | No heat loss at the wall; charged burden 298 K; conductivity of the bed 1.5 W/mK; gas 35 % CO + 65 % N2 | not printed. 5 W/m²K at the wall: A 47 / 51 K, B 61 / 63 K, so a small loss is likely but cannot be separated. Conductivity 0.5-15: at most 2 K |
| 10 | Burden leaves through the raceway; no burden flow below the line from 8.6 m on the axis to the foot of the raceway | read from Figs. 8(F) and 9(F), where gas and burden have the same temperature below that line |
| 11 | Streamline upwinding in the heat balance | the plain Galerkin method of the paper is unstable for this flow; the wiggles in its 1795 K isotherm may be that |
| 12 | Same element size as the paper | with sides divided by 3 the errors are: pressure 3.5 (Fig. 4), 17.1, 31.9 %; gas temperature 4.2, 9.5 %; burden 5.6, 11.0 % |
| 13 | Heat given by the gas and taken up by the burden differ by 3 % (1 % with sides divided by 3) | discretisation |
| 14 | Curves traced from the 600 dpi scan, about 0.1 m; not compared: gas flow around the cohesive zone, case 6 (place of the dead zone not printed), cases 7-8 (no figures) | |

## Validation against Shen et al. (2015), 2D (Dec 24, 2026)

Y. Shen, B. Guo, S. Chew, P. Austin, A. Yu, *Three-Dimensional Modeling of Flow and Thermochemical Behavior in a Blast Furnace*, Metall. Mater. Trans. B 46 (2015) 432-448. Chosen by yann as the main reference for the 2D model.
App: page *Validation*, fifth tab. Data and settings: `data/shen2015.yaml`; values read: `validation/shen2015_fields.csv`; code: `bfmodel/shen2015.py`,
`app/shen2015view.py`; errors: `python scripts/validate_shen2015.py` (`--variants` for the table of changes).

![Shen et al. 2015](docs/figures/app_validation_2015.png)

A furnace of about 1000 m³ with 12 tuyeres, calculated by the authors in 3D with gas, burden and liquid. The furnace, charge (Fig. 4) and gas (Table VI) of the paper are given to our 2D model. The paper prints its results as colour maps; 2017 values were read from Figs. 13-17 by matching each colour with the figure's own scale.

| Part | Settings of the journal | Simulator, current (Muchi 1967) |
|---|---|---|
| Gas-solid heat transfer | 0.2 (2 + 0.6 (9 Re)^0.5 Pr^(1/3)) k/dp, falling to a tenth between 1473 and 1673 K (Table III, Sec. II-B) | Eq. 81 |
| Gas flow | ore and coke layers in series and in parallel, voids of Table VI; ore void falls to 20 % in the cohesive zone; raceway 1.0 m | one mixed bed, gas enters over the whole section |
| Coke gasification (R2) | rate equation, k2 of Yagi & Muchi (1970) | all CO2 at once above 1273 K |
| Reaction rates | concentrations at the actual pressure, diffusivities ~ 1/P | 1 atm |
| Heat for melting | 132 kcal/kg hot metal between 1473 and 1673 K | not included |
| Heat loss at the wall | none | Eq. 83 |

Error = RMSE / range of the journal's values:

| Variable (figure) | Settings of the journal | Simulator, current | Typical error, journal settings |
|---|---|---|---|
| Solid temperature (13) | 11.9 % | 18.0 % | 193 K (mean -16 K) |
| CO in the gas (15) | 26.6 % | 29.3 % | 5.1 mass %, model higher |
| Gas utilisation (16) | 14.3 % | 12.9 % | 9 points by mass, model lower |
| Reduction of the ore (17) | 7.3 % | 16.4 % | 6 points (mean 0) |
| Coke in the burden (14a) | 13.1 % | 18.5 % | mostly at the edge of the cohesive zone |
| Iron oxides and iron (14b) | 13.4 % | 16.3 % | same |

- What agrees: the inverted-V cohesive zone comes out by itself; hot, coke-rich and well reduced centre, cold and less reduced wall; the thermal reserve zone; gas utilisation at the top 46 % by volume (journal about 48 %).
- **Cohesive zone too thick.** It starts at 13.3 m on the axis and 15.6 m at the wall (journal about 16.2 and 19.6 m, read by eye) and ends at 17.8 m on the axis (18.5 m); at the wall some ore is still not molten at the tuyeres (journal: molten at about 22 m).
- **Temperature.** The burden is about 175 K too hot at the 1357 and 1504 K lines and 430 K too cold at the 2240 K line: the journal's temperature jumps from 1500 to 2240 K within about 2 m, ours rises slowly. Likely reasons (tested on Dec 24, 2026, see "Burden flow to the raceway and separate liquid"): our burden sinks everywhere at the same speed, while the journal's coke below the cohesive zone moves slowly and only towards the raceway; there is no liquid phase.
- **CO too high in the lower shaft** (6 mass % at 10-15 m), because R2 works higher up than in the journal.
- **The 57 % gas utilisation printed in the journal is a ratio of masses, not of volumes** as its text says. Above 8 m no coke is gasified, so the carbon per N2 must stay the same up to the top. From Figs. 15 and 16 it does (0.394 to 0.403) if the ratio is by mass, and does not (0.55 to 0.70) if by volume. By volume it is about 48 %.
- **The journal's gas holds less oxygen than its ore gives off**: 0.59 kmol per kmol of tuyere gas at the top, 0.70 expected from Table VI. Our model closes this balance exactly, so part of the difference cannot disappear.
- Nothing was fitted to this paper. Of the choices the paper leaves open, those of the table above were kept because they are the physically complete ones; the effect of the others is listed below.

Single changes (RMSE, in brackets the mean difference):

| Change | Solid temperature | Gas utilisation | Reduction |
|---|---|---|---|
| settings of the journal | 193 K (-16) | 0.091 | 0.065 |
| heat loss at the wall, Eq. 83 | 260 K (-147) | 0.062 | 0.121 |
| gas volume +10 % | 225 K (+111) | 0.144 | 0.119 |
| gas volume -10 % | 248 K (-132) | 0.067 | 0.118 |
| no heat for melting | 239 K (+127) | 0.165 | 0.157 |
| heat for melting x 0.5 | 204 K (+65) | 0.127 | 0.102 |
| all CO2 gasified above 1273 K | 214 K (-92) | 0.136 | 0.087 |
| k2 x 10 / x 0.1 | 191 / 203 K | 0.105 / 0.081 | 0.077 / 0.063 |
| heat transfer of Muchi (not settled) | 319 K (-128) | 0.058 | 0.123 |
| belly 8.5 m as drawn | 195 K | 0.095 | 0.064 |
| rows of 0.1 m / 20 columns (not settled) | 190 / 192 K | 0.092 / 0.090 | 0.064 / 0.064 |

**In the simulator**

- **Drawing.** The page Model now shows the 2D result in the layout of the journal: a vertical plane and horizontal slices in the journal's colours, with the limits of the cohesive zone as grey surfaces (`app/furnace3d.py`). It can be turned. It is the 2D result turned about the axis, not a 3D calculation; below the tuyeres nothing is calculated. *Flat section with values* brings back the earlier drawing.
- **Equations.** The switch *Equations: Muchi (1967) / Shen et al. (2015)* calculates the simulator's furnace with the settings above (Eq. 83 for the wall stays on). Muchi stays the start setting (decided by yann, Dec 23, 2026), because the 2015 equations fit the 1967 profiles worse:

| Fit to Muchi (1967), 2D | Gas temperature | CO2 | CO | Ore reduced | Limestone | Pressure |
|---|---|---|---|---|---|---|
| A, current settings | 3.6 % | 19.5 % | 8.7 % | 17.3 % | 27.6 % | 2.3 % |
| A, equations of 2015 | 15.9 % | 12.7 % | 6.2 % | 41.8 % | 65.1 % | 29.8 % |
| D, current settings | 3.1 % | 13.1 % | 10.5 % | 10.4 % | 24.2 % | 3.3 % |
| D, equations of 2015 | 21.1 % | 10.2 % | 5.1 % | 20.2 % | 42.6 % | 21.8 % |

![Same layout as the journal](docs/figures/app_validation_2015_3d.png)

| # | Assumption or departure | Reason |
|---|---|---|
| 1 | Heights 1.85 / 14.75 / 18.95 / 22.95 m (start of shaft, belly, bosh, hearth) and tuyeres at 24.0 m | read from Figs. 13, 15, 16; only diameters and the 25 m are printed. Belly 8.8 m as printed (drawn about 8.5 m) |
| 2 | The model ends at the tuyeres; deadman, liquid flow and the last metre are not compared | outside the 2D model |
| 3 | Charged burden 473 K | lowest value of the scale of Fig. 13; not printed |
| 4 | No heat loss at the wall | none is mentioned; effect in the table above |
| 5 | Heat for melting 131.9 kcal/kg hot metal, evenly between 1473 and 1673 K | Muchi (1967), Table 2, furnace A; the paper lets melting go linearly between two temperatures (Table IV) and does not print the heat |
| 6 | k2 = 2.99x10^13 exp(-80000/Rt), Yagi & Muchi (1970, p. 392) | the constants of Hatano et al. (1980) are not printed in the paper |
| 7 | R1 with the constants of Muchi (1967), ore 30 mm | the paper uses the same type of equation from Omori (1987); constants not printed |
| 8 | Coke density 1000 kg/m3; bed volume follows from it | not printed; does not change the mass flows |
| 9 | log in the coke void is log10 | ln would give 0.29 |
| 10 | Ore void in the cohesive zone falls to 20 %, linearly with temperature | Dong et al. (2010), the paper's ref. 27 |
| 11 | Burden sinks in plug flow, same speed over the section | no burden flow model yet |
| 12 | FeO in the ore counts as 7.0 % reduced at the top | agrees with the lowest value of the scale of Fig. 17 |
| 13 | Gas utilisation compared by mass | see above |
| 14 | Gas enters through a ring 1.0 m deep instead of 12 separate raceways | 2D |
| 15 | Reading of the figures: about +/-0.2 m, +/-1 % of the scale; Fig. 17 from its slices (left and right half agree within 0.02 on average). Error % is relative to the range, because large parts of the maps are zero |  |

New options of the 2D model, all off by default: `latent_heat`, `heat_exchange`, `coke_size_profile`; `top: fs0` is now used by the 2D model too (0 in furnaces A and D).

### Every ore and coke layer calculated (Dec 24, 2026)

Shen et al. (2015) do **not** calculate the layers one by one: "the layered structure is not explicitly considered in this model" (Sec. III-A). They use an average bed that is harder to pass across the layers than along them, and our setting for this journal already did the same. The new option `gas_flow = "explicit"` goes one step further, along the lines of Dong, Yu, Chew, Zulli, Metall. Mater. Trans. B 41 (2010) 330 (ref. 27 of the paper, same furnace): each ore layer and each coke layer has its own cells. Ore reacts in the ore layers and coke in the coke layers, the ore layers soften between 1473 and 1673 K and close (void down to 20 %), and the gas passes through the coke between them.

![Layers](docs/figures/app_validation_2015_layers.png)

| | Average bed (journal) | Every layer |
|---|---|---|
| Solid temperature | 11.9 % | 11.9 % |
| CO in the gas | 26.6 % | 26.8 % |
| Gas utilisation | 14.3 % | 14.4 % |
| Reduction of the ore | 7.3 % | 7.2 % |
| Coke in the burden | 13.1 % | 12.9 % |
| Iron oxides and iron | 13.4 % | 13.3 % |
| Cohesive zone, axis | 13.3 to 17.8 m | 13.2 to 17.8 m |
| Pressure drop | 25 kPa | 26 kPa |

- **The errors do not change** (all differences 0.2 points or less). So the average bed of the journal is good enough for temperature and composition, and the missing layers were not the reason for the thick cohesive zone and the cold coke below it. Burden flow towards the raceway and a separate liquid phase were tested next, see below.
- **What is new**: coke windows. In the cohesive zone about 8 times more gas flows sideways through the coke layers than through the soft ore layers.
- Pairs of 0.5 and 1.2 m, rows of 0.05 m and 20 columns change the errors by at most 0.8 points (`python scripts/validate_shen2015.py --layers`).
- Simulator: page *Model*, *Across the radius*, *Ore and coke in the calculation* = *Every layer*; thickness from the charge of Table 1 (A 1.13 m, D 0.85 m). Off by default. With the raceway furnace A settles, with a tuyere pressure of 3.24 kg/cm2 (journal 2.96); furnace D settles only with the equations of 2015, otherwise the page says that the result is approximate.

| # | Assumption | Reason |
|---|---|---|
| 1 | One ore + coke pair is 0.82 m high at the stock line | fitted to the 33 coke bands drawn in Fig. 6(d), +/-0.02 m; every pair keeps its volume on the way down (bands follow this within 0.11 m). Mean ore layer at the belly 0.26 m, at the wall 0.35 m; Dong et al. (2010) print "around 30 cm" for the same furnace |
| 2 | Flat layers, ore on top of its coke, one moment of the descent | the layers move; at three other moments the errors change by at most 0.3 points. Dong et al. average eight moments |
| 3 | Burden temperature: ore and coke in a cell share one temperature, and heat moves down with the mean flow | as in the averaged model; one stream of burden |
| 4 | Below the melting line only coke is left for the gas flow, but burden and liquid still exchange heat as one stream with the surface of the mixture | there is no separate liquid phase |
| 5 | Size of the softening ore does not change | not printed by Shen et al.; with x 0.4 (Dong et al. 2010) the pressure drop rises from 26 to 46 kPa and CO error to 28.3 % |

### Burden flow to the raceway and separate liquid (Dec 24, 2026)

Until now every column of burden sank at the speed of the stock line and molten ore stayed in it. With `burden_flow = "potential"` (`bfmodel/burden.py`) ore and coke flow to the raceway around a deadman and leave only there; the volume of molten ore and gasified coke disappears, so the burden slows down below the cohesive zone; liquid iron and slag drip straight down with their own temperature and exchange heat with gas and coke. The ore melts evenly between 1473 and 1673 K, as in Table IV of the paper (before: at 1673 K).

![Burden flow](docs/figures/app_validation_2015_flow.png)

|  | Plug flow, one stream | Burden flow and liquid, one specific heat (before) | Own specific heat for coke, liquid as before | Own specific heat for coke, coke factor 0.3 (now) |
|---|---|---|---|---|
| Fitted factor on the liquid | none | 0.003 | 0.003 | 0.0005 |
| Solid temperature (13) | 11.9 % | 5.8 % | 16.6 % | 6.1 % |
| CO in the gas (15) | 26.6 % | 23.0 % | 18.1 % | 21.0 % |
| Gas utilisation (16) | 14.3 % | 10.0 % | 8.0 % | 8.8 % |
| Reduction of the ore (17) | 7.3 % | 6.5 % | 10.4 % | 7.2 % |
| Coke in the burden (14a) | 13.1 % | 4.3 % | 11.9 % | 3.2 % |
| Iron oxides and iron (14b) | 13.4 % | 7.9 % | 11.0 % | 6.8 % |
| Mean of the six | 14.4 % | 9.6 % | 12.7 % | 8.9 % |
| Cohesive zone starts, axis / wall (journal 16.2 / 19.6 m) | 13.3 / 15.6 m | 14.7 / 18.9 m | 16.7 / 19.9 m | 15.5 / 19.3 m |
| Cohesive zone ends, axis / wall (journal 18.5 / about 22 m) | 17.8 m / not molten | 18.0 / 22.1 m | 20.0 / 23.1 m | 18.3 / 22.2 m |
| Coke at the 2240 K line | 430 K too cold | 180 K too cold | 630 K too cold | 200 K too cold |

- **Cohesive zone: coke needs more heat than the model gave it (Dec 25, 2026).** Until then ore and coke had one specific heat, the mean of the burden (Muchi 1967): 0.28 kcal/kg K at 1500 K. Coke is nearly pure carbon, which takes about 0.45. Below the cohesive zone the solid is coke only, and the centre is rich in coke, so just there the burden warmed up too easily and the zone began too high. Now coke has the specific heat of carbon of Yagi & Muchi, Trans. ISIJ 10 (1970) 181, and the ore has what is left, so the charge as a whole keeps the value of Muchi (`coke_heat`, `bfmodel/specific_heat.py`). For the ore that gives 0.23, close to the values for iron oxides, iron and gangue in the same journal.
- **Coke exchanges heat with the factor 0.3** of Dong et al. (2010), at every temperature (before 0.2). They print it for the same furnace, and for the whole bed; the ore keeps the factor of Shen et al., 0.2 falling to 0.02. This makes the zone thinner: with 0.2 the mean error is 9.4 % and the zone on the axis is 3.1 m thick.
- **Result.** On the axis the zone starts 0.7 m too high (before 1.5 m) and is 2.8 m thick (before 3.3 m; journal about 2.3 m); at the wall it is 2.9 m thick (before 3.2 m; journal about 2.4 m). The mean error falls from 9.6 to 8.9 %. Two errors rise a little: temperature 5.8 to 6.1 %, reduction 6.5 to 7.2 %. The factor on the liquid was fitted again: 0.0005 instead of 0.003. Tried: 0.0003, 0.0004, 0.0005, 0.0006, 0.001, 0.003 and 1; mean 9.1, 8.8, 8.9, 9.0, 10.2, 13.1 and 18.1 %. 0.0004 is as good, but 0.0005 holds better on a finer grid.
- **Tested for the thickness and not taken over**: gasification of coke 5 times faster makes the zone 2.3 m thick, as in the journal, but the mean error rises to 11.2 % and no journal supports the factor (carbon monoxide slows the reaction down rather). Coke factor 0.5: 2.2 m thick and mean error 8.7 %, also without a source. No heat of fusion, another void of the soft ore, size of the soft ore x 0.4 and heat loss at the wall, tested with the settings before this change, make it worse or change nothing.
- **The simulator keeps one specific heat.** Its option Burden flow and liquid does not use this change: with it the gas temperature error against Muchi (1967) rises from 4.7 to 5.9 % (A) and from 2.6 to 3.0 % (D). The curves of 1967 were calculated with one specific heat themselves. The mean of six errors changes from 8.1 to 7.1 % (A) and from 7.3 to 7.6 % (D).

The comparison of contact surfaces below was made before this change (one specific heat, coke factor 0.2):

|  | Plug flow, one stream | Surface of Niu, nothing fitted | Surface of Onda, nothing fitted (before) | Surface of Niu, x 0.003 (fitted) |
|---|---|---|---|---|
| Solid temperature (13) | 11.9 % | 20.4 % | 18.1 % | 5.8 % |
| CO in the gas (15) | 26.6 % | 16.0 % | 17.8 % | 23.0 % |
| Gas utilisation (16) | 14.3 % | 10.0 % | 8.6 % | 10.0 % |
| Reduction of the ore (17) | 7.3 % | 15.6 % | 11.7 % | 6.5 % |
| Coke in the burden (14a) | 13.1 % | 25.0 % | 17.0 % | 4.3 % |
| Iron oxides and iron (14b) | 13.4 % | 21.5 % | 15.0 % | 7.9 % |
| Mean of the six | 14.4 % | 18.1 % | 14.7 % | 9.6 % |
| Cohesive zone starts, axis / wall (journal 16.2 / 19.6 m) | 13.3 / 15.6 m | 20.2 / 22.1 m | 17.2 / 20.4 m | 14.7 / 18.9 m |
| Cohesive zone ends, axis / wall (journal 18.5 / about 22 m) | 17.8 m / not molten | 23.1 / 23.6 m | 20.9 / 23.5 m | 18.0 / 22.1 m |
| Coke at the 2240 K line | 430 K too cold | 770 K too cold | 690 K too cold | 180 K too cold |

- **Contact surface of the liquid, measured for ironmaking.** Niu, Akiyama, Takahashi & Yagi, Tetsu-to-Hagane 82 (1996) 647, measured the wetted surface of beds that the liquid wets badly (contact angle 103 to 121 degrees, as iron and slag on coke) and fitted Eq. (5): a_w / a_t = 0.400 Re^0.218 We^0.0428 Fr^-0.0238 (1 + cos theta)^-0.0235, all points within 10 %. With their Table 1 for iron and slag it gives about 50 m2 per m3 of bed, two thirds of the coke. Before: 1.2 m2 per m3 from Onda et al. (1968). Niu et al. found that Onda gives only about a third of what they measured.
- **It does not replace the fitted factor for Shen et al.; the factor gets smaller, 0.003 instead of 0.125.** The surface is 40 times larger and the factor about 40 times smaller, so the exchange of heat and all six errors are the same as before. Without the factor the mean error is 18.1 % and the temperature error 20.4 %, worse than with Onda (14.7 and 18.1 %) and worse than plug flow (14.4 and 11.9 %). Tried: 0.002, 0.0025, 0.003, 0.004, 0.0075 and larger; mean 12.3, 10.2, 9.6, 9.8 % for the first four. The six maps are no independent test of this setting.
- **So the contact surface is not the reason for the factor. Likely reason: the heat balance of the journal's temperature map.** The gas enters at 2313 K. While it cools to 2240 K it can give about 45 Mcal per tonne of hot metal; heating all liquid from 1573 to 2240 K would take about 280. So the liquid must stay much colder than the coke, although the paper writes of strong heat transfer between all phases. In the model it reaches the tuyeres at 1833 K on average. The factor makes up for this and is not a property of the liquid.
- **The simulator uses the surface of Niu with nothing fitted.** Page Model, Across the radius, Ore and coke in the calculation = Burden flow and liquid. Against Muchi (1967), gas temperature: furnace D 2.6 % (Onda 7.2 %), furnace A 4.7 % (Onda 4.3 %); mean of the two 3.7 % against 5.8 %. For A the gas composition is also closer (CO2 16.3 % against 20.7 %, reduction 13.1 % against 24.4 %); for D CO2 is closer (11.3 against 16.3 %) and reduction worse (11.0 against 7.9 %). The liquid reaches the tuyeres at 1928 K (A) and 2010 K (D). Half or twice the heat exchange changes the gas temperature error by at most 0.8 points. The option stays off by default; the start setting, the mixed bed, does not change: 3.6 % for A.
- **Coke keeps its heat exchange.** The journal multiplies the gas-solid heat transfer by a factor that falls from 0.2 at 1473 K to 0.02 at 1673 K, "to account for bed movement and fusion" (Sec. II-B). Coke does not fuse, so only the share of the ore falls to 0.02 (`fusion_of: ore`). This is our reading: the paper prints one factor for the bed. Support: Dong et al. (2010), same group and same furnace, use a constant 0.3. With the factor on coke too the coke at the 2240 K line was 560 K too cold. Since Dec 25 coke has the 0.3 itself, see above.
- **Better than plug flow** in all six errors. The deadman comes out by itself as a cone about 2 m high on the axis, as in Figs. 6 and 10 of the journal.
- **Still off**: the burden is about 70 K too hot at the 1504 K line and 200 K too cold at the 2240 K line, the cohesive zone starts 0.7 m too high on the axis and is 0.5 m too thick, and the CO error is 21.0 %.
- **Sensitive** to the fitted factor: temperature error 7.6 % with x 0.0006 and 11.8 % with x 0.001. Also to the heat of fusion, which the paper does not print: 10 % more gives 14.6 %. Liquid volume 0.005 and 20 columns change the errors by at most 0.8 points. Rows of 0.1 m change them by up to 2.9 points (mean 9.9 %; that run still moved by a few K when it stopped) (`python scripts/validate_shen2015.py --flow`). Without sideways flow of the solids the mean error is 16.1 %.

| # | Assumption | Reason |
|---|---|---|
| 1 | Solids move as a potential flow (speed proportional to the slope of a potential) | used for the blast furnace by Wang, Lu & Zhou, Powder Technol. (2022) 117903; the paper itself uses a viscous flow |
| 2 | Deadman: slower than coke size / 9 per minute, connected to the axis; 100 times less mobile; coke 20 mm, 65 % solids | limit, coke size and solids from Sec. II-C of the paper; factor 100: Austin et al., ISIJ Int. 37 (1997) 458 |
| 3 | Liquid volume 0.003 of the bed; it sets the speed of the liquid | read from Fig. 10(d), 0.002 to 0.005; with 0.005 the mean error is 8.8 % |
| 4 | Contact surface of the liquid, with gas and with coke, = wetted surface of Niu et al. (1996); iron and slag apart, the two surfaces added | measured is the surface between liquid and packing; that the gas meets the same surface is our assumption. Measured with CaCl2 solutions on spheres of 10 mm, continuous flow (Re from 0.157). In the case of Shen et al. iron has Re about 5, inside; slag about 0.04, outside, where the flow breaks up into drops. Without the slag the Muchi errors change by at most 0.3 points in gas temperature. Coke counted as spheres |
| 5 | Heat exchange of the liquid x 0.0005, only for the case of Shen et al.; x 1 in the simulator | fitted, see above |
| 6 | Slag has the flow and heat properties of hot metal; in the case of Shen et al. coke has the specific heat of carbon and ore and liquid the rest of the mean of Muchi (1967); in the simulator all have that mean | one liquid, as in the paper; keeps the heat balance closed |
| 7 | The liquid drips straight down and does not go around the raceway | "almost vertically" in the paper; the detour is a 3D effect |
| 8 | R3 (molten FeO + coke) runs on the liquid, at the rate of Muchi (1967) | as before |
| 9 | Works with the averaged layers only, not with every layer calculated | the layers would have to be followed along curved paths |
| 10 | Only ore loses heat exchange with the gas when it softens; coke has the factor 0.3 | coke does not fuse; the paper prints one factor for the bed, Dong et al. (2010) a constant 0.3; see above |

### Gas flow, raceway and zones (Dec 26, 2026)

![Gas speed](docs/figures/app_validation_2015_gas.png)

Asked by yann: do the gas flow and the zones agree with the journal and with a furnace drawing (V-shaped layers, inverted-V cohesive zone, raceway, dripping iron and slag, deadman)?
New: `bfmodel/gasflow.py` (gas speed, streamlines), view **Gas flow** on the page *Model*, view *Gas flow* on *Validation* > Shen et al. (2015).

Gas speed against Fig. 9(b), 89 points read from the colours of nine slices (`validation/shen2015_gas_speed.csv`). Nothing was fitted to it:

| Setting | Typical error | of the journal's range | above the cohesive zone (to 15 m) |
|---|---|---|---|
| Burden flow and liquid | 0.68 m/s | 16 % | 0.46 m/s |
| Every layer calculated | 1.13 m/s | 26 % | 0.34 m/s |
| Settings of this journal | 1.26 m/s | 29 % | 0.39 m/s |
| Muchi (1967), mixed bed, no raceway | 1.19 m/s | 28 % | 0.99 m/s |

- Agrees: faster in the centre than at the wall, slower on the way down the shaft, twice as fast right below the cohesive zone (20 m, axis: 7.1 m/s, journal 7.1).
- Weak: about 6-15 % too slow in the shaft; 17.5 m, axis: 2.2 instead of 3.6 m/s, because our cohesive zone begins too high there; 22.5 m, axis: 2.1 instead of 6.4 m/s, because our deadman reaches higher.
- The journal's colours carry its own gas volume at a void of about 0.43, so the figure shows the speed between the particles, not over the empty section.

**Start setting of the page *Model* since Dec 26, 2026, chosen by yann: *Burden flow and liquid*** (gas from a raceway of 1.35 m, deadman, separate liquid; equations of Muchi 1967 otherwise). Mean of the errors
against Muchi (1967), *Mixed* -> *Burden flow and liquid*: A 14.7 -> 14.3 %, D 14.7 -> 14.6 % (gas temperature A 3.5 -> 4.7 %, D 6.1 -> 4.8 %). The cohesive zone of furnace A then lies lower: on the axis 21.3-22.6 m
instead of 18.5-20.8 m. With only a raceway added to the mixed bed the inverted V disappears. These numbers are with the heat data of 1967; since later that day the page starts with the corrected ones (list 3l).
`simulate2d`, the scripts and the pages *Validation*, *Design* and *Details* are unchanged.

**Drawing (view Layers).** Gas lines, raceway and deadman come from the calculation now (before: strokes at random places). The lines are streamlines, evenly spaced over the radius at the stock line (chosen by yann): read the amount of gas from the speed, not from their spacing. The V-shape of the layers is drawn only: 32.5 degrees at the stock line, mean of ore 35 and coke 30
(Yagi et al. 1982, Table 3), flat from 83 % of the height   # ASSUMED. The hearth with deadman, slag and iron below the tuyeres is schematic: the model ends at the tuyeres.

## Combined panels: heat transfer and reduction along the height (Dec 2026)

![B.F. (A)](docs/figures/combined_A.png)

Same layout as Fig. 5 of N. A. Spirin, Yu. G. Yaroshenko, V. V. Lavrov, *Development of heat-transfer circuits in the
blast furnace*, IOP Conf. Ser.: Mater. Sci. Eng. 150 (2016) 012022. In the app: first tab, *Layout*. All curves come
from this model; their furnace and data are different, so compare shapes only (assumptions: list 3d).

- Similar: CO falls and CO2 rises towards the top, Fe2O3 -> Fe3O4 -> FeO -> Fe follow one another, and coke
  gasification and the strong heat demand start at the zone boundary.
- Different: the boundary is lower (21.9 / 23.1 m against about 15.5 m), because the 1D model gasifies coke only once
  CO2 is used up (k2 as printed is slow, future work 1). m stays at 0.62-0.69 because the heat of reaction is not in it;
  m_app exceeds 1 just below the boundary and at the melting level.
- At about 3-5 m the burden is up to 4.3 K (A) / 3.2 K (D) hotter than the gas, from the heat of Fe2O3 -> Fe3O4. Fig. 5 of
  Spirin et al. is their case without such overheating.

## Future work (pekerjaan berikutnya)

The single list of what is still to be done; keep it current together with the assumptions above.

1. **Kinetic solution loss in 2D**: in use with the corrected heat data since Dec 26, 2026 (list 3l); open for the pages Validation and Details. History (deferred by yann, Dec 18): replace the 1273 K switch by R2/R6 kinetics (k2 as printed in 1967 is too slow). Dec 23, 2026: Yagi & Muchi (1970, p. 392) print k2 = 2.99x10^13 instead of 10^3; it works in 2D (`data/yagi1970b.yaml`). Checked Dec 23, 2026: not used in the simulator, because the temperature profiles get worse (see the productivity section).
2. **Scale operating data with the geometry** (option): e.g. blast and solids flow per unit volume or hearth area when the furnace size changes.
3. **Validate the wall heat loss for other shapes**: Eq. 83 was written for the paper's furnaces.
4. **Cohesive zone physics**: it is now displayed (1473-1673 K, Yu et al. 2022) and, with the layered gas flow, has its own flow resistance. Since Dec 24, 2026 the layers can be calculated one by one, with softening ore layers and coke windows (option). Left: plant data for the softening.
5. **Raceway / tuyere zone**: Eqs. 91-92 are in since Dec 23, 2026 (list 3f). Left: coke temperature from the overall heat balance (Eq. 90), eta from the raceway size, coal burnout against PCI rate.
6. **Cohesive-zone permeability** (Dec 20): layer voids (Dong et al. 2010) are in (`layered_voids`); the softening of ore layers in the CZ (`cz_softening`) is experimental: make it converge robustly and recalibrate the void so the tuyere pressure matches again. Also a radial ore/coke profile from plant data (journals give it only qualitatively).
7. **Indonesian burden and furnace data**: ore/pellet/coke properties and the geometry and operating data of an Indonesian blast furnace (needs plant data).
8. **Reduce the 2D gas-temperature gap** (mean error A 28 K, D 26 K vs 25 K and 34 K in 1D): radial heat dispersion, wall loss distribution, solution-loss temperature.
9. **Decide the seventeen assumptions in list 6.**
10. **Mass balance: full coke-ash and slag analysis, top-gas H2O** so that the minor elements and H close (needs plant data).
11. **Mass balance for Indonesian operation**: pellet, PCI and dolomite streams exist (each with its own analysis); the analyses and rates must come from the plant.
12. **Hot metal and slag**: composition is in since Dec 23, 2026 (list 3g). Si and S improved Dec 24, 2026. Left: Si and S against plant data (Si tested on one furnace pair only, S limited by the calculated slag), effect of basicity on Si and Mn, hot metal temperature from a hearth heat balance, slag viscosity / liquidus check.
13. **Close the basicity gap** (deferred by yann, Dec 18): computed B2 A 1.24 vs Table 1 1.18, D 1.05 vs 1.25. Find a coke-ash analysis from the literature (Al2O3, Fe2O3, CaO, SiO2 of coke ash of that era) to replace the unanalysed part (Al2O3 of the coke ash is in since Dec 23, 2026, list 3g; it does not change CaO/SiO2); check D slag rate (observed 42.9 vs calculated 48.8 t/h).
14. **Zone below the melting level (1970 cases)**: overheating mostly solved Dec 23, 2026 (coke surface). Left: about 300 K at the tuyeres for A (0.30), ore reduction too low at the melting level, liquid surface of the droplets (Mada's equation, as in Hashimoto et al. 2019), and whether the thesis furnace should use the coke surface too.
15. **Pressure in the concentrations**: 1 atm fits the 1967 figures, actual pressure fits the 1970 figures. The productivity paper (1970, p. 392) prints the actual pressure, with diffusivities ~ 1/P'; without it top pressure has no effect on production. Decide which form the thesis furnace should use.
16. **Tuyere level**: end the model at the tuyeres of Fig. 5 (25.25 m A, 26.05 m D) instead of the bottom of the bosh, and recalibrate.
17. **Early reduction in the shaft**: solved Dec 22, 2026 (ore size and CO diffusivity in R1). The 1970 whole-furnace runs fit better with the earlier settings; find out why.
19. **Productivity paper**: find why the top gas holds more CO2 than in the journal at low pressure, which weakens the effect of pressure and blast temperature; pre-reduced ore (Figs. 10-11).
18. **Furnace D, lower part**: f_s lags below 16 m in 1D.
20. **Layered gas flow of Yagi et al. (1982) in the simulator**: joined to the reactions of Muchi (1967) on Dec 23, 2026, as an option. The pressure drop was corrected on Dec 24, 2026 (voids of Ichikawa et al. 2017). Left: layer angles, voids and particle sizes from plant data; temperatures of furnace D with sloping layers; single cells near the cohesive zone keep moving without the raceway or on a finer radial grid; layers that even out on the way down; why the pressure of Figs. 8-9 of the 1982 paper comes out too high.

21. **2D model against Shen et al. (2015)**: burden flow, deadman and liquid are in since Dec 24, 2026 (option). Coke below the cohesive zone corrected Dec 24, 2026 (560 to 180 K too cold), cohesive zone Dec 25, 2026 (starts 0.7 instead of 1.5 m too high, 2.8 instead of 3.3 m thick, journal 2.3 m). Left: contact surface of the liquid from Niu et al. (1996) is in, but for this journal a factor of 0.0005 is still fitted, most likely because of its heat balance; constants of Hatano et al. (1980) for coke gasification.
22. **Separate ores** (list 3i, Dec 24, 2026). Left: analysis, RI, porosity and size of the ores of an Indonesian plant; softening and melting temperature of each ore; bed void of a mix with small pellets; fluxed pellet; a furnace or test with the reduction of each ore measured apart.
23. **Moisture of the charge** (list 3j, Dec 25, 2026). Left: measured moisture of each material by season; crystal water of lump ore; a drying rate per material. The coke for a wet charge is in since Dec 25, 2026 (list 3n).
24. **Balance of each compound** (list 3k, Dec 25, 2026). Left: measured mineral phases (Fe3O4) of the ores, FeO of the slag, amount and analysis of the dust, full ash analyses from the plant; ore and slag analysed for MgO at the same time.
25. **Corrected heat data** (list 3l, Dec 25, 2026). Left: the 1D model and the pages Validation and Details; gas utilisation of furnace D, 4 points too high; speed of the water-gas shift on lump ore and sinter, measured in the gas of a blast furnace; specific heats of the gases from NIST instead of Eq. (78) (probably a few % higher at 2300 K, to be checked); measured temperatures inside a furnace to test the profiles.
26. **Energy and CO2** (list 3m, Dec 25, 2026). Left: measured heating values of coke, coal and oil; top gas flow and analysis of a plant.
27. **Calculated coke rate** (list 3n, Dec 25, 2026). Left: why hydrogen (oil, coal) saves too much coke and the hot blast too little; cracking heat of oil; heat losses and coke rate of a plant; blast given and ore calculated.
28. **Iron reduced directly** (list 3o, Dec 25, 2026). Left: measured share of a furnace from its own gas and heat data; basis (iron or oxygen) of the literature values.
29. **Production figures** (list 3p, Dec 25, 2026). Left: gas analysis, blower blast, FeO in slag and dust of a plant; a journal for the two coefficients; why the 2D model uses so little hydrogen.
30. **Factors on the coke rate** (list 3q, Dec 25, 2026). Left: hot blast, coal and raw limestone against plant data; effect of top pressure; journal values instead of rules of thumb.
31. **Design for a given hot metal** (list 3r, Dec 25, 2026). Left: values of a real plant for r_d, heat losses and hydrogen use; check of the sulphur; furnace size from the output; passing the design on to the 2D model; a source for Nb; quartzite and dolomite as flux; Fe of the coke and coal ash; the slag without the unanalysed part also on page Model.

## 2D axisymmetric model (r, z), Dec 2026

`bfmodel/model2d.py` (`simulate2d("A")`) uses the same rates (`kinetics.py`), heats, gas-solid heat
transfer (Eq. 81) and Ergun law (Eq. 74) as the 1D model, on a grid of rows (dz = 0.2 m) and radial
columns (8 columns of equal width in r/R). What is new:

* **Gas** flows up in r and z. The pressure field follows Ergun in vector form with total moles
  conserved, so gas takes the more permeable path. Species are marched cell by cell in flow order
  with molar flows (N2, C, H, O conserved exactly), with the water-gas shift at equilibrium in each cell.
* **Solids** descend in plug flow, one stream tube per column; the ore/coke ratio can vary with radius.
* **Heat**: gas and solid energy solved together, wall loss at the outer ring, radial dispersion.
* **Boundaries where the material enters**: solids at the stock line, gas at tuyere level (blast
  composition, 2200 K). No shooting on T0: the top gas temperature and composition are results.
* Solution: Picard iteration from the 1D solution, rates under-relaxed, reaction heat partly implicit.
* Speed (Dec 20): rates of all cells at once with numpy (`bfmodel/kinetics_vec.py`, same equations
  as `kinetics.py`), and the species march done level by level (all cells whose upstream cells are
  done, together). Same result as the cell-by-cell code to round-off (`tests/test_speed2d.py`, which
  keeps the old loops `_rates_loop` / `_species_loop` as reference). Time for A: 15 s -> about 6 s
  (+2 s the first time for the 1D start, which is then cached). The app can also start from the
  previous 2D result (warm start, see list 3b): about 1 s after a small slider change.

Settings are in the `model2d:` block of each furnace file (assumptions in list 3b above). Run it with
`python scripts/run_case_2d.py A` (maps and profiles in `results/`) or in the app, tab **2D model (r, z)**.

Results with the default data (radially uniform burden), cross-section means:

| | B.F. (A) 2D | 1D | paper | B.F. (D) 2D | 1D | paper |
|---|---|---|---|---|---|---|
| Top gas T0 [K] | 616 | 617 | 572 | 599 | 592 | 575 |
| Top CO / CO2 | 0.255 / 0.172 | (given) | 0.239 / 0.184 | 0.251 / 0.186 | (given) | 0.224 / 0.198 |
| Gas T, mean abs. error vs figure (points of Dec 22) | 28 K | 25 K | | 26 K | 34 K | |
| Pressure at tuyeres [kg/cm2] | 2.99 | 3.01 | 2.96 | 2.82 | 2.80 | 2.83 |

The 2D model predicts the top gas from the blast, which the 1D model takes from Table 4, so its
agreement with Table 4 is a real check. The centre runs ~100 K hotter than the 1D profile and the outer
ring (wall loss) 200-300 K colder. Checks (`tests/test_model2d.py`): one column fed with the 1D tuyere
gas reproduces the 1D profiles (top gas within 25 K and 0.01; fs within 0.04); N2 and H conserved;
less ore in the centre makes the centre hotter and better reduced.

Not modelled in the default run: cohesive zone and its layer structure, raceway, ore/coke
layers with different void (options, list 3b). Not modelled at all: deadman, solid flow other than plug flow, radial gas inlet profile.

### Layered gas flow with the reactions (Dec 23, 2026)

Option that joins two journals: the gas flows through sloping ore and coke layers and a cohesive zone as in Yagi, Takeda & Omori (1982),
and reacts as in Muchi (1967). App: page *Model*, *Across the radius*, "Gas flows through ore and coke layers", with the two layer angles.
In Python: `simulate2d("A", settings=dict(gas_flow="layers", layer_angles={"ore": 35, "coke": 30}, raceway_depth=1.35))`.
Assumptions: list 3b.

![Layered gas flow in the app](docs/figures/app_layered_flow.png)

**Check of the flow** (`python scripts/check_layered_flow.py`): same furnace, layers and gas as the finite element model of the 1982 paper,
without cohesive zone and reactions; five rings at five levels.

| Ore / coke angle | Gas flow | Pressure |
|---|---|---|
| 35 / 30 deg | 4.6 % | 5.3 % |
| 30 / 30 deg | 5.1 % | 4.1 % |
| flat | 0.3 % | 3.1 % |

**Fit to Muchi (1967)**, RMSE / mean [%], cross-section means:

| | Gas T | Burden T | CO2 | CO | Ore reduction | Pressure | Tuyere pressure [kg/cm2] |
|---|---|---|---|---|---|---|---|
| A, mixed bed (default) | 3.6 | 4.4 | 19.5 | 8.7 | 17.3 | 2.3 | 2.99 |
| A, flat layers | 7.2 | 6.2 | 23.1 | 8.9 | 24.1 | 3.2 | 3.10 |
| A, 35 / 30 deg, raceway | 4.5 | 5.0 | 25.4 | 9.1 | 21.1 | 5.8 | 2.89 |
| A, 35 / 30 deg | 16.6 | 13.2 | 38.1 | 13.2 | 51.0 | 5.4 | 2.73 |
| D, mixed bed (default) | 3.1 | 4.2 | 13.1 | 10.5 | 10.4 | 3.3 | 2.82 |
| D, 32 / 30 deg, raceway | 9.4 | 9.0 | 19.4 | 12.4 | 8.8 | 1.6 | 2.76 |
| D, 35 / 30 deg, raceway | 13.0 | 11.6 | 33.9 | 16.9 | 30.2 | 1.7 | 2.68 |

- The mixed bed stays the default: its temperatures and gas composition fit the 1967 journal better, which calculated with a mixed bed itself.
- **Pressure (corrected Dec 24, 2026).** With the voids of Yagi et al. (0.36 / 0.45) the upper shaft had only half of the resistance it needs and the tuyere pressure was 2.29 (A) and 2.21 (D) kg/cm2; pressure error 22.7 and 16.2 %. With the ore-layer void measured for a blast furnace burden and the coke-layer void used with it (Ichikawa et al. 2017) it is 2.89 and 2.68 against 2.96 and 2.83 in the journal; error 5.8 and 1.7 %. Nothing is fitted.
- With 35 / 30 deg the cohesive zone becomes an inverted V by itself: for A with the raceway it starts at 19.0 m on the axis and 23.4 m at the wall.
- **Furnace D reacts strongly to the layer angles.** Its layers are thinner (39 + 46 cm instead of 60 + 53 cm), so the same angles take more ore from the centre (0.42 of the mean): with 35 / 30 deg the zone climbs to 10.5 m on the axis and the gas temperature error rises to 13 % (8.5 % with the old voids). With 32 / 30 deg it is 9.4 %. The journal prints no angles.
- Without the raceway hot gas enters on the axis as well and the zone climbs to 11 m there; single cells then do not settle within 800 iterations. The app says so when it happens.

### Zones: cohesive zone, direct and indirect reduction (Dec 2026)

`bfmodel/zones2d.py` classifies every 2D cell by its solid temperature and splits the ore oxygen
removal into indirect (gas) and direct (carbon) reduction. The app (tab **2D model**, section *Zones*)
draws the zone map with the cohesive-zone boundaries and the two reduction-rate maps, and gives the degree of direct reduction rd;
`scripts/run_case_2d.py` writes `results/zones_<furnace>_2d.png`.

| B.F. (A), default data | uniform burden | less ore at the centre (0.4 / 1.1 / 1.1) |
|---|---|---|
| Degree of direct reduction rd | 0.42 | 0.43 |
| Volume: lumpy indirect / mixed / direct / cohesive (soft., soft.+melt., molten) / dripping | 75 / 8 / 7 / 6 (3, 1, 2) / 3 % | 74 / 8 / 7 / 6 (3, 1, 2) / 5 % |
| Cohesive-zone shape | nearly flat, 22.4-23.8 m, dips at the wall | inverted V, apex at 15 m |

**Mixed zone (Dec 25, 2026).** Between indirect and direct reduction both run side by side. Its limits follow from the calculation:

| Case | mixed zone, solid temperature | shape |
|---|---|---|
| Shen et al. (2015), burden flow and liquid | 957 to 1370 °C | wide; ends inside the cohesive zone |
| Shen et al. (2015), settings of the journal | 974 to 1406 °C | wide; ends at the end of the cohesive zone |
| B.F. (A), equations of Shen et al. (2015) | 1032 to 1403 °C | wide; ends at the end of the cohesive zone |
| B.F. (A), equations of Muchi (1967) | 976 to 1014 °C | thin band: this model gasifies all CO2 above 1000 °C at once (assumed switch) |

Nicolle, *Metall. Res. Technol.* 120 (2023) 108, doi:10.1051/metal/2022098: coke gasification starts at about 950 °C, and above it the reduction is partly or entirely direct. Shen et al. (2015) print the reactions but no map or share of indirect and direct reduction, so the zone cannot be checked against them.

**Sources for the cohesive zone (peer-reviewed):**
- Dong, X., Yu, A., Chew, S., et al. (2010). Modeling of blast furnace with layered cohesive zone.
  *Metall. Mater. Trans. B* 41, 330-349, doi:10.1007/s11663-009-9327-y. CZ = 1473-1673 K; three layers
  by the normalised shrinkage ratio (softening 0-0.5, softening + melting 0.5-0.7, molten 0.7-1.0).
- Yu, X., Li, Y., Xu, H., Shen, Y. (2022). *Powder Technol.* 407, 117646, doi:10.1016/j.powtec.2022.117646.
  CZ labelled by the solid temperatures 1473-1673 K.
- Muchi, I. (1967). *Trans. ISIJ* 7, 223: ore melting at 1673 K (the model's R1 -> R3 switch).
- For comparison: Fan, X., Jiao, K., Zhang, J., Wang, R. (2021). *ISIJ Int.* 61, 1758-1767,
  doi:10.2355/isijinternational.ISIJINT-2020-693 (dissected furnaces): the real range depends on the
  burden, e.g. softening about 1373 K, melting 1473-1523 K, dripping about 1723 K in one furnace. For an
  Indonesian burden, set the two temperatures from its softening-melting test (sliders in the app).

**Why the cohesive zone sits low and flat (checked Dec 20, 2026).** The geometry is not the cause:
for B.F. (A) the cohesive zone (22.4-23.8 m) lies in the bosh (21.2-24.7 m), and dissected furnaces
also have the root near the tuyeres (Fan et al. 2021: Fangda 1050 m3 "from the lower part of stack
to the upper part of tuyere"; Laigang 125 m3 root 0.5 m above the raceway; LKAB experimental BF:
about 1/4 of the working height). What is not realistic is the flat, thin shape (about 2 m). Causes:
(1) Muchi's own temperature field (Fig. 6: gas 1390 K at 22 m, 2200 K only at the tuyeres);
(2) gas enters over the whole section, (3) uniform burden and one void fraction for ore and coke.
With the raceway option the gas enters near the wall: the wall side gets hotter and the centre
(deadman side) colder, so the cohesive zone does not rise in the centre (figure
`results/zones_A_2d_raceway.png`). In real furnaces the central gas flow that lifts the
inverted V comes from the permeability of the coke layers and the central coke (Dong et al. 2010;
Fan et al. 2021), which this model does not have yet: one void fraction for all burden (future work 6).
Journals report the radial ore/coke ratio only qualitatively (low or zero at the centre with central
coke charging: Dong et al. 2010; Li et al., Processes 8 (2020) 239), so a numerical radial profile must
come from the plant (burden profile or radar measurement).

**Ore and coke layers (Dec 20, 2026).** With the layer voids of Dong et al. (2010) (ore 0.45, coke
0.53 for A) a coke-rich centre becomes only about 11 % less resistant, so the cohesive-zone shape
hardly changes (with ore share 0.4/1.1/1.1 the apex moves from 15.3 m to 13.8 m). The big effect in a
real furnace comes from the softening ore layers in the cohesive zone, which force the gas sideways
through the coke slits (Dong et al. 2010). That is in the model as the experimental option
`cz_softening`: with the settings of Dec 22, 2026 it hardly moves the cohesive zone (top 22.3 m instead of
22.4 m for A, uniform burden; with the previous settings 20.7 m instead of 21.8 m) and raises the tuyere
pressure to 6.3 kg/cm2 against the paper's 2.96, so it cannot be used with
Muchi's calibration as it is.

With a uniform burden the cohesive zone is flat; charging less ore (more coke) at the centre gives
the inverted-V shape that is typical of a real furnace. The cohesive zone is a display only: its
softening, layer structure and pressure drop are not in the model (future work 4).

## Layer view: sinter, lump ore, pellet and coke (Dec 2026)

![B.F. (A), Table 1 materials](docs/figures/layers_A.png)

The app tab **Ore and coke layers** draws every charge as a coke layer and an ore layer. The layers descend,
soften and melt where the calculated solid temperature says so. Gas lines come from the 2D result. Move the pointer over the furnace for a magnified
view (particles to scale) and the model values at that point. Temperatures come from the 1D model or from the
last 2D result. Without the app:

```bash
python scripts/run_layers.py A                    # results/layers_A.html, open in a browser
python scripts/run_layers.py A --mix 70,0,30      # sinter, lump ore, pellet in the ore volume (drawing only)
python scripts/run_layers.py A --2d --ore-profile 0,0.5,1 0.4,1.1,1.1
```

**Fit with the papers.** The equations treat the burden as a uniform mixture, so this is a drawing and no result
changes. The amounts are Muchi's (Table 1, volumes per charge):

| | B.F. (A) | B.F. (D) |
|---|---|---|
| Sinter / lump ore / pellet, share of the ore volume | 70.6 / 28.8 / 0.6 % | 87.9 / 12.1 / 0 % |
| Coke / ore layer (with fluxes) at the stock line | 60 / 53 cm | 39 / 46 cm |
| Charge volume x charges per day, against Fs (Table 2) | 267.8, 271.7 m3/hr | 223.8, 223.8 m3/hr |

Pellet was almost absent in these furnaces ("Metal, pellet" in Table 1), so a visible pellet layer needs an own mix.
To let layers affect the gas flow, use the 2D option `gas_flow="layers"` (or `layered_voids` and `cz_softening`), list 3b.
A new furnace file needs a `charge:` block for this view.

## Checking R1 (indirect reduction by CO) on its own

`python scripts/validate_R1.py` checks the rate constant k1 against Fig. 1, then integrates
single hematite particles in CO with the same `rate_R1` the furnace uses and compares them
with the measured points of Fig. 2 (`validation/paper_fig2_R1.csv`). The paper does not give the
test gas. Refs. 21-22 are taken as pure CO; refs. 23-24 (1173 K = 900 C, 2 cm particles) as
26% CO / 74% N2 (assumed, fitted; column `x_CO`). With pure
CO those two come out 2-3 times too fast. None of the paper's constants are changed for this.

## Validation of each reaction (R1-R7)

`python scripts/validate_reactions.py` (and the **Reaction validation (R1-R7)** tab of the app)
checks every reaction against what the paper offers:

| Reaction | Lab data in the paper | What is checked | Result |
|---|---|---|---|
| R1 CO reduction | Figs. 1, 2 | k1 line, single particles, f_s/CO/CO2 profiles | k1 exact; Fig. 2 matches at all four conditions (error 0.01-0.07), with 26% CO assumed for the 1173 K tests |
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
within about 40 K. The gap comes from R1 being too fast above 848 K
(cause found on Dec 22, 2026: the ore was given the mean size of ore and coke; this section describes the state before that):

1. Above 848 K Eq. 12 uses D_CO = 2.592e-6 T^2, while Eq. 8 below 848 K uses T^1.78. At 848 K this
   is a jump of about 4x in diffusivity, so indirect reduction speeds up sharply.
2. Reduction finishes early (furnace D: fs = 0.61 at 16 m vs 0.36 in the paper), so little FeO is left
   for direct reduction / solution loss, which is the main heat sink in the lower shaft.
3. The shooting closure (gas must reach 2200 K at the tuyere) then lowers T0 to balance the heat,
   which shifts the whole profile 100-300 K down.

Sensitivity (shooting closure, mean absolute T error vs. paper points, A | D; made with the points read by eye before Dec 22, 2026):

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

**Replaced on Dec 22, 2026: T^2 as printed is the default again, with the right ore size (see the validation section).**

**Superseded decision of Dec 13, 2026: T^1.78 above 848 K.** The PDF prints T^2 in Eq. 12
(checked by yann), but T^1.78 is consistent with Eq. 8 and with the paper's own furnace profiles, so
we treat T^2 as a likely misprint. This is a departure from the printed paper. To use the printed
value, pick 2.0 in the sidebar (now the default) ("CO diffusivity exponent above 848 K") or pass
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
