const fs = require("fs");
const path = require("path");
const {
  Document, Packer, Paragraph, TextRun, HeadingLevel, AlignmentType, Table, TableRow, TableCell,
  WidthType, ShadingType, ImageRun, LevelFormat, TableOfContents, PageBreak, Footer, PageNumber,
  BorderStyle,
} = require("docx");

const FIG = process.argv[2];
const OUT = process.argv[3];
const FONT = "Calibri";
const W = 9026; // A4 text width at 1in margins (DXA)

// ---------- helpers
function runs(text, base = {}) {
  // **bold** and _italic_ markup
  const out = [];
  const re = /(\*\*[^*]+\*\*|~[^~]+~)/g;
  let last = 0, m;
  while ((m = re.exec(text)) !== null) {
    if (m.index > last) out.push(new TextRun({ text: text.slice(last, m.index), ...base }));
    const t = m[0];
    if (t.startsWith("**")) out.push(new TextRun({ text: t.slice(2, -2), bold: true, ...base }));
    else out.push(new TextRun({ text: t.slice(1, -1), italics: true, ...base }));
    last = m.index + t.length;
  }
  if (last < text.length) out.push(new TextRun({ text: text.slice(last), ...base }));
  return out;
}
const P = (t, opts = {}) => new Paragraph({ children: runs(t), spacing: { after: 120 }, ...opts });
const H1 = (t) => new Paragraph({ heading: HeadingLevel.HEADING_1, children: [new TextRun(t)] });
const H2 = (t) => new Paragraph({ heading: HeadingLevel.HEADING_2, children: [new TextRun(t)] });
const H3 = (t) => new Paragraph({ heading: HeadingLevel.HEADING_3, children: [new TextRun(t)] });
const B = (t, level = 0) => new Paragraph({ numbering: { reference: "bullets", level }, children: runs(t), spacing: { after: 60 } });
const EQ = (t, num) => new Paragraph({
  alignment: AlignmentType.LEFT, indent: { left: 567 }, spacing: { before: 60, after: 60 },
  children: [new TextRun({ text: t, font: "Cambria Math", size: 21 }),
    ...(num ? [new TextRun({ text: `\t(${num})`, font: FONT, size: 20 })] : [])],
  tabStops: [{ type: "right", position: W }],
});
const NOTE = (t) => new Paragraph({
  children: runs(t, { size: 20 }), spacing: { before: 60, after: 120 }, indent: { left: 284 },
  border: { left: { style: BorderStyle.SINGLE, size: 12, color: "C0504D", space: 8 } },
});

function table(header, rows, widths) {
  const total = widths.reduce((a, b) => a + b, 0);
  const cell = (text, isHead, w) => new TableCell({
    width: { size: w, type: WidthType.DXA },
    shading: isHead ? { fill: "D9E2F3", type: ShadingType.CLEAR, color: "auto" } : undefined,
    margins: { top: 50, bottom: 50, left: 90, right: 90 },
    children: [new Paragraph({ children: runs(String(text), { size: 18, bold: isHead || undefined }) })],
  });
  return new Table({
    width: { size: total, type: WidthType.DXA }, columnWidths: widths,
    rows: [new TableRow({ tableHeader: true, children: header.map((h, i) => cell(h, true, widths[i])) }),
      ...rows.map(r => new TableRow({ children: r.map((c, i) => cell(c, false, widths[i])) }))],
  });
}
const gap = () => new Paragraph({ spacing: { after: 80 }, children: [] });

function figure(file, caption, widthIn = 6.2) {
  const buf = fs.readFileSync(path.join(FIG, file));
  const w = buf.readUInt32BE(16), h = buf.readUInt32BE(20);
  const wpx = widthIn * 96, hpx = wpx * h / w;
  return [
    new Paragraph({ alignment: AlignmentType.CENTER, keepNext: true, spacing: { before: 120 },
      children: [new ImageRun({ type: "png", data: buf, transformation: { width: wpx, height: hpx },
        altText: { title: caption, description: caption, name: file } })] }),
    new Paragraph({ alignment: AlignmentType.CENTER, spacing: { after: 200 },
      children: runs(caption, { size: 18, italics: true }) }),
  ];
}

// ---------- content
const c = [];
c.push(new Paragraph({ heading: HeadingLevel.TITLE, children: [new TextRun("1D and 2D Blast Furnace Model after Muchi (1967)")] }));
c.push(P("**Reactions, assumptions and validation**", { alignment: AlignmentType.LEFT }));
c.push(P("Prepared for yann · Model version: GitHub riandyrzk/bf-model, main branch · updated 22 December 2026"));
c.push(P("Reference: I. Muchi, “Mathematical Model of Blast Furnace”, ~Transactions ISIJ~ 7 (1967) 223–237. Equation, table and figure numbers in this document refer to that paper unless stated otherwise."));

// 1
c.push(H1("1. Purpose and summary"));
c.push(P("This document explains, reaction by reaction, how the 1D steady-state blast furnace model was built from Muchi (1967): which equations and constants come from the paper, how the code implements them, every assumption or departure from the paper and why it was made, and how each part was checked against the paper's own data."));
c.push(P("**Main findings**"));
c.push(B("All seven reactions are implemented with the paper's rate expressions and constants. One printed constant has been changed: the CO-diffusivity exponent above 848 K (Eq. 12, T² → T^1.78, a likely misprint; see Section 3). Where the paper is silent, values were assumed and are listed in Section 6."));
c.push(B("Only two reactions have laboratory data in the paper: R1 (CO reduction, Figs. 1–2) and R4 (limestone, Fig. 3). Both are reproduced: Fig. 2 within 0.01–0.07 in f_s and Fig. 3 within 0.03–0.04 in f_l."));
c.push(B("In the furnace (B.F. A and D), gas composition (CO, CO₂, H₂) and the reduction degree follow Figs. 6–7 closely. CO₂ disappears 21–22 m below the stock line, as in the paper."));
c.push(B("Gas temperatures follow Figs. 6–7 within 24 K (A) and 15 K (D) on average, and limestone decomposes at the right height. With a calibrated void fraction of 0.30 the pressure at the tuyeres also matches (2.96 and 2.76 vs paper 2.96 and 2.83 kg/cm²)."));

// 2
c.push(H1("2. Model set-up"));
c.push(H2("2.1 Domain and assumptions of the paper"));
c.push(P("The model covers the packed bed from the stock line (z = 0) down to the tuyere level (z = H). Following Sec. III-1 of the paper:"));
c.push(B("steady state; all variables are averages over the furnace cross-section (one-dimensional in height z);"));
c.push(B("the volume flow of solids F_s and the bed void fraction ε are constant along the height;"));
c.push(B("gas flows upward, solids downward (counter-current plug flow);"));
c.push(B("the ore melts at 1400 °C (1673 K). Above this temperature indirect reduction (R1) is used, below it (in depth) direct reduction of molten wüstite (R3)."));
c.push(H2("2.2 Geometry"));
c.push(P("The furnace profile is taken from Fig. 5: a conical shaft from the stock-line diameter D₀ to the belly diameter D_b, a cylindrical belly, and a bosh narrowing to the tuyere diameter D₁. The cross-section A_z = πD_z²/4 and the wall perimeter πD_z enter the balances. The shaft and bosh angles computed from the dimensions (84°57′ and 81°52′ for B.F. A) agree with Fig. 5, which is checked by a unit test."));
c.push(table(["Dimension", "B.F. (A)", "B.F. (D)"], [
  ["Stock-line diameter D₀ [m]", "6.7", "7.2"], ["Belly diameter D_b [m]", "10.0", "10.8"],
  ["Tuyere diameter D₁ [m]", "9.0", "9.8"], ["Shaft / belly / bosh height [m]", "18.7 / 2.5 / 3.5", "19.15 / 2.7 / 3.34"],
  ["Stock line to tuyere H [m]", "24.7", "25.19"], ["Bed volume [m³]", "1482", "1760"],
], [4026, 2500, 2500]));
c.push(gap());
c.push(P("**Variable geometry.** The inner profile is built from sections, from the stock line down: throat (diameter D₀, height L_t below the stock line), shaft (cone D₀ → D_b, height L_s), belly (D_b, L_b), bosh (cone D_b → D₁, L_bosh) to the tuyere level, and the hearth (D₁, L_h) below. The paper's furnaces have no throat below the stock line (L_t = 0). Any other shape can be given point by point (depth, diameter; straight lines in between). Both the 1D and 2D models accept every shape; the hearth and the throat above the stock line count only in the inner volume. Geometry can be changed in the app (sidebar and Geometry tab), in the data file, or with --geo in the scripts. The shaft angle ω₁ (tan ω₁ = L_s / ((D_b − D₀)/2)) and the bosh angle ω₂ (tan ω₂ = L_bosh / ((D_b − D₁)/2)), measured from the horizontal as in the paper, can also be set directly; the app then computes either the height or the diameter of that section and shows which one. By default the shaft angle is varied as in Yu, Li, Xu and Shen, Powder Technology 407 (2022) 117646: belly, bosh, hearth and shaft height fixed, the shaft wall pivots about the belly and the throat diameter follows (they study 77–83° on a 4300–5000 m³ commercial furnace). Muchi's furnaces are smaller (A 85.0°, D 84.6°); at 77° furnace A would get a 1.4 m throat, so the journal range fits a furnace of that size."));
c.push(H2("2.3 State variables and balance equations"));
c.push(P("Nine ordinary differential equations (Eqs. 66–74) are integrated along z for:"));
c.push(table(["Symbol", "Meaning", "Equation"], [
  ["T", "gas temperature [K]", "66"], ["t", "solid temperature [K]", "67"], ["f_s", "fractional reduction of iron ore", "68"],
  ["f_l", "fractional decomposition of limestone", "69"], ["x, y, w", "mole fractions of CO, CO₂, H₂", "70–72"],
  ["ρ_b", "bulk density of solids [kg/m³ bed]", "73"], ["p", "gas pressure [kg/m²]", "74"],
], [1500, 5526, 2000]));
c.push(gap());
c.push(P("Two algebraic equations give the gas density at standard state and the gas volume flow:"));
c.push(EQ("ρ = 1.2507 + 0.7261·y − 1.1614·w − 0.4471·v", "75"));
c.push(EQ("F = 47.4·F_b / (1 − x − y − w − v)", "76"));
c.push(P("Eq. 76 is the nitrogen balance (47.4 = 0.79 × 60, F_b in Nm³/min). The H₂O fraction v follows from the constant total hydrogen flow ψ = F(w + v) (Eq. 64)."));
c.push(P("**Gas temperature (Eq. 66).** The gas exchanges heat with the solids (q₃), loses heat through the wall, and receives the gas generated by reactions:"));
c.push(EQ("dT/dz = [A_z(q₁ + 22.4·C·q₂·T + q₃) + πD_z·U·(T − T_we)] / [ρF(C + T·dC/dT)]", "66"));
c.push(P("**Solid temperature (Eq. 67):**"));
c.push(EQ("dt/dz = A_z(q₃ + C_s·t·q₅ + q₄) / [ρ_b·F_s·(C_s + t·dC_s/dt)]", "67"));
c.push(P("Here q₁ and q₄ are the reaction heats taken up by the gas and by the solids (fractions α′…ζ′; the paper sets all to 1, so all reaction heat goes to the solids and q₁ = 0), q₂ is the mass of gas generated, q₅ the mass lost by the solids, and q₃ = 6(1 − ε)h_p(T − t)/(φd_p) the gas–solid heat transfer. h_p comes from the Ranz correlation (Eq. 81)."));
c.push(P("**Conversions and gas composition (Eqs. 68–72).** With R_i = R1 above the melting level (ζ = 1, ξ = 0, τ = 1) and R_i = R3 below it (ζ = −1, ξ = 1, τ = 0):"));
c.push(EQ("df_s/dz = A_z(R_i + R5) / (3F_s·c_H0)", "68"));
c.push(EQ("df_l/dz = A_z·R4 / (F_s·c_L0)", "69"));
c.push(EQ("dx/dz = 22.4A_z[(ζ + ξx)R_i + (x − 2)R2 + x·R4 + (x − 1)R6] / F", "70"));
c.push(EQ("dy/dz = 22.4A_z[(ξy − τ)R_i + (y + 1)R2 + (y − 1)R4 + y·R6] / F", "71"));
c.push(EQ("dw/dz = 22.4A_z[ξw·R_i + w·R2 + w·R4 + R5 + (w − 1)R6] / F", "72"));
c.push(P("These were re-derived from the species balances (gas moving upward, z downward) and agree with the paper's signs."));
c.push(P("**Bulk density and pressure (Eqs. 73–74):**"));
c.push(EQ("dρ_b/dz = −A_z·[(16 + 12ξ)R_i + 12R2 + 44R4 + 16R5 + 12R6] / F_s", "73"));
c.push(EQ("dp/dz = f_k(1 − ε)G²p°T / (g_c·ε³·d_p·ρ·T°·p),   f_k = 1.75 + 150(1 − ε)/Re", "74"));
c.push(H2("2.4 Physical properties"));
c.push(B("Gas specific heat C from Eq. 78 (mixture of CO, CO₂, H₂, H₂O, N₂); viscosity μ = 4.960×10⁻³ T^1.5/(T + 103)."));
c.push(B("Solid specific heat C_s = 0.1897 + 3.147×10⁻⁵ t (A, Eq. 79) and 0.1913 + 3.464×10⁻⁵ t (D, Eq. 80); t is used in K as printed."));
c.push(B("Mass transfer coefficients from Sh = 2 + 0.55 Re^½ Sc^⅓ (Eq. 7); heat transfer coefficient from Nu = 2 + 0.60 Re^½ Pr^⅓ (Eq. 81). The gas conductivity, which the paper does not give, is taken as k = Cμ/Pr with Pr = 0.72 (assumed)."));
c.push(B("Wall heat transfer coefficient U from Eq. 83 with the heat loss of Eq. 106: U ≈ 23 kcal/m²·h·K for A and 24 for D."));
c.push(H2("2.5 Numerical method and top boundary closure"));
c.push(P("The equations are integrated downward from the top of the bed with the Runge–Kutta–Gill method, as in the paper, with a step of 0.02 m (0.05 m in the app; results are the same within 1 K). After each step the water-gas shift R7 is brought to equilibrium (Section 4.7)."));
c.push(P("**Closure (assumption).** The paper integrates from the top using T₀, t₀ and the top-gas composition obtained from overall heat and material balances, and then adjusts operating conditions until the tuyere-level temperatures agree (Sec. III-1, steps 1–3). Integrating a counter-current bed from one end is extremely sensitive to the top gas temperature: a change of a fraction of a kelvin decides whether the profile stalls in the thermal reserve zone at about 800 K or runs away above 3000 K. The model therefore adjusts T₀ by bisection until the gas reaches the tuyere-level temperature T_m = 2200 K (read from Figs. 6–7). The resulting T₀ is 603 K for A (paper 572 K) and 556 K for D (paper 575 K). The option “fixed T₀” in the app integrates with the paper's T₀ unchanged and shows that sensitivity."));
c.push(H2("2.6 Data files"));
c.push(P("All numbers are kept in editable YAML files: data/kinetics.yaml (rate constants, equilibria, diffusivities, heats of reaction) and data/furnace_A.yaml, data/furnace_D.yaml (geometry, Tables 1–6, assumed values marked # ASSUMED, numerical options). The paper's figure data used for validation are CSV files in validation/."));

// 3 overview table
c.push(H1("3. The seven reactions at a glance"));
c.push(table(["", "Reaction", "Paper Eqs.", "Lab data in paper", "Code"], [
  ["R1", "(1/3)Fe₂O₃ + CO = (2/3)Fe + CO₂", "1–18", "Figs. 1, 2", "rate_R1"],
  ["R2", "C + CO₂ = 2CO (solution loss)", "19–28", "none", "rate_R2"],
  ["R3", "FeO(l) + C = Fe(l) + CO", "29–35", "none", "rate_R3"],
  ["R4", "CaCO₃ = CaO + CO₂", "36–46", "Fig. 3", "rate_R4"],
  ["R5", "(1/3)Fe₂O₃ + H₂ = (2/3)Fe + H₂O", "47–54", "none", "rate_R5"],
  ["R6", "C + H₂O = CO + H₂", "55–61", "none", "rate_R6"],
  ["R7", "CO + H₂O = CO₂ + H₂ (equilibrium)", "62–65, 77", "not needed", "shift_equilibrium"],
], [600, 3426, 1300, 1600, 2100]));
c.push(gap());
c.push(P("All rates are expressed in kgmol per m³ of bed per hour. Gas concentrations are written as 273·(mole fraction)/(22.4·t), i.e. at 1 atm, exactly as in the paper; an option allows the real pressure to be used instead. The rate functions are “local”: they only need the local state, so they can be reused unchanged in a later 2D or 3D model."));

// 4 reactions
c.push(new Paragraph({ children: [new PageBreak()] }));
c.push(H1("4. Reaction-by-reaction description"));

// R1
c.push(H2("4.1 R1 – Indirect reduction of iron ore by CO"));
c.push(EQ("(1/3)Fe₂O₃ + CO ⇄ (2/3)Fe + CO₂,     R1* = −dn_CO / (V_B·dθ)", "1, 2"));
c.push(H3("Paper model"));
c.push(P("An unreacted-core model with three resistances in series: gas-film diffusion (Eq. 3), diffusion through the reduced iron shell (Eq. 4) and chemical reaction at the core interface (Eq. 5). Combined (Eq. 6):"));
c.push(EQ("R1* = πd_p²φ⁻¹N · 273(x − x_e)/(22.4t) / [ 1/k_f1 + (d_p/2){(1 − f_s)^(−1/3) − 1}/D_s1 + {(1 − f_s)^(2/3)·k₁(1 + 1/K₁)}⁻¹ ]", "6"));
c.push(table(["Quantity", "Paper expression / value", "Eq."], [
  ["Gas-film coefficient k_f1", "Sh = k_f1·d_p/D_CO = 2 + 0.55Re^½Sc^⅓", "7"],
  ["CO diffusivity D_CO [m²/h]", "2.592×10⁻⁶ T^1.78 at all T (paper prints T² above 848 K)", "8, 12"],
  ["Intraparticle diffusivity D_s1", "D_CO(t)·ε_v·ξ, ε_v = 0.53 + 0.47ε_p, ξ = 0.238ε_p + 0.04", "9–11"],
  ["Rate constant k₁ [m/h]", "347·exp(−3460/t)  (E = 6.9 kcal/mol)", "13"],
  ["K₁, t < 848 K", "f_s < 0.111: exp(4.91 + 6235/t); f_s > 0.111: exp(−0.7625 + 543.3/t)", "14, 15"],
  ["K₁, t > 848 K", "f_s < 0.111: exp(4.91 + 6235/t); 0.111–0.333: exp(2.13 − 2050/t); > 0.333: exp(−2.642 + 2164/t)", "16–18"],
  ["Ore particles per m³ bed N", "4.49×10⁴ (from B.F. A operating data)", "Sec. II-1"],
  ["Heat of reaction [kcal/kgmol CO]", "−7.88×10³ (Fe₂O₃→Fe₃O₄), +7.12×10³ (Fe₃O₄→FeO), −5.45×10³ (FeO→Fe)", "Sec. III-2"],
], [2500, 5526, 1000]));
c.push(H3("Implementation"));
c.push(P("bfmodel/kinetics.py, function rate_R1, writes Eq. 6 term by term. The film term uses the gas temperature T, the intraparticle diffusivity and k₁ use the solid temperature t (as the paper states for Eq. 9). K₁ is chosen from t and the reduction stage f_s (0.111 = end of Fe₂O₃→Fe₃O₄, 0.333 = end of Fe₃O₄→FeO). In the furnace, R1 feeds f_s (Eq. 68), CO and CO₂ (Eqs. 70–71 with ζ = 1, ξ = 0, τ = 1), the gas mass term q₂ (0.7261) and solid mass term q₅ (16). The reaction heat is chosen by the f_s stage. R1 is switched off below the melting level, where R3 takes over."));
c.push(H3("Assumptions and differences from the paper"));
c.push(B("**Equilibrium CO fraction x_e (interpretation).** The paper does not write x_e explicitly. Because R1 does not change the sum CO + CO₂, x_e = (x + y)/(1 + K₁) is used."));
c.push(B("**No re-oxidation (addition).** R1 is not allowed to become negative. The paper does not model re-oxidation of the burden, and a negative value would only appear numerically when x < x_e."));
c.push(B("**Shape factor φ = 1 and ore porosity ε_p = 0.30 (assumed).** The paper gives neither for the furnace burden."));
c.push(B("**CO diffusivity above 848 K (departure from the printed paper).** The PDF prints Eq. 12 as D_CO = 2.592×10⁻⁶ T² (checked by yann), while Eq. 8 below 848 K is 2.592×10⁻⁶ T^1.78. With T² the diffusivity jumps about 4 times at 848 K, R1 runs too fast in the furnace, reduction ends too early, little FeO is left for the heat-absorbing direct reduction in the lower shaft, and the shooting closure then lowers T₀ so that the whole temperature profile falls 100–300 K below Figs. 6–7. With T^1.78 the mean gas-temperature error drops from 146 K to 24 K (A) and from 201 K to 110 K (D; 15 K after the ore particle number of D was calibrated, Section 6), while CO, CO₂ and f_s stay close to the paper. T² is therefore treated as a misprint and T^1.78 is the default. The printed value can be selected in the app (CO diffusivity exponent above 848 K = 2.0) or with kinetics_overrides {R1: {D_CO: {n_high: 2.0}}}. Other assumed values (void, Pr, k₂, wall loss, T_m) were tested and do not close the gap."));
c.push(B("**Heat of reaction below 848 K (as in the paper).** The paper chooses the heat by f_s stage only. An option (wustite_unstable_heat) uses Fe₃O₄ → Fe directly below 848 K; it is off by default."));
c.push(H3("Validation"));
c.push(P("**Fig. 1 – rate constant.** Eq. 13 gives log₁₀k₁ = 1.26 (cm/min) at 1/t = 1.0×10⁻³ and 0.51 at 1.5×10⁻³, on the paper's line; the activation energy 3460 × 1.987 = 6.88 kcal/mol agrees with the stated 6.9."));
c.push(P("**Fig. 2 – single hematite particles.** Each test is reproduced by integrating Eq. 2 for one particle with the same rate_R1 function the furnace uses (N = 1, dense hematite 5240 kg/m³ × (1 − ε_p))."));
c.push(table(["Test (Fig. 2)", "Conditions", "Gas", "Mean |error| in f_s"], [
  ["Ref. 21", "d_p 0.07 cm, 673 K, ε_p 0", "100% CO (assumed)", "0.070"],
  ["Ref. 22", "d_p 0.56 cm, 773 K, ε_p 0.25", "100% CO (assumed)", "0.011"],
  ["Ref. 23", "d_p 2.0 cm, 1173 K, ε_p 0.47", "35% CO / 65% N₂ (assumed)", "0.023  (0.261 if pure CO)"],
  ["Ref. 24", "d_p 2.0 cm, 1173 K, ε_p 0.072", "35% CO / 65% N₂ (assumed)", "0.014  (0.153 if pure CO)"],
], [1400, 2900, 2526, 2200]));
c.push(NOTE("**Why 35% CO at 1173 K.** The paper does not state the test gas. With pure CO, refs. 23–24 reduce 2–3 times faster than measured. At 1173 K the core reaction controls the rate, which scales almost directly with the driving force (x − x_e), so the gas composition is the dominant unknown. A CO–N₂ mixture of about 30–40% CO is the usual reducibility-test gas at 900 °C, and with 35% CO both porosities match. This is an assumption about the experiments only. It does not change any constant of the furnace model, which always uses the local gas composition."));
c.push(P("**In the furnace.** CO and CO₂ follow Figs. 6–7 within 0.006–0.022 (mean), and f_s for furnace D within 0.05. The CO points below 16 m were re-read by tracing the curve pixels; an earlier hand reading of 0.34 at 22 m in Fig. 7 belonged to a neighbouring curve (the traced value is 0.41, which the model reproduces)."));
c.push(...figure("validate_R1.png", "Figure 1. R1 checks: rate constant (Fig. 1), single particles (Fig. 2; dashed = pure CO), and furnace profiles of f_s, CO and CO₂ against Figs. 6–7.", 6.3));

// R2
c.push(H2("4.2 R2 – Solution-loss reaction"));
c.push(EQ("C + CO₂ = 2CO,     R2* = −dn_CO₂ / (V_B·dθ)", "19, 20"));
c.push(H3("Paper model"));
c.push(P("Gas-film diffusion to the coke particle in series with pore diffusion and reaction inside the coke, described with an effectiveness factor. The reverse reaction is neglected."));
c.push(EQ("R2* = πd_c²φ_c⁻¹N_c · 273y/(22.4t) / [ 1/k_f2 + 6/(d_c·ρ_c·E_f·k₂) ]", "23"));
c.push(table(["Quantity", "Paper expression / value", "Eq."], [
  ["CO₂ diffusivity D_CO₂", "2.236×10⁻⁶ T^1.78 [m²/h]", "24"],
  ["Rate constant k₂", "2.99×10³·exp(−80 000/Rt) [m³/kg·h]", "25"],
  ["Effectiveness factor", "E_f = 3(m·coth m − 1)/m², m = (d_c/2)√(ρ_c·k₂/D_s2)", "26, 27"],
  ["Pore diffusivity", "D_s2 = D_CO₂(t)·ε_c·ξ_c, ε_c = 0.45, ξ_c = 0.238ε_c + 0.04", "28"],
  ["Heat of reaction", "+40.8×10³ kcal/kgmol CO₂", "Sec. III-2"],
], [2500, 5526, 1000]));
c.push(H3("Implementation"));
c.push(P("rate_R2 implements Eq. 23 with E_f from Eqs. 26–27. The number of coke particles per m³ of bed is not given in the paper, so it is computed from the coke volume in the charge (Table 1): N_c = 6(1 − ε)·(coke volume fraction)/(πd_c³), about 4100 m⁻³ for B.F. A."));
c.push(H3("Assumptions and differences from the paper"));
c.push(B("**Coke apparent density ρ_c = 1000 kg/m³ (assumed)** and **shape factor φ_c = 1 (assumed).**"));
c.push(B("**CO₂ closure (addition).** With k₂ exactly as printed, the chemical rate is very small (k₂ ≈ 10⁻⁸ m³/kg·h at 1600 K). Integrating Eqs. 70–71 downward, CO₂ produced higher up by R1 and R4 must come from somewhere below; with a frozen R2 the equations drive y negative. The paper does not say how it treated this. The model therefore applies: wherever the gas contains no CO₂ (y ≤ 10⁻⁵), the CO₂ released by R1 and R4 is gasified by coke at once, R2 ≥ R1 + R4. The net reaction there becomes FeO + C = Fe + CO, the usual “direct reduction” of the lower shaft. This keeps the carbon and oxygen balances closed (checked by a unit test)."));
c.push(B("**k₂ multiplier.** kinetics.yaml and the app have a multiplier on k₂ (default 1, i.e. the printed value) for sensitivity studies. Tests with multipliers up to 10¹⁶ showed that the furnace results are mainly set by the closure, not by k₂."));
c.push(H3("Validation"));
c.push(P("The paper has no laboratory data for R2, so its kinetics cannot be validated independently. Indirect checks: the CO₂ profile matches Figs. 6–7 (mean error 0.005 for A, 0.012 for D) and CO₂ disappears at 21–22 m, as in the paper."));
c.push(...figure("validate_R2.png", "Figure 2. R2: printed k₂, chemical rate against temperature, furnace CO/CO₂ profiles and R2 along the height (A and D).", 4.5));

// R3
c.push(H2("4.3 R3 – Direct reduction of molten wüstite by coke"));
c.push(EQ("FeO(l) + C(s) = Fe(l) + CO(g)", "29"));
c.push(H3("Paper model"));
c.push(P("Second order in the wüstite concentration in the slag (Shabrin et al., Philbrook et al.). Only this reaction is used for molten material; the reaction with dissolved carbon (Eq. 30) is not modelled, as in the paper."));
c.push(EQ("R3* = k₃·(A/V_B)·c_W²,     k₃ = 4.66×10⁴·exp(−53 300/Rt)", "31, 32"));
c.push(EQ("c_W = 3F_mH(1 − f_s) / [W_S/ρ_S + 71.85·3F_mH(1 − f_s)/ρ_W]", "33"));
c.push(EQ("A/V_B = 0.078·6(1 − ε)/(φ_c·d_c)", "35"));
c.push(P("Heat of reaction +31.13×10³ kcal/kgmol CO. F_mH (hematite molar flow) and W_S (slag rate) from Tables 2 and 4."));
c.push(H3("Implementation and assumptions"));
c.push(B("rate_R3 implements Eqs. 31–35. It is active once the solid temperature reaches t_melt = 1673 K; from then on R3 replaces R1 in Eqs. 68–73 (ζ = −1, ξ = 1, τ = 0)."));
c.push(B("**Slag density ρ_S = 2600 kg/m³ and molten FeO density ρ_W = 4700 kg/m³ (assumed).** The paper does not give them."));
c.push(B("**Heat of fusion.** The paper uses ΣF_mi·L_fi only in the overall heat balance. An option (latent_heat_plateau, off by default) holds t at the melting point until the heat of fusion has been supplied."));
c.push(B("**H₂ reduction above the melting point** (R5) is switched off by default because the particle model no longer applies; option r5_in_melt keeps it."));
c.push(H3("Validation"));
c.push(P("No laboratory data in the paper. In the model the ore melts only about 0.5–0.6 m above the tuyeres (z ≈ 24.1 m for A, 24.6 m for D), so R3 completes only the last few per cent of reduction (final f_s = 0.97–0.98). In the paper melting appears somewhat higher. Because melting depends on the temperature profile, this is part of the temperature gap described in Section 7."));
c.push(...figure("validate_R3.png", "Figure 3. R3: rate constant k₃, reduction degree in the furnace and R1/R3 along the height.", 4.5));

// R4
c.push(H2("4.4 R4 – Decomposition of limestone"));
c.push(EQ("CaCO₃ = CaO + CO₂,     R4* = −dn_L/(V_B·dθ)", "36, 37"));
c.push(H3("Paper model"));
c.push(P("Unreacted-core model with gas-film diffusion, diffusion of CO₂ through the CaO layer and reaction at the interface (Eqs. 38–40), combined in Eq. 41:"));
c.push(EQ("R4* = πd_L²φ_L⁻¹N_L(c′_e − c′) / [ 1/k_f4 + d_L{(1 − f_l)^(−1/3) − 1}/(2D_s4) + {(1 − f_l)^(2/3)·k₄R′t/K₄}⁻¹ ]", "41"));
c.push(table(["Quantity", "Paper expression / value", "Eq."], [
  ["Pore diffusivity", "D_s4 = D_CO₂·ε_vL·ξ_L, ε_vL = 0.702ε_pL + 0.298, ξ_L = ε_vL^0.41, ε_pL = 0.20", "42–44"],
  ["Film diffusivity", "D_CO₂ at T (T < 1173 K) or at (T + t)/2 (T > 1173 K)", "Sec. II-4"],
  ["Rate constant k₄", "5.47×10⁶·exp(−40 000/RT) [kgmol/m²·h]", "45"],
  ["Equilibrium", "log₁₀K₄ = −8202.5/t + 7.0099 [atm]", "46"],
  ["Heat of reaction", "+42.5×10³ kcal/kgmol CO₂", "Sec. III-2"],
], [2000, 6026, 1000]));
c.push(H3("Implementation and assumptions"));
c.push(B("rate_R4 implements Eq. 41 with c′_e = K₄/(R′t) and c′ the CO₂ concentration of the gas (1 atm basis, as in the paper)."));
c.push(B("**Irreversible (addition).** R4 = 0 when c′ ≥ c′_e; re-carbonation is not modelled (the paper does not consider it)."));
c.push(B("**k₄ uses the gas temperature T** because Eq. 45 is printed with capital T; the rest of the expression uses t."));
c.push(B("**Number of limestone particles N_L** is computed from the limestone volume in Table 1 (as for coke); **φ_L = 1 (assumed).**"));
c.push(H3("Validation"));
c.push(P("**Fig. 3 – single limestone particles** (≈1.3 cm, ≈1200 K, ε_pL = 0.2, no gas flow). The particle is integrated with rate_R4 using dense calcite 2710 kg/m³ × (1 − ε_pL) and no CO₂ in the surrounding gas (assumed). Mean errors: 0.026 (1.32 cm, 1203 K) and 0.043 (1.30 cm, 1198 K)."));
c.push(P("**In the furnace** the limestone decomposes too low: near 23–24 m instead of 16–21 m (A) and 16–18 m (D). Fig. 3 shows that the R4 rate itself is right; the cause is the model's lower mid-shaft temperature (R4 needs about 1050–1300 K)."));
c.push(...figure("validate_R4.png", "Figure 4. R4: single particles against Fig. 3, equilibrium pressure K₄, and f_l in the furnace against Figs. 6–7.", 5.4));

// R5
c.push(H2("4.5 R5 – Indirect reduction of iron ore by H₂"));
c.push(EQ("(1/3)Fe₂O₃ + H₂ ⇄ (2/3)Fe + H₂O", "47"));
c.push(H3("Paper model"));
c.push(P("Same unreacted-core form as R1 (Eq. 48), with H₂ in place of CO:"));
c.push(EQ("R5* = πd_p²φ⁻¹N · 273(w − w_e)/(22.4t) / [ 1/k_f5 + (d_p/2){(1 − f_s)^(−1/3) − 1}/D_s5 + {(1 − f_s)^(2/3)·k₅(1 + 1/K₅)}⁻¹ ]", "48"));
c.push(table(["Quantity", "Paper expression / value", "Eq."], [
  ["H₂ diffusivity", "D_H₂ = 3.960×10⁻⁶ T^1.78; D_s5 = D_H₂(t)·ε_v·ξ", "49, 50"],
  ["t < 848 K", "k₅ = 102.78·t·exp(−14 900/Rt); K₅ = exp(8.883 − 8475/t)", "51, 52"],
  ["t > 848 K", "k₅ = 82.50·t·exp(−15 300/Rt); K₅ = exp(1.0837 − 1737.2/t)", "53, 54"],
  ["Heats [kcal/kgmol H₂]", "−2.8×10³, +16.1×10³, +6.5×10³ for the three stages", "Sec. III-2"],
], [2000, 6026, 1000]));
c.push(H3("Implementation and assumptions"));
c.push(B("rate_R5 implements Eq. 48 with w_e = (w + v)/(1 + K₅) (same reasoning as x_e for R1)."));
c.push(B("**No re-oxidation (addition).** As printed, K₅ below 848 K is small, so near the top the formula would give a negative rate (oxidation of hematite by H₂O), which is physically meaningless. R5 is therefore limited to ≥ 0."));
c.push(B("**H₂O closure (addition),** analogous to the CO₂ closure: where the gas holds no H₂O, the H₂O formed by R5 reacts with coke at once (R6 ≥ R5), and H₂ can never exceed the total hydrogen ψ/F."));
c.push(B("The adsorption of H₂O on magnetite discussed in the paper is neglected, as the paper also concludes."));
c.push(H3("Validation"));
c.push(P("No laboratory data in this paper (the kinetics come from the author's earlier work, ref. 20). Indirectly: the H₂ profile of furnace D follows Fig. 7 within 0.0006 (mean). R5 is small compared with R1, in line with the paper's conclusion that R5 plays a minor role."));
c.push(...figure("validate_R5.png", "Figure 5. R5: K₅ and k₅ (note the step at 848 K, as printed), H₂ profile and R1/R5 along the height.", 4.5));

// R6
c.push(H2("4.6 R6 – Reaction between coke and steam"));
c.push(EQ("C + H₂O = CO + H₂", "55"));
c.push(H3("Paper model"));
c.push(P("First-order, irreversible, with gas-film diffusion and an effectiveness factor as for R2:"));
c.push(EQ("R6* = πd_c²φ_c⁻¹N_c · 273v/(22.4t) / [ 1/k_f6 + 6/(d_c·ρ_c·E′_f·k₆) ]", "56"));
c.push(table(["Quantity", "Paper expression / value", "Eq."], [
  ["H₂O diffusivity", "D_H₂O = 1.500×10⁻⁶ T^1.78; D_s6 = 6.620×10⁻²·(1.500×10⁻⁶ t^1.78)", "57, 59, 60"],
  ["Thiele modulus", "m′ = (d_c/2)√(ρ_c·k₆/D_s6)", "58"],
  ["Rate constant k₆", "4.83×10⁴·t·exp(−17 311/t) [m³/kg·h]", "61"],
  ["Heat of reaction", "+31.5×10³ kcal/kgmol CO", "Sec. III-2"],
], [2000, 6026, 1000]));
c.push(H3("Implementation and assumptions"));
c.push(B("rate_R6 implements Eqs. 56–61 with the same coke particle number, density and shape factor as R2."));
c.push(B("The H₂O closure described under R5 can raise R6 where steam is exhausted."));
c.push(H3("Validation"));
c.push(P("No laboratory data in the paper (Eq. 61 is a modification of Kunugi et al.). k₆ is many orders of magnitude larger than the printed k₂, so steam reacts quickly wherever the coke is hot. The model's H₂O fraction in furnace D is about 0.001–0.0025, while the curve read from Fig. 7 is about 0.0035 (mean difference 0.0014). That curve is very small and hard to read, so this comparison is uncertain."));
c.push(...figure("validate_R6.png", "Figure 6. R6: k₆ compared with the printed k₂, H₂O profile and R6 along the height.", 4.5));

// R7
c.push(H2("4.7 R7 – Water-gas shift reaction (equilibrium)"));
c.push(EQ("CO + H₂O ⇄ CO₂ + H₂,     K₇ = y·w/(x·v) = exp(4355/T − 3.8207)", "62, 63"));
c.push(H3("Paper model"));
c.push(P("The reaction is assumed to be at chemical equilibrium in the gas at every height (it is catalysed by iron oxide and coke). Total hydrogen is constant, ψ = F(w + v) (Eq. 64). The paper adjusts w to equilibrium after each integration step (Eq. 77) and defines R7 from the change in F·w (Eq. 65). Heat of reaction −9.84×10³ kcal/kgmol CO₂."));
c.push(H3("Implementation and assumptions"));
c.push(B("After each Runge–Kutta–Gill step, kinetics.shift_equilibrium solves K₇(x − s)(v − s) = (y + s)(w + s) for the shift extent s, and R7 = −F·Δw/(22.4·A_z·Δz)."));
c.push(B("**Consistent shift (difference).** Eq. 77 changes only w (and v). The default mode applies the shift to CO, CO₂, H₂ and H₂O together, which keeps the carbon and oxygen balances closed. The paper's version is available as shift_mode: paper."));
c.push(B("**Top H₂O fraction (assumption).** Table 4 gives no v₀; it is set so that the shift is at equilibrium at the top gas temperature (v₀ ≈ 0.001)."));
c.push(H3("Validation"));
c.push(P("No rate data are needed. The check is that the model holds K₇ at every height where H₂O is present: the ratio y·w/(x·v) equals K₇(T) to machine precision for both furnaces. As in the paper, R7 runs forward (exothermic) in the upper shaft and reverses lower down."));
c.push(...figure("validate_R7.png", "Figure 7. R7: K₇ against temperature, model ratio yw/(xv) against K₇(T), and R7 along the height.", 4.5));

// 5 furnace validation
c.push(H1("5. Whole-furnace results compared with Figs. 6 and 7"));
c.push(P("Points were read by eye from Figs. 6 (B.F. A) and 7 (B.F. D), with an accuracy of roughly ±0.5 m in height and ±3% of each axis. Results with the default data, step 0.02 m:"));
c.push(table(["Quantity", "B.F. (A)", "B.F. (D)"], [
  ["Top gas T₀ found by shooting (paper, Table 6)", "600 K (572 K)", "578 K (575 K)"],
  ["Gas T at tuyere level (target)", "2191 K (2200 K)", "2195 K (2200 K)"],
  ["CO₂ y, mean |error|", "0.011", "0.005"],
  ["CO x, mean |error|", "0.021", "0.014"],
  ["H₂ w, mean |error|", "not read", "0.0018"],
  ["f_s, mean |error|", "not read", "0.055"],
  ["Gas T, mean |error|", "27 K", "14 K"],
  ["f_l (limestone), mean |error| of 2 points", "0.11", "0.29"],
  ["Pressure at tuyere (paper)", "2.96 (2.96) kg/cm² abs", "2.76 (2.83) kg/cm² abs"],
  ["Final reduction degree f_s", "0.96", "0.97"],
], [4526, 2250, 2250]));
c.push(...figure("profile_A.png", "Figure 8. B.F. (A): model profiles (lines) and points read from Fig. 6 (circles).", 4.6));
c.push(...figure("profile_D.png", "Figure 9. B.F. (D): model profiles (lines) and points read from Fig. 7 (circles).", 4.6));

// 6 assumptions
c.push(H1("6. Complete list of assumptions and additions"));
c.push(P("This section is the single list of everything that is not taken directly from the printed paper. It is kept up to date with the code (data/*.yaml, items marked # ASSUMED)."));
c.push(H2("6.0 Summary: departures and calibrated values"));
c.push(table(["Item", "Value used", "Type and how chosen"], [
  ["D_CO above 848 K (Eq. 12)", "2.592×10⁻⁶ T^1.78 (paper prints T²)", "Departure from the paper: likely misprint; T² leaves the shaft 100–300 K too cold"],
  ["Bed void fraction ε (A and D)", "0.30", "Calibrated to the tuyere pressure of Figs. 6–7"],
  ["Ore particles N, furnace D", "6.0×10⁴ m⁻³", "Calibrated to the Fig. 7 gas temperature"],
  ["Fig. 2 test gas, refs. 23–24", "35% CO / 65% N₂", "Calibrated (validation only); not stated in the paper"],
  ["2D model only", "t_solution_loss 1273 K, plug-flow descent, radial dispersion, …", "Assumed, not calibrated; full list in Section 6.3"],
  ["Mass balance, B.F. (D) Table 3", "F_b 2837 Nm³/min (Table 2), V_b 35.5 g/Nm³ (Tables 1–2), silica 1311 kg/h (Table 1)", "Table 3 prints F_b 1413 and V_b 15.3, which do not close N₂ and H; full list in Section 6.5"],
  ["Points from Figs. 1–3, 6–7", "validation/*.csv", "Read by eye (±0.5 m, ±3% of axis); CO below 16 m and the Fig. 6 pressure traced from curve pixels"],
], [2900, 2600, 3526]));
c.push(gap());
c.push(H2("6.1 Values not given in the paper"));
c.push(table(["Parameter", "Value used", "Reason"], [
  ["Bed void fraction ε", "0.30", "The paper uses a constant ε but gives no number. Calibrated to the tuyere pressure of Figs. 6–7; with 0.40 the pressure drop was about 2.3 times too small"],
  ["Shape factors φ, φ_c, φ_L", "1.0", "Not given; spheres"],
  ["Ore porosity ε_p (furnace)", "0.30", "Not given; within the range of Eqs. 10–11 (0.15–0.5)"],
  ["Coke apparent density ρ_c", "1000 kg/m³", "Not given; typical coke"],
  ["Slag / molten FeO density", "2600 / 4700 kg/m³", "Not given; typical values"],
  ["Gas Prandtl number", "0.72", "Needed for the gas conductivity in Eq. 81"],
  ["Tuyere-level gas temperature T_m", "2200 K", "Read from Figs. 6–7; used as shooting target and in Eq. 83"],
  ["Ore particles N, furnace D", "6.0×10⁴ m⁻³", "Paper gives N for A only. Calibrated to the Fig. 7 gas temperature (T error 15 K, T₀ 580 K vs paper 575 K); scaling A by ore volume and ore size gives 6.6×10⁴"],
  ["Throat below the stock line (A, D)", "none (L_t = 0)", "Fig. 5 starts the shaft at the stock line"],
  ["Hearth, throat above the stock line", "not modelled; volume only", "The paper's model ends at the tuyere level"],
  ["Wall loss (Eq. 83) for other shapes", "D_b = largest diameter, D₁ = diameter at the tuyeres", "Eq. 83 is written for the paper's shape"],
  ["Operating data when the geometry changes", "not scaled", "Blast, solids flow and burden are separate inputs"],
  ["Coke and limestone particle numbers", "from Table 1 volumes", "Not given; N = 6(1 − ε)·vol. fraction/(πd³)"],
  ["Top H₂O fraction v₀", "shift equilibrium at T₀", "Not in Table 4"],
  ["Test gas, Fig. 2 refs. 21–22 / 23–24", "100% CO / 35% CO", "Not stated in the paper (validation only)"],
  ["Test gas, Fig. 3", "no CO₂", "Not stated (validation only)"],
  ["Hematite / calcite densities (validation)", "5240 / 2710 kg/m³", "Dense minerals, for single-particle checks"],
], [2900, 2000, 4126]));
c.push(gap());
c.push(H2("6.2 Interpretations and additions to the paper's equations"));
c.push(table(["Item", "What the model does", "Why"], [
  ["Equilibrium fractions x_e, w_e", "(x + y)/(1 + K₁), (w + v)/(1 + K₅)", "Paper does not write them out; CO + CO₂ and H₂ + H₂O are conserved by R1 and R5"],
  ["No re-oxidation", "R1, R5 ≥ 0; R4 ≥ 0", "Avoids non-physical negative rates; paper does not model re-oxidation or re-carbonation"],
  ["CO₂ closure", "R2 ≥ R1 + R4 where y ≈ 0", "Printed k₂ is too slow; without it CO₂ would go negative and C/O balances break"],
  ["H₂O closure", "R6 ≥ R5 where v ≈ 0; w ≤ ψ/F", "Same reason for hydrogen"],
  ["Top boundary closure", "T₀ adjusted so gas reaches 2200 K at the tuyeres", "Top-down integration is extremely sensitive to T₀; mirrors the paper's iteration"],
  ["Water-gas shift", "Applied to all four species", "Keeps C and O balances closed (paper's Eq. 77 mode available)"],
  ["Melting", "R1 → R3 at t = 1673 K; R5 off in the melt", "As in the paper; particle model no longer applies"],
  ["Concentrations", "1 atm basis 273/(22.4t)", "As printed in the paper (real-pressure option available)"],
  ["Constants as printed", "k₂, k₄ with T, C_s with t in K", "Kept exactly as printed even where they look questionable"],
  ["D_CO above 848 K", "T^1.78 instead of printed T²", "Likely misprint; T² puts the shaft 100–300 K too cold"],
], [2300, 3200, 3526]));

// 6.3 2D assumptions
c.push(H2("6.3 Assumptions of the 2D model (model2d block; not used by the 1D model)"));
c.push(table(["Item", "Value used", "Reason"], [
  ["Gas at tuyere level", "From the blast: O₂ → CO, moisture → CO + H₂, all hydrogen ψ (as in 1D) as H₂; T = 2200 K; uniform pressure over the section", "Raceway not modelled. Humidity from Table 2 (A 22.5, D 35.5 g/Nm³)"],
  ["Solution loss / steam closure", "Above t = 1273 K (1000 °C) coke gasifies all CO₂ and H₂O in the cell; switch spread over 20 K", "In 1D the closure starts where CO₂ runs out (t = 1220 K for A, 1323 K for D); 2D needs a local rule"],
  ["Melting R1 → R3", "Spread over t_melt ± 10 K", "A sharp switch makes the iteration oscillate on a 0.2 m grid"],
  ["Burden descent", "Plug flow along r/R = const, uniform velocity", "No solid-flow model yet"],
  ["Radial burden distribution", "Ore share vs r/R (total kept); coke fills the rest; N, c_H0 ∝ ore share; N_c ∝ coke share; d_p from Sauter mean; limestone and ε uniform", "Simplest link between charging pattern and the paper's parameters"],
  ["Wall heat loss", "U from Eq. 83 (as 1D) on the gas of the outer ring", "Heat leaves through the wall"],
  ["Radial heat dispersion", "Gas Pe_r = 10; burden 5 kcal/(m h K)", "Typical packed-bed values"],
  ["Gas flow", "Eq. 74 in vector form, moles conserved; small grid non-orthogonality ignored", "Gas chooses its path by permeability"],
  ["Heat of R1/R5 in a cell crossing f_s = 0.111 or 0.333", "Conversion-weighted mean of the stage heats", "Avoids a jump between iterations"],
  ["Numerics", "0.2 m × R/8 cells, first-order upwind, Picard iteration with under-relaxation", "Converges in about 250 iterations, about 6 s (15 s before the numpy version of 20 Dec; same result to round-off)"],
  ["Warm start (app option, on by default)", "The iteration starts from the previous converged 2D result of the same furnace and grid, with the relaxation factors it ended with", "After one slider change: 7–170 iterations (0.2–4 s) instead of about 270. Same solution within the iteration tolerance (top gas within 0.1 K, single cells within about 4 K). Scripts, tests and validation always start from the 1D solution"],
  ["Cohesive zone (display)", "Solid t between 1473 K and 1673 K; three layers by normalised shrinkage Sh*: softening (≤ 0.5), softening + melting (0.5–0.7), molten (0.7–1.0)", "Dong, Yu, Chew et al., Metall. Mater. Trans. B 41 (2010) 330–349; Yu et al., Powder Technol. 407 (2022) 117646; 1673 K = Muchi's melting point. Temperature only: no softening physics or extra pressure drop"],
  ["Raceway (option, off by default)", "Gas enters at tuyere level only through the annulus R₁ − d_R … R₁, d_R = 1.35 m; same composition and 2200 K", "d_R measured 1.35 m (1.05–1.65 m), Wei & Chen, ISIJ Int. 55 (2015) 586–591; 1.66–1.69 m (model, 2500 m³), Tang et al., ISIJ Int. 62 (2022) 477–486. Raceway shape, flame temperature and deadman not modelled"],
  ["Ore and coke layers (option, off)", "Layer voids from Dong et al. (2010), Table V: ore 0.403(100 d)^0.14 = 0.45, coke 0.153 log₁₀ d + 0.724 = 0.53 (A); series for vertical, parallel for radial flow", "Normalised by the uniform burden, so the calibrated void 0.30 and the validation stay"],
  ["Cohesive-zone softening (option, experimental)", "In the CZ the ore-layer void falls to 20% and size to 40% (Dong et al. 2010), linear in Sh* (assumed); molten ore leaves coke only", "Lifts the CZ but raises the tuyere pressure to 5.2 kg/cm² (paper 2.96); may not converge"],
  ["Ore share floor", "At least 1% of the mean ore share in every column", "Numerical: a column with no ore divides by zero"],
  ["Sh* versus temperature", "Linear, Sh* = 0 at 1473 K and 1 at 1673 K", "Dong et al. state a linear relation (Fig. 9a) without an equation: end points assumed"],
  ["Indirect / direct reduction zones", "Indirect below the solution-loss start (1273 K); direct above it and in the dripping zone (R3)", "Follows the model's reactions"],
  ["Split of reduction per cell", "direct = R3 + min(R1 + R5, max(R2 + R6 − R4, 0)); indirect = rest of R1 + R5; rd = direct / all", "CO₂/H₂O from reduction regasified by coke = FeO + C → Fe + CO; limestone CO₂ is not ore oxygen"],
], [2300, 3700, 3026]));
c.push(P("**Layer view (drawing only, bfmodel/layers.py).** The app tab Ore and coke layers draws each charge of Table 1 as a coke layer and an ore layer; no model result uses it, because Muchi (1967) and Yagi & Muchi (1970) calculate with a uniform mixture. From the paper: volumes per charge, diameters, constant F_s (a charge keeps its volume). Assumed for the drawing: flat separate layers; order sinter, lump ore, pellet; fluxes and Mn ore mixed into the ore layer; pellet diameter 1.2 cm; coke only below the melting level; bell, tuyeres, raceway and hearth schematic. An own ore mix changes the drawing only."));

c.push(P("Combined panels (bfmodel/combined.py, layout of Spirin, Yaroshenko & Lavrov, IOP Conf. Ser.: Mater. Sci. Eng. 150 (2016) 012022, Fig. 5; display only):"));
c.push(table(["Item", "Value used", "Reason"], [
  ["Iron phases", "From f_s alone, one stage at a time (1/9 = Fe₃O₄, 1/3 = FeO); mass % without gangue; pure hematite at the top; FeO shown also below 848 K", "The model has one conversion f_s; same stages as its heats of reaction"],
  ["m = W_m/W_g", "Heat-capacity flows of Eqs. 66–67, without heat of reaction", "Spirin et al. Eq. 1"],
  ["m_app", "W_m − A·q_chem/(dt/dz) in place of W_m; not shown where dt/dz < 10 K/m", "Apparent heat capacity with the heat of reaction; infinite where the burden is not heated"],
  ["Q_chem, q_g", "Heat of R1–R7 per m of height, positive = released; coke carbon of R2, R3 and R6 summed from the stock line down", "Local or summed q_g is not stated by Spirin et al."],
  ["Boundary between thermal zones", "First depth where R2 + R3 + R6 ≥ 10% of R1 + R3 + R5 (A 20.8 m, D 22.1 m)", "Start of coke gasification (Spirin et al.); the 10% is assumed"],
], [2300, 3700, 3026]));

c.push(H2("6.4 Awaiting yann's approval (added 18 Dec 2026)"));
c.push(table(["#", "Assumption", "Where"], [
  ["1", "2D: solution loss and coke + steam happen at once above solid t = 1273 K; kinetic R2 deferred (Section 10)", "6.3"],
  ["2", "Hearth and throat above the stock line are not modelled; volume only", "6.1"],
  ["3", "Operating data are not scaled when the geometry changes", "6.1"],
  ["4", "Wall loss Eq. 83 for other shapes: D_b = largest diameter, D₁ = diameter at the tuyeres", "6.1"],
  ["5", "Shaft angle varied as in Yu et al. (2022): throat diameter follows, other sections fixed; operating data not scaled (Yu et al. keep productivity fixed)", "2.2"],
], [600, 6900, 1526]));

c.push(H2("6.5 Mass-balance assumptions (added 18 Dec 2026)"));
c.push(table(["#", "Assumption", "Why"], [
  ["1", "Ore W_o is split into sinter / lump ore / pellet in the Table 1 charge proportions", "Table 3 gives only the total"],
  ["2", "All ore types carry the Table 5 ore analysis", "The paper gives one ore analysis"],
  ["3", "Dry air is 21% O₂, 79% N₂", "Standard air; Eq. 97 uses 0.79 N₂"],
  ["4", "Fe not present as FeO is taken as Fe₂O₃", "Usual convention; TFe and FeO are given"],
  ["5", "Limestone CaO is charged as CaCO₃", "Table 5 gives CaO; R4 decomposes CaCO₃"],
  ["6", "Top gas is the dry analysis of Table 4; the H balance uses H₂ only", "No H₂O given; explains H at 88% for D"],
  ["7", "Charge moisture and coke volatiles are not included", "Not given in the paper"],
  ["8", "B.F. (D): F_b 2837 (Table 2) instead of 1413, V_b 35.5 (Tables 1–2) instead of 15.3, silica 1311 kg/h added (Table 1)", "Table 3 values close neither N₂ nor H; silica is charged per Table 1"],
  ["9", "Computed mode: no FeO in the slag; hot metal analysis and dust stay as in Tables 1, 3, 5 when inputs change", "One operating point in the paper; editable in the app"],
  ["10", "Computed mode: unanalysed part of the charge goes to the slag as 'not analysed'; H leaves as H₂ unless η_H2 > 0", "Mostly coke ash; Table 4 is a dry analysis"],
  ["11", "PCI has no default analysis; the user types it", "No PCI in the paper"],
  ["12", "Dolomite default is pure CaMg(CO₃)₂ (CaO 30.4%, MgO 21.9%); flux CaO and MgO charged as carbonates", "The paper charges no dolomite; stoichiometry"],
  ["13", "Target basicity: Si in hot metal stays at the Table 3 analysis when the flux changes", "No Si partition model yet (future work)"],
], [600, 5400, 3026]));

// 7 2D model
c.push(H1("7. 2D axisymmetric model (r, z)"));
c.push(P("bfmodel/model2d.py uses the same rates, heats of reaction, gas–solid heat transfer (Eq. 81) and Ergun law (Eq. 74) as the 1D model, on rows of 0.2 m and 8 radial columns. Gas flows up in r and z along the pressure field of the vector Ergun law and takes the more permeable path; species are marched cell by cell with molar flows, so N₂, C, H and O are conserved exactly, and the water-gas shift is held at equilibrium in each cell. Solids descend in plug flow (one stream tube per column) and the ore/coke ratio can vary with radius. Gas and solid energy are solved together, with the wall loss at the outer ring."));
c.push(P("Boundaries are placed where material enters: solids at the stock line, gas at tuyere level with the blast composition and 2200 K. There is no shooting on T₀: the top gas temperature and composition are results, which makes Table 4 a real check (the 1D model takes the top gas from Table 4)."));
c.push(table(["Quantity (cross-section mean)", "B.F. (A) 2D / 1D / paper", "B.F. (D) 2D / 1D / paper"], [
  ["Top gas T₀ [K]", "617 / 600 / 572", "601 / 578 / 575"],
  ["Top CO / CO₂", "0.242 / 0.182 vs paper 0.239 / 0.184", "0.242 / 0.192 vs paper 0.224 / 0.198"],
  ["Gas T, mean |error| vs figure", "53 K / 27 K", "48 K / 14 K"],
  ["Pressure at tuyeres [kg/cm² abs]", "3.00 / 2.96 / 2.96", "2.83 / 2.76 / 2.83"],
], [3326, 2850, 2850]));
c.push(P("The centre runs about 100 K hotter than the 1D profile and the outer ring (wall loss) 200–300 K colder. With one radial column and the 1D tuyere gas as inlet the 2D model reproduces the 1D profiles (top gas within 25 K and 0.01). Less ore in the centre makes the centre hotter and better reduced."));
c.push(...figure("maps_A_2d.png", "Figure 10. B.F. (A), 2D model: maps over the furnace section (mirrored about the axis).", 6.2));
c.push(...figure("profiles_D_2d.png", "Figure 11. B.F. (D), 2D model: cross-section means against the 1D model and Fig. 7, and radial profiles.", 6.3));
c.push(H2("7.1 Zones: cohesive zone, direct and indirect reduction"));
c.push(P("bfmodel/zones2d.py classifies every cell by its solid temperature: lumpy zone with indirect reduction (below the solution-loss start, 1273 K), lumpy zone with direct reduction (coke regasifies CO₂/H₂O), cohesive zone between 1473 K and 1673 K, and dripping zone. The cohesive-zone window and its three layers follow Dong, Yu, Chew et al., Metall. Mater. Trans. B 41 (2010) 330–349 (“the CZ was defined to start and finish within the temperature range 1473–1673 K”; softening for normalised shrinkage 0–0.5, softening + melting 0.5–0.7, molten 0.7–1.0); Yu et al., Powder Technol. 407 (2022) 117646 use the same window, and 1673 K is Muchi's melting point. Dissected furnaces (Fan, Jiao, Zhang, Wang, ISIJ Int. 61 (2021) 1758–1767) show that the real range depends on the burden, so for an Indonesian burden the two temperatures should come from its softening–melting test. The ore oxygen removal is split into indirect (gas) and direct (carbon) reduction, which gives the degree of direct reduction rd. For B.F. (A) rd = 0.40. With a uniform burden the cohesive zone is nearly flat (21.8–24 m); with less ore at the centre (0.4 / 1.1 / 1.1) it becomes the inverted V of a real furnace, apex at 13 m (Figure 12). The cohesive zone is a display only: softening, layer structure and its pressure drop are not modelled."));
c.push(P("Why the cohesive zone sits low and flat (checked 20 Dec 2026): the geometry is not the cause. For B.F. (A) the cohesive zone (21.8–24.0 m) lies in the bosh (21.2–24.7 m), and dissected furnaces also have the root near the tuyeres (Fan et al. 2021: Fangda 1050 m³ from the lower stack to just above the tuyeres; Laigang root 0.5 m above the raceway; LKAB about one quarter of the working height). The flat, thin shape comes from Muchi's own temperature field (Fig. 6: gas 1390 K at 22 m), gas entering over the whole section, and one void fraction for ore and coke. With the raceway option the wall side gets hotter and the centre colder. In real furnaces the central gas flow that lifts the inverted V comes from the permeability of coke layers and central coke (Dong et al. 2010), which is not yet in the model (Section 10.1). Journals give the radial ore/coke ratio only qualitatively (low or zero at the centre: Dong et al. 2010; Li et al., Processes 8 (2020) 239), so a numerical profile must come from the plant."));
c.push(P("Ore and coke layers: with the layer voids of Dong et al. (2010) (ore 0.45, coke 0.53 for A) a coke-rich centre becomes only about 11% less resistant, so the cohesive-zone shape hardly changes. The large effect in a real furnace comes from the softening ore layers in the cohesive zone, which force the gas sideways through the coke slits; this is included as an experimental option. It lifts the cohesive zone (top about 20.7 m instead of 21.8 m) but raises the tuyere pressure to 5.2 kg/cm² against the paper's 2.96, so it does not fit Muchi's calibration as it is."));
c.push(...figure("zones_A_2d_raceway.png", "Figure 12b. B.F. (A), 2D model with a raceway of 1.35 m (Wei & Chen 2015) and uniform burden.", 6.4));
c.push(...figure("zones_A_2d_centre_coke.png", "Figure 12. B.F. (A), 2D model with less ore at the centre: zones, indirect and direct reduction rates; dashed and solid lines = cohesive zone top (1473 K) and bottom (1673 K), dotted = solution-loss start.", 6.4));
c.push(P("Not modelled yet: shape and layer structure of the cohesive zone, deadman and raceway, ore and coke layers with different void, solid flow other than plug flow, radial gas inlet profile."));

// 8 mass balance
c.push(H1("8. Overall mass balance"));
c.push(P("bfmodel/massbalance.py builds the overall material balance in t/h from the paper's own data only: Table 3 (inputs, W_P, W_S, W_D, α), Table 4 (top gas, pig iron, slag; calculated and observed), Table 5 (analyses of ore, coke, Mn ore, limestone, dust) and Table 1 (slag analysis, P and S of the pig iron, charge per day). Each value in data/*.yaml names its table. Elements are balanced as well (22.4 Nm³/kmol). Any gap is drawn as its own node 'Unaccounted (closure)', so both sides read 100% and nothing is forced. The app tab 'Mass balance' shows the Sankey diagram and the top gas and slag pies; scripts/run_mass_balance.py writes the tables."));
c.push(table(["", "B.F. (A)", "B.F. (D)"], [
  ["Inputs / outputs [t/h] (Table 4 calculated)", "553.3 / 553.2", "508.6 / 508.0"],
  ["Total closure", "99.97%", "99.89%"],
  ["Closure with Table 4 observed outputs", "99.29%", "98.54%"],
  ["Fe / C / N / O / H closure", "100.3 / 100.3 / 100.5 / 102.1 / 99.9%", "100.7 / 100.0 / 100.0 / 101.4 / 88.1%"],
], [3326, 2850, 2850]));
c.push(P("Minor elements (Si, Ca, Mg, Mn, Al, Ti) do not close (e.g. Al 153%, Ti 1%) because the coke ash is only partly analysed and the slag analysis of Table 1 covers only CaO, MgO, SiO₂, Al₂O₃ and S. They carry little mass and are listed for information. Assumptions: Section 6.5."));
c.push(P("Varying the inputs: in the app panel 'Vary the inputs' (or the data file) the blast rate, O₂ and moisture, coke, ore burden and its mix (sinter / lump ore / pellet, each with its own analysis), limestone, Mn ore, silica, scrap, oil, PCI (coal analysis typed by the user) and the hot metal analysis can be changed. In the mode 'Computed from the inputs' the hot metal follows from the Fe balance, the slag from the oxide balances (plus the unanalysed part of the charge) and the top gas from the C, O, N and H balances, so every element closes at 100%. With the paper's inputs this reproduces Table 4 without fitting:"));
c.push(table(["", "Hot metal calc / Table 4 [t/h]", "Slag [t/h]", "Top gas CO / CO₂ (Table 4)"], [
  ["B.F. (A)", "145.8 / 145.8", "50.1 / 49.0", "0.237 / 0.186 (0.239 / 0.184)"],
  ["B.F. (D)", "123.6 / 124.3", "49.5 / 48.8", "0.222 / 0.200 (0.224 / 0.198)"],
], [1800, 2600, 1800, 2826]));
c.push(P("Slag basicity is not a free setting: it follows from the CaO, MgO, SiO₂ and Al₂O₃ charged minus the Si that goes into the hot metal, and in practice is controlled with the flux rate. The app shows B2 = CaO/SiO₂, B3 = (CaO+MgO)/SiO₂ and B4 = (CaO+MgO)/(SiO₂+Al₂O₃), and solves the limestone or dolomite rate for a target B2 or B3."));
c.push(table(["", "Table 1 slag B2 / B3 / B4", "Computed B2 / B3 / B4", "Limestone for Table 1 B2 (charged)"], [
  ["B.F. (A)", "1.18 / 1.31 / 0.89", "1.24 / 1.40 / 1.02", "9.6 t/h (11.2)"],
  ["B.F. (D)", "1.25 / 1.43 / 1.01", "1.05 / 1.24 / 1.00", "19.3 t/h (12.7)"],
], [1500, 2500, 2500, 2526]));
c.push(P("The computed basicity differs from the measured slag because the paper's analyses are incomplete (coke ash not fully analysed; for D the observed slag is 42.9 t/h against 48.8 t/h calculated). Typical values: B2 about 1.1 (Harvey, ISIJ Int. 60 (2020) 1159–1171); B2 1.10–1.15 with MgO ≥ 8% suitable for slag fluidity (Chang et al., ISIJ Int. 59 (2019) 39–45)."));
c.push(...figure("mass_balance_A.png", "Figure 13. B.F. (A): overall mass balance (t/h), top gas and slag composition.", 6.3));
c.push(...figure("mass_balance_D.png", "Figure 14. B.F. (D): overall mass balance (t/h), top gas and slag composition.", 6.3));

// 9 gaps

// 9 Yagi 1970
c.push(H1("9. Validation against Yagi & Muchi (1970), stage by stage"));
c.push(P("J. Yagi and I. Muchi, “Improved Mathematical Model for Estimating Process Variables in Blast Furnace”, ~Trans. ISIJ~ 10 (1970) 181–187. Equation and figure numbers in this section refer to that paper. The new physics are options; the 1967 validation and the 2D model are unchanged."));
c.push(table(["Stage", "Model", "Paper", "Verdict"], [
  ["1. Silica in slag (Fig. 1): f_Si at the tuyeres for melt 1822 / 1872 / 1922 K", "0.061 / 0.082 / 0.109", "0.049 / 0.065 / 0.087", "Same temperature effect, level 25% high"],
  ["2. Shift kinetics (Eqs. 6–8)", "H₂ flat in the upper shaft", "Same (Fig. 2)", "Consistent; tested only through Fig. 2"],
  ["3. H₂ utilisation (Fig. 3): W_p and C_r from the top gas", "148–156 t/h, 426–451 kg/t", "153–160 t/h, 419–443 kg/t", "Within 3.2% and 1.8%"],
  ["4. Heat transfer (Table 1), Eqs. 12, 13, 14, 16, 17", "41, 116, 167, 148, 134", "41, 116, 166, 148, 134", "Match; Eq. 15 as printed gives 255, the table 221 (not used)"],
  ["4. Top gas temperature (Table 2), Eq. 12 / 13", "570 / 557 K", "577 / 559 K", "Within 7 K (melting level matched)"],
  ["5. Specific heat (Eqs. 18–38)", "Implemented", "No figure", "Not independently validated"],
  ["6. Fig. 5, B.F. (A): mean error of R1 and f_s", "0.59 kgmol/m³h, 0.036", "peaks 3–4.5; 0–1", "Good"],
  ["6. Fig. 6, B.F. (D): mean error of R1 and f_s", "0.93 kgmol/m³h, 0.061", "peaks 2–4; 0–1", "Fair; limestone about 4 m too low"],
], [3300, 1900, 1900, 1926]));
c.push(...figure("yagi1970_stages.png", "Figure Y1. Stage-by-stage checks against Yagi & Muchi (1970).", 6.2));
c.push(...figure("yagi1970_furnace.png", "Figure Y2. Whole-furnace runs against Figs. 4–6 of Yagi & Muchi (1970).", 6.2));
c.push(P("**Main finding.** With T, t, CO, CO₂, f_s and p read from Fig. 4, the R1 equation gives the rates of Fig. 5 only when gas concentrations use the actual pressure (mean error 0.44 kgmol/m³h); with 1 atm the rate is 2–4 times too low (1.65). The 1967 figures are the opposite: 1 atm fits them and actual pressure does not. Actual pressure is therefore used for the 1970 cases only."));
c.push(P("**What does not match.** Below the melting level the gas is too hot: 2870–2930 K at the tuyeres against about 2290 K when the melting level is matched, and for utilisation 0.42 the run overheats and stops at 21–22 m. Matching 2290 K instead leaves the shaft gas 157 K off on average and melting at 22.4 m instead of 19 m."));
c.push(H2("9.1 Assumptions of the 1970 validation (added 22 Dec 2026)"));
c.push(table(["#", "Assumption", "Why"], [
  ["1", "Stock line 1.7 m lower for A (tuyeres at 23.0 m) and 1.2 m for D (24.0 m), same shaft angle", "z axes of the figures; geometry not printed"],
  ["2", "Gas concentrations at the actual pressure (R1, R2, R4, R5, R6)", "Fits Fig. 5; Eqs. 6–7 use P explicitly"],
  ["3", "Shift kinetic below t = 1173 K, equilibrium above", "Coke reactions start at 900 °C in the paper; H₂ jumps there in Fig. 2; downward integration of a fast steam-consuming reaction is unstable"],
  ["4", "T₀ adjusted so melting starts at the level in the figure (not a prediction)", "T₀ can match one end only; tuyere closure reported too"],
  ["5", "Limestone, Mn ore, slag, heat of fusion ∝ W_o; oil as in 1967", "Only W_o and W_c are printed"],
  ["6", "f_s at the top 0.049 (A), from the FeO of the ore", "Figs. 4–5 start at 0.04–0.05"],
  ["7", "Utilisation 0.20 and 0.30: x₀, y₀, W_p, C_r from Fig. 3; H₂ + H₂O = 0.0588; W_o ∝ W_p", "Not printed"],
  ["8", "t₀ 500 / 475 / 455 K, tuyere gas 2290 K", "Read from Figs. 2 and 4"],
  ["9", "D: operating data of 1967, H₂O from utilisation 0.42, tuyere gas 2200 K", "Not printed"],
  ["10", "R2 of Figs. 5–6 in kgmol CO = 2 × the model's R2", "Nomenclature; the peak equals 2(R1 + R4)"],
  ["11", "R4 axis of Fig. 6 read as ×10, not ×10³", "×10³ would decompose about 1% of the limestone"],
  ["12", "Silica: coke area as for R3 (1967 Eq. 35), slag 2600 kg/m³, no fitting; f_Si 0.48 in the text read as 0.048", "A/V_B not printed; Fig. 1"],
  ["13", "C_s: Eqs. 18–38 are means from 0 °C (heat capacity c + t dc/dt); slag and pig iron as heat capacities; carbon closes the mass", "Interpretation"],
  ["14", "Solids held at 1673 K until the heat of fusion is absorbed", "Vertical step in t in Figs. 2 and 4"],
  ["15", "Figure points read by eye", "±0.3 m, ±2% of axis"],
], [600, 5000, 3426]));

c.push(H1("10. Known gaps and next steps"));
c.push(B("**Temperature of B.F. D depends on an assumed value.** N for B.F. D is calibrated (6.0×10⁴), not given in the paper. With 7.62×10⁴ the lower shaft runs about 100–200 K cold. A k₂ larger than printed was also tested: it lowers CO in the shaft but cools the furnace and leaves CO₂ and unreduced FeO at the tuyeres, while k₂ as printed gives a tuyere gas (CO 0.35, H₂ 0.03 for D) close to what the blast gives (about CO 0.36, H₂ 0.034). So k₂ stays as printed."));
c.push(B("**Limestone** now decomposes at about 19 m (A) and 17.7 m (D), close to the paper."));
c.push(B("**Pressure drop depends on a calibrated value.** Eq. 74 and its constants match the paper. ε = 0.30 (one value for both furnaces) reproduces the tuyere pressure and the traced Fig. 6 pressure curve within 0.03 kg/cm². With 0.40 it was 2.1 kg/cm²."));
c.push(B("**Solution-loss kinetics (R2) cannot be validated** from the paper and, as printed, are almost inactive; the closure carries the reaction."));
c.push(H2("10.1 Future work (pekerjaan berikutnya)"));
[
  "**Kinetic solution loss in 2D** (deferred by yann, 18 Dec): replace the 1273 K switch by R2/R6 kinetics; k₂ as printed is too slow, so a validated rate is needed.",
  "**Scale operating data with the geometry** (option): e.g. blast and solids flow per unit volume or hearth area when the furnace size changes.",
  "**Validate the wall heat loss for other shapes:** Eq. 83 was written for the paper's furnaces.",
  "**Cohesive zone physics:** now displayed (1473–1673 K, Yu et al. 2022) but without its own physics: softening–melting of ore layers, coke slits, extra pressure drop.",
  "**Raceway / tuyere zone:** the paper's Eqs. 90–92 for the tuyere-level gas temperature instead of a fixed 2200 K; in 2D a gas inlet near the wall.",
  "**Cohesive-zone permeability:** layer voids (Dong et al. 2010) are in; the softening of ore layers in the cohesive zone is experimental: make it converge robustly and recalibrate the void to the tuyere pressure. Radial ore/coke profile from plant data.",
  "**Indonesian burden and furnace data:** ore/pellet/coke properties and the geometry and operating data of an Indonesian blast furnace (needs plant data).",
  "**Reduce the 2D gas-temperature gap** (mean error A 53 K, D 48 K vs 27 K and 14 K in 1D): radial heat dispersion, wall-loss distribution, solution-loss temperature.",
  "**Decide the five assumptions in Section 6.4.**",
  "**Mass balance: full coke-ash and slag analysis, charge moisture, top-gas H₂O** so that the minor elements and H close (needs plant data).",
  "**Si partition between slag and hot metal** as a function of basicity and temperature (now fixed), and a slag viscosity / liquidus check for the chosen basicity.",
  "**Close the basicity gap** (deferred by yann, 18 Dec): computed B2 A 1.24 vs Table 1 1.18, D 1.05 vs 1.25. Find a coke-ash analysis from the literature to replace the unanalysed part; check the D slag rate (observed 42.9 vs calculated 48.8 t/h).",
  "**Mass balance for Indonesian operation:** pellet, PCI and dolomite streams exist (each with its own analysis); the analyses and rates must come from the plant.",
  "**Zone below the melting level (1970 cases):** check R3, heat transfer in the dripping zone and R2 above 900 °C.",
  "**Pressure in the concentrations:** 1 atm fits the 1967 figures, actual pressure the 1970 figures; decide which form the thesis furnace uses.",
].forEach(t => c.push(B(t)));

// 8 reproduce
c.push(H1("11. How to reproduce"));
c.push(P("From the repository folder (see README.md):"));
c.push(B("python scripts/run_mass_balance.py A (or D, --observed, --computed) — mass-balance tables (CSV) and Sankey + pies (HTML) in results/."));
c.push(B("streamlit run app/streamlit_app.py — page Model: inputs in t/h, 2D furnace and results on one screen (assumptions of the input conversion and of the heat balance: README list 3e); page Details and validation: all sliders, Validation tab and Reaction validation (R1–R7) tab."));
c.push(B("python scripts/run_case.py A (or D) — profile CSV and plot in results/."));
c.push(B("python scripts/validate_reactions.py — all reaction checks and plots; python scripts/validate_R1.py — R1 step by step."));
c.push(B("python scripts/run_case_2d.py A (or D) — 2D model: CSV per cell, maps and profiles in results/; in the app, tab 2D model (r, z)."));
c.push(B("python scripts/validate_yagi1970.py — stage-by-stage check against Yagi & Muchi (1970); in the app, tab Yagi 1970."));
c.push(B("python -m pytest -q tests — checks: geometry (sections, free profile, other shapes), N₂/H/C balances, shift equilibrium, agreement with the paper's figures, and the 2D model (one column = 1D, conservation, radial effects)."));

const doc = new Document({
  creator: "bf-model", title: "1D and 2D Blast Furnace Model after Muchi (1967)",
  styles: {
    default: { document: { run: { font: FONT, size: 22 } } },
    paragraphStyles: [
      { id: "Title", name: "Title", basedOn: "Normal", next: "Normal", run: { font: FONT, size: 40, bold: true, color: "1F3864" }, paragraph: { spacing: { before: 0, after: 120 }, keepNext: true } },
      { id: "Heading1", name: "Heading 1", basedOn: "Normal", next: "Normal", quickFormat: true, run: { font: FONT, size: 32, bold: true, color: "1F3864" }, paragraph: { spacing: { before: 360, after: 140 }, keepNext: true, outlineLevel: 0 } },
      { id: "Heading2", name: "Heading 2", basedOn: "Normal", next: "Normal", quickFormat: true, run: { font: FONT, size: 26, bold: true, color: "2F5496" }, paragraph: { spacing: { before: 280, after: 100 }, keepNext: true, outlineLevel: 1 } },
      { id: "Heading3", name: "Heading 3", basedOn: "Normal", next: "Normal", quickFormat: true, run: { font: FONT, size: 22, bold: true, color: "404040" }, paragraph: { spacing: { before: 180, after: 60 }, keepNext: true, outlineLevel: 2 } },
    ],
  },
  numbering: { config: [{ reference: "bullets", levels: [{ level: 0, format: LevelFormat.BULLET, text: "•", alignment: AlignmentType.LEFT, style: { paragraph: { indent: { left: 567, hanging: 283 } } } }] }] },
  sections: [{
    properties: { page: { margin: { top: 1440, bottom: 1440, left: 1440, right: 1440 } } },
    footers: { default: new Footer({ children: [new Paragraph({ alignment: AlignmentType.CENTER, children: [new TextRun({ children: ["Page ", PageNumber.CURRENT], size: 18 })] })] }) },
    children: c,
  }],
});
Packer.toBuffer(doc).then(b => { fs.writeFileSync(OUT, b); console.log("written", OUT); });
