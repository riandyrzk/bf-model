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
      ...rows.map(r => new TableRow({ cantSplit: true, children: r.map((c, i) => cell(c, false, widths[i])) }))],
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
c.push(P("Prepared for yann · Model version: GitHub riandyrzk/bf-model, main branch · updated 25 December 2026"));
c.push(P("Reference: I. Muchi, “Mathematical Model of Blast Furnace”, ~Transactions ISIJ~ 7 (1967) 223–237. Equation, table and figure numbers in this document refer to that paper unless stated otherwise. Sections 9 to 11 check the model against three later papers of the same school: Yagi & Muchi (1970, two papers) and Yagi, Takeda & Omori (1982)."));

// 1
c.push(H1("1. Purpose and summary"));
c.push(P("This document explains, reaction by reaction, how the 1D and 2D steady-state blast furnace models were built from Muchi (1967): which equations and constants come from the paper, how the code implements them, every assumption or departure from the paper and why it was made, and how each part was checked against the paper's own data."));
c.push(P("**Main findings**"));
c.push(B("All seven reactions are implemented with the paper's rate expressions and constants. No printed constant of the furnace reactions is changed: since 22 December 2026 the CO diffusivity above 848 K is T² as printed (Eq. 12), together with the diameter of the ore itself in R1 and R5 (Section 4.1). Where the paper is silent, values were assumed and are listed in Section 6."));
c.push(B("Only two reactions have laboratory data in the paper: R1 (CO reduction, Figs. 1–2) and R4 (limestone, Fig. 3). Both are reproduced: Fig. 2 within 0.01–0.07 in f_s and Fig. 3 within 0.03–0.04 in f_l."));
c.push(B("In the furnace (B.F. A and D), gas composition (CO, CO₂, H₂) and the reduction degree follow Figs. 6–7 closely (Section 5). CO₂ disappears at about 22 m (A) and 23 m (D) below the stock line. The weak point is the reduction degree of furnace D in the lower shaft."));
c.push(B("Gas temperatures follow Figs. 6–7 within 25 K (A) and 34 K (D) on average, and limestone decomposes within about 1 m of the right height. With a calibrated void fraction of 0.30 the pressure at the tuyeres also matches (3.01 and 2.80 vs paper 2.96 and 2.83 kg/cm²)."));
c.push(B("The 2D model of the simulator starts from the blast instead of the top gas and predicts the top gas of both furnaces (Section 7). It can also let the gas flow through sloping ore and coke layers as in Yagi, Takeda & Omori (1982), together with the reactions of Muchi; the cohesive zone then takes the shape of an inverted V by itself (Section 7.2)."));
c.push(B("Shen et al. (2015) is the main reference for the 2D model (Section 12). With its settings and nothing fitted, the model gives the inverted-V cohesive zone, the ore reduction within 7% and the burden temperature within 12% of the range of the journal. The cohesive zone is too thick and the coke below it too cold."));
c.push(B("Hot-blast temperature, added oxygen, coal (PCI) and oil are inputs of the simulator; they set the gas at the tuyeres through the paper's Eqs. 91–92 (Section 6.7). Validation runs keep the 2200 K read from the paper."));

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
c.push(P("**Closure (assumption).** The paper integrates from the top using T₀, t₀ and the top-gas composition obtained from overall heat and material balances, and then adjusts operating conditions until the tuyere-level temperatures agree (Sec. III-1, steps 1–3). Integrating a counter-current bed from one end is extremely sensitive to the top gas temperature: a change of a fraction of a kelvin decides whether the profile stalls in the thermal reserve zone at about 800 K or runs away above 3000 K. The model therefore adjusts T₀ by bisection until the gas reaches the tuyere-level temperature T_m = 2200 K (read from Figs. 6–7). The resulting T₀ is 617 K for A (paper 572 K) and 592 K for D (paper 575 K). The option “fixed T₀” in the app integrates with the paper's T₀ unchanged and shows that sensitivity."));
c.push(H2("2.6 Data files"));
c.push(P("All numbers are kept in editable YAML files: data/kinetics.yaml (rate constants, equilibria, diffusivities, heats of reaction) and data/furnace_A.yaml, data/furnace_D.yaml (geometry, Tables 1–6, assumed values marked # ASSUMED, numerical options). data/validation.yaml, data/yagi1970.yaml, data/yagi1970b.yaml and data/yagi1982.yaml hold the validation cases. The paper's figure data used for validation are CSV files in validation/."));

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
c.push(P("All rates are expressed in kgmol per m³ of bed per hour. Gas concentrations are written as 273·(mole fraction)/(22.4·t), i.e. at 1 atm, exactly as in the paper; an option allows the real pressure to be used instead. The rate functions are “local”: they only need the local state, so the 2D model uses them unchanged."));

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
  ["CO diffusivity D_CO [m²/h]", "2.592×10⁻⁶ T^1.78 below 848 K; 2.592×10⁻⁶ T² above, as printed", "8, 12"],
  ["Intraparticle diffusivity D_s1", "D_CO(t)·ε_v·ξ, ε_v = 0.53 + 0.47ε_p, ξ = 0.238ε_p + 0.04", "9–11"],
  ["Rate constant k₁ [m/h]", "347·exp(−3460/t)  (E = 6.9 kcal/mol)", "13"],
  ["K₁, t < 848 K", "f_s < 0.111: exp(4.91 + 6235/t); f_s > 0.111: exp(−0.7625 + 543.3/t)", "14, 15"],
  ["K₁, t > 848 K", "f_s < 0.111: exp(4.91 + 6235/t); 0.111–0.333: exp(2.13 − 2050/t); > 0.333: exp(−2.642 + 2164/t)", "16–18"],
  ["Ore particles per m³ bed N", "4.49×10⁴ (from B.F. A operating data); D 6.62×10⁴ (scaled from A)", "Sec. II-1"],
  ["Ore diameter d_p in R1 and R5", "A 2.1 cm (fitted), D 1.77 cm (Table 1); not the mean burden size 2.97 cm", "Table 1"],
  ["Heat of reaction [kcal/kgmol CO]", "−7.88×10³ (Fe₂O₃→Fe₃O₄), +7.12×10³ (Fe₃O₄→FeO), −5.45×10³ (FeO→Fe)", "Sec. III-2"],
], [2500, 5526, 1000]));
c.push(H3("Implementation"));
c.push(P("bfmodel/kinetics.py, function rate_R1, writes Eq. 6 term by term. The film term uses the gas temperature T, the intraparticle diffusivity and k₁ use the solid temperature t (as the paper states for Eq. 9). K₁ is chosen from t and the reduction stage f_s (0.111 = end of Fe₂O₃→Fe₃O₄, 0.333 = end of Fe₃O₄→FeO). In the furnace, R1 feeds f_s (Eq. 68), CO and CO₂ (Eqs. 70–71 with ζ = 1, ξ = 0, τ = 1), the gas mass term q₂ (0.7261) and solid mass term q₅ (16). The reaction heat is chosen by the f_s stage. R1 is switched off below the melting level, where R3 takes over."));
c.push(H3("Assumptions and differences from the paper"));
c.push(B("**Equilibrium CO fraction x_e (interpretation).** The paper does not write x_e explicitly. Because R1 does not change the sum CO + CO₂, x_e = (x + y)/(1 + K₁) is used."));
c.push(B("**No re-oxidation (addition).** R1 is not allowed to become negative. The paper does not model re-oxidation of the burden, and a negative value would only appear numerically when x < x_e."));
c.push(B("**Shape factor φ = 1 and ore porosity ε_p = 0.30 (assumed).** The paper gives neither for the furnace burden."));
c.push(B("**Ore size (changed 22 December 2026, chosen by yann).** R1 and R5 had used the mean diameter of the whole burden including coke, 2.97 cm for A (Table 2, Eq. 82). In Eq. 6 the diameter belongs to the ore particle. Table 1 gives 1.85 cm for sinter and 2.18 cm for lump ore, 1.94 cm together. With 2.97 cm and N = 4.49×10⁴ the particles would weigh about 1380 kg/m³, impossible for ore; with 1.94 cm about 5000 kg/m³. Furnace A now uses 2.1 cm, fitted to Fig. 6; furnace D uses 1.77 cm from Table 1, not fitted. Heat transfer and pressure drop keep the mean diameter."));
c.push(B("**CO diffusivity above 848 K (as printed again).** Eq. 12 prints D_CO = 2.592×10⁻⁶ T². From 13 to 22 December the model used T^1.78, because T² with the too large ore size left the shaft 100–300 K too cold. With the right ore size the printed T² fits better: T^1.78 had only compensated for the ore size. Yagi & Muchi (1970, p. 392) print T² again and use the ore diameter of 19.35 mm. The earlier settings can still be compared on the page Validation, Settings."));
c.push(table(["Error, RMSE / mean [%]", "T", "CO", "CO₂", "f_s", "f_l"], [
  ["A 1D, before (T^1.78, 2.97 cm)", "5.0", "7.5", "18.9", "25.4", "20.1"],
  ["A 1D, T² and 1.94 cm (Table 1, not fitted)", "7.6", "3.5", "9.3", "8.3", "50.1"],
  ["**A 1D, T² and 2.1 cm (now)**", "2.8", "2.8", "6.9", "5.3", "12.0"],
  ["D 1D, before / now", "2.9 / 5.1", "5.8 / 1.5", "12.6 / 4.1", "17.3 / 23.7", "18.8 / 20.2"],
  ["A 2D, before / now", "4.0 / 3.7", "12.2 / 9.7", "27.1 / 17.6", "40.3 / 13.5", "50.1 / 25.4"],
  ["D 2D, before / now", "6.6 / 3.1", "14.2 / 10.5", "25.0 / 13.1", "25.5 / 10.4", "41.8 / 24.2"],
], [3276, 1150, 1150, 1150, 1150, 1150]));
c.push(gap());
c.push(B("**Heat of reaction below 848 K (as in the paper).** The paper chooses the heat by f_s stage only. An option (wustite_unstable_heat) uses Fe₃O₄ → Fe directly below 848 K; it is off by default."));
c.push(H3("Validation"));
c.push(P("**Fig. 1 – rate constant.** Eq. 13 gives log₁₀k₁ = 1.26 (cm/min) at 1/t = 1.0×10⁻³ and 0.51 at 1.5×10⁻³, on the paper's line; the activation energy 3460 × 1.987 = 6.88 kcal/mol agrees with the stated 6.9."));
c.push(P("**Fig. 2 – single hematite particles.** Each test is reproduced by integrating Eq. 2 for one particle with the same rate_R1 function the furnace uses (N = 1, dense hematite 5240 kg/m³ × (1 − ε_p))."));
c.push(table(["Test (Fig. 2)", "Conditions", "Gas", "Mean |error| in f_s"], [
  ["Ref. 21", "d_p 0.07 cm, 673 K, ε_p 0", "100% CO (assumed)", "0.070"],
  ["Ref. 22", "d_p 0.56 cm, 773 K, ε_p 0.25", "100% CO (assumed)", "0.011"],
  ["Ref. 23", "d_p 2.0 cm, 1173 K, ε_p 0.47", "26% CO / 74% N₂ (fitted)", "0.020  (0.408 if pure CO)"],
  ["Ref. 24", "d_p 2.0 cm, 1173 K, ε_p 0.072", "26% CO / 74% N₂ (fitted)", "0.017  (0.271 if pure CO)"],
], [1400, 2900, 2526, 2200]));
c.push(NOTE("**Why 26% CO at 1173 K.** The paper does not state the test gas. With pure CO, refs. 23–24 reduce several times faster than measured. The rate scales almost directly with the driving force (x − x_e), so the gas composition is the dominant unknown. It was fitted: 24–28% CO matches both porosities. The usual reducibility-test gas at 900 °C holds about 30–40% CO, so 26% is somewhat low. This is an assumption about the experiments only. It does not change any constant of the furnace model, which always uses the local gas composition."));
c.push(P("**In the furnace.** CO and CO₂ follow Figs. 6–7 within 0.011 (A) and 0.003 (D) on average, and f_s within 0.02 (A) and 0.05 (D). For D f_s lags in the lower part (0.69 instead of 0.84 at 24 m). All curves of Figs. 6–7 were traced from the scan on 22 December 2026, one point per metre."));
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
c.push(P("The paper has no laboratory data for R2, so its kinetics cannot be validated independently. Indirect checks: the CO₂ profile matches Figs. 6–7 (mean error 0.011 for A, 0.003 for D) and CO₂ disappears at about 22 m (A) and 23 m (D). Yagi & Muchi (1970, p. 392) print the same equation with 2.99×10¹³ instead of 10³, so the 1967 value may be a misprint; the 1967 curves do not confirm it (Section 10)."));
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
c.push(P("No laboratory data in the paper. In the model the ore melts only about 0.5–0.6 m above the tuyeres (z ≈ 24.1 m for A, 24.7 m for D), so R3 completes only the last part of the reduction (final f_s = 0.95 for A, 0.97 for D). In the paper melting appears somewhat higher."));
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
c.push(P("**In the furnace** half of the limestone is decomposed at 17.8 m for A (paper about 18.5 m) and 17.7 m for D (paper about 16.9 m). R4 reacts strongly to 20–40 K of shaft temperature, so its error in per cent stays large (A 12–20%, D 20%)."));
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
c.push(P("No laboratory data in this paper (the kinetics come from the author's earlier work, ref. 20). Indirectly: the H₂ profile of furnace D follows Fig. 7 within 0.0034 (mean), that of furnace A with an error of 3.3% when the run starts from the H₂ at the top of Fig. 6 (Section 5). R5 is small compared with R1, in line with the paper's conclusion that R5 plays a minor role."));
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
c.push(P("No laboratory data in the paper (Eq. 61 is a modification of Kunugi et al.). k₆ is many orders of magnitude larger than the printed k₂, so steam reacts quickly wherever the coke is hot. The model's H₂O fraction in furnace D (0.004–0.006 in the shaft) follows the curve of Fig. 7 within 0.0005 (mean)."));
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
c.push(P("All curves were traced from the scan, one point per metre (11 curves of Fig. 6, 12 of Fig. 7; about ±0.1–0.15 m in height and ±0.5–1% of each axis). Error % = RMSE / mean of the paper's values. 1D model, step 0.02 m. The same comparison is on the app page Validation."));
c.push(table(["Variable", "B.F. (A), error %", "B.F. (D), error %"], [
  ["Gas / solid temperature", "2.8 / 2.6", "5.1 / 5.2"],
  ["CO", "2.8", "1.5"], ["CO₂", "6.9", "4.1"], ["H₂", "3.3", "12.9"], ["H₂O", "not drawn", "18.8"],
  ["Reduction degree f_s", "5.3", "**23.7**"], ["Limestone f_l", "12.0", "**20.2**"],
  ["Pressure", "1.2", "2.6"], ["Bulk density / gas density / gas flow", "0.4 / 0.3 / 0.7", "1.0 / 0.3 / 0.6"],
], [4026, 2500, 2500]));
c.push(gap());
c.push(table(["Quantity", "B.F. (A)", "B.F. (D)"], [
  ["Top gas T₀ found by shooting (paper, Table 6)", "617 K (572 K)", "592 K (575 K)"],
  ["Gas T, mean |error|", "25 K", "34 K"],
  ["Pressure at tuyere (paper)", "3.01 (2.96) kg/cm² abs", "2.80 (2.83) kg/cm² abs"],
  ["Final reduction degree f_s", "0.95", "0.97"],
], [4526, 2250, 2250]));
c.push(gap());
c.push(B("Below 20% error: 11 of 11 variables for A, 10 of 12 for D (bold = outside). The 20% limit is ours: it follows the classes of Jamieson, Porter & Wilson, Field Crops Res. 27 (1991) 337–350, a crop-model paper; Muchi gives no tolerance."));
c.push(B("The first table uses the top gas H₂ of 0.044 for A, where the curve of Fig. 6 starts (the observed value of Table 4). The second table and Figure 8 use the calculated 0.056 of the base case; with it 9 of 11 variables stay below 20%."));
c.push(B("The figures of the paper are Muchi's own calculation, not a measurement. Void fraction (A, D) and ore size (A) were calibrated to them, so A is not a fully independent check; D is, except for the pressure."));
c.push(B("The paper puts the tuyeres at 25.25 m (A) and 26.05 m (D); the model ends at the bottom of the bosh, 24.7 and 25.19 m. Points below are not compared."));
c.push(...figure("app_validation_page.png", "App page Validation: model against Muchi (1967).", 6.3));
c.push(...figure("profile_A.png", "Figure 8. B.F. (A): model profiles (lines) and points read from Fig. 6 (circles).", 4.6));
c.push(...figure("profile_D.png", "Figure 9. B.F. (D): model profiles (lines) and points read from Fig. 7 (circles).", 4.6));

// 6 assumptions
c.push(H1("6. Complete list of assumptions and additions"));
c.push(P("This section is the single list of everything that is not taken directly from the printed paper. It is kept up to date with the code (data/*.yaml, items marked # ASSUMED)."));
c.push(H2("6.0 Summary: departures and calibrated values"));
c.push(table(["Item", "Value used", "Type and how chosen"], [
  ["Printed constants of R1–R7", "as printed", "No departure since 22 December 2026 (before: T^1.78 instead of T² in Eq. 12)"],
  ["Ore size for R1 and R5, furnace A", "2.1 cm", "Fitted to Fig. 6; Table 1 gives 1.94 cm (sinter 1.85, lump ore 2.18)"],
  ["Tuyere heat balance (Eq. 91), page Model only", "coke sensible heat with 2 C per O₂ instead of 1", "Departure: the printed form gives furnace D a flame colder than its gas (Section 6.7)"],
  ["Bed void fraction ε (A and D)", "0.30", "Calibrated to the tuyere pressure of Figs. 6–7"],
  ["Fig. 2 test gas, refs. 23–24", "26% CO / 74% N₂", "Calibrated (validation only); not stated in the paper"],
  ["Yagi et al. (1982), validation only", "gas flow 205 kg/s; 0.18 × Ranz; 1.18 × Muchi's C_s", "Fitted to Figs. 4 and 8 of that paper (Section 11)"],
  ["2D model only", "t_solution_loss 1273 K, plug-flow descent, radial dispersion, …", "Assumed, not calibrated; full list in Section 6.3"],
  ["Mass balance, B.F. (D) Table 3", "F_b 2837 Nm³/min (Table 2), V_b 35.5 g/Nm³ (Tables 1–2), silica 1311 kg/h (Table 1)", "Table 3 prints F_b 1413 and V_b 15.3, which do not close N₂ and H; full list in Section 6.5"],
  ["Points from Figs. 1–3, 6–7", "validation/*.csv", "Figs. 6–7 traced from the scan (±0.1–0.15 m, ±0.5–1% of axis); Figs. 1–3 read by eye"],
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
  ["Tuyere-level gas temperature T_m", "2200 K", "Read from Figs. 6–7; used as shooting target and in Eq. 83. On the page Model it follows from the blast (Section 6.7)"],
  ["Ore size and number, furnace D", "1.77 cm, 6.62×10⁴ m⁻³", "Size from Table 1; the paper gives N for A only, scaled here by ore volume / size³. Not fitted"],
  ["Ore size for R1 and R5, furnace A", "2.1 cm", "Fitted to Fig. 6 (Section 4.1)"],
  ["Throat below the stock line (A, D)", "none (L_t = 0)", "Fig. 5 starts the shaft at the stock line"],
  ["Hearth, throat above the stock line", "not modelled; volume only", "The paper's model ends at the tuyere level"],
  ["Wall loss (Eq. 83) for other shapes", "D_b = largest diameter, D₁ = diameter at the tuyeres", "Eq. 83 is written for the paper's shape"],
  ["Operating data when the geometry changes", "not scaled", "Blast, solids flow and burden are separate inputs"],
  ["Coke and limestone particle numbers", "from Table 1 volumes", "Not given; N = 6(1 − ε)·vol. fraction/(πd³)"],
  ["Top H₂O fraction v₀", "shift equilibrium at T₀", "Not in Table 4"],
  ["Test gas, Fig. 2 refs. 21–22 / 23–24", "100% CO / 26% CO", "Not stated in the paper (validation only)"],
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
], [2300, 3200, 3526]));

// 6.3 2D assumptions
c.push(H2("6.3 Assumptions of the 2D model (model2d block; not used by the 1D model)"));
c.push(table(["Item", "Value used", "Reason"], [
  ["Gas at tuyere level", "From the blast: O₂ → CO, moisture → CO + H₂, all hydrogen ψ (as in 1D) as H₂; T = 2200 K; uniform pressure over the section", "Raceway not modelled. Humidity from Table 2 (A 22.5, D 35.5 g/Nm³)"],
  ["Solution loss / steam closure", "Above t = 1273 K (1000 °C) coke gasifies all CO₂ and H₂O in the cell; switch spread over 20 K", "In 1D the closure starts where CO₂ runs out (t = 1372 K for A, 1422 K for D); 2D needs a local rule"],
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
  ["Cohesive-zone softening (option, experimental)", "In the CZ the ore-layer void falls to 20% and size to 40% (Dong et al. 2010), linear in Sh* (assumed); molten ore leaves coke only", "Raises the tuyere pressure to 6.3 kg/cm² for A (paper 2.96) and no longer lifts the CZ with the settings of 22 December; may not converge"],
  ["Layered gas flow (option gas_flow=\"layers\", off by default)", "Ergun equation in each layer with the particle sizes of the case. Void / shape factor: ore layer 0.28 / 0.84, coke layer 0.42 / 0.785, cohesive void 0.10. Resistances add up across the layers, permeabilities along them; the result is one bed whose easy direction follows the slope. Replaces the calibrated void 0.30", "Yagi et al. calculate every layer with finite elements. The simplification was checked against that model: see Section 7.2. Voids 0.28 (measured, burden without mixed coke) and 0.42 with 0.785: Ichikawa et al., ISIJ Int. 57 (2017) 254–261; the rest: Yagi et al., Table 2 (their 0.36 and 0.45 / 0.90 give half the pressure drop in the shaft). The 0.28 was measured on a 10 mm burden and is **assumed** to hold for the 18–21 mm ore here. Nothing fitted"],
  ["Layer slope and radial ore share (option layer_angles)", "ore 35°, coke 30° at the stock line (Yagi et al. 1982, Table 3); equal slopes from 50% of the height, flat from 83% (their 18 and 10 m). Layer thickness at the stock line gives the ore share: A 0.53 of the mean on the axis, 1.21 at the wall", "Muchi (1967) gives no angles. Each column keeps its ore share on the way down (plug flow); in Yagi et al. the thickness evens out where the slopes become equal, so the simulator sends up to 15% more gas to the axis of the lower shaft"],
  ["Cohesive zone in the layered flow", "void of the ore layers falls linearly from 0.28 at 1473 K to 0.10 at the melting point, then coke only", "0.10: Yagi et al. (1982); for ore without mixed coke Ichikawa et al. (2017) measured 0.043; temperatures: Dong et al. (2010). Yagi et al. prescribe the place of the cohesive layers, here it follows from the temperature. The linear course is assumed"],
  ["Permeability of the layered flow", "5% of the change taken over per iteration", "the cohesive zone and the temperature feed back on each other (numerical)"],
  ["Ore share floor", "At least 1% of the mean ore share in every column", "Numerical: a column with no ore divides by zero"],
  ["Sh* versus temperature", "Linear, Sh* = 0 at 1473 K and 1 at 1673 K", "Dong et al. state a linear relation (Fig. 9a) without an equation: end points assumed"],
  ["Indirect / direct reduction zones", "Mixed from the solid temperature where carbon removes 10 % of the ore oxygen until it removes 90 %; indirect above it, direct below it and in the dripping zone (R3)", "Calculated from the result; the two shares are assumed"],
  ["Split of reduction per cell", "direct = R3 + min(R1 + R5, max(R2 + R6 − R4, 0)); indirect = rest of R1 + R5; rd = direct / all", "CO₂/H₂O from reduction regasified by coke = FeO + C → Fe + CO; limestone CO₂ is not ore oxygen"],
], [2300, 3700, 3026]));
c.push(P("**Layer view (drawing only, bfmodel/layers.py).** The view Layers of the page Model draws each charge of Table 1 as a coke layer and an ore layer; no model result uses it, because Muchi (1967) and Yagi & Muchi (1970) calculate with a uniform mixture. From the paper: volumes per charge, diameters, constant F_s (a charge keeps its volume). Assumed for the drawing: flat separate layers; order sinter, lump ore, pellet; fluxes and Mn ore mixed into the ore layer; pellet diameter 1.2 cm; coke only below the melting level; bell, tuyeres, raceway and hearth schematic. An own ore mix changes the drawing only."));

c.push(P("Combined panels (bfmodel/combined.py, layout of Spirin, Yaroshenko & Lavrov, IOP Conf. Ser.: Mater. Sci. Eng. 150 (2016) 012022, Fig. 5; display only):"));
c.push(table(["Item", "Value used", "Reason"], [
  ["Iron phases", "From f_s alone, one stage at a time (1/9 = Fe₃O₄, 1/3 = FeO); mass % without gangue; pure hematite at the top; FeO shown also below 848 K", "The model has one conversion f_s; same stages as its heats of reaction"],
  ["m = W_m/W_g", "Heat-capacity flows of Eqs. 66–67, without heat of reaction", "Spirin et al. Eq. 1"],
  ["m_app", "W_m − A·q_chem/(dt/dz) in place of W_m; not shown where dt/dz < 10 K/m", "Apparent heat capacity with the heat of reaction; infinite where the burden is not heated"],
  ["Q_chem, q_g", "Heat of R1–R7 per m of height, positive = released; coke carbon of R2, R3 and R6 summed from the stock line down", "Local or summed q_g is not stated by Spirin et al."],
  ["Boundary between thermal zones", "First depth where R2 + R3 + R6 ≥ 10% of R1 + R3 + R5 (A 21.9 m, D 23.1 m)", "Start of coke gasification (Spirin et al.); the 10% is assumed"],
], [2300, 3700, 3026]));

c.push(H2("6.4 Awaiting yann's approval (added 18 Dec 2026)"));
c.push(table(["#", "Assumption", "Section"], [
  ["1", "2D: solution loss and coke + steam happen at once above solid t = 1273 K; with the corrected heat data of the page Model the rate equations are used instead (Dec 26, 2026)", "6.3"],
  ["2", "Hearth and throat above the stock line are not modelled; volume only", "6.1"],
  ["3", "Operating data are not scaled when the geometry changes", "6.1"],
  ["4", "Wall loss Eq. 83 for other shapes: D_b = largest diameter, D₁ = diameter at the tuyeres", "6.1"],
  ["5", "Shaft angle varied as in Yu et al. (2022): throat diameter follows, other sections fixed; operating data not scaled (Yu et al. keep productivity fixed)", "2.2"],
  ["6", "Tuyere zone: fixed coke temperature and η, corrected Eq. 91, borrowed coal analysis, complete burnout (added 23 Dec 2026)", "6.7"],
  ["7", "Hot metal and slag: temperature follows the tuyere gas, Mn share constant, all P to the metal, all S from the coke, borrowed ash analyses; the optional modern data set; Si from the coke and coal ash at the flame temperature; S from equilibrium with carbon, 73% reached (added 23 Dec 2026)", "6.8"],
  ["8", "Separate ores (optional): analyses, RI, porosity and size from different literature samples; one factor on k₁ and k₅ from the RI; same melting point and void for all ores (added 24 Dec 2026)", "6.10"],
  ["9", "Moisture of the charge (optional): typical values from the literature (sinter without a source), evaporation between 50 and 100 °C burden temperature, steam does not react; coke for it only with a calculated coke rate, Section 6.15 (added 25 Dec 2026)", "6.11"],
  ["10", "Balance of each compound: FeO of the ores shown as Fe₃O₄, no iron in the slag, fixed dust (added 25 Dec 2026)", "6.12"],
  ["11", "Corrected heat data (start setting of the page Model since 26 Dec 2026): gas from the raceway at the flame temperature, ore number per m³ from volume and size instead of the printed N, FeO of the ore as charged, specific heats of 1970, melting evenly between 1473 and 1673 K, coke gasification by the rate equations with k₂ of 1970, water-gas shift by its rate equations in the gas and on the ore, CO of the hearth enters with the gas of the tuyeres (added 25 Dec 2026)", "6.13"],
  ["12", "Energy and CO₂: furnace only, all CO of the top gas counted as burnt in the total, heating value of the oil from IPCC, all hydrogen as H₂ (added 25 Dec 2026)", "6.14"],
  ["13", "Calculated coke rate (optional): heat losses from Eq. (106) of Muchi (1967), ore given, coke and blast calculated, no cracking heat of oil (added 25 Dec 2026)", "6.15"],
  ["14", "Iron reduced directly (display only): carbon takes oxygen only from FeO; FeO left at the tuyeres is reduced completely by carbon in the hearth (added 25 Dec 2026)", "6.16"],
  ["15", "Production figures (display only): no nitrogen blown in besides the blast, FeO in slag 0 until typed in, definitions of heat and carbon use without a journal (added 25 Dec 2026)", "6.17"],
  ["16", "Factors on the coke rate (display only): how each factor is changed, Si raised with everything else the same, rules of thumb from a web article (added 25 Dec 2026)", "6.18"],
  ["17", "Page Design: start values from different sources (r_d 45 %, hydrogen use 30 %, heat losses 400 MJ/t), gas limit at 950 °C with hydrogen counted as CO, element distribution (Nb as V), charge without an analysis left out of the slag, scrap as pure iron, elements shared in proportion in the diagram (added 25 Dec 2026)", "6.19"],
], [600, 6900, 1526]));

c.push(H2("6.5 Mass-balance assumptions (added 18 Dec 2026)"));
c.push(table(["#", "Assumption", "Why"], [
  ["1", "Ore W_o is split into sinter / lump ore / pellet in the Table 1 charge proportions", "Table 3 gives only the total"],
  ["2", "All ore types carry the Table 5 ore analysis", "The paper gives one ore analysis"],
  ["3", "Dry air is 21% O₂, 79% N₂", "Standard air; Eq. 97 uses 0.79 N₂"],
  ["4", "Fe not present as FeO is taken as Fe₂O₃", "Usual convention; TFe and FeO are given"],
  ["5", "Limestone CaO is charged as CaCO₃", "Table 5 gives CaO; R4 decomposes CaCO₃"],
  ["6", "Top gas is the dry analysis of Table 4; the H balance uses H₂ only", "No H₂O given; explains H at 88% for D"],
  ["7", "Charge moisture is 0 unless given (Section 6.11); coke volatiles are not included", "Not given in the paper"],
  ["8", "B.F. (D): F_b 2837 (Table 2) instead of 1413, V_b 35.5 (Tables 1–2) instead of 15.3, silica 1311 kg/h added (Table 1)", "Table 3 values close neither N₂ nor H; silica is charged per Table 1"],
  ["9", "Computed mode of the tab on page Details: no FeO in the slag; hot metal analysis and dust stay as in Tables 1, 3, 5 when inputs change", "One operating point in the paper; editable in the app"],
  ["10", "Computed mode: unanalysed part of the charge goes to the slag as 'not analysed'; H leaves as H₂ unless η_H2 > 0", "Mostly coke ash; Table 4 is a dry analysis"],
  ["11", "Mass balance on the page Details: PCI has no default analysis, the user types it (page Model: Section 6.7)", "No PCI in the paper"],
  ["12", "Dolomite default is pure CaMg(CO₃)₂ (CaO 30.4%, MgO 21.9%); flux CaO and MgO charged as carbonates", "The paper charges no dolomite; stoichiometry"],
  ["13", "Target basicity: Si in hot metal stays at the Table 3 analysis when the flux changes", "No Si partition model yet (future work)"],
], [600, 5400, 3026]));

c.push(H2("6.6 Inputs in t/h on the page Model and heat balance"));
c.push(P("bfmodel/operating.py turns the plant inputs into model parameters by scaling the furnace file; bfmodel/heatbalance.py gives the heat balance of a 2D result. With the file's own inputs nothing is scaled; the only difference from the 2D case of Section 6.3 is the ore share across the radius (first row, start setting since 25 Dec 2026, chosen by yann)."));
c.push(table(["Item", "Value", "Reason"], [
  ["Ore share across the radius, start setting", "0.6 / 0.9 / 1.2 of the mean at the centre, half radius and wall; 1 / 1 / 1 with Sloping layers, where the layer angles set it", "ASSUMED for this furnace: straight line of Shen et al. (2015), Fig. 4 (ore 40% of the bed at the centre, 80% at the wall). Only the shape is used, the total ore stays that of Muchi (1967), who gives no distribution"],
  ["Bed volume flow Fs, bulk density, cH0, cL0, FmH, coke share", "paper's value x (new inputs / file's inputs), volumes from the t and m³ per charge of Table 1", "Tables 1 and 3 give slightly different totals (A 269 against Fs 271.7 m³/h); scaling keeps the validated point exact"],
  ["Pellet bulk density, setting One ore (1967)", "2.0 t/m³ (Table 1, A: 0.20 t / 0.10 m³), also for D", "D charges no pellet. From a very small amount: replace with plant data"],
  ["Sinter, lump ore and pellet, setting One ore (1967) (start setting)", "same analysis and same mean particle size; a new mix changes only the bed volume", "One ore analysis in Table 5. The setting Separate ores calculates each ore by itself: Section 6.10"],
  ["Particle size dp, N", "N follows the ore share of the bed; dp by the Sauter mean of ore, coke and limestone", "As in the 2D model for a radial burden"],
  ["Mn ore, silica, scrap, dust", "as in the file", "Not on the page"],
  ["Hot metal analysis", "the file's analysis for the inputs of the 1D and 2D models; the results shown on the page use Section 6.8", "Keeps the furnace calculation as validated; the effect on slag rate and top gas is small"],
  ["Slag rate Ws, top gas x0, y0, w0", "file's value + change in the element balance (Section 6.5, computed mode)", "Starting values of the 1D run and hydrogen input of the 2D run"],
  ["Limestone 0", "0.1% of the file's rate in the models", "They divide by its concentration"],
  ["Coke rate", "the 2D model burns coke by blast and reactions, not by t/h charged; the page warns when the two differ by more than 5% from the ratio of the paper's case (A 1.00, D 1.05)", "No feedback of the carbon balance on the furnace"],
  ["Hot blast temperature, O₂ enrichment, coal, oil", "inputs since Dec 23, 2026: Section 6.7", "They set the gas temperature and composition at the tuyeres"],
  ["Heat balance", "stock line to tuyere level, above 298 K, the model's own Cs, C, heats of reaction and wall loss; closes within 0.3%", "Combustion, hearth and heat of fusion are outside the model"],
], [2300, 3700, 3026]));
c.push(gap());
c.push(P("Effect of the ore share across the radius on B.F. (A), even burden → start setting: the cohesive zone starts at 22.4 → 18.5 m on the axis and 23.4 → 23.7 m at the wall, so it gets the inverted V of Shen et al. (2015) instead of lying flat. Mean error of the gas temperature against Fig. 6: 28 → 30 K; top gas 343 → 344 °C (measured 209 °C); ore reduced at the tuyeres 94.7 → 92.3%. For B.F. (D), which is not on the page Model, the gas temperature error rises from 26 to 42 K. With gas entering only near the wall most of the V goes away again. The pages Validation and Details, the scripts and the results of the options in Sections 6.7 and 6.10 to 6.13 keep the even burden."));
c.push(...figure("app_model_page.png", "App page Model: inputs, 2D furnace and results on one screen.", 6.3));
c.push(H2("6.7 Tuyere zone: hot blast, added oxygen, coal and oil (page Model only)"));
c.push(P("bfmodel/raceway.py uses Eqs. 91–92 of the paper: blast, moisture, oil, coal and coke burn to CO, H₂ and N₂ in a closed zone, which gives the flame temperature T_t; the mean gas temperature at tuyere level is T_m = (1 − η)T_t + η·t_c. The 1D and 2D models start from T_m. Validation runs do not use this and keep 2200 K."));
c.push(table(["Item", "Value", "Reason"], [
  ["Hot-blast temperature", "A 1093 °C, D 922 °C", "Tables 1 and 5"],
  ["Departure from the printed Eq. 91", "coke sensible heat with 2 C per O₂ instead of 1 (terms c' in C and J)", "O₂ + 2C = 2CO; the same equation has 2 C per O₂ for oil. As printed, furnace D gets a flame colder than its 2200 K gas, which is impossible"],
  ["Coke temperature t_c", "fixed: burden at tuyere level in the 2D run of the file (A 1929 K, D 2022 K)", "Letting it follow the run was tried and dropped: when the ore is fully reduced, burden and gas heat each other without limit"],
  ["eta of Eq. 92", "fixed per furnace so that the file's own inputs give 2200 K: A 0.37, D 0.40", "Needs raceway depth and coke size at the tuyeres, not given. The two furnaces agree although each is calculated alone"],
  ["Coal analysis (dry)", "C 80.6, H 4.1, O 4.6, N 2.2, ash 8.2%, HHV 32.3 MJ/kg", "SSAB BF 4: Kesavan et al., ~Materials~ 18 (2025) 3061. **Replace with plant data** (raceway: coal:). Taken as dry"],
  ["Heat to break down the coal", "from analysis and HHV (Hess), no separate assumption", ""],
  ["Coal and oil", "burn completely at the tuyeres, enter at 298 K; ash and its heat neglected in the flame temperature", "Real burnout is lower (73–79% at the raceway outlet: Zhou et al., ~ISIJ Int.~ 57 (2017) 279), so high coal rates are too favourable"],
  ["Coal ash", "in the slag shown on the page: SiO₂ and Al₂O₃ by Section 6.8, the rest \"not analysed\"", "No ash analysis of this coal"],
  ["Added oxygen", "percentage points above 21%; the dry blast includes it", "Total blast stays the same, nitrogen falls"],
], [2100, 3500, 3426]));
c.push(gap());
c.push(P("Effect on the flame temperature of the base case: +100 °C blast +70 K; +1% O₂ about +44 K; +10 g/Nm³ moisture −48 K; +10 kg/t coal about −13 K. Check with a published case with 200 kg/t coal (Bailera et al., ISIJ Int. 62 (2022) 2454, Table 4): 2214 °C here, 2117 °C in the reference data, 2405 °C in their own model. The page warns outside 2000–2300 °C, the usual range (Bailera et al., Open Research Europe (2021), doi:10.12688/openreseurope.14275.1)."));
c.push(H2("6.8 Hot metal and slag composition (page Model only, added 23 Dec 2026, Si and S improved 24 Dec 2026)"));
c.push(P("bfmodel/composition.py calculates C, Si, Mn, P and S of the hot metal and the oxides and basicity of the slag from the inputs. A published relation gives the change of each element from the measured operating point of the furnace file, so the start values return exactly the hot metal of Table 1. That agreement is by construction, not a validation. The slag is not fitted: it is what remains of the charge. The 1D and 2D models and all validation results do not use this and are unchanged."));
c.push(table(["Item", "Method", "Source or reason"], [
  ["Hot metal temperature", "Table 1 (A 1450 °C, D 1377 °C) + change of the mean gas temperature at the tuyeres (Section 6.7), or a measured value", "**ASSUMED** that both change by the same number of degrees; a change of ore or coke alone does not change it"],
  ["Si", "Si of the start point × (SiO₂ brought by coke and coal ash per t hot metal, against the start) × k₈(flame temperature) / k₈(start flame temperature); k₈ ~ exp(−62870/(R T))", "In steelmaking iron most SiO gas comes from the coke ash, slag silica matters only above about 2% Si: Taguchi et al., ~Tetsu-to-Hagané~ 68 (1982) 2311. k₈: Yagi & Muchi (1970), Eq. (4), a rate for silica in slag, **ASSUMED** to hold for the ash. **ASSUMED**: coal ash counts like coke ash; no effect of slag basicity or pressure"],
  ["Flame temperature for Si", "heat balance of the burning zone (Section 6.7). If a hot metal temperature is typed in: + (typed − calculated) / (1 − eta), eta 0.367 (A), 0.399 (D)", "**ASSUMED**: a hotter metal means a hotter flame, through Eq. (92) of Muchi (1967)"],
  ["C", "Table 1 + change of saturation: 1.34 + 2.54×10⁻³ T(°C) − 0.30 Si + 0.04 Mn − 0.35 P − 0.54 S", "Gao et al., ~Processes~ 14 (2026) 1754, Eq. 6. At Table 1: A 4.79% (measured 4.59), D 4.59% (measured 4.78)"],
  ["S", "charged S shared by L_S = (%S)/[%S]; log L_S = log C_S − 935/T + 1.375 + log f_S − log a_O + constant. Journal (1967): constant from Table 1 (L_S A 26, D 28). Modern (assumed): constant −0.138, the slag takes up 73% of the equilibrium L_S", "Andersson et al., ~ISIJ Int.~ 39 (1999) 1140, Eq. (13). −0.138 is **CALIBRATED**: the mean of the five furnaces below"],
  ["Oxygen in the metal a_O", "log a_O = −2.122 − 1029/T − log [%C] − (0.14 C + 0.08 Si − 0.012 Mn + 0.051 P + 0.046 S)", "Carbon of the metal with CO: Kim et al., ~ISIJ Int.~ 58 (2018) 408, Eq. (7); Xie et al., ~Metals~ 12 (2022) 1608, Eq. (3) and Table 5 (coefficients used without their temperature correction); Condo, thesis KTH (2018), Eq. (27), its misprinted sign read as +6126/T. CO at 1 atm **ASSUMED**"],
  ["Sulphide capacity", "log C_S = −6.08 + 4.49/Λ + (15893 − 15864/Λ)/T; Λ = optical basicity", "Zhang, Chou & Pal, ~ISIJ Int.~ 53 (2013) 761, Eq. 10, Table 2"],
  ["f_S", "0.113 C + 0.063 Si − 0.026 Mn (log f_S)", "Slović et al., ~Mater. Tehnol.~ 46 (2012) 683"],
  ["Mn", "constant share of the charged Mn: A 73%, D 83%", "From Table 1. **ASSUMED** independent of temperature and basicity"],
  ["P", "all of the charged P goes to the metal", "**ASSUMED**; usual for blast furnaces"],
  ["S and P in the charge", "all S from the coke (A 0.80%, D 0.60%), all P from the ore (A 0.116%, D 0.077%)", "Not analysed in the paper; values that meet Table 1. For A the sulphur of the oil is counted as coke sulphur. S in top gas and dust neglected"],
  ["Al₂O₃ of the coke ash", "0.479 × SiO₂ of the coke", "Not in Table 5. Mean of three cokes: Xing et al., ~ISIJ Int.~ 56 (2016) 786, Table 1"],
  ["Coal ash (PCI)", "SiO₂ 54.5%, Al₂O₃ 26.2% of the ash; S as in the coke", "**ASSUMED**, the coke ash of Xing et al.; replace with plant data (hearth: block)"],
], [1700, 3900, 3426]));
c.push(gap());
c.push(P("Slag of the start values against Table 1, model / measured, scaled to CaO + MgO + SiO₂ + Al₂O₃ = 100% (nothing fitted):"));
c.push(table(["", "CaO", "MgO", "SiO₂", "Al₂O₃", "CaO/SiO₂"], [
  ["A", "43.3 / 42.4", "5.6 / 4.6", "34.9 / 36.0", "16.3 / 17.1", "1.24 / 1.18"],
  ["D", "40.8 / 43.9", "7.3 / 6.4", "38.8 / 35.2", "13.2 / 14.6", "1.05 / 1.25"],
], [1026, 1600, 1600, 1600, 1600, 1600]));
c.push(gap());
c.push(P("**Test of S on five furnaces.** L_S from the measured slag, temperature and total sulphur. The constant is the mean of the other four furnaces, so no furnace sees its own data:"));
c.push(table(["Furnace", "L_S measured", "L_S calculated", "S measured [%]", "S calculated [%]"], [
  ["A (Muchi 1967)", "25.8", "26.8", "0.038", "0.037"],
  ["D (Muchi 1967)", "27.5", "25.1", "0.028", "0.030"],
  ["Cardoso et al. 2022", "50.0", "42.6", "0.023", "0.027"],
  ["SSAB Oxelösund BF 4 (Condo 2018)", "28.6", "32.1", "0.049", "no slag rate given"],
  ["Ma et al. 2022", "39.0", "42.9", "0.021", "0.019"],
], [3026, 1500, 1500, 1500, 1500]));
c.push(gap());
c.push(P("L_S is met within 15% and S within 16%. Without the oxygen term (the relation used before) the largest error is 25%. Of the four published sulphide capacities tried, that of Zhang et al. scatters least (standard deviation of log L_S 0.04; Young 0.09, Sosinsky & Sommerville 0.13, Taniguchi 0.29). Cardoso, di Felice & Baptista, ~Mater. Res.~ 25 (2022) e20210439; Condo, doctoral thesis KTH (2018), Table 8; Ma et al., ~ISIJ Int.~ 62 (2022) 2236 (C and Mn not given there, 4.65 and 0.29% **ASSUMED**). Data: validation/hot_metal_furnaces.csv."));
c.push(P("**Test of the whole chain.** Furnace D predicted from the measured point of A (own temperature, own S and P input, slag calculated from the charge), mass %:"));
c.push(table(["", "C", "Si", "Mn", "P", "S"], [
  ["D, predicted from A", "4.37", "0.74", "0.89", "0.12", "0.061"],
  ["the same before Dec 24, 2026", "4.43", "0.55", "0.89", "0.12", "0.063"],
  ["D, measured", "4.78", "0.76", "1.00", "0.12", "0.028"],
], [2526, 1300, 1300, 1300, 1300, 1300]));
c.push(gap());
c.push(P("Si is now 3% too low (before 27%). S stays about twice too high here, although it is right (0.030%) with the measured slag: the calculated slag of D has CaO/SiO₂ 1.05, the measured one 1.25 (gap known, future work). **S is only as good as the basicity of the calculated slag.** C and Mn are within about 11%. P agrees because its input is derived from the same measurement. Si rests on one furnace pair only."));
c.push(P("Change of Si with temperature: +50 °C hot metal gives × 1.55. Two furnaces of ArcelorMittal Poland gave × 1.44 to 2.08 for 50 °C (Klimczyk et al., METAL 2014, 7% MgO); the relation used before gave × 1.37."));
c.push(P("**The level of Si cannot be predicted from one furnace to another.** In 21 large furnaces (Jiao et al., ~ISIJ Int.~ 57 (2017) 983, validation/jiao2017_furnaces.csv) Si and temperature are not related (correlation 0.09), and no simple relation tried does better than the mean (0.43%, scatter 0.09%). Starting from the 1967 point, a modern furnace would come out above 1% Si against 0.34% measured. The level is therefore always the typical value of the era, and only its change is calculated. Basicity does lower Si in practice (about 0.15 to 0.2% less when CaO/SiO₂ goes from 1.1 to 1.2, Klimczyk et al.); this is not in the model."));
c.push(P("Effect in the start case (A): +100 °C hot blast raises the hot metal by 44 °C, Si 0.58 → 0.85%, S 0.038 → 0.025%, CaO/SiO₂ 1.24 → 1.32. +1% oxygen: Si 0.74%. Without limestone: CaO/SiO₂ 0.80, S 0.092%."));
c.push(P("**Assumed data for a modern furnace (23 Dec 2026, yann: use assumptions).** No Indonesian plant data are public. The choice Modern (assumed) on the page Model replaces the 1967 start point by typical literature values (data/modern_assumed.yaml). The start setting stays Journal (1967). The furnace calculation and all validation results are the same with both. Every value is an assumption, and the values come from different furnaces:"));
c.push(table(["Item", "Value", "Source"], [
  ["Hot metal temperature; Si, S", "1504.5 °C; 0.44, 0.029%", "Zhou et al., ~ISIJ Int.~ 55 (2015) 2519, mean of 19 large furnaces in China, 2011-2014. Same source for Si and temperature. S only for comparison"],
  ["C, Mn, P in the hot metal", "4.635, 0.29, 0.074%", "Cardoso, di Felice & Baptista, ~Mater. Res.~ 25 (2022) e20210439 (plant means)"],
  ["S partition L_S", "calculated, 73% of equilibrium", "five furnaces above; no start value needed"],
  ["Mn to the metal; P to the metal", "50%; 100%", "Wang et al., ~Metals~ 14 (2024) 465, Table A5"],
  ["S in coke", "0.52%", "Gao et al., ~High Temp. Mater. Proc.~ 43 (2024) 20240050, Table 3"],
  ["S in coal; coal ash SiO₂, Al₂O₃, CaO, MgO", "0.36%; 60.3, 37.4, 1.3, 1.0% of the ash", "Wang et al. (2024), Table A3"],
  ["P in ore", "0.047%", "0.074% P × 1000 / 1565 kg ore per t, Song et al., ~High Temp. Mater. Proc.~ 39 (2020) 10, Table 2"],
  ["Slag, for comparison only", "CaO 40.4, SiO₂ 34.1, Al₂O₃ 14.1, MgO 7.6%", "mean of 21 furnaces, Jiao et al. (2017), Table 2"],
], [3000, 2700, 3326]));
c.push(gap());
c.push(P("The materials analyses of ore, limestone and coke ash, and the coal's C, H, O, N and ash content, stay as before. The start inputs are **ASSUMED** to be the operating point where Si is 0.44%. With them: 1504 °C, C 4.65, Si 0.44, Mn 0.52, P 0.075, S 0.014%, CaO/SiO₂ 1.20. S is below the typical 0.029%, because this charge brings only 2.4 kg S per t hot metal; the furnace of Cardoso et al. has 3.1."));
c.push(...figure("app_hot_metal_slag.png", "Figure H1. Page Model, tab Metal and slag: hot blast raised from 1093 to 1150 °C.", 6.3));
c.push(H2("6.10 Sinter, lump ore and pellet as separate ores (page Model only, optional, added 24 Dec 2026)"));
c.push(P("(Section 6.9 is kept free for the Indonesian materials, which are not in this version.) Optional: the start setting stays the one ore of Muchi (1967), and the validations do not use this list."));
c.push(P("Each ore has its own analysis, size, porosity and rate constant, and its own reduction degree on the way down."));
c.push(table(["", "Sinter", "Lump ore", "Pellet", "Source"], [
  ["Total Fe [%]", "54.58", "64.60", "61.00", "sinter, lump ore: Zeng et al., ~ISIJ Int.~ 65 (2025) 1803, Table 1 (S-A, L-A); pellet: Deng et al., ~Metalurgija~ 60 (2021) 185, Table 1 (pellet 3)"],
  ["FeO [%]", "9.13", "1.01", "1.00", "sinter, lump ore: Guo et al., ~Metals~ 16 (2026) 12, Table 2 (other samples); pellet: Deng et al."],
  ["SiO₂ [%]", "5.75", "5.40", "4.50", "Zeng et al. (2025); pellet: Deng et al. (2021)"],
  ["CaO [%]", "11.19", "0.08", "4.40", "Zeng et al. (2025); pellet: Deng et al. (2021)"],
  ["MgO [%]", "2.29", "0.01", "1.80", "Zeng et al. (2025); pellet: Deng et al. (2021)"],
  ["Al₂O₃ [%]", "2.57", "1.34", "0.79", "Zeng et al. (2025); pellet: Deng et al. (2021)"],
  ["MnO, TiO₂ [%]", "0.36, 0.56", "0.36, 0.56", "0.36, 0.70", "Muchi (1967), Table 5; TiO₂ of the pellet: Deng et al."],
  ["CaO/SiO₂", "1.95", "0.01", "0.98", "from the lines above"],
  ["Reducibility index RI [%]", "83.5", "72.4", "69.2", "Zeng et al. (2025), test GB/T 13241; the pellet value is that of their acid pellet P-A, because Deng et al. print none"],
  ["Porosity [%]", "43.6", "11.6", "34.5", "Barustan et al., ~ISIJ Int.~ 64 (2024) 1517 (other samples)"],
  ["Size [mm]", "18.5", "21.8", "12.0", "Muchi (1967), Table 1; pellet assumed (usual 10-16 mm)"],
  ["Bulk density [t/m³]", "Table 1 of Muchi", "Table 1 of Muchi", "2.14", "pellet: de Medeiros & Castro, ~ISIJ Int.~ 65 (2025) no. 13, Table 3"],
  ["Factor on k₁ and k₅ (**calibrated**)", "0.70", "1.31", "0.67", "fitted so that the calculated test gives the RI"],
  ["RI calculated without the factor [%]", "93.9", "65.0", "83.6", "Eq. (6) as printed"]
], [2000, 1200, 1200, 1200, 3426]));
c.push(gap());
c.push(P("All these values are **ASSUMED** for the furnace: they come from different samples, none Indonesian. Each can be changed on the page. The pellet composition was changed on Dec 25, 2026 (yann) from the acid pellet P-A of Zeng et al. (Fe 62.25, SiO₂ 7.36, CaO 0.66 %) to pellet 3 of Deng et al., the pellet used most in their industrial test."));
c.push(table(["Assumption", "Choice", "Reason"], [
  ["Rate", "Eqs. (6) and (48) for each ore, porosity in Eqs. (10)-(11), one factor on k₁", "the only thing a single RI number can fix"],
  ["Test for the factor", "900 °C, 30 % CO, 70 % N₂, 10-12.5 mm, 15 NL/min, 180 min; the FeO in the ore counts as reduced", "GB/T 13241"],
  ["H₂", "same factor on k₅", "no RI with H₂ for these samples"],
  ["Reduction at the top of the furnace", "0 for every ore; the FeO in the sinter is not counted as reduced", "as Muchi (1967)"],
  ["Size in the furnace", "the ratio of the fitted ore size of the file (2.10 cm) to the mean of the charge table (1.94 cm) is kept for every ore", "three equal ores then give the single ore again"],
  ["Shared by all ores", "gas, solid and gas temperature, melting point 1673 K, specific heat", "no softening data for the separate ores in these sources"],
  ["Molten FeO (R3)", "divided over the ores in proportion to the oxygen left", "one melt"],
  ["Void of the bed", "0.30 for every mix", "no data; the pressure drop changes only through the particle size"],
  ["Limestone", "optional: solved for a target CaO/SiO₂ of the slag (start 1.24, the calculated value of the base case)", "otherwise the mix changes the slag basicity"]
], [2000, 4000, 3026]));
c.push(gap());
c.push(P("**Result, furnace A, 2D** (python scripts/compare_ores.py, results/ores_comparison.csv). Pellet replaces sinter at the same iron input; coke, blast and lump ore stay the same. Pellet is in % of the ore mass."));
c.push(table(["", "One ore (1967)", "Separate, same t/h and limestone", "Separate, CaO/SiO₂ 1.24", "30 % pellet", "60 % pellet"], [
  ["Hot metal [t/h]", "145.8", "143.8", "143.8", "143.8", "143.8"],
  ["Slag [kg/t]", "343", "357", "318", "288", "259"],
  ["CaO/SiO₂ of the slag", "1.24", "1.61", "1.24", "1.24", "1.24"],
  ["Limestone [t/h]", "11.2", "11.2", "1.3", "8.4", "15.2"],
  ["Gas utilisation CO [%]", "40.3", "37.5", "38.6", "39.4", "40.2"],
  ["Top gas [°C]", "343", "342", "373", "361", "354"],
  ["Ore reduced at 1000 °C [%]", "56.8", "53.7", "57.5", "57.2", "56.8"],
  ["Ore reduced at the tuyeres [%]", "94.7", "93.2", "96.1", "96.2", "96.1"],
  ["Pressure drop [kg/cm²]", "1.56", "1.56", "1.62", "1.68", "1.75"],
  ["Carbon used [kg/t]", "415", "423", "422", "422", "423"]
], [2526, 1300, 1300, 1300, 1300, 1300]));
c.push(gap());
c.push(P("The first three columns have 0.6 % pellet, as charged in 1967."));
c.push(...figure("ores_comparison.png", "Figure O1. Effect of the pellet share, furnace A, slag CaO/SiO₂ 1.24.", 6.3));
c.push(B("With one ore, 30 % pellet changes almost nothing (slag and limestone the same). With separate ores the slag falls by 30 kg/t and the limestone need rises by 7 t/h; reduction and carbon stay almost the same."));
c.push(B("At 1000 °C and 30 % pellet: pellet 67 %, sinter 63 %, lump ore 46 % reduced. The pellet is ahead because it is small, although its reducibility is the lowest."));
c.push(B("What 30 % pellet does, one property at a time (57.5 % at 0.6 % pellet): size only 61.1 %, porosity and reducibility only 56.1 %, analysis with the limestone it needs only 55.8 %. The effects nearly cancel."));
c.push(B("The remaining limestone is needed because the lump ore (38 % of the ore) is acid and the basic sinter becomes less."));
c.push(B("The pellet analysis matters: with the acid pellet P-A of Zeng et al. (used until Dec 25, 2026) 30 % pellet needed 17.6 t/h limestone, slag was 314 kg/t and only 53.7 % was reduced at 1000 °C."));
c.push(B("**Not validated**: no furnace data with the reduction of each ore apart were found. The comparison between mixes is more reliable than the level of one ore."));
c.push(P("**Check against the literature** (python scripts/check_ores_literature.py, results/ores_literature.csv, Dec 25, 2026). Industrial test of Deng et al., ~Metalurgija~ 60 (2021) 185 (450 m³ furnace, pellet share raised in five phases), with their sinter and pellet analyses; their lump ore is left out and slag CaO/SiO₂ 1.24 is **ASSUMED**, because neither is printed:"));
c.push(table(["Pellet share of sinter + pellet [%]", "20", "31", "50", "59", "73"], [
  ["Limestone, measured [kg/t]", "0", "0", "0", "14", "35"],
  ["Limestone, model [kg/t]", "0", "0", "0", "0", "29"],
  ["Coke, measured [kg/t]", "408", "401", "397", "395", "390"],
  ["Carbon used, model [kg/t]", "413", "412", "410", "409", "410"],
  ["Slag, model [kg/t] (not printed by Deng et al.)", "344", "328", "312", "292", "284"],
  ["Ore reduced at 1000 °C, model [%]", "61.9", "62.6", "63.6", "64.2", "63.7"]
], [3526, 1100, 1100, 1100, 1100, 1100]));
c.push(gap());
c.push(B("With plant materials the limestone need agrees. It is mainly a mass balance, so it tests the analyses and not the kinetics."));
c.push(B("The coke saving has the right sign but is far too small (carbon -0.6 %, coke measured -4.4 %)."));
c.push(B("The reduction rises a little with more pellet here, but not in the table above, where the acid lump ore stays and limestone has to be added."));
c.push(B("Order of the ores: Heikkilä et al., ~Steel Res. Int.~ (2020) 2000047, found lump ore slowest at every temperature, and sinter ahead of pellet from 800 °C. With the sizes of furnace A the model has pellet ahead of sinter (67 against 63 % at 1000 °C); with their sizes it gives their order (sinter 73, pellet 69, lump ore 39 %). The order of sinter and pellet thus depends on the sizes, and 18.5 mm for the sinter decides it here."));
c.push(H2("6.11 Moisture of the charge (page Model only, optional, added 25 Dec 2026)"));
c.push(P("Optional: the start setting is a dry charge, as in Muchi (1967), and then all results are identical to before (checked number by number for A and D). The validations do not use this list."));
c.push(table(["Material", "Moisture [% of the wet mass]", "Source"], [["Lump ore", "5.4", "US EPA, AP-42, Sec. 13.2.4, Table 13.2.4-1, iron and steel plants: mean of 6 samples (1.6-8.0 %)"], ["Coke", "3.5", "Shulga et al., ~Coke and Chemistry~ 62 (2019) 402: 3.0-4.0 % after wet quenching. After dry quenching 1-2 %"], ["Pellet", "2.2", "the EPA table, iron and steel plants: mean of 11 samples (0.64-4.0 %)"], ["Limestone", "0.7", "the EPA table, crushed limestone from quarries: mean of 2 samples (0.3-1.1 %); its 2 samples from steel plants have 0.2 %"], ["Sinter", "0.5", "**no published value found**; assumed, because sinter leaves the plant hot and gets wet only by sprays and rain"]], [1500, 1800, 5726]));
c.push(gap());
c.push(P("All five are **ASSUMED** for the furnace, none is Indonesian, and rain changes them. They can be changed on the page (data/moisture.yaml)."));
c.push(table(["Assumption", "Choice", "Reason"], [["Free water only", "crystal water of the ore and hydroxides are not included", "no analysis of it in the sources; lump ore can hold several %"], ["Amount", "% of the wet mass; the t/h of the page stay dry, the water comes on top", "the validated dry charge stays the same"], ["Where it evaporates", "share gone rises evenly with the burden temperature from 50 to 100 °C (option drying_range); no condensation higher up", "a drying rate needs pore and surface data of each material. With 90-110 °C the top gas changes by less than 0.1 K"], ["Heat", "water enters at 25 °C and leaves as steam at the burden temperature: 2442 kJ/kg (steam tables) + sensible heat of steam (Eq. 78, 12 % above the steam tables), all from the burden", "also when the dry burden is charged hotter, as the 178 °C of Muchi (1967)"], ["Steam does not react", "no water-gas shift, no reaction with ore or coke", "the shift was seen from 400-450 °C on (Kemppainen et al., ~ISIJ Int.~ 54 (2014) 801); equilibrium (Eq. 77) would turn nearly all steam into H₂ at the cold top"], ["Steam and gas flow", "counts in gas volume, density, specific heat and pressure drop", "mass balance"], ["Radius", "water follows the ore, coke and limestone of each column and sinks straight down, also with the setting Burden flow", "it is gone within the first metre"], ["Not included", "moisture of coal (PCI is dry), Mn ore and silica; breakage of wet lump ore; wet fines", "no data"], ["Lower furnace", "gas temperature and composition at the tuyeres stay as given", "the model has no feedback from a colder top to the coke rate; plants do add coke (below)"]], [1700, 4000, 3326]));
c.push(gap());
c.push(P("**Result, furnace A, 2D** (python scripts/compare_moisture.py, results/moisture_comparison.csv). The temperature is that of the charge."));
c.push(table(["", "Dry, 178 °C (1967)", "Typical, 178 °C", "Dry, 25 °C", "Typical, 25 °C", "2 x typical, 25 °C"], [["Water charged [kg/t hot metal]", "0", "56", "0", "56", "117"], ["Top gas [°C]", "343", "291", "250", "200", "148"], ["H₂O in the top gas [vol %]", "0.2", "3.7", "0.1", "3.6", "7.3"], ["Heat for drying [GJ/h]", "0", "19.9", "0", "19.9", "41.8"], ["Heat left in the top gas [GJ/h]", "140.3", "121.3", "98.4", "79.0", "57.5"], ["Burden 1 m below the stock line [°C]", "439", "405", "372", "327", "238"], ["Burden 5 m below [°C]", "627", "627", "628", "628", "627"], ["Gas utilisation CO [%]", "40.3", "40.4", "40.4", "40.4", "40.3"], ["Ore reduced at the tuyeres [%]", "94.7", "94.7", "94.6", "94.6", "94.5"], ["Pressure drop [kg/cm²]", "1.56", "1.55", "1.55", "1.54", "1.53"]], [2526, 1300, 1300, 1300, 1300, 1300]));
c.push(gap());
c.push(...figure("app_moisture.png", "Figure W1. Page Model with a wet charge at 25 °C, typical moisture.", 6.3));
c.push(B("The effect stays in the top 5 m. The top gas gets about 50 °C colder; reduction, gas utilisation and the lower furnace hardly change."));
c.push(B("Share of each material in the 53 °C (charge at 178 °C): lump ore 32, coke 16, sinter 4, limestone and pellet together 0.2 °C (furnace A charges almost no pellet)."));
c.push(B("A charge at 25 instead of 178 °C cools the top gas by another 91 °C. The 178 °C of the journal cannot be a wet charge, so set the charge temperature too."));
c.push(B("**Check with a plant**: Tata Steel saw about 0.7 °C colder top gas per kg of coke moisture per t hot metal (Rustagi et al., Impact of transition from dry to wet quenching; no journal named). The model gives 0.9 °C. Furnace and gas volume differ, so only the size of the effect is confirmed."));
c.push(B("The same plant raised the coke rate to keep the top gas warm. The model does not do this by itself, so **the calculated carbon does not show the cost of moisture**. The calculated coke rate (Section 6.15) includes the heat of the water, but does not hold the top gas at a temperature."));
c.push(B("Below about 100 °C top gas the page warns: plants keep it above 100-150 °C (Rustagi et al.)."));

c.push(H2("6.12 Balance of each compound, in and out (page Model, tab Mass balance, added 25 Dec 2026)"));
c.push(P("Fe₂O₃, Fe₃O₄, FeO, Fe, total Fe, SiO₂, Al₂O₃, CaO, MgO and MnO in t/h: in with every material (ores, coke ash, coal ash, limestone, Mn ore, silica, scrap), out with hot metal, slag and top gas dust. It is another view of the mass balance that was already there, so no result of the models changes. K₂O and Na₂O are left out (yann, 25 Dec 2026). Code: bfmodel/compounds.py."));
c.push(table(["Assumption", "Choice", "Reason"], [
  ["FeO of the analyses", "Counted as magnetite, Fe₃O₄ = FeO + Fe₂O₃ (one to one); FeO left over stays FeO. The page can show the FeO of the laboratory instead", "Analyses give total Fe and FeO, not Fe₃O₄. Magnetite rises with FeO in sinter, but calcium ferrite also holds some Fe²⁺ (Murakami et al., ~ISIJ Int.~ 60 (2020) 2678), so Fe₃O₄ is **an upper estimate**. Total iron is the same"],
  ["Iron oxides", "No closure of their own; the table shows what is used up and formed (out − in)", "They are reduced; only total iron must balance"],
  ["FeO inside the furnace", "Not in the table: it forms and is reduced again before the outlet", "The stages along the height are in the tab Reduction. The 1D and 2D models charge all ore iron as Fe₂O₃ (Muchi 1967), so they do not start from the Fe₃O₄ of this table"],
  ["Si and Mn of the hot metal", "Given as SiO₂ and MnO", "So that these rows balance"],
  ["Iron in the slag", "None (Section 6.5)", "Not analysed in the journal. Harvey, ~ISIJ Int.~ 60 (2020) 1159 uses 0.3% Fe in slag: about 0.15 t/h here, 0.1% of the iron"],
  ["CaO and MgO of the limestone", "The oxide only; the CO₂ goes to the gas", "Carbonates decompose (R4)"],
  ["Top gas", "Carries these compounds only as dust; amount and analysis of the dust fixed", "No dust model"],
  ["Coke and coal ash", "Al₂O₃ of the coke and all coal ash borrowed from the literature (Section 6.8); iron in the ash not included", "The journal gives no Al₂O₃ and no iron for the coke"],
], [1900, 3563, 3563]));
c.push(gap());
c.push(P("**The closure of 100% is no proof**: the slag is calculated as what remains. The real test is the hot metal and slag measured in the journal (Table 4 observed, analysis of Table 1); the page shows it with the start inputs. Out / in [%]:"));
c.push(table(["", "Fe total", "SiO₂", "Al₂O₃", "CaO", "MgO"], [["Furnace A", "100.1", "102.4", "104.3", "97.7", "81.7"], ["Furnace D", "101.2", "89.8", "107.7", "104.6", "85.4"]], [2026, 1400, 1400, 1400, 1400, 1400]));
c.push(gap());
c.push(P("Total iron fits within about 1%, the main slag oxides of A within 5% and of D within about 10%. MgO is 15 to 18% short in both: the measured slag holds less MgO than the analyses of the charge bring in (see below). MnO cannot be tested (not analysed in the slag)."));
c.push(P("**Why MgO is short (checked Dec 25, 2026).** In tonnes the gap is small: 0.40 t/h in A, the same size as SiO₂ (0.38) and CaO (0.39). MgO brings only 2.2 t/h, so the same tonnes are 18%. In D it is 0.46 t/h, against 1.94 for SiO₂ and 0.82 for CaO. Possible causes:"));
c.push(table(["Possible cause", "Check"], [["Copying error", "none: all MgO values agree with the PDF, Tables 1 and 5"], ["Slag rate", "no: the slag would have to be 51.2 t/h (A) and 50.3 t/h (D) instead of the measured 41.7 and 42.9, and CaO would then be 20 to 23% too high"], ["Limestone or dolomite", "no: the journal gives no MgO for the limestone and charges no dolomite. MgO in the limestone would widen the gap (1% MgO in it: A 77.8%)"], ["Coke ash", "not enough: without any MgO from the coke the result is still 88.6% (A) and 89.1% (D)"], ["Dust", "no: it would have to be 12 times (A) and 25 times (D) as much"], ["Ore or slag analysis", "left over: ore with 0.71 instead of 0.88% MgO (A) and 1.31 instead of 1.55% (D) closes the balance, or slag with 5.2 instead of 4.24% and 7.4 instead of 6.29%"]], [2026, 7000]));
c.push(gap());
c.push(P("So the ore and slag analyses of the journal do not agree with each other in MgO. They differ in the same direction in both furnaces, so it is probably not only chance; which of the two is off cannot be told from the journal. **No value was changed**, because any correction would be invented."));
c.push(...figure("app_compounds.png", "Figure C1. Balance of each compound, base case (Muchi 1967, furnace A).", 4.4));

c.push(H2("6.13 Corrected heat data (page Model only, added 25 Dec 2026, extended 26 Dec 2026)"));
c.push(P("Start setting of the page Model since Dec 26, 2026; the pages Validation and Details, the 1D model and the scripts keep the heat data of Muchi (1967), so all earlier validations stay as they were. With the data of 1967 the heat balance closes too, but only from stock line to tuyere level, so it cannot show that the furnace gets about 19 % more heat with the tuyere gas than the burning zone gives. Code: bfmodel/enthalpy.py."));
c.push(table(["Item", "Choice", "Reason"], [["Heat of the gas", "integral of Eq. (78), from 25 °C; CO with 0.10 x instead of the printed 0.60 x", "The coefficients of Eq. (78) are those of the true specific heat, but the paper calls it a mean and uses C T in Eq. (66), so the part that grows with temperature counts twice. The integral is what its own Eq. (91) has, also with 6.60 (= 6.50 + 0.10) for CO. Result at 2200 K, furnace A: 654 GJ/h; Eq. (91) 653; as printed 778"], ["Heat of the burden", "Fe₂O₃, Fe₃O₄, FeO, Fe, CaCO₃, coke carbon and gangue each by itself, Yagi & Muchi (1970) Eqs. (18)-(38)", "Eq. (79) is one mean for the whole burden. The gangue has the oxide shares of the ore in Table 5; ash and everything not analysed count as gangue"], ["Melting", "from solid to molten iron, FeO and slag evenly between 1473 and 1673 K; pig iron and slag expressions of 1970 taken as total heat above 0 °C; FeO + 80 kcal/kg (NIST-JANAF)", "They give 1.26 MJ/kg metal and 1.73 MJ/kg slag at 1500 °C, the usual tapping values, so they contain the heat of fusion. 51 GJ/h for A; the sum of pure oxides of Eq. (103) gives 80"], ["Heats of reaction", "at 25 °C, from standard heats of formation (NIST-JANAF)", "The heat contents start at 25 °C. Muchi: R2, R4, R6, R7 within 1 %; R1 and R3 differ more"], ["Heat of gas made or used", "travels with it between burden and gas", "needed for the balance to close"], ["Coke mass", "479 kg/m³ of coke layer (Table 1), 89.4 % C", "The assumed 1000 kg/m³ apparent density gives 101 t/h; charged are 68 t/h"], ["Ore size and number", "mean size of Table 1 (A 1.94, D 1.77 cm); number per m³ from ore volume, void 0.30 and that size (A 8.1×10⁴, D 1.2×10⁵)", "**Departure**: the paper prints N = 4.49×10⁴ (A). With it and 2.10 cm, which was fitted with the heat data of 1967, too little ore is reduced by gas (see the table). Nothing is fitted here"], ["Ore as charged", "degree of reduction from its FeO: A 0.049, D 0.045", "The FeO of Table 5 needs less oxygen removed; the 1967 case starts from pure Fe₂O₃"], ["Tuyere gas", "2200 K as before (Section 6.7) when the gas enters over the whole section. When it enters only from the raceway: the flame temperature of Eq. (91), A 2357 K, D 2318 K", "2200 K is the mean of Eq. (92) over the whole section, its colder middle included. A gas that enters only in front of the tuyeres has the temperature of the burning zone. The heat of the whole furnace does not change, only where it is given off"], ["Burden flow and liquid", "solids, melting ore and liquid each carry their own heat content; the ore takes its heat of fusion from the solids where it melts and carries it into the liquid; coke counts as carbon, its ash stays with the ore", "same data as for the mixed bed, so the balance closes within 0.1 %. The setting coke_heat is not needed any more: every component has its own heat content"], ["Hearth", "metal at tapping temperature, slag 30 K hotter (Table 5: 30 K in both furnaces); FeO that is left is reduced by coke; Si, Mn, P and C of the metal; no oil cracking heat", "gives the heat left for losses below the tuyeres: a result, not an input"], ["Not with", "the 1D model and the pages Validation and Details", "these keep the data of 1967"]], [1500, 3500, 4026]));
c.push(gap());
c.push(P("**Result, Burden flow and liquid with the ore share of the page, the start setting** (python scripts/validate_heat.py). Nothing fitted."));
c.push(table(["", "A 1967", "A corrected", "A measured", "D 1967", "D corrected", "D measured"], [["Heat of the tuyere gas [GJ/h]", "778", "715", "", "736", "661", ""], ["Top gas, dry charge [°C]", "347", "**267**", "209", "333", "**259**", "209"], ["Top gas, typical moisture (assumed) [°C]", "", "**208**", "209", "", "**218**", "209"], ["CO₂, dry [%]", "16.8", "**18.2**", "18.4", "18.0", "20.0", "18.6"], ["CO, dry [%]", "25.7", "**22.5**", "23.6", "25.7", "21.8", "23.6"], ["Gas utilisation CO [%]", "39.5", "**44.7**", "43.8", "41.1", "47.9", "44.1"], ["Ore reduced at the tuyeres [%]", "92.5", "90.7", "", "95.2", "93.7", ""], ["Left for the hearth [GJ/h]", "", "-34", "", "", "-3", ""], ["All heat losses [GJ/h]", "", "-4", "11 (from the data)", "", "27", "44 (from the data)"], ["Cohesive zone on the axis [m]", "21.3-22.6", "22.0-23.0", "", "19.7-20.7", "21.3-22.0", ""], ["Gas temperature against the curves of Figs. 6-7 [K]", "37", "90", "", "38", "68", ""]], [2426, 1100, 1100, 1100, 1100, 1100, 1100]));
c.push(gap());
c.push(B("**Better, against measured values**: top gas 50-58 °C too hot instead of 124-138 °C, and within 9 °C with typical moisture; CO₂ and gas utilisation of furnace A within 1 point; heat losses within 15-17 GJ/h (2 % of the heat in) of what the operating data of the journal leave."));
c.push(B("**Not better**: the gas utilisation of furnace D is 3.8 points too high, and the cohesive zone lies 0.8 (A) to 1.5 m (D) lower on the axis (corrected later that day, see below)."));
c.push(B("**Furnace A stays 34 GJ/h (5 % of the heat in) short below the tuyeres.** Most of it is in the data of the journal: they leave only 11 GJ/h for all losses, where Eq. (106) asks for 55. With calculated coke (Section 6.15) the balance closes completely."));
c.push(P("**Coke gasification at its own speed: the cohesive zone (added Dec 26, 2026, start setting of the page Model).**"));
c.push(P("With the corrected heat data the cohesive zone lay about 1 m too low. Cause: above an assumed 1273 K coke gasified all CO₂ and steam at once. That takes much heat in a thin layer and holds the burden near 1000 °C. The switch was needed because Muchi (1967) prints k₂ = 2.99x10³; Yagi & Muchi (1970, p. 392) print 10¹³ with the same other numbers. In Dec 23 tests 10¹³ without the switch fitted the curves of 1967 worse, but that was with the heat data of 1967. With the corrected data it fits better. So with Corrected heat data gasification now follows the rate equations: R2 with 10¹³, R6 as printed. Nothing is fitted."));
c.push(table(["", "A switch", "A rate equation", "A reference", "D switch", "D rate equation", "D reference"], [["Cohesive zone on the axis [m]", "22.0-23.0", "**20.8-22.7**", "", "21.3-22.0", "**19.9-21.4**", ""], ["Mean burden passes 1200 °C at [m]", "23.7", "**23.1**", "22.8 (Muchi, calculated)", "23.9", "**23.1**", "23.6 (Muchi, calculated)"], ["Gas temperature against Figs. 6-7 [K]", "90", "**53**", "", "68", "**47**", ""], ["All heat losses [GJ/h]", "-4", "**13**", "11 (operating data)", "27", "**38**", "44 (operating data)"], ["Calculated coke rate, page settings [kg/t]", "510", "**490**", "467 (measured)", "604", "**590**", "556 (measured)"], ["Top gas, dry charge [°C]", "267", "270", "209 (measured)", "259", "261", "209 (measured)"], ["Gas utilisation CO [%]", "**44.7**", "47.5", "43.8 (measured)", "**47.9**", "49.9", "44.1 (measured)"]], [2126, 1000, 1200, 1250, 1000, 1200, 1250]));
c.push(gap());
c.push(B("**Better**: position of the zone, gas temperature, heat losses and coke rate, in both furnaces. The heat missing below the tuyeres of furnace A falls from 34 to 19 GJ/h."));
c.push(B("**Worse** (improved later that day, see below): the gas utilisation is 3.7 (A) and 5.8 points (D) too high, before 0.9 and 3.8; CO₂ of furnace A 19.2 instead of 18.2 % (measured 18.4)."));
c.push(B("The zone hardly depends on the uncertain constant: k₂ = 10^12 to 10^14 moves its start by 0.6 m (A) and 0.8 m (D) in all. Rows of 0.1 m: 0.3 to 0.5 m lower; 16 columns: 0.2 (A) and 0.9 m (D) higher."));
c.push(B("**Shen et al. (2015)**: their case already used the rate equation, so nothing changes there. With corrected heat data its zone still starts at 19.3 m on the axis, journal 16.2 m; the reason is the heat that their map lacks (audit below). It is another furnace, so its depth is no target for A and D; its thickness, about 2.3 m, is closer to the new 1.9 and 1.5 m than to the old 1.0 and 0.8 m."));
c.push(B("The zone stays lower than the 18.5 m that the page showed for furnace A before Dec 26: that came with a gas that entered over the whole section and with about 19 % too much heat."));
c.push(B("The columns corrected of the other tables of this list are with the switch."));
c.push(...figure("cohesive_zone_gasification.png", "Figure H0. Start setting of the page Model, before (all CO₂ gasified at once above 1273 K) and after (rate equation).", 6.3));
c.push(P("**Gas utilisation: the gas of the hearth and a slower water-gas shift (added Dec 26, 2026).** The next paragraph adds the shift on the ore; \"now\" is before it."));
c.push(P("The gas utilisation was too high for two reasons. (1) 6 to 8 % of the ore oxygen reaches the hearth as FeO and is reduced by coke there. The balance charged heat and carbon for it, but its CO, and that from Si, Mn and P, never entered the gas: 471 (A) and 328 kmol/h (D), 5 to 10 % of all CO and CO₂. (2) CO + H₂O = CO₂ + H₂ was always at equilibrium (Muchi 1967). At the cold top that turns nearly all steam into H₂ and makes CO₂ from CO. Measured H₂ in furnace A says otherwise. With Corrected heat data the CO of the hearth now joins the gas, and the shift follows the rate equation of Yagi & Muchi (1970, p. 181, Eqs. 6-8). Nothing is fitted."));
c.push(table(["", "A before", "A + hearth gas", "A + slow shift (now)", "A measured", "D before", "D + hearth gas", "D + slow shift (now)", "D measured"], [["Gas utilisation CO [%]", "47.5", "46.5", "**41.8**", "43.8", "49.9", "49.4", "**47.1**", "44.1"], ["CO, dry [%]", "21.2", "22.5", "25.0", "23.6", "20.8", "21.6", "**22.8**", "23.6"], ["CO₂, dry [%]", "19.2", "19.6", "**17.9**", "18.4", "20.7", "21.1", "**20.3**", "18.6"], ["H2, dry [%]", "5.8", "5.6", "**4.1**", "4.4", "2.8", "2.7", "1.9", "2.9"], ["All heat losses [GJ/h]", "13", "25", "17", "11 (data)", "38", "48", "**45**", "44 (data)"], ["Calculated coke rate, page settings [kg/t]", "490", "478", "**485**", "467", "590", "576", "**579**", "556"], ["Gas temperature against Figs. 6-7 [K]", "53", "26", "**31**", "", "47", "45", "44", ""], ["Mean burden passes 1200 °C at [m]", "23.1", "22.6", "**22.7**", "22.8 (Muchi)", "23.1", "22.5", "22.6", "23.6 (Muchi)"], ["Cohesive zone on the axis [m]", "20.8-22.7", "19.7-21.5", "19.9-21.7", "", "19.9-21.4", "18.9-20.4", "19.1-20.6", ""], ["Top gas, dry charge [°C]", "270", "287", "272", "209", "261", "273", "266", "209"]], [1826, 850, 900, 950, 900, 850, 900, 950, 900]));
c.push(gap());
c.push(B("**Better**: the error of the gas utilisation falls from 3.7 to 2.0 points (A, now too low) and from 5.8 to 3.0 (D). Coke rate and, for furnace A, H2, gas temperature and depth of the zone also come closer. The oxygen of the whole furnace now closes with the top gas alone (within 1 %, tests/test_heat.py)."));
c.push(B("**Not better**: H₂ of furnace D is 1.0 point too low (before 0.1), CO of furnace A 1.4 points too high (before 2.4 too low), heat losses of A 17 instead of 13 GJ/h (data 11), top gas 2 to 5 °C hotter, CO₂ in the top gas of D 10.5 instead of 8.8 % above the measured value. The burden of furnace D reaches 1200 °C 1.0 m higher than in the curve of Muchi, before 0.5 m."));
c.push(B("**Furnace D cannot reach 44.1 % with its own charge**: the element balance of the charge and blast in the journal (mass balance) gives 47.3 % (A 44.0 %). So most of what is left there is in the data of the journal."));
c.push(B("**ASSUMED**: the CO of the hearth enters with the gas of the tuyeres, at tapping temperature; Si, Mn and P by the metal analysis of the furnace file. The rate equation of the shift was measured without ore; iron oxides speed the shift up (seen from 400-450 °C on, Section 6.11), so the truth probably lies between the two settings."));
c.push(B("Results marked rate equation in results/heat_comparison.csv are before, hearth gas and slow shift after. The case of Shen et al. (2015), the heat data of 1967 and the pages Validation, Design and Details do not change."));
c.push(...figure("gas_utilisation_hearth_gas.png", "Figure H0b. Top gas with the start setting of the page Model at that step, before and after the gas of the hearth and the slower water-gas shift, against the measured values of Muchi (1967).", 6.3));
c.push(P("**Water-gas shift on the ore (added Dec 26, 2026, start setting of the page Model).**"));
c.push(P("The rate equation of 1970 was measured without ore, but iron and its oxides speed CO + H₂O = CO₂ + H₂ up. Two rates are now added to it (shift=\"ore\", kinetics_vec.shift_on_ore): on metallic iron k = 3.76e-4 exp(-52460/RT) mol/(m3 s Pa2) times the share of metal (Murayama et al., Tetsu-to-Hagane 78 (1992) 998, as cited by Kashiwaya & Ishii, ISIJ Int. 59 (2019) No. 4), and on the oxides 2.683e5 exp(-112000/RT) (magnetite) and 4.56e3 exp(-88000/RT) mol/(kg s bar2) (hematite) (Hamadeh et al., Materials 11 (2018) 1865, Table 3). Nothing is fitted."));
c.push(table(["", "A before", "A now", "A measured", "D before", "D now", "D measured"], [["Gas utilisation CO [%]", "41.8", "**44.2**", "43.8", "47.1", "48.3", "44.1"], ["CO, dry [%]", "25.0", "**23.8**", "23.6", "22.8", "22.2", "23.6"], ["CO₂, dry [%]", "17.9", "18.8", "18.4", "20.3", "20.7", "18.6"], ["H₂, dry [%]", "4.1", "4.7", "4.4", "1.9", "**2.3**", "2.9"], ["Calculated coke rate, page settings [kg/t]", "485", "**479**", "467", "579", "**577**", "556"], ["All heat losses [GJ/h]", "17", "23", "11 (data)", "45", "47", "44 (data)"], ["Gas temperature against Figs. 6-7 [K]", "31", "**28**", "", "44", "46", ""], ["Mean burden passes 1200 °C at [m]", "22.7", "22.6", "22.8 (Muchi)", "22.6", "22.5", "23.6 (Muchi)"], ["Top gas, dry charge [°C]", "272", "277", "209", "266", "269", "209"]], [2626, 1050, 1050, 1100, 1050, 1050, 1100]));
c.push(gap());
c.push(B("**Better**: gas utilisation and CO of furnace A, H₂ of furnace D (error 1.0 → 0.6 points) and the coke rate of both."));
c.push(B("**Worse**: gas utilisation of furnace D (error 3.0 → 4.2 points; the charge data of the journal give 47.3 %), its CO₂ in kg/t (+10.5 → +13.0 %) and heat losses of furnace A (6 → 12 GJ/h above the data). H₂ of A is now 0.3 points too high instead of 0.3 too low."));
c.push(B("**H₂ of furnace D cannot reach 2.9 %**: equilibrium everywhere gives 2.7 %, which is nearly all hydrogen of its blast. The rest is hydrogen that the calculation does not have, such as volatile matter of the coke or moisture (not checked)."));
c.push(B("**Test against a pellet bed** (python scripts/shift_lab_check.py): Kemppainen et al., ISIJ Int. 54 (2014) 801, 500 C, magnetite pellets. Measured: 4 to 6 % H₂, nearly equilibrium (5.6 %) after 5 to 10 cm. The model gives 0.4 % after 5 cm and 1.2 % after 15 cm, the gas alone 0.0 %. The oxide rate would have to be 10 to 25 times faster. An empty tube also made 1 to 2 % H₂ there, so its wall took part. It is kept as published."));
c.push(B("**If the oxides were 25 times faster** (R7: ore: oxides: 25): gas utilisation 45.2 % (A) and 48.8 % (D), H₂ 5.1 and 2.4 %. So the uncertain rate moves the gas utilisation by about 1 point."));
c.push(B("**ASSUMED**: the oxide rate of magnetite also holds for wustite; the pressures of Table 3 are in bar, as in the list of symbols there; all pellets, sinter and lump ore alike. Only the citing papers were read for the iron rate, not Murayama et al. itself."));
c.push(B("Rows slow shift (before) and page (now) in results/heat_comparison.csv. The case of Shen et al. (2015), the heat data of 1967 and the pages Validation, Design and Details do not change."));
c.push(...figure("gas_utilisation_shift_ore.png", "Figure H0c. Top gas with the start setting of the page Model, before and after the water-gas shift on the ore, against the measured values of Muchi (1967).", 6.3));
c.push(P("**Against Shen et al. (2015)** (python scripts/validate_heat.py --shen, results/heat_comparison_shen2015.csv). The data of 1967 fit the maps better; the furnace gets 228 K colder on average with the corrected data. The heat exchange of the liquid, the one fitted value, does not help: 0.005 and 1 give 17.3 and 19.6 %."));
c.push(table(["Error, % of the journal's range", "Flow and liquid, 1967", "Flow and liquid, corrected", "Settings of the journal, 1967", "Settings of the journal, corrected"], [["Solid temperature", "6.1", "20.5", "11.9", "15.6"], ["CO", "21.0", "13.4", "26.6", "18.1"], ["Gas utilisation", "8.8", "10.3", "14.3", "9.7"], ["Reduction", "7.2", "17.4", "7.3", "11.2"], ["Coke", "3.2", "21.8", "13.1", "17.7"], ["Iron oxides", "6.8", "18.9", "13.4", "15.6"], ["**Mean**", "**8.9**", "**17.1**", "**14.4**", "**14.7**"]], [2226, 1700, 1700, 1700, 1700]));
c.push(gap());
c.push(P("**Why the curves of the journals fit worse.** The furnace states that agree with them need more heat than the gas brings. Audit of the states calculated with the data of 1967, with the corrected heat contents (--audit):"));
c.push(table(["Furnace", "Heat the tuyere gas really brings [GJ/h]", "Missing [GJ/h]"], [["Muchi (1967), A", "654", "142"], ["Muchi (1967), D", "617", "124"], ["Shen et al. (2015)", "298", "37"]], [3026, 3500, 2500]));
c.push(gap());
c.push(P("So no other setting can give both: right heat and these temperatures. The curves of both journals are calculated, not measured; for Shen et al. (2015) the audit is of our result, 99 K from their map, because their heat data are not printed. Only measured temperatures inside a furnace can settle it."));
c.push(P("**Result, 2D, mixed bed, even burden** (python scripts/validate_heat.py). Heat only: corrected heat data with the ore particles of 1967. New: the setting Corrected. Plant: measured, Muchi (1967), Table 1."));
c.push(table(["", "A 1967", "A heat only", "A new", "A plant", "D 1967", "D heat only", "D new", "D plant"], [["Heat of the tuyere gas [GJ/h]", "778", "654", "654", "", "736", "617", "617", ""], ["Top gas [°C]", "343", "242", "**252**", "209", "326", "241", "**249**", "209"], ["CO₂, dry [%]", "17.2", "15.4", "18.4", "18.4", "18.6", "16.8", "20.2", "18.6"], ["CO, dry [%]", "25.5", "24.5", "21.5", "23.6", "25.1", "25.1", "21.3", "23.6"], ["Gas utilisation CO [%]", "40.3", "38.6", "46.1", "43.8", "42.5", "40.1", "48.8", "44.1"], ["Ore reduced at the tuyeres [%]", "94.7", "75.5", "85.1", "", "97.3", "83.2", "91.9", ""], ["Burden at the tuyeres [°C]", "1656", "1455", "1499", "", "1749", "1503", "1589", ""], ["All heat losses [GJ/h]", "", "-52", "3", "11 (from the data)", "", "-24", "35", "44 (from the data)"], ["Gas temperature against Figs. 6-7 [K]", "28", "122", "108", "", "26", "106", "95", ""]], [2226, 850, 850, 850, 850, 850, 850, 850, 850]));
c.push(gap());
c.push(...figure("app_heat.png", "Figure H1. Page Model with corrected heat data: heat balance of the whole furnace, base case.", 6.3));
c.push(B("**Better**: the top gas is 43 and 40 °C too hot instead of 134 and 117 °C. With typical moisture (Section 6.11, assumed values) it is 193 and 209 °C. The CO₂ of furnace A agrees with the measurement. The heat losses agree within about 10 GJ/h with those that the operating data of the journal leave without any model."));
c.push(B("**Not better**: gas utilisation of furnace D is 4.7 points too high (before 1.6 too low), and CO is about 2 points too low in both. The temperature curves of Figs. 6-7 fit worse, 108 and 95 K instead of 28 and 26 K; those curves were calculated with the heat data of 1967, not measured, so they cannot decide which data are right."));
c.push(B("**The heat data alone are not enough** (column heat only): the ore size fitted in 1967 mode had made up for the surplus heat."));
c.push(B("6 to 15 % of the ore oxygen reaches the hearth as FeO. The balance of the whole furnace charges the heat and the carbon for it."));
c.push(B("Eq. (106) asks for heat losses of 55 (A) and 60 GJ/h (D), more than the operating data leave. So the balance of furnace A is about 30 GJ/h short below the tuyeres (4 % of the heat in), and a small negative rest on the page is within the accuracy of the data."));

c.push(H2("6.14 Energy use and CO₂ (page Model, tab Energy and CO2, added 25 Dec 2026)"));
c.push(P("For the blast furnace only (yann): no coke making, sintering, stove losses, oxygen making or electricity. Per t of hot metal. No result of the models changes."));
c.push(table(["Item", "Choice", "Reason"], [["Source of the numbers", "element balance of the inputs (Section 6.5, computed mode)", "It counts the coke, coal and oil that are charged. The 2D model burns coke by blast and reactions, not by t/h charged (Section 6.6); its CO₂ stands beside it for comparison"], ["CO₂ in top gas", "the CO₂ that leaves the furnace", "direct result"], ["CO₂ if the CO is burnt too", "carbon in - hot metal - dust, times 44/12", "Carbon balance as in IPCC (2006), Vol. 3, Ch. 4, Eq. (4.9). The CO becomes CO₂ where the gas is burnt, also in the stoves, so their fuel is not counted a second time. **ASSUMED**: all of it is burnt; the carbon of hot metal and dust is not"], ["Energy in", "coke carbon x 32.8 MJ/kg (heat of C → CO₂), coal by its analysis, oil 40.4 MJ/kg, hot blast above 25 °C", "Coal: gross value of the furnace file less the evaporation of its water. Oil: IPCC (2006), Vol. 2, Table 1.2, residual fuel oil, **ASSUMED** for this oil; the journal gives only C and H"], ["Left in top gas", "CO 283.0 and H₂ 241.8 MJ/kmol", "All hydrogen counts as H₂ (Section 6.5), so this is slightly too high. The sensible heat of the gas is not credited"], ["Net energy use", "energy in - left in top gas", "the energy the furnace itself takes up: reduction, carbon of the metal, heat of metal and slag, losses"], ["Measured CO₂ of the journal", "Table 4: gas analysis and hot metal observed; gas flow from the N₂ of the blast", "The observed column is given here without its own gas flow"]], [1800, 3400, 3826]));
c.push(gap());
c.push(P("**CO₂ against the journal** [kg/t hot metal] (python scripts/validate_co2.py; difference from the measured value in brackets)"));
c.push(table(["", "A, in top gas", "A, CO burnt too", "D, in top gas", "D, CO burnt too"], [["Journal, measured", "646", "1475", "716", "1624"], ["Journal, calculated", "667 (+3.2 %)", "1533 (+4.0 %)", "768 (+7.2 %)", "1636 (+0.7 %)"], ["Element balance", "673 (+4.2 %)", "1529 (+3.7 %)", "780 (+8.9 %)", "1648 (+1.4 %)"], ["2D model", "604 (-6.4 %)", "1540 (+4.5 %)", "711 (-0.7 %)", "1737 (+6.9 %)"], ["2D model, corrected heat data", "673 (+4.3 %)", "1512 (+2.6 %)", "809 (+13.0 %)", "1671 (+2.9 %)"]], [2626, 1600, 1600, 1600, 1600]));
c.push(gap());
c.push(B("Energy A / D [GJ/t]: in 17.7 / 17.9, left in top gas 6.6 / 6.2, net 11.0 / 11.6."));
c.push(B("The element balance uses the same charge as the journal, so its agreement tests the arithmetic more than a prediction. The 2D rows are the test of the model."));
c.push(B("For A the measured charge alone gives 1531 kg/t and the measured gas 1475: the data of the journal differ by 4 % among themselves (D 1629 and 1624)."));
c.push(B("Independent check: heat of reduction, carbon of metal and dust, limestone, Si, and heat of metal, slag and top gas add up to 95 to 101 % of the net energy (tests/test_energy.py). The rest is heat loss."));
c.push(B("The IPCC (2006) default for blast furnace iron, 1350 kg/t (Vol. 3, Table 4.1), is an average of plants and is shown only for orientation."));
c.push(B("**Limit**: the blast sets how much oxygen there is. More coke with the same blast makes more CO instead of CO₂, so CO₂ in the top gas and net energy fall (A, +5 t/h coke: 673 → 560 kg/t, 11.0 → 10.6 GJ/t) while energy in and total CO₂ rise. The tab warns when coke, blast and ore do not fit together; then only energy in and total CO₂ can be compared."));
c.push(B("With One ore (1967) sinter and pellet have the same analysis, so exchanging them changes nothing here. Use Separate ores for that."));
c.push(...figure("app_energy_co2.png", "Figure E1. Page Model, tab Energy and CO2, base case (Muchi 1967, furnace A).", 4.8));

c.push(H2("6.15 Coke rate from the 2D model (page Model, setting Coke and blast: Calculated, added 25 Dec 2026)"));
c.push(P("Optional; the start setting keeps the coke and blast that are typed in, and all earlier results stay as they were. Before, the 2D model burnt coke by blast and reactions, whatever t/h was typed in, so carbon and heat balance were not tied to each other. Now the ore, limestone, coal, oil and the condition of the blast are given, and the 2D model is run again with other coke and blast until **both** balances close:"));
c.push(B("Carbon: coke + fuel - hot metal - dust = carbon burnt by the blast + carbon used by the reactions of the 2D run + carbon for the FeO left at the tuyeres + carbon for Si, Mn and P."));
c.push(B("Heat: the balance of the whole furnace (Section 6.13) leaves exactly the given heat losses."));
c.push(table(["Item", "Choice", "Reason"], [["Unknowns", "coke [t/h] and dry blast [Nm³/min]; the ore stays", "Two balances give two unknowns. The coke rate is per t of hot metal, and the ore sets the hot metal. The coke and blast typed in are not used, not even as a first guess"], ["Heat losses, wall and hearth", "input; start value Eq. (106) of Muchi (1967): A 55, D 60 GJ/h", "**ASSUMED** for any other furnace: replace with cooling water data. 10 GJ/h more costs 6 kg/t"], ["Coke gasification", "rate equations (Section 6.13)", "since Dec 26, 2026; before, all CO₂ at once above 1273 K"], ["Heat data", "always Corrected (Section 6.13)", "With the data of 1967 the tuyere gas brings about 19 % too much heat, so the furnace would seem to need too little coke"], ["Water of the charge", "its evaporation is in the heat balance (Section 6.11)", "The coke for a wet charge is therefore included"], ["Not included", "cracking heat of oil, heat of slag formation, burnout of coal below 100 %", "no data in the journal"], ["Search", "Newton steps, Jacobian corrected after every run (Broyden), each run starts from the one before; ends when both balances are within 0.05 %", "3 to 5 runs, about 30 s. A run from the beginning with the result gives the same balances (tests/test_cokerate.py), so the way there does not matter: about 0.3 kg/t"], ["Not with", "1D model, pages Validation and Details", "as Section 6.13"]], [2000, 3500, 3526]));
c.push(gap());
c.push(P("**Against the measured coke rate** (python scripts/validate_coke_rate.py, results/coke_rate.csv). Nothing is fitted."));
c.push(table(["", "A coke [kg/t]", "A blast [Nm³/t]", "D coke [kg/t]", "D blast [Nm³/t]"], [["Measured, Muchi (1967)", "467", "1212", "556", "1364"], ["Calculated, even burden, losses Eq. (106)", "**466 (-0.2 %)**", "1256 (+3.6 %)", "**567 (+1.9 %)**", "1387 (+1.7 %)"], ["Calculated, even burden, losses that the operating data leave (A 11, D 44 GJ/h)", "445 (-4.7 %)", "1157 (-4.6 %)", "559 (+0.6 %)", "1348 (-1.2 %)"], ["Calculated, ore share of the page Model, Eq. (106)", "476 (+2.0 %)", "1282 (+5.8 %)", "574 (+3.3 %)", "1406 (+3.1 %)"], ["The same with Burden flow and liquid, the start setting", "479 (+2.6 %)", "1292 (+6.5 %)", "577 (+3.7 %)", "1414 (+3.6 %)"]], [3426, 1400, 1400, 1400, 1400]));
c.push(gap());
c.push(P("**Effect of the inputs**, furnace A, ore share of the page Model:"));
c.push(table(["Change", "Coke, model", "Literature"], [["Hot blast + 100 K", "-5.3 kg/t (-1.1 %)", "-2.8 % (Kornilov et al., J. Chem. Technol. Metall. 61 (2026) 887)"], ["Blast moisture + 10 g/Nm³", "+5.0 kg/t", "no value found that we could check"], ["Heat losses + 10 GJ/h (2.8 MW)", "+6.3 kg/t (+1.3 %)", "+0.6 % (same paper, 0.21 % per MW; another furnace size)"], ["Oil 52 kg/t instead of none", "1.68 kg coke per kg oil", "1.17 (Geerdes, cited by Suopajärvi et al., Resources 2 (2013) 58)"], ["Coal 103 kg/t instead of nothing", "1.26 kg coke per kg coal", "below 1.0 (Ariyama, cited in the same paper)"], ["Typical moisture of the charge, 56 kg water/t", "+0.6 kg/t, top gas 291 → 236 °C", "no value found that we could check"]], [2000, 3500, 3526]));
c.push(gap());
c.push(B("**Good**: the level agrees within 2 % with an even burden, and the difference between them (D needs 22 % more than A, measured 19 %) is nearly met. With all CO₂ gasified at once above 1273 K, as until Dec 26, 2026, it was 7 % in both."));
c.push(B("**Weak: oil and coal replace too much coke.** Without them the gas holds less hydrogen, and the gas use in the model falls from 44 to 41 %. The model seems to overrate how much hydrogen helps the reduction; the missing cracking heat of oil adds a little. Do not use the calculated coke rate to judge how much PCI pays."));
c.push(B("**Weak: the hot blast saves too little.** A hotter blast needs less blast, so less gas is left to reduce the ore, and that takes back much of the gain in the model."));
c.push(B("**A wet charge costs hardly any coke**, because the water evaporates at the top with heat that the top gas would carry away anyway. That holds while the top gas stays hot enough (it was 291 °C); the calculation does not include the higher heat need of a furnace that dries too slowly."));
c.push(B("With the equations of Shen et al. (2015) furnace A comes to 469 kg/t, with sloping layers to 569 (that one still with the 1273 K switch): the choice of equations matters more than any of the inputs above. The close agreement of the first is not a proof; it was not tested on furnace D."));
c.push(B("Coke and CO₂ of the element balance and of the 2D model now belong to the same furnace state (total CO₂ within 3 %)."));
c.push(...figure("app_coke_rate.png", "Figure K1. Page Model with calculated coke and blast, base case (Muchi 1967, furnace A).", 6.3));

c.push(H2("6.16 Iron reduced directly by carbon (page Model, tab Heat balance, added 25 Dec 2026)"));
c.push(P("How much of the iron is reduced directly by carbon, and what that does to the energy balance. Only a new way to read the results: no result of the models changes. Works with every setting of the page."));
c.push(table(["Item", "Choice", "Reason"], [["Basis", "kmol of iron whose last oxygen (FeO to Fe) goes to carbon, per kmol of iron in the ore, hearth included", "This is what the heat of the reaction follows. The rd of the zones counts ore oxygen, above the tuyeres only, and is therefore lower (A 0.42 against 68 % of the iron with the heat data of 1967)"], ["Direct routes", "CO₂ or H₂O of the reduction gasified again by coke (R2, R6, less the CO₂ of the limestone); molten FeO on coke (R3); FeO left at tuyere level, reduced in the hearth", "Same split as for the zones, plus the hearth. FeO left is assumed to be reduced by carbon completely: no FeO in the slag"], ["One direct O = one Fe", "carbon takes oxygen only from FeO", "**ASSUMED**; at most 1 % of the direct oxygen comes from cells where the ore is still Fe₂O₃ or Fe₃O₄ (test)"], ["Indirect, CO or H₂", "the rest of the iron, shared as R1 and R5 share the reduction of FeO", "result of the model"], ["Heat", "25 °C, standard heats of formation (Section 6.13): direct +161.5, by CO -11.0, by H₂ +30.2 MJ/kmol Fe", "The same in both settings of the heat data, so it differs from the reaction table of the page"]], [2000, 3500, 3526]));
c.push(gap());
c.push(P("**Effect on heat and coke**, 2D model with calculated coke rate (Section 6.15), even burden, heat losses of Eq. (106) (python scripts/validate_direct_reduction.py, results/direct_reduction.csv):"));
c.push(table(["Furnace, ore", "Iron reduced directly", "Heat of direct reduction [GJ/t]", "Burning + hot blast [GJ/t]", "Top gas [GJ/t]", "Coke [kg/t]"], [["A, 2 x more reducible", "46 %", "1.25", "4.43", "0.61", "457"], ["**A, base**", "**54 %**", "**1.46**", "**4.77**", "**0.69**", "**500**"], ["A, 2 x less reducible", "69 %", "1.86", "5.45", "0.87", "585"], ["D, 2 x more reducible", "40 %", "1.14", "4.62", "0.61", "561"], ["**D, base**", "**45 %**", "**1.29**", "**4.86**", "**0.67**", "**595**"], ["D, 2 x less reducible", "56 %", "1.60", "5.39", "0.81", "666"]], [2226, 1360, 1360, 1360, 1360, 1360]));
c.push(gap());
c.push(B("This table and the points below keep the 1273 K switch. With the rate equations of Section 6.13 the base cases gave 50 % and 480 kg/t (A) and 43 % and 583 kg/t (D), before the gas of the hearth was added."));
c.push(B("**10 % more of the iron reduced directly costs 57 (A) to 66 (D) kg of coke and 0.45 to 0.48 GJ per t of hot metal.** The reaction itself is 0.27 to 0.28 GJ of that; most of the rest leaves with more and hotter top gas."));
c.push(B("The share is a result, not an input. It was moved here by the reducibility of the ore, so the gas utilisation moves with it (A 53 to 32 %): the slope is not the effect of the share alone."));
c.push(B("The assumed temperature above which coke gasifies all CO₂ (1273 K) matters less: 1173 to 1373 K gives 55 to 52 % and 512 to 491 kg/t for A."));
c.push(B("With the heat data of 1967 the share is higher (68 and 59 % for A and D, 71 % for A with the ore share of the page) than with the corrected data and calculated coke (54 and 45 %)."));
c.push(B("Literature: about 45 % typical in China with 399 kg of carbon per t, 35 to 40 % the practical minimum with 343 to 361 kg/t (Processes 13 (2025) 1702); 49.5 % for an all-coke furnace (High Temp. Mater. Processes 39 (2020), doi:10.1515/htmp-2020-0031). The slope is close to ours. We could not confirm whether these count iron or oxygen, so the level is no strict test. No measured share exists for furnaces A and D."));
c.push(...figure("direct_reduction_vs_heat.png", "Figure L1. Iron reduced directly, coke rate and heat need (2D model, calculated coke rate).", 6.3));
c.push(...figure("app_direct_reduction.png", "Figure L2. Page Model, tab Heat balance, base case (Muchi 1967, furnace A).", 4.8));

c.push(H2("6.17 Figures of a running furnace (page Model, tab Production, added 25 Dec 2026)"));
c.push(P("What a plant works out from its weights, its blast and its top gas analysis: where every element goes, the blast that really enters, the use of heat, carbon and hydrogen. No result of the 1D and 2D models changes. Two columns: the measured top gas (typed in; start values of Muchi (1967): Table 4 observed, 209 °C from Table 1) and the top gas of the 2D model."));
c.push(table(["Item", "Choice", "Reason"], [["Top gas volume", "carbon charged - hot metal - dust = CO + CO₂ of the gas", "nothing else holds carbon; CH₄ is not counted"], ["Blast that enters", "N₂ of that volume - N₂ of the coal, divided by the N₂ share of the blast; N₂ of the gas = 100 - CO - CO₂ - H₂", "N₂ does not react. Leakage = 1 - this blast / blast of the blower. No N₂ in coke and no nitrogen blown elsewhere (**ASSUMED**: bell or hopper nitrogen would hide leakage)"], ["Hydrogen use", "H₂ of blast moisture, oil and coal that is not in the dry gas has become H₂O", "hydrogen balance; H₂ from coke is not counted"], ["Heat used", "(heat in - top gas - heat losses) / heat in", "Definition of the Chinese heat balance, effective heat / heat in; about 90 % when all oxides count as split into their elements, as here (encyclopedia of the China Association for Science and Technology, kepuchina.cn, \"高炉热量有效利用系数\"; **no journal read for it**). Left empty if the heat in does not cover the needs"], ["Heat of the carbon used", "heat the oxidised carbon gave / heat if all of it became CO₂ = 0.281 + 0.719 x CO₂ share", "heats of formation (Section 6.13); CO₂ of the limestone left out. **No source read**: definition written out here"], ["Heat balance", "first and last state of every material, above 25 °C. In: carbon to CO and CO₂, hydrogen to H₂O, hot blast, charge. Out: iron oxides, Si, Mn, P and C of the metal, limestone, steam, coal, metal, slag, drying, top gas; the rest is heat loss", "the path inside the furnace does not matter, so the 2D model is not needed. Data of Section 6.13; ore FeO as Fe₃O₄ (Section 6.12); slag 30 K hotter than the metal (Muchi 1967, Table 5)"], ["Left out", "cracking heat of oil, heat of the dust, sulphur, heat of slag formation", "small or no data; they end up in the heat losses"], ["Iron in the slag", "typed in as FeO in slag (page Model, Hot metal and sulphur), start value 0", "the journal does not analyse it. Example: 0.41 %, Song et al., High Temp. Mater. Processes 39 (2020) 10, Table 4. Changes hot metal and slag of the element balance only; the 2D model and the calculated coke rate still reduce all iron"], ["Dust", "fixed amount and analysis of the journal", "mass balance section"]], [1900, 3700, 3426]));
c.push(gap());
c.push(P("**Result with the measured gas of the journal** (python scripts/validate_production.py, results/production.csv):"));
c.push(table(["", "Blast given [Nm³/min]", "Blast from the gas", "Leakage", "Heat used", "Heat of the carbon used", "Hydrogen use", "Heat losses"], [["Furnace A", "2942", "3054", "-3.8 %", "90.0 %", "58.7 %", "22 %", "5.3 % of the heat in"], ["Furnace D", "2837", "2844", "-0.2 %", "92.1 %", "58.7 %", "5.5 %", "3.0 %"]], [1326, 1100, 1100, 1100, 1100, 1100, 1100, 1100]));
c.push(gap());
c.push(B("**The journal data show no leakage.** A negative value means the gas analysis, blast and coke do not fit exactly."));
c.push(B("**Good: the heat closes with 3 to 5 % losses** without any fitting, and the heat used is near the 90 % of the source."));
c.push(B("**How exact it is**: 0.5 points more CO or CO₂ raise the leakage by 2 points, 1 % more coke lowers it by 1 point, 0.5 points H₂ change it by 1 point. So a leakage below about 3 % cannot be told from zero."));
c.push(B("**Hydrogen use is weak**: 0.5 points H₂ change it by 9 points (A) and about 16 (D). The 2D model gives only 1 to 3 %. For A that is too low against the 22 % of the measured gas; for D the measurement is too uncertain to tell."));
c.push(B("With the gas of the 2D model and the heat data of 1967, 77 GJ/h are missing in A: the heat from nowhere of Section 6.13, seen from outside."));
c.push(B("Charge at 25 °C instead of 178 °C (Table 6) raises the heat used to 92.3 % (A) and 94.7 % (D) and leaves 2.9 and 0.3 % for losses."));
c.push(...figure("app_production.png", "Figure M1. Page Model, tab Production, base case (Muchi 1967, furnace A).", 4.8));
c.push(H2("6.18 What moves the coke rate (page Model, tab Coke rate, added 25 Dec 2026)"));
c.push(P("One factor is changed at a time and coke and blast are solved again (Section 6.15). The page shows the start case of furnace A from results/coke_factors.csv; with Coke and blast: Calculated a button does the same for the inputs typed in (about 3 to 4 minutes). No other result changes."));
c.push(table(["Factor", "How it is changed", "Reason"], [["Fe of the ore", "+ 1 point Fe as Fe₂O₃, taken from SiO₂ and Al₂O₃ in their ratio; limestone follows so that slag CaO/SiO₂ stays", "richer ore brings less acid gangue and needs less flux"], ["Slag", "+ 100 kg/t with the CaO, SiO₂, Al₂O₃ and MgO shares of the slag, mixed into the ore; limestone stays", "only the slag itself, without extra raw stone"], ["Raw limestone", "+ 50 kg/t instead of the same CaO (and SiO₂) in the ore", "only the carbonate, slag stays the same. With separate ores the CaO comes from each ore in proportion to what it holds"], ["Ash of the coke", "+ 1 point instead of carbon, SiO₂ and Al₂O₃; limestone follows", "the coke rate counts kg of coke, so less carbon in it also counts"], ["Si of the hot metal", "+ 0.1 point with everything else the same (**ASSUMED**; in the other rows Si follows from ash and flame temperature)", "separates the effect of Si itself"], ["All others", "hot blast, blast moisture, oxygen, top pressure, heat losses and coal as on the page", ""]], [1900, 3900, 3226]));
c.push(gap());
c.push(P("**Result**, ore share of the page Model (python scripts/compare_coke_factors.py). Base case A 476, D 574 kg/t; change of the coke rate in kg/t:"));
c.push(table(["Factor", "Furnace A", "Furnace D", "Rule of thumb"], [["Coal (PCI) + 20 kg/t", "-24.2 (-5.1 %)", "-24.5 (-4.3 %)", "-18 to -20"], ["Raw limestone + 50 kg/t", "+16.5 (+3.5 %)", "+14.8 (+2.6 %)", "+12 to +16"], ["Fe of the ore + 1 point", "-13.7 (-2.9 %)", "-14.2 (-2.5 %)", "-0.8 to -1.2 %"], ["Ash of the coke + 1 point", "+10.8 (+2.3 %)", "+11.4 (+2.0 %)", "+1 to +1.5 %"], ["Slag + 100 kg/t", "+9.1 (+1.9 %)", "+9.5 (+1.6 %)", "+20"], ["Added oxygen + 1 point", "+7.1 (+1.5 %)", "+8.4 (+1.5 %)", "no number found"], ["Hot blast + 100 °C", "-5.3 (-1.1 %)", "-4.0 (-0.7 %)", "-2 to -2.8 %"], ["Heat losses + 10 GJ/h", "+6.3 (+1.3 %)", "+6.2 (+1.1 %)", "+0.6 %"], ["Blast moisture + 10 g/Nm³", "+5.0 (+1.1 %)", "+3.5 (+0.6 %)", "no number found"], ["Si of the hot metal + 0.1 point", "+2.9 (+0.6 %)", "+2.0 (+0.3 %)", "+0.5 to +1.5 %"], ["Top pressure + 0.1 kg/cm²", "0", "0", "-0.1 %"]], [3326, 1900, 1900, 1900]));
c.push(gap());
c.push(P("Rules of thumb (data/coke_factors.yaml): S. K. Sarna, IspatGuru, \"Factors affecting coke rate in a blast furnace\" (web article, not a journal); slag and limestone: Bhagat, Proc. EESI-2011, Ranchi (Astier: 100 kg slag about 20 kg coke, 100 kg CO₂ of limestone about 75 kg; Bhilai: 4.6 % per 100 kg of limestone); hot blast 2.8 % and heat losses: Kornilov et al. (Section 6.15). They hold for other furnaces."));
c.push(B("**Good**: every factor with a published direction moves the coke rate that way, except the top pressure, which has no effect. Slag and Si come out lower than the rules, ash higher."));
c.push(B("**Fe of the ore looks 2 to 3 times too strong, mostly because of the limestone**: it falls by 38 kg/t in A, which alone explains about 13 of the 14 kg. With separate ores only 9 kg/t of raw limestone is charged, so there is hardly any to save (slag CaO/SiO2 then rises to 1.44), and 1 point Fe saves 1.1 %, as the rule says."));
c.push(B("**Weak: raw limestone counts up to 40 % too much, coal about 20 % too much, the hot blast half as much as it should or less** (Section 6.15)."));
c.push(B("**Oxygen raises the coke rate by 7 to 8 kg/t.** Less blast brings less heat, and the hotter flame puts more Si into the metal. No number was found to check it; without more coal this direction is possible, but it is not proven."));
c.push(B("**Top pressure has no effect**, because the reaction rates of 1967 are written for 1 atm (see Section 13)."));
c.push(B("**Direct reduction** is a result of the model, not an input: 10 % more of the iron costs 57 (A) to 66 kg/t (D), Section 6.16."));
c.push(B("The factors do not simply add up: each was changed alone."));
c.push(...figure("app_coke_factors.png", "Figure N1. Page Model, tab Coke rate, base case (Muchi 1967, furnace A).", 4.8));
c.push(H2("6.19 Design for a given hot metal (page Design, added 25 Dec 2026)"));
c.push(P("The page Model goes from the charge to the hot metal. The page Design goes the other way, as in the design column of the USTB lecture table (basis 1 t of hot metal): hot metal, materials, blast and slag CaO/SiO₂ are given, the amounts are calculated. Only element and heat balances, no 2D model, so a result takes about 0.1 s. The other pages are unchanged."));
c.push(table(["Calculated", "From", "Assumption"], [["Ore", "iron of the hot metal, the slag (FeO) and the dust, less the scrap", "scrap is given (0 at the start) and counted as pure iron **ASSUMED**; the shares of sinter, lump ore and pellet are given"], ["Limestone", "slag CaO/SiO₂", "none if the ores are already more basic; the page says so"], ["Blast", "carbon burnt at the tuyeres = coke + coal + oil - hot metal - dust - direct reduction of FeO, Si, Mn and P", "all carbon that is left burns to CO at the tuyeres"], ["Slag", "CaO, SiO₂, MgO, Al2O3 and the other analysed oxides that are left, and sulphur; same as (CaO charged - CaO of the dust) / CaO share of the slag", "the part of the charge without an analysis (loss on ignition and others, 16 kg/t at the start) is left out"], ["Element distribution", "given share of Fe, Mn, P, V, Ti and Nb to the hot metal, the rest to the slag", "table below **ASSUMED**"], ["Top gas", "what remains of C, O, N and H", "hydrogen use is given, 30 % at the start (Yagi & Muchi 1970 use 20, 30 and 42 %) **ASSUMED**"], ["Coke rate", "heat balance (Section 6.17): the coke rate that leaves exactly the given heat losses", "start values: losses 400 MJ/t, top gas 200 °C, hot metal 1500 °C **ASSUMED**"], ["Check of r_d", "the gas made below 950 °C must be enough for the indirect reduction of FeO (Rist's limit): FeO/Fe equilibrium of data/kinetics.yaml, 29.5 %", "950 °C, and hydrogen counted as CO **ASSUMED**"]], [1700, 3900, 3426]));
c.push(gap());
c.push(P("r_d is the share of the iron, without the scrap, whose last oxygen goes to carbon, hearth included (as Section 6.16), 45 % at the start (typical value of Processes 13 (2025) 1702; that text does not say if it counts iron or oxygen). With Coke rate: Typed in the heat that is left shows if coke rate and r_d fit. Start values: data/design.yaml; they are typical values from different sources, not one real furnace."));
c.push(P("**Element distribution** (second USTB slide, \"Material balance calculation\", added Dec 26, 2026). Share of the charged element, less the dust, that goes to the hot metal; every number can be changed on the page, and the tab Elements shows kg/t in charge, hot metal, slag, gas and dust:"));
c.push(table(["Element", "To the hot metal", "Source"], [["Fe", "99.75 %", "Wang et al., Metals 14 (2024) 465, Table A5 (patent CN102722652B: 99.4 %)"], ["Mn", "50 %", "same table"], ["P", "100 %", "same table"], ["V", "86.7 %", "furnace with V-Ti-Cr magnetite, Metall. Res. Technol. (2016) metal150121, only the abstract was read"], ["Ti", "6.5 %", "same furnace"], ["Nb", "86.7 %", "no value found, taken as V **ASSUMED**"], ["S", "given in the hot metal analysis", "5 % of the charged S goes to the top gas (Wang et al., Table A5), the rest to the slag"]], [1700, 3900, 3426]));
c.push(gap());
c.push(P("V and Nb are 0 in the start ores and count only when V2O5 and Nb2O5 are typed into the ore table; S of the ores can be typed there too. They are shown in the slag as V2O5 and Nb2O5. The heat and carbon for reducing Ti, V and Nb are counted."));
c.push(P("**Material balance table and diagrams** (third USTB slide, \"Blast furnace material balance table\", bfmodel/flows.py, added Dec 26, 2026). The tab Material balance lists ore, flux, scrap, coke, coal, oil and blast against hot metal, slag, dry gas, moisture in the gas, dust and the part without an analysis, with the absolute and relative error. Through the furnace is the same diagram as on the page Model, in kg/t. Material to product shows which material ends in which product:"));
c.push(B("An element that several materials bring is shared in proportion to what each brings **ASSUMED**. The carbon of the hot metal comes from coke, coal and oil in this way; the carbon of the limestone goes to the gas."));
c.push(B("Dust: its carbon comes from the coke, the rest from the ores **ASSUMED**. The FeO of the slag comes from the ores, all scrap goes to the hot metal."));
c.push(B("**The error is 0 % by construction**, because gas and slag are what remains of the elements. The slide asks for less than 0.1 % from software. It proves only that nothing was lost. The measured products of Muchi (1967) give -0.7 % (A) and -1.5 % (D)."));
c.push(B("100 kg/t of scrap saves about 170 kg ore and 26 kg coke per t at the start values. No plant data were found to check it."));
c.push(P("**Result against the measured furnaces of Muchi (1967)** (python scripts/validate_design.py, results/design.csv). Nothing is fitted: r_d 45 % and hydrogen use 30 % as above, heat losses from Eq. (106), analyses and temperatures of the journal, no Fe and all Ti in the slag because the journal shows it so:"));
c.push(table(["Per t of hot metal", "A calculated", "A measured", "D calculated", "D measured"], [["Coke rate (kg)", "424 (-9 %)", "467", "571 (+3 %)", "556"], ["Dry blast (Nm³)", "1132 (-7 %)", "1212", "1390 (+2 %)", "1364"], ["Ore (kg)", "1602 (-0.1 %)", "1604", "1628 (+1 %)", "1612"], ["Limestone (kg)", "63 (-18 %)", "77", "157 (+55 %)", "102"], ["Slag (kg)", "272 (-5 %)", "286", "392 (+14 %)", "344"], ["CaO of the slag (%)", "39.6", "39.5", "44.2", "43.4"], ["SiO₂ of the slag (%)", "33.6", "33.5", "35.4", "34.8"]], [2226, 1700, 1700, 1700, 1700]));
c.push(gap());
c.push(B("**Good**: coke rate within 9 %, blast within 7 %. The measured coke rate needs r_d 54 % in A and 42 % in D; both are plausible."));
c.push(B("**Leaving out the part without an analysis is right for the slag**: its amount is off by 5 and 14 % instead of 11 and 27 %, and CaO, SiO₂ and Al2O3 agree with the measured slag. The coke rate of A moved 1.5 points further away by this (it was 7 % too low), and 0.5 more by counting its scrap as metal. The page Model still counts that part as slag."));
c.push(B("**r_d decides most**: 5 points more or less change the coke rate by 24 kg/t (A) and 27 kg/t (D). Heat losses + 100 MJ/t cost 9 to 11 kg/t, top gas + 50 °C 11 to 16 kg/t, hydrogen use 20 to 42 % under 4 kg/t."));
c.push(B("**Weak: slag and limestone of furnace D**. The slag of the design holds all SiO₂ that is charged, and the limestone follows it. The journal's own analyses do not close for SiO₂ in D (Section 6.12), so the measured slag is smaller."));
c.push(B("150 instead of 100 kg/t of coal saves about 0.9 kg coke per kg coal."));
c.push(B("Hot metal Si and S are given, not calculated: the page does not check if this slag can remove the sulphur."));
c.push(B("Manganese ore and silica are not part of the design. For the comparison they are mixed into the ore."));
c.push(...figure("app_design.png", "Figure O1. Page Design with its start values.", 6.2));
c.push(...figure("app_design_balance.png", "Figure O2. Page Design, tab Material balance: through the furnace.", 4.6));
c.push(...figure("app_design_flows.png", "Figure O3. Page Design, tab Material balance: material to product, with 50 kg/t of scrap.", 4.6));
c.push(...figure("app_design_elements.png", "Figure O4. Page Design, tab Elements.", 5.0));
c.push(...figure("app_design_rd.png", "Figure O5. Page Design, tab Coke rate and r_d.", 4.8));

// 7 2D model
c.push(H1("7. 2D axisymmetric model (r, z)"));
c.push(P("bfmodel/model2d.py uses the same rates, heats of reaction, gas–solid heat transfer (Eq. 81) and Ergun law (Eq. 74) as the 1D model, on rows of 0.2 m and 8 radial columns. Gas flows up in r and z along the pressure field of the vector Ergun law and takes the more permeable path; species are marched cell by cell with molar flows, so N₂, C, H and O are conserved exactly, and the water-gas shift is held at equilibrium in each cell. Solids descend in plug flow (one stream tube per column) and the ore/coke ratio can vary with radius. Gas and solid energy are solved together, with the wall loss at the outer ring."));
c.push(P("Boundaries are placed where material enters: solids at the stock line, gas at tuyere level with the blast composition and 2200 K. There is no shooting on T₀: the top gas temperature and composition are results, which makes Table 4 a real check (the 1D model takes the top gas from Table 4)."));
c.push(table(["Quantity (cross-section mean)", "B.F. (A) 2D / 1D / paper", "B.F. (D) 2D / 1D / paper"], [
  ["Top gas T₀ [K]", "616 / 617 / 572", "599 / 592 / 575"],
  ["Top CO / CO₂", "0.255 / 0.172 vs paper 0.239 / 0.184", "0.251 / 0.186 vs paper 0.224 / 0.198"],
  ["Gas T, mean |error| vs figure", "28 K / 25 K", "26 K / 34 K"],
  ["Pressure at tuyeres [kg/cm² abs]", "2.99 / 3.01 / 2.96", "2.82 / 2.80 / 2.83"],
], [3326, 2850, 2850]));
c.push(P("The centre runs about 100 K hotter than the 1D profile and the outer ring (wall loss) 200–300 K colder. With one radial column and the 1D tuyere gas as inlet the 2D model reproduces the 1D profiles (top gas within 25 K and 0.01). Less ore in the centre makes the centre hotter and better reduced."));
c.push(...figure("maps_A_2d.png", "Figure 10. B.F. (A), 2D model: maps over the furnace section (mirrored about the axis).", 6.2));
c.push(...figure("profiles_D_2d.png", "Figure 11. B.F. (D), 2D model: cross-section means against the 1D model and Fig. 7, and radial profiles.", 6.3));
c.push(H2("7.1 Zones: cohesive zone, direct and indirect reduction"));
c.push(P("bfmodel/zones2d.py classifies every cell by its solid temperature: lumpy zone with indirect reduction (gas), mixed zone (gas and carbon side by side, from where carbon removes 10 % of the oxygen until it removes 90 %; for B.F. (A) 976–1014 °C, with the equations of Shen et al. (2015) 1032–1403 °C), lumpy zone with direct reduction (coke regasifies CO₂/H₂O), cohesive zone between 1473 K and 1673 K, and dripping zone. The cohesive-zone window and its three layers follow Dong, Yu, Chew et al., Metall. Mater. Trans. B 41 (2010) 330–349 (“the CZ was defined to start and finish within the temperature range 1473–1673 K”; softening for normalised shrinkage 0–0.5, softening + melting 0.5–0.7, molten 0.7–1.0); Yu et al., Powder Technol. 407 (2022) 117646 use the same window, and 1673 K is Muchi's melting point. Dissected furnaces (Fan, Jiao, Zhang, Wang, ISIJ Int. 61 (2021) 1758–1767) show that the real range depends on the burden, so for an Indonesian burden the two temperatures should come from its softening–melting test. The ore oxygen removal is split into indirect (gas) and direct (carbon) reduction, which gives the degree of direct reduction rd. For B.F. (A) rd = 0.42. With a uniform burden the cohesive zone is nearly flat (22.4–23.8 m); with less ore at the centre (0.4 / 1.1 / 1.1) it becomes the inverted V of a real furnace, apex at 15 m (Figure 12). In the default run the cohesive zone is a display only; its softening, layers and pressure drop belong to the options of Sections 6.3 and 7.2."));
c.push(P("Why the cohesive zone sits low and flat (checked 20 Dec 2026): the geometry is not the cause. For B.F. (A) the cohesive zone (22.4–23.8 m) lies in the bosh (21.2–24.7 m), and dissected furnaces also have the root near the tuyeres (Fan et al. 2021: Fangda 1050 m³ from the lower stack to just above the tuyeres; Laigang root 0.5 m above the raceway; LKAB about one quarter of the working height). The flat, thin shape comes from Muchi's own temperature field (Fig. 6: gas 1390 K at 22 m), gas entering over the whole section, and one void fraction for ore and coke. With the raceway option the wall side gets hotter and the centre colder. In real furnaces the central gas flow that lifts the inverted V comes from the permeability of coke layers and central coke (Dong et al. 2010), which the default run does not contain (option: Section 7.2). Journals give the radial ore/coke ratio only qualitatively (low or zero at the centre: Dong et al. 2010; Li et al., Processes 8 (2020) 239), so a numerical profile must come from the plant."));
c.push(P("Ore and coke layers: with the layer voids of Dong et al. (2010) (ore 0.45, coke 0.53 for A) a coke-rich centre becomes only about 11% less resistant, so the cohesive-zone shape hardly changes. The large effect in a real furnace comes from the softening ore layers in the cohesive zone, which force the gas sideways through the coke slits; this is included as an experimental option. With the present settings it leaves the cohesive zone where it is and raises the tuyere pressure to 6.3 kg/cm² against the paper's 2.96, so it does not fit Muchi's calibration as it is."));
c.push(...figure("zones_A_2d_raceway.png", "Figure 12b. B.F. (A), 2D model with a raceway of 1.35 m (Wei & Chen 2015) and uniform burden.", 6.4));
c.push(...figure("zones_A_2d_centre_coke.png", "Figure 12. B.F. (A), 2D model with less ore at the centre: zones, indirect and direct reduction rates; dashed and solid lines = cohesive zone top (1473 K) and bottom (1673 K), dotted and dash-dotted = start and end of the mixed zone.", 6.4));
c.push(P("Not modelled in the default run: cohesive zone and its layers, raceway, ore and coke layers with different void (options). Not modelled at all: deadman, solid flow other than plug flow, radial gas inlet profile."));
c.push(H2("7.2 Layered gas flow with the reactions (added 23 Dec 2026)"));
c.push(P("This option joins two journals: the gas flows through sloping ore and coke layers and a cohesive zone as in Yagi, Takeda & Omori (1982), and reacts as in Muchi (1967). In the app: page Model, Across the radius, “Gas flows through ore and coke layers”, with the two layer angles; best used together with the raceway. The layers act as one bed that gas passes more easily along the layers than across them: resistances add up across the layers, permeabilities along them. Assumptions: Section 6.3."));
c.push(P("**Check of the flow** (scripts/check_layered_flow.py): same furnace, layers and gas as the finite element model of Section 11, which follows every layer, without cohesive zone and reactions. Error = RMSE / mean, for pressure relative to the mean drop from the top."));
c.push(table(["Ore / coke angle", "Gas flow", "Pressure"], [
  ["35 / 30°", "4.6%", "5.3%"],
  ["30 / 30°", "5.1%", "4.1%"],
  ["flat", "0.3%", "3.1%"],
], [4026, 2500, 2500]));
c.push(gap());
c.push(P("**Fit to Muchi (1967)**, RMSE / mean [%] of the cross-section means. Runs with the base case (top gas H₂ 0.056); the validation runs of Sections 4.1 and 10.1 use 0.044 for A and differ slightly:"));
c.push(table(["", "Gas T", "Burden T", "CO₂", "CO", "Ore reduction", "Pressure", "Tuyere pressure [kg/cm²]"], [
  ["A, mixed bed (default)", "3.6", "4.4", "19.5", "8.7", "17.3", "2.3", "2.99"],
  ["A, flat layers", "7.2", "6.2", "23.1", "8.9", "24.1", "3.2", "3.10"],
  ["A, 35 / 30°, raceway", "4.5", "5.0", "25.4", "9.1", "21.1", "5.8", "2.89"],
  ["A, 35 / 30°", "16.6", "13.2", "38.1", "13.2", "51.0", "5.4", "2.73"],
  ["D, mixed bed (default)", "3.1", "4.2", "13.1", "10.5", "10.4", "3.3", "2.82"],
  ["D, 32 / 30°, raceway", "9.4", "9.0", "19.4", "12.4", "8.8", "1.6", "2.76"],
  ["D, 35 / 30°, raceway", "13.0", "11.6", "33.9", "16.9", "30.2", "1.7", "2.68"],
], [2226, 900, 1000, 900, 800, 1100, 900, 1200]));
c.push(gap());
c.push(B("The mixed bed stays the default: its temperatures and gas composition fit the 1967 paper better, which calculated with a mixed bed itself."));
c.push(B("**Pressure (corrected 24 December 2026).** With the voids of Yagi et al. (0.36 / 0.45) the upper shaft had only half of the resistance it needs and the tuyere pressure was 2.29 (A) and 2.21 (D) kg/cm²; pressure error 22.7 and 16.2%. With the ore-layer void measured for a blast furnace burden and the coke-layer void used with it (Ichikawa et al. 2017) it is 2.89 and 2.68 against 2.96 and 2.83 in the paper; error 5.8 and 1.7%. Nothing is fitted."));
c.push(B("With 35 / 30° the cohesive zone becomes an inverted V by itself: for A with the raceway it starts at 19.0 m on the axis and 23.4 m at the wall."));
c.push(B("**Furnace D reacts strongly to the layer angles.** Its layers are thinner (39 + 46 cm instead of 60 + 53 cm), so the same angles take more ore from the centre (0.42 of the mean): with 35 / 30° the zone climbs to 10.5 m on the axis and the gas temperature error rises to 13% (8.5% with the old voids). With 32 / 30° it is 9.4%. The paper prints no angles."));
c.push(B("Without the raceway hot gas enters on the axis as well and the zone climbs to 11 m there; single cells then do not settle within 800 iterations. The app says so when it happens."));
c.push(...figure("app_layered_flow.png", "B.F. (A) in the app with layered gas flow (35° / 30°) and raceway: inverted-V cohesive zone.", 6.3));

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
  ["6. Fig. 5, B.F. (A): mean error of R1 and f_s", "0.57 kgmol/m³h, 0.041", "peaks 3–4.5; 0–1", "Good"],
  ["6. Fig. 6, B.F. (D): mean error of R1 and f_s", "0.92 kgmol/m³h, 0.051", "peaks 2–4; 0–1", "Fair; limestone about 4 m too low"],
], [3300, 1900, 1900, 1926]));
c.push(...figure("yagi1970_stages.png", "Figure Y1. Stage-by-stage checks against Yagi & Muchi (1970).", 6.2));
c.push(...figure("yagi1970_furnace.png", "Figure Y2. Whole-furnace runs against Figs. 4–6 of Yagi & Muchi (1970).", 6.2));
c.push(P("**Main finding.** With T, t, CO, CO₂, f_s and p read from Fig. 4, the R1 equation gives the rates of Fig. 5 only when gas concentrations use the actual pressure (mean error 0.38 kgmol/m³h); with 1 atm the rate is 2–4 times too low (1.71). The 1967 figures are the opposite: 1 atm fits them and actual pressure does not. Actual pressure is therefore used for the 1970 cases only. This check does not decide between T^1.78 with the mean size and T² with 2.1 cm ore (0.38 and 0.39); the 1970 runs keep the earlier R1 settings, because the whole-furnace runs fit that paper better with them."));
c.push(P("**The zone below the melting level (corrected 23 December 2026).** The model overheated there (2870–2930 K at the tuyeres instead of about 2290 K), because Eq. 81 used the surface of all burden particles although the ore is liquid. For the 1970 cases only the coke surface now takes part (5.3 cm, 0.53 of the bed volume for A); no fitted number. For A with utilisation 0.30 the error of the gas / solid temperature falls from 22 / 30% to 10.5 / 11% and the tuyere gas to 2580 K. Still open: the burden reaches the melting level with 19% of its oxygen left (7% in the paper), and for D the tuyere gas is now too cold (1880 K instead of 2200 K). The 1967 cases and the simulator keep Eq. 81 as printed, because the coke surface makes their fit worse (gas T 2.8 → 5.8% for A)."));
c.push(P("**Error by variable** (RMSE / mean of the paper's values, %; melting level matched):"));
c.push(table(["Variable", "A, utilisation 0.30 (Figs. 2, 5)", "A, 0.42 (Fig. 4)", "D (Fig. 6)"], [
  ["Gas / solid temperature", "10.5 / 11", "18 / 17", ""],
  ["CO / CO₂ / H₂", "2.5 / 8.6 / 5.8", "21 / 13 / 38", ""],
  ["Ore reduced / limestone", "18 / 37", "15 / 112", "15 / 110"],
  ["Gas flow / pressure", "0.9 / –", "3.9 / 1.7", ""],
  ["R1 / R2 / R3", "29 / 103 / 502", "", "52 / 109 / 125"],
  ["R4 / R5 / R6", "90 / 105 / –", "", "118 / 71 / 61"],
], [2826, 2300, 1950, 1950]));
c.push(gap());
c.push(P("Narrow rate peaks give large errors when they lie 1–2 m (A) or up to 4 m (D) lower than in the paper. R3 cannot be judged from Fig. 5: the drawn R3 removes about 59 kgmol/h of oxygen, while the paper's own f_s curve needs about 280."));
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
  ["15", "Figs. 2 (0.30), 4 (Eq. 12), 5 and 6 traced from the scan; Fig. 1, the other H₂ curves of Fig. 2, h_p and Eq. 13 read by eye", "±0.1 m, ±0.5% of axis; by eye ±0.3 m, ±2%"],
  ["16", "Case 0.30: profiles of Fig. 2 (dotted) and rates of Fig. 5 taken as one calculation", "p. 185 says so"],
  ["17", "Below the melting level gas–solid heat transfer only through the coke surface (Eq. 81 with 5.3 cm and the coke share of the bed volume)", "The ore is liquid there; with all particles the heat does not balance"],
], [600, 5000, 3426]));

c.push(H1("10. Validation against Yagi & Muchi (1970), productivity"));
c.push(P("J. Yagi and I. Muchi, “Theoretical Estimations on the Longitudinal Distributions of Process Variables in Blast Furnace and on Its Productivity”, ~Trans. ISIJ~ 10 (1970) 392–405. A different paper from Section 9, same furnace A. Its main result is the pig iron rate W_p and the carbon ratio C_r when one operating variable changes. The model gets the blast, the top pressure and the ore size; ore and coke rates follow from the carbon balance and from the burden temperature at the tuyeres of the 1967 operating point (2003 K). The 2D model is used with one radial column. Nothing is fitted to this paper."));
c.push(P("Error = RMSE / mean of the paper's values; change = from the first to the last point of the curve, paper / model."));
c.push(table(["Varied (figure)", "W_p error", "C_r error", "W_p change", "C_r change"], [
  ["Top pressure (Fig. 3)", "3.2%", "2.3%", "2942 Nm³/min: +11 / +5%; 3500 Nm³/min: +11 / +6%", "2942 Nm³/min: −12 / −5%; 3500 Nm³/min: −12 / −6%"],
  ["Ore diameter (Fig. 4)", "5.3%", "4.0%", "2.03×10⁴ kg/m²: −12 / −17%; 4.03×10⁴ kg/m²: −12 / −16%", "2.03×10⁴ kg/m²: +12 / +22%; 4.03×10⁴ kg/m²: +12 / +19%"],
  ["Blast volume (Fig. 5)", "3.6%", "2.5%", "2.03×10⁴ kg/m²: +157 / +160%; 5.03×10⁴ kg/m²: +172 / +158%", "2.03×10⁴ kg/m²: +11 / +6%; 5.03×10⁴ kg/m²: +6 / +7%"],
  ["Blast temperature (Fig. 6)", "1.9%", "2.9%", "+8 / +4%", "−6 / −2%"],
  ["Blast temperature with steam (Fig. 7)", "4.1%", "2.7%", "+10 / +3%", "−7 / +0%"],
  ["Oxygen added (Fig. 9)", "3.2%", "5.3%", "+33 / +39%", "+7 / +3%"],
], [1700, 900, 900, 2763, 2763]));
c.push(gap());
c.push(B("The level is right within about 2–5%, and the direction of every effect except C_r in Fig. 7. The size of several effects is not: top pressure and blast temperature act about half as strongly as in the paper or less, and ore size acts too strongly. Read the small errors together with these changes."));
c.push(B("Likely reason: the model already turns more CO into CO₂ than the paper at low pressure (top gas CO₂ 20.7% against 17.7%). The cause is not found yet."));
c.push(B("Along the furnace (Figs. 2 and 8): error of gas temperature 9–14%, CO 7–16%, CO₂ 10–32%, ore reduction 36–40%, limestone 17–79%."));
c.push(...figure("app_validation_1970b.png", "App page Validation: productivity, Yagi & Muchi (1970, p. 392).", 6.3));
c.push(H2("10.1 What this paper means for the simulator"));
c.push(B("It prints T² for D_CO above 848 K again and uses the ore diameter of 19.35 mm. This supports the choice for R1 (Section 4.1)."));
c.push(B("It prints k₂ = 2.99×10¹³·exp(−80 000/Rt), where Muchi (1967) prints 10³. With 10¹³ solution loss works without the 1273 K switch."));
c.push(B("It uses concentrations at the actual pressure and diffusivities divided by it. With the simulator's settings (neither) the top pressure has **no effect at all** on W_p and C_r."));
c.push(P("Checked against Muchi (1967) on 23 December 2026, 2D model, RMSE / mean and CO / CO₂ of the dry top gas (plant: A 23.6 / 18.4%, D 23.6 / 18.6%). The fit gets worse, so the defaults were kept:"));
c.push(table(["Settings, 2D", "A: T, CO₂, f_s, limestone", "A: top gas", "D: T, CO₂, f_s, limestone", "D: top gas"], [
  ["current", "3.7, 17.6, 13.5, 25.4%", "26.1 / 17.3%", "3.1, 13.1, 10.4, 24.2%", "25.1 / 18.6%"],
  ["k₂ = 10¹³, 1273 K switch kept", "3.8, 17.7, 13.3, 24.7%", "26.1 / 17.2%", "3.1, 13.2, 10.5, 24.0%", "25.2 / 18.6%"],
  ["k₂ = 10¹³, no switch", "8.7, 10.9, 17.7, 59.9%", "23.9 / 18.8%", "12.3, 10.0, 13.0, 43.0%", "23.3 / 19.9%"],
  ["pressure terms", "4.0, 10.3, 42.7, 26.9%", "21.2 / 21.0%", "8.3, 9.1, 19.6, 24.8%", "20.7 / 21.8%"],
], [2126, 2050, 1400, 2050, 1400]));
c.push(gap());
c.push(H2("10.2 Assumptions of the productivity validation"));
c.push(table(["#", "Assumption or departure", "Reason"], [
  ["1", "Burden temperature at the tuyeres fixed at the model's 1967 value", "the authors fix the hot metal temperature \"on the basis of practical operations\" and do not print it"],
  ["2", "Compositions, oil per Nm³ of blast, limestone per t ore, dust and slag chemistry as in Muchi (1967)", "not printed"],
  ["3", "Oxygen is added on top of the blast: blast (1 + x) Nm³, O₂ (0.21 + x)/(1 + x)", "N₂ in Fig. 8 stays near 0.79 F_b"],
  ["4", "Fig. 4: number of ore particles ∝ 1/d³ from N_ore 4.49×10⁴ per m³ (1967), mean burden size for heat transfer and pressure drop unchanged", "N not printed"],
  ["5", "Tuyeres at 23.0 m, shaft shortened as for the first 1970 paper", "axis of Figs. 2 and 8"],
  ["6", "Water-gas shift at equilibrium, heat of fusion and silica reduction left out, heat transfer over the whole burden surface below the melting level", "as in the 2D model; the paper has shift and silica kinetics"],
  ["7", "Curves traced from the 300 dpi scan, about 1% of the axis; where dashed curves cross others, up to about 3%", ""],
  ["8", "Not compared: pre-reduced ore (Figs. 10–11) and the parameter studies (Figs. 12–17)", "the 2D model has no pre-reduction of the charge yet"],
], [500, 5100, 3426]));
c.push(gap());
c.push(H1("11. Validation against Yagi, Takeda & Omori (1982), 2D gas flow and heat transfer"));
c.push(P("J. Yagi, K. Takeda and Y. Omori, “Two-dimensional Simulation on the Gas Flow and Heat Transfer in the Blast Furnace”, ~Trans. ISIJ~ 22 (1982) 884–892. A different furnace (hearth 13.4 m, 99.97 kg/s of pig iron) and a different kind of model: the gas flows through every single ore and coke layer, solved with finite elements, together with the heat exchange with the burden. There are **no reactions** in it. The paper's model was rebuilt in bfmodel/yagi1982.py: multi-dimensional Ergun equation (Eqs. 1–12), potential flow of the burden (Eqs. 19–20), heat balances of gas and burden (Eqs. 13–16), layers of constant volume whose slope flattens on the way down, the cohesive layers and raceway of Figs. 2 and 8, and the size and voidage distributions of Figs. 6–7."));
c.push(P("Error = RMSE / mean of the paper's values at 805 points on its contour lines (plus Fig. 5); pressure: RMSE / mean drop from the top."));
c.push(table(["Figure", "Pressure", "Gas flow", "Gas temperature", "Burden temperature", "Role"], [
  ["4", "1.7%", "not printed", "–", "–", "gas flow rate **fitted** here"],
  ["5, wall (case 4)", "1.8%", "–", "–", "–", "same case as Fig. 4, not used in the fit"],
  ["8, size distribution A", "12.4%", "6.0%", "3.7% (44 K)", "4.5% (47 K)", "two heat values **fitted** to its temperatures"],
  ["9, size distribution B", "24.4%", "5.3%", "6.8% (80 K)", "8.0% (85 K)", "**independent check**, nothing fitted"],
], [2326, 1100, 1200, 1400, 1400, 1600]));
c.push(gap());
c.push(B("Fig. 9 is the independent check; it comes out about 60 K too hot on average."));
c.push(B("Confirmed without fitting: the vector form of the Ergun equation raises the pressure drop by 7 kPa (paper: about 10 kPa); steeper ore layers send more gas to the centre; cohesive layers that do not touch the wall lower the pressure."));
c.push(B("**Weak point: the pressure in Figs. 8–9 is too high**, by 2.4 and 5.5 kPa on average. The cause was not found in the paper."));
c.push(B("With the heat part unfitted (Ranz equation, Muchi's specific heat) the temperature errors are 36–56%."));
c.push(...figure("app_validation_1982.png", "App page Validation: Yagi, Takeda & Omori (1982).", 6.3));
c.push(P("The layered flow of this paper is available in the simulator together with the reactions of Muchi: Section 7.2."));
c.push(H2("11.1 Assumptions of the 1982 validation"));
c.push(table(["#", "Assumption or departure", "Reason"], [
  ["1", "Gas flow **205 kg/s, fitted to Fig. 4**", "Table 1 prints a blast of 93.75 Nm³/s = 121 kg/s, which gives less than half the pressure drop of Fig. 4. Rough estimate of the real top gas (blast + carbon + oxygen of the ore): about 190 kg/s. ±5% changes the error of Fig. 4 from 1.7 to 9–10%"],
  ["2", "Gas-solid heat transfer **0.18 × Ranz, fitted to Fig. 8**", "not printed. Moving beds are known to exchange less heat than Ranz: Akiyama, Takahashi & Yagi, ISIJ Int. 33 (1993) 703 measured 0.39 instead of 0.6 in front of Re^½; the fit is lower still, so it also covers other unknowns"],
  ["3", "Heat capacity of the burden **1.18 × Muchi (1967) Eq. (79), fitted to Fig. 8**", "not printed. Only the ratio to the heat capacity of the gas matters"],
  ["4", "Gas at the tuyeres 1800 K", "not printed; highest isotherm of Figs. 8–9 is 1795 K"],
  ["5", "Top pressure 0.167 MPa", "printed in Figs. 4, 8, 9; Table 1 prints 0.275 MPa"],
  ["6", "Figs. 8–9 use the Ergun equation per component, as cases 3–6", "not stated; chosen because it fits better. With the vector form the pressure errors are 26.5 and 39.5%, the rest is unchanged"],
  ["7", "Bosh ends at 6.8 m as drawn in Figs. 2 and 5", "Fig. 1 prints 6.07 m; its angles (73.4, 75.5°) do not agree with its own diameters and heights, so the latter are used"],
  ["8", "Layer volumes 62 + 62 m³ (Fig. 2) and 62 + 57 m³ (Fig. 8)", "read from the element drawings; the charge of Table 1 with the bulk densities of Muchi (1967) gives 67 + 58 m³"],
  ["9", "No heat loss at the wall; charged burden 298 K; conductivity of the bed 1.5 W/mK; gas 35% CO + 65% N₂", "not printed. 5 W/m²K at the wall: A 47 / 51 K, B 61 / 63 K, so a small loss is likely but cannot be separated. Conductivity 0.5–15: at most 2 K"],
  ["10", "Burden leaves through the raceway; no burden flow below the line from 8.6 m on the axis to the foot of the raceway", "read from Figs. 8(F) and 9(F), where gas and burden have the same temperature below that line"],
  ["11", "Streamline upwinding in the heat balance", "the plain Galerkin method of the paper is unstable for this flow; the wiggles in its 1795 K isotherm may be that"],
  ["12", "Same element size as the paper", "with sides divided by 3 the errors are: pressure 3.5 (Fig. 4), 17.1, 31.9%; gas temperature 4.2, 9.5%; burden 5.6, 11.0%"],
  ["13", "Heat given by the gas and taken up by the burden differ by 3% (1% with sides divided by 3)", "discretisation"],
  ["14", "Curves traced from the 600 dpi scan, about 0.1 m; not compared: gas flow around the cohesive zone, case 6 (place of the dead zone not printed), cases 7–8 (no figures)", ""],
], [500, 3900, 4626]));
c.push(gap());
c.push(H1("12. Validation against Shen et al. (2015), 2D"));
c.push(P("Y. Shen, B. Guo, S. Chew, P. Austin, A. Yu, ~Three-Dimensional Modeling of Flow and Thermochemical Behavior in a Blast Furnace~, Metall. Mater. Trans. B 46 (2015) 432–448. Chosen as the main reference for the 2D model."));
c.push(P("A furnace of about 1000 m³ with 12 tuyeres, calculated by the authors in 3D with gas, burden and liquid. The furnace, charge (Fig. 4) and gas (Table VI) of the paper are given to our 2D model. The paper prints its results as colour maps; 2017 values were read from Figs. 13–17 by matching each colour with the figure's own scale."));
c.push(table(["Part", "Settings of the journal", "Simulator, current (Muchi 1967)"], [
  ["Gas-solid heat transfer", "0.2 (2 + 0.6 (9 Re)^0.5 Pr^(1/3)) k/dp, falling to a tenth between 1473 and 1673 K (Table III, Sec. II-B)", "Eq. 81"],
  ["Gas flow", "ore and coke layers in series and in parallel, voids of Table VI; ore void falls to 20% in the cohesive zone; raceway 1.0 m", "one mixed bed, gas enters over the whole section"],
  ["Coke gasification (R2)", "rate equation, k2 of Yagi & Muchi (1970)", "all CO₂ at once above 1273 K"],
  ["Reaction rates", "concentrations at the actual pressure, diffusivities ~ 1/P", "1 atm"],
  ["Heat for melting", "132 kcal/kg hot metal between 1473 and 1673 K", "not included"],
  ["Heat loss at the wall", "none", "Eq. 83"],
], [1900, 4226, 2900]));
c.push(gap());
c.push(P("Error = RMSE / range of the journal's values:"));
c.push(table(["Variable (figure)", "Settings of the journal", "Simulator, current", "Typical error, journal settings"], [
  ["Solid temperature (13)", "11.9%", "18.0%", "193 K (mean -16 K)"],
  ["CO in the gas (15)", "26.6%", "29.3%", "5.1 mass%, model higher"],
  ["Gas utilisation (16)", "14.3%", "12.9%", "9 points by mass, model lower"],
  ["Reduction of the ore (17)", "7.3%", "16.4%", "6 points (mean 0)"],
  ["Coke in the burden (14a)", "13.1%", "18.5%", "mostly at the edge of the cohesive zone"],
  ["Iron oxides and iron (14b)", "13.4%", "16.3%", "same"],
], [2426, 1900, 1900, 2800]));
c.push(gap());
c.push(B("What agrees: the inverted-V cohesive zone comes out by itself; hot, coke-rich and well reduced centre, cold and less reduced wall; the thermal reserve zone; gas utilisation at the top 46% by volume (journal about 48%)."));
c.push(B("**Cohesive zone too thick.** It starts at 13.3 m on the axis and 15.6 m at the wall (journal about 16.2 and 19.6 m, read by eye) and ends at 17.8 m on the axis (18.5 m); at the wall some ore is still not molten at the tuyeres (journal: molten at about 22 m)."));
c.push(B("**Temperature.** The burden is about 175 K too hot at the 1357 and 1504 K lines and 430 K too cold at the 2240 K line: the journal's temperature jumps from 1500 to 2240 K within about 2 m, ours rises slowly. Likely reasons (tested on 24 December 2026, Section 12.4): our burden sinks everywhere at the same speed, while the journal's coke below the cohesive zone moves slowly and only towards the raceway; there is no liquid phase."));
c.push(B("**CO too high in the lower shaft** (6 mass% at 10–15 m), because R2 works higher up than in the journal."));
c.push(B("**The 57% gas utilisation printed in the journal is a ratio of masses, not of volumes** as its text says. Above 8 m no coke is gasified, so the carbon per N₂ must stay the same up to the top. From Figs. 15 and 16 it does (0.394 to 0.403) if the ratio is by mass, and does not (0.55 to 0.70) if by volume. By volume it is about 48%."));
c.push(B("**The journal's gas holds less oxygen than its ore gives off**: 0.59 kmol per kmol of tuyere gas at the top, 0.70 expected from Table VI. Our model closes this balance exactly, so part of the difference cannot disappear."));
c.push(B("Nothing was fitted to this paper. Of the choices the paper leaves open, those of the table above were kept because they are the physically complete ones; the effect of the others is listed below."));
c.push(...figure("app_validation_2015.png", "App page Validation: Shen et al. (2015). Top row: read from the journal; bottom row: this model.", 6.3));
c.push(P("Single changes (RMSE, in brackets the mean difference):"));
c.push(table(["Change", "Solid temperature", "Gas utilisation", "Reduction"], [
  ["settings of the journal", "193 K (-16)", "0.091", "0.065"],
  ["heat loss at the wall, Eq. 83", "260 K (-147)", "0.062", "0.121"],
  ["gas volume +10%", "225 K (+111)", "0.144", "0.119"],
  ["gas volume -10%", "248 K (-132)", "0.067", "0.118"],
  ["no heat for melting", "239 K (+127)", "0.165", "0.157"],
  ["heat for melting x 0.5", "204 K (+65)", "0.127", "0.102"],
  ["all CO₂ gasified above 1273 K", "214 K (-92)", "0.136", "0.087"],
  ["k2 x 10 / x 0.1", "191 / 203 K", "0.105 / 0.081", "0.077 / 0.063"],
  ["heat transfer of Muchi (not settled)", "319 K (-128)", "0.058", "0.123"],
  ["belly 8.5 m as drawn", "195 K", "0.095", "0.064"],
  ["rows of 0.1 m / 20 columns (not settled)", "190 / 192 K", "0.092 / 0.090", "0.064 / 0.064"],
], [3726, 1900, 1700, 1700]));
c.push(gap());
c.push(H2("12.1 In the simulator"));
c.push(B("**Drawing.** The page Model now shows the 2D result in the layout of the journal: a vertical plane and horizontal slices in the journal's colours, with the limits of the cohesive zone as grey surfaces (app/furnace3d.py). It can be turned. It is the 2D result turned about the axis, not a 3D calculation; below the tuyeres nothing is calculated. ~Flat section with values~ brings back the earlier drawing."));
c.push(B("**Equations.** The switch ~Equations: Muchi (1967) / Shen et al. (2015)~ calculates the simulator's furnace with the settings above (Eq. 83 for the wall stays on). Muchi stays the start setting (decided by yann, Dec 23, 2026), because the 2015 equations fit the 1967 profiles worse:"));
c.push(table(["Fit to Muchi (1967), 2D", "Gas temperature", "CO₂", "CO", "Ore reduced", "Limestone", "Pressure"], [
  ["A, current settings", "3.6%", "19.5%", "8.7%", "17.3%", "27.6%", "2.3%"],
  ["A, equations of 2015", "15.9%", "12.7%", "6.2%", "41.8%", "65.1%", "29.8%"],
  ["D, current settings", "3.1%", "13.1%", "10.5%", "10.4%", "24.2%", "3.3%"],
  ["D, equations of 2015", "21.1%", "10.2%", "5.1%", "20.2%", "42.6%", "21.8%"],
], [2426, 1300, 1000, 1000, 1100, 1100, 1100]));
c.push(gap());
c.push(...figure("app_validation_2015_3d.png", "The 2D result in the layout of Figs. 13–17 of the journal.", 6.3));
c.push(H2("12.2 Assumptions of the 2015 validation"));
c.push(table(["#", "Assumption or departure", "Reason"], [
  ["1", "Heights 1.85 / 14.75 / 18.95 / 22.95 m (start of shaft, belly, bosh, hearth) and tuyeres at 24.0 m", "read from Figs. 13, 15, 16; only diameters and the 25 m are printed. Belly 8.8 m as printed (drawn about 8.5 m)"],
  ["2", "The model ends at the tuyeres; deadman, liquid flow and the last metre are not compared", "outside the 2D model"],
  ["3", "Charged burden 473 K", "lowest value of the scale of Fig. 13; not printed"],
  ["4", "No heat loss at the wall", "none is mentioned; effect in the table above"],
  ["5", "Heat for melting 131.9 kcal/kg hot metal, evenly between 1473 and 1673 K", "Muchi (1967), Table 2, furnace A; the paper lets melting go linearly between two temperatures (Table IV) and does not print the heat"],
  ["6", "k2 = 2.99x10¹³ exp(-80000/Rt), Yagi & Muchi (1970, p. 392)", "the constants of Hatano et al. (1980) are not printed in the paper"],
  ["7", "R1 with the constants of Muchi (1967), ore 30 mm", "the paper uses the same type of equation from Omori (1987); constants not printed"],
  ["8", "Coke density 1000 kg/m³; bed volume follows from it", "not printed; does not change the mass flows"],
  ["9", "log in the coke void is log10", "ln would give 0.29"],
  ["10", "Ore void in the cohesive zone falls to 20%, linearly with temperature", "Dong et al. (2010), the paper's ref. 27"],
  ["11", "Burden sinks in plug flow, same speed over the section", "no burden flow model yet"],
  ["12", "FeO in the ore counts as 7.0% reduced at the top", "agrees with the lowest value of the scale of Fig. 17"],
  ["13", "Gas utilisation compared by mass", "see above"],
  ["14", "Gas enters through a ring 1.0 m deep instead of 12 separate raceways", "2D"],
  ["15", "Reading of the figures: about ±0.2 m, ±1% of the scale; Fig. 17 from its slices (left and right half agree within 0.02 on average). Error% is relative to the range, because large parts of the maps are zero", ""],
], [500, 4100, 4426]));
c.push(gap());
c.push(H2("12.3 Every ore and coke layer calculated"));
c.push(P("Shen et al. (2015) do **not** calculate the layers one by one: \"the layered structure is not explicitly considered in this model\" (Sec. III-A). They use an average bed that is harder to pass across the layers than along them, and our setting for this journal already did the same. The new option gas_flow = \"explicit\" goes one step further, along the lines of Dong, Yu, Chew, Zulli, Metall. Mater. Trans. B 41 (2010) 330 (ref. 27 of the paper, same furnace): each ore layer and each coke layer has its own cells. Ore reacts in the ore layers and coke in the coke layers, the ore layers soften between 1473 and 1673 K and close (void down to 20 %), and the gas passes through the coke between them."));
c.push(...figure("app_validation_2015_layers.png", "App page Validation: calculated layers, the cohesive zone enlarged, and the gas flow through it.", 6.3));
c.push(table(["", "Average bed (journal)", "Every layer"], [
  ["Solid temperature", "11.9%", "11.9%"],
  ["CO in the gas", "26.6%", "26.8%"],
  ["Gas utilisation", "14.3%", "14.4%"],
  ["Reduction of the ore", "7.3%", "7.2%"],
  ["Coke in the burden", "13.1%", "12.9%"],
  ["Iron oxides and iron", "13.4%", "13.3%"],
  ["Cohesive zone, axis", "13.3 to 17.8 m", "13.2 to 17.8 m"],
  ["Pressure drop", "25 kPa", "26 kPa"],
], [3826, 2600, 2600]));
c.push(gap());
c.push(B("**The errors do not change** (all differences 0.2 points or less). So the average bed of the journal is good enough for temperature and composition, and the missing layers were not the reason for the thick cohesive zone and the cold coke below it. Burden flow towards the raceway and a separate liquid phase were tested next (Section 12.4)."));
c.push(B("**What is new**: coke windows. In the cohesive zone about 8 times more gas flows sideways through the coke layers than through the soft ore layers."));
c.push(B("Pairs of 0.5 and 1.2 m, rows of 0.05 m and 20 columns change the errors by at most 0.8 points (python scripts/validate_shen2015.py --layers)."));
c.push(B("Simulator: page ~Model~, ~Across the radius~, ~Ore and coke in the calculation~ = ~Every layer~; thickness from the charge of Table 1 (A 1.13 m, D 0.85 m). Off by default. With the raceway furnace A settles, with a tuyere pressure of 3.24 kg/cm2 (journal 2.96); furnace D settles only with the equations of 2015, otherwise the page says that the result is approximate."));
c.push(gap());
c.push(table(["#", "Assumption", "Reason"], [
  ["1", "One ore + coke pair is 0.82 m high at the stock line", "fitted to the 33 coke bands drawn in Fig. 6(d), +/-0.02 m; every pair keeps its volume on the way down (bands follow this within 0.11 m). Mean ore layer at the belly 0.26 m, at the wall 0.35 m; Dong et al. (2010) print \"around 30 cm\" for the same furnace"],
  ["2", "Flat layers, ore on top of its coke, one moment of the descent", "the layers move; at three other moments the errors change by at most 0.3 points. Dong et al. average eight moments"],
  ["3", "Burden temperature: ore and coke in a cell share one temperature, and heat moves down with the mean flow", "as in the averaged model; one stream of burden"],
  ["4", "Below the melting line only coke is left for the gas flow, but burden and liquid still exchange heat as one stream with the surface of the mixture", "there is no separate liquid phase"],
  ["5", "Size of the softening ore does not change", "not printed by Shen et al.; with x 0.4 (Dong et al. 2010) the pressure drop rises from 26 to 46 kPa and CO error to 28.3%"],
], [500, 4100, 4426]));
c.push(gap());
c.push(H2("12.4 Burden flow to the raceway and separate liquid"));
c.push(P("Until now every column of burden sank at the speed of the stock line and molten ore stayed in it. With burden_flow = \"potential\" (bfmodel/burden.py) ore and coke flow to the raceway around a deadman and leave only there; the volume of molten ore and gasified coke disappears, so the burden slows down below the cohesive zone; liquid iron and slag drip straight down with their own temperature and exchange heat with gas and coke. The ore melts evenly between 1473 and 1673 K, as in Table IV of the paper (before: at 1673 K)."));
c.push(...figure("app_validation_2015_flow.png", "App page Validation: paths of the solids, liquid and its temperature. Grey: deadman.", 6.3));
c.push(table(["", "Plug flow, one stream", "Burden flow and liquid, one specific heat (before)", "Own specific heat for coke, liquid as before", "Own specific heat for coke, coke factor 0.3 (now)"], [
  ["Fitted factor on the liquid", "none", "0.003", "0.003", "0.0005"],
  ["Solid temperature (13)", "11.9%", "5.8%", "16.6%", "6.1%"],
  ["CO in the gas (15)", "26.6%", "23.0%", "18.1%", "21.0%"],
  ["Gas utilisation (16)", "14.3%", "10.0%", "8.0%", "8.8%"],
  ["Reduction of the ore (17)", "7.3%", "6.5%", "10.4%", "7.2%"],
  ["Coke in the burden (14a)", "13.1%", "4.3%", "11.9%", "3.2%"],
  ["Iron oxides and iron (14b)", "13.4%", "7.9%", "11.0%", "6.8%"],
  ["Mean of the six", "14.4%", "9.6%", "12.7%", "8.9%"],
  ["Cohesive zone starts, axis / wall (journal 16.2 / 19.6 m)", "13.3 / 15.6 m", "14.7 / 18.9 m", "16.7 / 19.9 m", "15.5 / 19.3 m"],
  ["Cohesive zone ends, axis / wall (journal 18.5 / about 22 m)", "17.8 m / not molten", "18.0 / 22.1 m", "20.0 / 23.1 m", "18.3 / 22.2 m"],
  ["Coke at the 2240 K line", "430 K too cold", "180 K too cold", "630 K too cold", "200 K too cold"],
], [2626, 1600, 1600, 1600, 1600]));
c.push(gap());
c.push(B("**Cohesive zone: coke needs more heat than the model gave it (Dec 25, 2026).** Until then ore and coke had one specific heat, the mean of the burden (Muchi 1967): 0.28 kcal/kg K at 1500 K. Coke is nearly pure carbon, which takes about 0.45. Below the cohesive zone the solid is coke only, and the centre is rich in coke, so just there the burden warmed up too easily and the zone began too high. Now coke has the specific heat of carbon of Yagi & Muchi, Trans. ISIJ 10 (1970) 181, and the ore has what is left, so the charge as a whole keeps the value of Muchi (coke_heat, bfmodel/specific_heat.py). For the ore that gives 0.23, close to the values for iron oxides, iron and gangue in the same journal."));
c.push(B("**Coke exchanges heat with the factor 0.3** of Dong et al. (2010), at every temperature (before 0.2). They print it for the same furnace, and for the whole bed; the ore keeps the factor of Shen et al., 0.2 falling to 0.02. This makes the zone thinner: with 0.2 the mean error is 9.4% and the zone on the axis is 3.1 m thick."));
c.push(B("**Result.** On the axis the zone starts 0.7 m too high (before 1.5 m) and is 2.8 m thick (before 3.3 m; journal about 2.3 m); at the wall it is 2.9 m thick (before 3.2 m; journal about 2.4 m). The mean error falls from 9.6 to 8.9%. Two errors rise a little: temperature 5.8 to 6.1%, reduction 6.5 to 7.2%. The factor on the liquid was fitted again: 0.0005 instead of 0.003. Tried: 0.0003, 0.0004, 0.0005, 0.0006, 0.001, 0.003 and 1; mean 9.1, 8.8, 8.9, 9.0, 10.2, 13.1 and 18.1%. 0.0004 is as good, but 0.0005 holds better on a finer grid."));
c.push(B("**Tested for the thickness and not taken over**: gasification of coke 5 times faster makes the zone 2.3 m thick, as in the journal, but the mean error rises to 11.2% and no journal supports the factor (carbon monoxide slows the reaction down rather). Coke factor 0.5: 2.2 m thick and mean error 8.7%, also without a source. No heat of fusion, another void of the soft ore, size of the soft ore x 0.4 and heat loss at the wall, tested with the settings before this change, make it worse or change nothing."));
c.push(B("**The simulator keeps one specific heat.** Its option Burden flow and liquid does not use this change: with it the gas temperature error against Muchi (1967) rises from 4.7 to 5.9% (A) and from 2.6 to 3.0% (D). The curves of 1967 were calculated with one specific heat themselves. The mean of six errors changes from 8.1 to 7.1% (A) and from 7.3 to 7.6% (D)."));
c.push(P("The comparison of contact surfaces below was made before this change (one specific heat, coke factor 0.2):"));
c.push(table(["", "Plug flow, one stream", "Surface of Niu, nothing fitted", "Surface of Onda, nothing fitted (before)", "Surface of Niu, x 0.003 (fitted)"], [
  ["Solid temperature (13)", "11.9%", "20.4%", "18.1%", "5.8%"],
  ["CO in the gas (15)", "26.6%", "16.0%", "17.8%", "23.0%"],
  ["Gas utilisation (16)", "14.3%", "10.0%", "8.6%", "10.0%"],
  ["Reduction of the ore (17)", "7.3%", "15.6%", "11.7%", "6.5%"],
  ["Coke in the burden (14a)", "13.1%", "25.0%", "17.0%", "4.3%"],
  ["Iron oxides and iron (14b)", "13.4%", "21.5%", "15.0%", "7.9%"],
  ["Mean of the six", "14.4%", "18.1%", "14.7%", "9.6%"],
  ["Cohesive zone starts, axis / wall (journal 16.2 / 19.6 m)", "13.3 / 15.6 m", "20.2 / 22.1 m", "17.2 / 20.4 m", "14.7 / 18.9 m"],
  ["Cohesive zone ends, axis / wall (journal 18.5 / about 22 m)", "17.8 m / not molten", "23.1 / 23.6 m", "20.9 / 23.5 m", "18.0 / 22.1 m"],
  ["Coke at the 2240 K line", "430 K too cold", "770 K too cold", "690 K too cold", "180 K too cold"],
], [2626, 1600, 1600, 1600, 1600]));
c.push(gap());
c.push(B("**Contact surface of the liquid, measured for ironmaking.** Niu, Akiyama, Takahashi & Yagi, Tetsu-to-Hagane 82 (1996) 647, measured the wetted surface of beds that the liquid wets badly (contact angle 103 to 121 degrees, as iron and slag on coke) and fitted Eq. (5): a_w / a_t = 0.400 Re^0.218 We^0.0428 Fr^-0.0238 (1 + cos theta)^-0.0235, all points within 10%. With their Table 1 for iron and slag it gives about 50 m2 per m3 of bed, two thirds of the coke. Before: 1.2 m2 per m3 from Onda et al. (1968). Niu et al. found that Onda gives only about a third of what they measured."));
c.push(B("**It does not replace the fitted factor for Shen et al.; the factor gets smaller, 0.003 instead of 0.125.** The surface is 40 times larger and the factor about 40 times smaller, so the exchange of heat and all six errors are the same as before. Without the factor the mean error is 18.1% and the temperature error 20.4%, worse than with Onda (14.7 and 18.1%) and worse than plug flow (14.4 and 11.9%). Tried: 0.002, 0.0025, 0.003, 0.004, 0.0075 and larger; mean 12.3, 10.2, 9.6, 9.8% for the first four. The six maps are no independent test of this setting."));
c.push(B("**So the contact surface is not the reason for the factor. Likely reason: the heat balance of the journal's temperature map.** The gas enters at 2313 K. While it cools to 2240 K it can give about 45 Mcal per tonne of hot metal; heating all liquid from 1573 to 2240 K would take about 280. So the liquid must stay much colder than the coke, although the paper writes of strong heat transfer between all phases. In the model it reaches the tuyeres at 1833 K on average. The factor makes up for this and is not a property of the liquid."));
c.push(B("**The simulator uses the surface of Niu with nothing fitted.** Page Model, Across the radius, Ore and coke in the calculation = Burden flow and liquid. Against Muchi (1967), gas temperature: furnace D 2.6% (Onda 7.2%), furnace A 4.7% (Onda 4.3%); mean of the two 3.7% against 5.8%. For A the gas composition is also closer (CO2 16.3% against 20.7%, reduction 13.1% against 24.4%); for D CO2 is closer (11.3 against 16.3%) and reduction worse (11.0 against 7.9%). The liquid reaches the tuyeres at 1928 K (A) and 2010 K (D). Half or twice the heat exchange changes the gas temperature error by at most 0.8 points. The option stays off by default; the start setting, the mixed bed, does not change: 3.6% for A."));
c.push(B("**Coke keeps its heat exchange.** The journal multiplies the gas-solid heat transfer by a factor that falls from 0.2 at 1473 K to 0.02 at 1673 K, \"to account for bed movement and fusion\" (Sec. II-B). Coke does not fuse, so only the share of the ore falls to 0.02 (fusion_of: ore). This is our reading: the paper prints one factor for the bed. Support: Dong et al. (2010), same group and same furnace, use a constant 0.3. With the factor on coke too the coke at the 2240 K line was 560 K too cold. Since Dec 25 coke has the 0.3 itself, see above."));
c.push(B("**Better than plug flow** in all six errors. The deadman comes out by itself as a cone about 2 m high on the axis, as in Figs. 6 and 10 of the journal."));
c.push(B("**Still off**: the burden is about 70 K too hot at the 1504 K line and 200 K too cold at the 2240 K line, the cohesive zone starts 0.7 m too high on the axis and is 0.5 m too thick, and the CO error is 21.0%."));
c.push(B("**Sensitive** to the fitted factor: temperature error 7.6% with x 0.0006 and 11.8% with x 0.001. Also to the heat of fusion, which the paper does not print: 10% more gives 14.6%. Liquid volume 0.005 and 20 columns change the errors by at most 0.8 points. Rows of 0.1 m change them by up to 2.9 points (mean 9.9%; that run still moved by a few K when it stopped) (python scripts/validate_shen2015.py --flow). Without sideways flow of the solids the mean error is 16.1%."));
c.push(gap());
c.push(table(["#", "Assumption", "Reason"], [
  ["1", "Solids move as a potential flow (speed proportional to the slope of a potential)", "used for the blast furnace by Wang, Lu & Zhou, Powder Technol. (2022) 117903; the paper itself uses a viscous flow"],
  ["2", "Deadman: slower than coke size / 9 per minute, connected to the axis; 100 times less mobile; coke 20 mm, 65% solids", "limit, coke size and solids from Sec. II-C of the paper; factor 100: Austin et al., ISIJ Int. 37 (1997) 458"],
  ["3", "Liquid volume 0.003 of the bed; it sets the speed of the liquid", "read from Fig. 10(d), 0.002 to 0.005; with 0.005 the mean error is 8.8%"],
  ["4", "Contact surface of the liquid, with gas and with coke, = wetted surface of Niu et al. (1996); iron and slag apart, the two surfaces added", "measured is the surface between liquid and packing; that the gas meets the same surface is our assumption. Measured with CaCl2 solutions on spheres of 10 mm, continuous flow (Re from 0.157). In the case of Shen et al. iron has Re about 5, inside; slag about 0.04, outside, where the flow breaks up into drops. Without the slag the Muchi errors change by at most 0.3 points in gas temperature. Coke counted as spheres"],
  ["5", "Heat exchange of the liquid x 0.0005, only for the case of Shen et al.; x 1 in the simulator", "fitted, see above"],
  ["6", "Slag has the flow and heat properties of hot metal; in the case of Shen et al. coke has the specific heat of carbon and ore and liquid the rest of the mean of Muchi (1967); in the simulator all have that mean", "one liquid, as in the paper; keeps the heat balance closed"],
  ["7", "The liquid drips straight down and does not go around the raceway", "\"almost vertically\" in the paper; the detour is a 3D effect"],
  ["8", "R3 (molten FeO + coke) runs on the liquid, at the rate of Muchi (1967)", "as before"],
  ["9", "Works with the averaged layers only, not with every layer calculated", "the layers would have to be followed along curved paths"],
  ["10", "Only ore loses heat exchange with the gas when it softens; coke has the factor 0.3", "coke does not fuse; the paper prints one factor for the bed, Dong et al. (2010) a constant 0.3; see above"],
], [500, 4100, 4426]));
c.push(gap());
c.push(H2("12.5 Gas flow, raceway and zones"));
c.push(P("The speed of the gas between the particles was compared with Fig. 9(b): 89 points read from the colours of nine slices. Nothing was fitted to it."));
c.push(...figure("app_validation_2015_gas.png", "App page Validation, view Gas flow: journal, this model with calculated streamlines, and both along the radius.", 6.3));
c.push(table(["Setting", "Typical error", "Of the journal's range", "To 15 m depth"], [
  ["Burden flow and liquid", "0.68 m/s", "16%", "0.46 m/s"],
  ["Every layer calculated", "1.13 m/s", "26%", "0.34 m/s"],
  ["Settings of this journal", "1.26 m/s", "29%", "0.39 m/s"],
  ["Muchi (1967), mixed bed, no raceway", "1.19 m/s", "28%", "0.99 m/s"],
], [3826, 1700, 1800, 1700]));
c.push(gap());
c.push(B("**Agrees:** faster in the centre than at the wall, and twice as fast right below the cohesive zone (20 m, axis: 7.1 m/s in both)."));
c.push(B("**Weak:** 6 to 15% too slow in the shaft; on the axis too slow at 17.5 m (2.2 instead of 3.6 m/s, our cohesive zone begins too high) and at 22.5 m (2.1 instead of 6.4 m/s, our deadman reaches higher)."));
c.push(B("**Start setting of the page Model since Dec 26, 2026:** Burden flow and liquid, with the equations of Muchi (1967). Mean error against Muchi (1967): A 14.7 to 14.3%, D 14.7 to 14.6%. These numbers are with the heat data of 1967; since later that day the page starts with the corrected ones (Section 6.13)."));
c.push(B("**View Layers:** gas lines, raceway and deadman are calculated; the V-shape of the layers (32.5 degrees at the stock line, after Yagi et al. 1982) is a drawing, and the hearth below the tuyeres is schematic."));
c.push(...figure("app_gas_flow.png", "App page Model, view Gas flow.", 6.3));

c.push(H1("13. Known gaps and next steps"));
c.push(B("**Furnace D, reduction.** With the ore size of Table 1 and nothing fitted, f_s lags below 16 m in the 1D model (error 24%)."));
c.push(B("**Limestone** decomposes within about 1 m of the paper's height, but its error stays near 20% because R4 is very sensitive to temperature."));
c.push(B("**Pressure drop depends on a calibrated value.** Eq. 74 and its constants match the paper. ε = 0.30 (one value for both furnaces) reproduces the tuyere pressure within 0.05 kg/cm². With 0.40 the pressure drop was about 2.3 times too small."));
c.push(B("**Solution-loss kinetics (R2) cannot be validated** from the 1967 paper and, as printed there, are almost inactive; the closure carries the reaction (Section 10.1)."));
c.push(H2("13.1 Future work (pekerjaan berikutnya)"));
[
  "**Kinetic solution loss in 2D**: in use with the corrected heat data since Dec 26, 2026 (Section 6.13); open for the pages Validation and Details. History (deferred by yann, Dec 18): replace the 1273 K switch by R2/R6 kinetics (k₂ as printed in 1967 is too slow). Dec 23, 2026: Yagi & Muchi (1970, p. 392) print k₂ = 2.99×10¹³ instead of 10³; it works in 2D (data/yagi1970b.yaml). Checked Dec 23, 2026: not used in the simulator, because the temperature profiles get worse (see the productivity section).",
  "**Scale operating data with the geometry** (option): e.g. blast and solids flow per unit volume or hearth area when the furnace size changes.",
  "**Validate the wall heat loss for other shapes**: Eq. 83 was written for the paper's furnaces.",
  "**Cohesive zone physics**: it is now displayed (1473–1673 K, Yu et al. 2022) and, with the layered gas flow, has its own flow resistance. Left: softening–melting of ore layers, coke slits, extra pressure drop.",
  "**Raceway / tuyere zone**: Eqs. 91–92 are in since Dec 23, 2026 (Section 6.7). Left: coke temperature from the overall heat balance (Eq. 90), eta from the raceway size, coal burnout against PCI rate.",
  "**Cohesive-zone permeability** (Dec 20): layer voids (Dong et al. 2010) are in (layered_voids); the softening of ore layers in the CZ (cz_softening) is experimental: make it converge robustly and recalibrate the void so the tuyere pressure matches again. Also a radial ore/coke profile from plant data (journals give it only qualitatively).",
  "**Indonesian burden and furnace data**: ore/pellet/coke properties and the geometry and operating data of an Indonesian blast furnace (needs plant data).",
  "**Reduce the 2D gas-temperature gap** (mean error A 28 K, D 26 K vs 25 K and 34 K in 1D): radial heat dispersion, wall loss distribution, solution-loss temperature.",
  "**Decide the thirteen assumptions in Section 6.4.**",
  "**Mass balance: full coke-ash and slag analysis, top-gas H₂O** so that the minor elements and H close (needs plant data).",
  "**Mass balance for Indonesian operation**: pellet, PCI and dolomite streams exist (each with its own analysis); the analyses and rates must come from the plant.",
  "**Hot metal and slag**: composition is in since Dec 23, 2026 (Section 6.8). Si and S improved Dec 24, 2026. Left: Si and S against plant data (Si tested on one furnace pair only, S limited by the calculated slag), effect of basicity on Si and Mn, hot metal temperature from a hearth heat balance, slag viscosity / liquidus check.",
  "**Close the basicity gap** (deferred by yann, Dec 18): computed B2 A 1.24 vs Table 1 1.18, D 1.05 vs 1.25. Find a coke-ash analysis from the literature (Al₂O₃, Fe₂O₃, CaO, SiO₂ of coke ash of that era) to replace the unanalysed part (Al₂O₃ of the coke ash is in, Section 6.8; it does not change CaO/SiO₂); check D slag rate (observed 42.9 vs calculated 48.8 t/h).",
  "**Zone below the melting level (1970 cases)**: overheating mostly solved Dec 23, 2026 (coke surface). Left: about 300 K at the tuyeres for A (0.30), ore reduction too low at the melting level, liquid surface of the droplets (Mada's equation, as in Hashimoto et al. 2019), and whether the thesis furnace should use the coke surface too.",
  "**Pressure in the concentrations**: 1 atm fits the 1967 figures, actual pressure fits the 1970 figures. The productivity paper (1970, p. 392) prints the actual pressure, with diffusivities about  1/P'; without it top pressure has no effect on production. Decide which form the thesis furnace should use.",
  "**Tuyere level**: end the model at the tuyeres of Fig. 5 (25.25 m A, 26.05 m D) instead of the bottom of the bosh, and recalibrate.",
  "**Furnace D, lower part**: f_s lags below 16 m in 1D.",
  "**Productivity paper**: find why the top gas holds more CO₂ than in the journal at low pressure, which weakens the effect of pressure and blast temperature; pre-reduced ore (Figs. 10–11).",
  "**Layered gas flow of Yagi et al. (1982) in the simulator**: joined to the reactions of Muchi (1967) on Dec 23, 2026, as an option. The pressure drop was corrected on 24 December 2026 (voids of Ichikawa et al. 2017). Left: layer angles, voids and particle sizes from plant data; temperatures of furnace D with sloping layers; single cells near the cohesive zone keep moving without the raceway or on a finer radial grid; layers that even out on the way down; why the pressure of Figs. 8–9 of the 1982 paper comes out too high.",
  "**2D model against Shen et al. (2015)**: burden flow, deadman and liquid are in since Dec 24, 2026 (option). Coke below the cohesive zone corrected Dec 24, 2026 (560 to 180 K too cold), cohesive zone Dec 25, 2026 (starts 0.7 instead of 1.5 m too high, 2.8 instead of 3.3 m thick, journal 2.3 m). Left: contact surface of the liquid from Niu et al. (1996) is in, but for this journal a factor of 0.0005 is still fitted, most likely because of its heat balance; constants of Hatano et al. (1980) for coke gasification.",
  "**Separate ores** (Section 6.10, added 24 Dec 2026). Left: analysis, RI, porosity and size of the ores of an Indonesian plant; softening and melting temperature of each ore; bed void of a mix with small pellets; fluxed pellet; a furnace or test with the reduction of each ore measured apart.",
  "**Moisture of the charge** (Section 6.11, Dec 25, 2026). Left: measured moisture of each material by season; crystal water of lump ore; a drying rate per material. The coke for a wet charge is in since Dec 25, 2026 (Section 6.15).",
  "**Balance of each compound** (Section 6.12, Dec 25, 2026). Left: measured mineral phases (Fe₃O₄) of the ores, FeO of the slag, amount and analysis of the dust, full ash analyses from the plant; ore and slag analysed for MgO at the same time.",
  "**Corrected heat data** (Section 6.13, Dec 25, 2026). Left: the 1D model and the pages Validation and Details; gas utilisation of furnace D, 4 points too high; speed of the water-gas shift on lump ore and sinter, measured in the gas of a blast furnace; specific heats of the gases from NIST instead of Eq. (78) (probably a few % higher at 2300 K, to be checked); measured temperatures inside a furnace to test the profiles.",
  "**Energy and CO₂** (Section 6.14, Dec 25, 2026). Left: measured heating values of coke, coal and oil; top gas flow and analysis of a plant.",
  "**Calculated coke rate** (Section 6.15, Dec 25, 2026). Left: why hydrogen (oil, coal) saves too much coke and the hot blast too little; cracking heat of oil; heat losses and coke rate of a plant; blast given and ore calculated.",
  "**Iron reduced directly** (Section 6.16, Dec 25, 2026). Left: measured share of a furnace from its own gas and heat data; basis (iron or oxygen) of the literature values.",
  "**Production figures** (Section 6.17, Dec 25, 2026). Left: gas analysis, blower blast, FeO in slag and dust of a plant; a journal for the two coefficients; why the 2D model uses so little hydrogen.",
  "**Factors on the coke rate** (Section 6.18, Dec 25, 2026). Left: hot blast, coal and raw limestone against plant data; effect of top pressure; journal values instead of rules of thumb.",
  "**Design for a given hot metal** (Section 6.19, Dec 25, 2026). Left: values of a real plant for r_d, heat losses and hydrogen use; check of the sulphur; furnace size from the output; passing the design on to the 2D model; a source for Nb; quartzite and dolomite as flux; Fe of the coke and coal ash; the slag without the unanalysed part also on page Model.",
  "**1970 cases and R1 settings:** find out why the 1970 whole-furnace runs fit better with the earlier R1 settings (T^1.78, mean size).",
].forEach(t => c.push(B(t)));

// 8 reproduce
c.push(H1("14. How to reproduce"));
c.push(B("python scripts/validate_co2.py — CO₂ and energy against Muchi (1967), Table 4 (Section 6.14)"));
c.push(B("python scripts/validate_coke_rate.py — calculated against measured coke rate, effect of the inputs (Section 6.15)"));
c.push(B("python scripts/validate_design.py — design against the measured furnaces A and D (Section 6.19)"));
c.push(B("python scripts/compare_coke_factors.py — effect of one factor at a time on the coke rate (Section 6.18)"));
c.push(B("python scripts/validate_production.py — production figures with the measured top gas, effect of measurement errors (Section 6.17)"));
c.push(B("python scripts/validate_direct_reduction.py — share of iron reduced directly, heat need and coke rate (Section 6.16)"));
c.push(B("python scripts/validate_heat.py — corrected heat data against those of Muchi (1967) and measured values (Section 6.13)"));
c.push(B("python scripts/compare_moisture.py — effect of the moisture of the charge (Section 6.11)"));
c.push(B("python scripts/compare_ores.py — one ore against separate ores, 0 to 60 % pellet (Section 6.10)"));
c.push(P("From the repository folder (see README.md):"));
c.push(B("python scripts/run_mass_balance.py A (or D, --observed, --computed) — mass-balance tables (CSV) and Sankey + pies (HTML) in results/."));
c.push(B("streamlit run app/streamlit_app.py — page Model: inputs in t/h, 2D furnace and results on one screen (Sections 6.6 to 6.8); page Validation: model against the five papers; page Details: all sliders and the reaction checks R1–R7."));
c.push(B("python scripts/run_case.py A (or D) — profile CSV and plot in results/."));
c.push(B("python scripts/validate_reactions.py — all reaction checks and plots; python scripts/validate_R1.py — R1 step by step."));
c.push(B("python scripts/run_case_2d.py A (or D) — 2D model: CSV per cell, maps and profiles in results/; in the app, tab 2D model (r, z)."));
c.push(B("python scripts/validate_yagi1970.py — stage-by-stage check against Yagi & Muchi (1970); in the app, page Validation."));
c.push(B("python scripts/validate_yagi1970b.py — productivity runs of Section 10 (about 4 minutes); python scripts/validate_yagi1982.py — errors of Section 11; python scripts/validate_shen2015.py — errors of Section 12; python scripts/check_layered_flow.py — layered gas flow of the simulator against the finite element model."));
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
