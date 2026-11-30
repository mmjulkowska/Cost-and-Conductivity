# Step 7: construction cost vs root-system conductance (Krs)

This step puts the two axes of the Pareto-front question side by side:
- **Cost:** what a root system costs to build (step 4);
- **Benefit:** how much water it can conduct (Krs, steps 5–6).

It does this for every traced seedling of the panel and for the three CPlantBox topologies.

## How cost is assigned
Every root piece gets the step-4 cost of its segment class. Classes are assigned exactly as for Krs, by distance from the root's own tip.

| Root | Classes, by distance from the tip |
|---|---|
| Main root | MT0 < 1.5 cm < MT < 4.5 cm < MM < 7.5 cm < MP |
| Laterals | LT < 1.5 cm < LM < 4.5 cm < LP |

Costs per mm are medians over sections of `outputs/costs/section_costs.csv` (`cost_per_segment.csv`):

| Class | Building C (µg mm⁻¹) | N (µg mm⁻¹) | Maintenance C (µg mm⁻¹ d⁻¹) | kr (×10⁻⁴ cm hPa⁻¹ d⁻¹) |
|---|---|---|---|---|
| MP | 5.60 | 0.233 | 0.161 | 0.60 |
| MM | 2.74 | 0.092 | 0.078 | 0.64 |
| MT | 2.15 | 0.070 | 0.061 | 1.12 |
| MT0 (= MT anatomy) | 2.15 | 0.070 | 0.061 | 4.96 |
| LP | 1.96 | 0.054 | 0.055 | 1.19 |
| LM | 1.69 | 0.048 | 0.047 | 1.19 |
| LT | 1.78 | 0.038 | 0.050 | 6.76 |

**What is costed:** the cortex only, as defined in step 4 (cell-wall C, N in cytoplasm and vacuole, and respiration of cortical cytoplasm). Stele and epidermis are not costed.

**The tissue economics in one sentence:** lateral tips are the cheapest root length and the most conductive per unit surface, while the proximal main root (MP) costs about 3× a lateral per mm and is the least conductive.

## Run
```bash
python 7_cost_krs/cost_krs.py && python 7_cost_krs/plot_cost_krs.py
```
This needs the outputs of:
- step 4 (`outputs/costs/`);
- step 5 (`outputs/krs/plants_assembled.csv`, `laterals_assembled.csv`, `krs_per_plant_day.csv`);
- step 6 (`outputs/cplantbox/krs/`).

Outputs go to `outputs/cost_krs/`:
- `cost_krs_per_plant_day.csv`: 5,037 plant-days. It includes class lengths, costs, Krs per µg C, Krs beyond cost (`KrsResid_C`, the residual of ln Krs on ln C on the panel day), Pareto efficiency, and membership of the front.
- `cost_krs_topologies_30cm.csv`, `cost_krs_topologies_timecourse.csv`.
- `cost_krs_summary.csv`.
- `cost_vs_krs.png/.pdf` (carbon) and `cost_vs_krs_N.png/.pdf` (nitrogen).

**Check:** class lengths add up to each plant's total root length (asserted in the script).

## Results (24 November 2026; panel day = the experiment's imaging day, control n = 798, salt n = 774)
- **Diminishing returns.** For ln Krs ~ ln C, the slope is 0.82 in control (R² = 0.84) and 0.95 in salt (R² = 0.68). Bigger root systems buy less conductance per carbon, because more of their length lies behind the barrier-free tips and in the expensive main root.
- **Conductance per carbon.** The median is 14.1 (control) and 11.8 (salt), in ×10⁻⁴ cm³ hPa⁻¹ d⁻¹ per mg C.
  - **Control, by type:** Christmas tree 15.3, Broomstick 14.0, Telephone pole 13.8, Droopy telephone pole 13.9 (Kruskal–Wallis P = 1e-8).
  - **Salt:** the broomstick holds its efficiency (14.4) while the others drop (10.7–12.5).
- **Size accounts for most of the type differences.** In control plants of 25–35 cm total root length, efficiency is 13.5 (B), 14.4 (C), 14.0 (T) and 14.4 (dT), and the differences are not significant (P = 0.11).
- **What does predict efficiency.** Krs beyond cost rises with the share of root length in lateral tips (Spearman 0.51 in control, 0.74 in salt).
- **Pareto front.** Every type reaches the front of most Krs for the carbon spent: in control, 11 C, 6 B, 12 T and 9 dT plants; in salt, 9, 9, 3 and 7.
- **CPlantBox topologies at 30 cm total root length:**

  | | Christmas tree | Broomstick | Droopy telephone pole |
  |---|---|---|---|
  | Cost (µg C) | 575 | 552 | 633 |
  | Krs per mg C | 14.4 | 14.3 | 16.0 |

  - **The droopy telephone pole costs the most but is the most efficient.** A quarter of its cost sits in main-root MP/MM, against 4% in the broomstick, yet its extra tips more than pay for it.
  - **Direction matches the panel.** At equal size the broomstick is again the least efficient. The CPlantBox contrast is sharper than in real size-matched plants, because the simulated types are idealized medians.

## Nitrogen (added 30 November 2026)

**Why a separate currency:** RootSlice gives two separate costs.
- **Carbon** comes from the cortical cell-wall volume.
- **Nitrogen** comes from the cytoplasm and vacuole volumes (protein and nitrate N).

The two do not have to agree, so the analysis is repeated with N as the cost (`Krs_per_N`, `KrsResid_N`, `pareto_eff_N`, `on_front_N`).

**The segments differ more in N than in C.**
- The proximal main root costs 6.2× a lateral tip in N (0.233 vs 0.038 µg mm⁻¹), against 3.1× in C.
- Lateral tips are the cheapest root length in N, not only in C.

**Results** (conductance per mg N in ×10⁻⁴ cm³ hPa⁻¹ d⁻¹ mg⁻¹; panel day):
- **Diminishing returns are a little stronger with N.** The slope of ln Krs on ln N is 0.78 in control (R² 0.78) and 0.83 in salt, against 0.82 and 0.95 for C. Big root systems carry more main-root length, which is N-expensive.
- **Median conductance per mg N:** 507 in control and 395 in salt.
  - **Control, by type:** Christmas tree 547, Broomstick 526, Telephone pole 499, Droopy telephone pole 489 (P = 7e-10).
  - **Salt:** Broomstick 511, Christmas tree 422, Droopy telephone pole 359, Telephone pole 348 (P = 2e-19).
- **Carbon and nitrogen rank plants the same way.** Spearman between Krs per C and Krs per N is 0.96 in control and 0.99 in salt. Both costs scale with cortex volume, so the currency hardly changes which plants come out efficient.
- **Size matters more than type with N too.** In control plants of 25–35 cm total root length, the types do not differ (B 487, C 504, T 520, dT 502; P = 0.51).
- **Lateral tips again predict efficiency, a little more strongly.** Spearman with the lateral-tip share of root length is 0.54 in control and 0.81 in salt (C: 0.51 and 0.74).
- **The CPlantBox topologies at 30 cm keep their order, but the gap shrinks:**

  | Krs per mg N | Christmas tree | Broomstick | Droopy telephone pole |
  |---|---|---|---|
  | Value | 548 | 546 | 583 |
  | Advantage of the droopy telephone pole | +6–7% | | |

  With carbon the droopy telephone pole's advantage was +11–12%. Its extra main-root length costs proportionally more N than C.

**Reading:** for this pipeline, the choice between C and N as the cost of the Pareto model changes magnitudes but barely changes rankings. The cheapest conductance in either currency is young lateral length.

## Caveats
- **N is cortical cytoplasm + vacuole N only;** cell-wall and stele N are not included.
- **Cortex only.** The costs leave out the stele, so the main root's cost is underestimated relative to its share of xylem.
- **Control anatomy for salt plants.** Salt plants use control anatomy and control costs, so salt effects are architectural only.
- **Tip costs.** MT0 uses the MT anatomy's cost. LT cost comes from lateral true-tip sections.
- **Barrier-free tip length.** The tip-zone length (1.5 cm) sets both Krs and how much length counts as cheap tip.
