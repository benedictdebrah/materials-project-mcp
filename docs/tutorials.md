# Tutorials

Five research questions, with real answers from Materials Project database 2026.09.28. Your assistant's wording will
differ, and values can change in later database versions. Tables are shortened.

- [Replace a toxic element](#1-replace-a-toxic-element)
- [Compare battery cathodes](#2-compare-battery-cathodes)
- [Plan and check a synthesis](#3-plan-and-check-a-synthesis)
- [Predict what happens in water](#4-predict-what-happens-in-water)
- [Find out what is in a powder](#5-find-out-what-is-in-a-powder)

## 1. Replace a toxic element

> I use CsPbBr3 but need to avoid lead. What could replace it, with a computed band gap between 0.8 and 2 eV? Compare the
> best options with the original.

The assistant finds CsPbBr3 (mp-567629), then uses `find_alternatives`:

| Formula | ID | Space group | Band gap (eV) | Energy above hull (eV/atom) | Seen experimentally |
|---|---|---|---|---|---|
| CsPbBr3 (original) | mp-567629 | Pnma | 2.01 | 0.005 | yes |
| CsSnBr3 | mp-1247749 | Pnma | 1.01 | 0.000 | no |
| CsEuBr3 | mp-638685 | Pnma | 1.04 | 0.000 | yes |
| CsGeBr3 | mp-1068340 | R3m | 1.20 | 0.000 | yes |
| CsHgBr3 | mp-1194175 | C2/c | 1.89 | 0.003 | yes |

It then compares CsSnBr3 and CsGeBr3 with the original using `compare_materials`, which adds this warning:

> The band gaps come from different methods (GGA, r2SCAN). Do not compare them directly.

**What to take from this**
- The tool does not know what is toxic. It lists CsHgBr3, so also tell it to avoid mercury.
- "Seen experimentally: no" is about this exact structure. CsSnBr3 may be known in another one, so check the literature.
- The CsSnBr3 gap was computed with another method, so you cannot conclude that it is smaller than that of CsGeBr3.
- Zero energy above hull does not mean stable in air. Oxygen and moisture are not included.

## 2. Compare battery cathodes

> Compare LiFePO4, LiCoO2 and LiMn2O4 as lithium battery cathodes.

The assistant finds each material, then uses `get_insertion_electrodes`:

| Material | ID | Average voltage (V) | Capacity (mAh/g) | Energy (Wh/kg) | Volume change |
|---|---|---|---|---|---|
| LiFePO4 | mp-19017 | 3.50 | 170 | 594 | 6.4% |
| LiCoO2 | mp-22526 | 3.79 | 274 | 1038 | 3.6% |
| LiMn2O4 | mp-1272804 | 2.17 | 413 | 895 | 21.6% |

LiMn2O4 looks poor until you ask for the voltage steps:

| From | To | Voltage (V) | Capacity (mAh/g) |
|---|---|---|---|
| MnO2 | LiMn2O4 | 3.84 | 148 |
| LiMn2O4 | LiMnO2 | 2.79 | 143 |
| LiMnO2 | Li5Mn4O8 | 0.48 | 70 |
| Li5Mn4O8 | Li3Mn2O4 | -0.73 | 69 |

**What to take from this**
- The LiMn2O4 row averages over more lithium than a real cell uses. Only the first step, 3.84 V and 148 mAh/g, is a fair
  comparison with the other two.
- Capacities are theoretical. LiCoO2 is not normally charged until all lithium is removed, so its usable capacity is
  much lower than 274 mAh/g.
- Rate, cycle life, safety and cost are not in this data.

## 3. Plan and check a synthesis

> How do people make LiFePO4? Which XRD peaks would show that it worked, and which would show leftover Fe2O3?

`get_synthesis_recipes` finds at least 100 published recipes. The most detailed one uses FeC2O4·2H2O, LiH2PO4 and sugar:
mill for 15 h, dry at 100 °C, heat at 350 °C for 3 h in argon, mill again, then heat at 650 °C for 10 h in argon
([source](https://doi.org/10.1016/j.electacta.2011.02.118)).

`get_diffraction_patterns` then gives the strongest peaks for Cu Kα1 radiation, below 40°:

| Phase | ID | 2θ (°) and relative intensity |
|---|---|---|
| LiFePO4 | mp-19017 | 20.95 (59%), 25.76 (78%), 29.91 (66%), 35.90 (100%) |
| Fe2O3 | mp-19770 | 23.94 (30%), 32.98 (100%), 35.22 (77%) |

**What to take from this**
- Look for Fe2O3 near 33°. Its second peak at 35.2° is close to the strongest LiFePO4 peak.
- LiFePO4 has a weaker peak at 32.5° (29%), so a small bump near 33° is not proof of Fe2O3 on its own.
- Computed peaks are shifted because the computed lattice is slightly off. Compare the pattern of peaks, not single
  positions.
- Recipes are extracted from papers by software. Read the paper, and check the hazards, before you follow one.

## 4. Predict what happens in water

> Is iron stable in water at pH 7 and 0 V? What forms instead?

`get_pourbaix_diagram` answers Fe2O3, a solid, and draws the whole diagram. The orange circle marks the conditions you
asked about:

![Pourbaix diagram of iron, with a circle at pH 7 and 0 V in the Fe2O3 region](pourbaix-iron.png)

At pH 2 and 0 V the answer changes to dissolved Fe²⁺.

**What to take from this**
- The potential is against the standard hydrogen electrode (SHE). Convert yours first if you measured against another
  reference.
- This is equilibrium. It says what should form, not how fast, and a dense oxide layer can protect the metal.

## 5. Find out what is in a powder

This needs the [optional extra](phase-identification.md#set-it-up). The pattern is
[in this repository](../tests/data/zno-in2o3.xrdml), so you can repeat it.

> The pattern in /home/me/zno-in2o3.xrdml is from a powder made in air. It can contain Zn, In and O. Which phases are in it?

The assistant uses `identify_phases` and answers in about half a minute:

| Formula | Space group | ID | Estimated amount |
|---|---|---|---|
| In2O3 | Ia-3 | mp-22598 | 56 wt% |
| ZnO | P6_3mc | mp-2133 | 44 wt% |

![Measured and fitted pattern of a ZnO and In2O3 powder](phases-zno-in2o3.png)

**What to take from this**
- Both phases are right. The powder was weighed as 60% In2O3 and 40% ZnO, so the amounts are 4 percentage points off.
- The difference line at the bottom is nearly flat, so little is left unexplained.
- This is an easy case with two phases. Read [how it was tested](phase-identification.md#how-we-tested-it) before you rely on
  an answer for a harder sample.

## Get better answers

- **Name the polymorph.** "Anatase TiO2" or "TiO2, space group I4_1/amd" avoids mix-ups.
- **Ask for IDs.** "Give the material ID for every value" lets you check each one on materialsproject.org.
- **Attach a guide.** Your assistant can attach `materials://guide/accuracy`, which is the
  [accuracy page](accuracy.md).
- **Use a ready-made prompt.** `analyse_material`, `find_material_for`, `replace_material` and `plan_synthesis` start a
  complete study.
- **Save the work.** "Export this as a notebook" gives colleagues a file that repeats every step without an AI.
- **Cite it.** Ask how to cite each material, and attach `materials://database` for the database version.
