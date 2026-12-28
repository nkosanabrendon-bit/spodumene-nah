# Spodumene and NaOH: a first computational look

A learning and analysis project on alkaline (sodium hydroxide) processing of spodumene, a lithium ore. The alkaline route is already published and partly patented, so this project does not claim a new process. It asks a smaller question: which solids are stable in the Li-Na-Al-Si-O-H system, and do the main reactions give off energy in a simple DFT picture?

Data: Materials Project (computed DFT energies, not lab measurements). The API key is read from the MP_API_KEY environment variable and is never stored in this repo.

## What was done
1. naoh_phases.py downloads every phase in the Li-Na-Al-Si-O-H system (1,071 entries) and computes formation energy and energy above the hull. Output: all_phases.csv, stable_phases.csv. 54 compounds are stable.
2. spodumene_check.py, check_entries.py and list_polymorphs.py check which crystal form each Materials Project entry is.
3. reactions.py computes reaction energies for spodumene + NaOH, and shows how much the choice of crystal form matters. Output: reaction_energies_by_form.csv.
4. papers_table.csv is a template for results from published papers. It is NOT filled in yet and nothing in it is verified.

## Results

Spodumene (LiAlSi2O6) has four entries in the data:

| Entry | Crystal | Energy above hull (eV per atom) | Density |
|---|---|---|---|
| mp-1222469 | Orthorhombic C222 | 0.0016 | 2.31 |
| mp-558808 | Triclinic P1 | 0.0245 | 2.004 |
| mp-6340 | Monoclinic C2/c | 0.0346 | 3.071 |
| mp-542874 | Monoclinic P2_1/c | 0.0376 | 3.112 |

mp-6340 is used as alpha-spodumene (monoclinic C2/c, density near 3.1). The lowest-energy entry is not the natural rock.

Reaction energies (eV per spodumene, negative means energy is released), using mp-6340 for spodumene, mp-23891 (orthorhombic Cmcm) for NaOH, and the nepheline-type mp-1198056 for NaAlSiO4:

| Reaction | Energy | Range over four NaAlSiO4 forms |
|---|---|---|
| A: spodumene + 3 NaOH -> LiOH + NaAlSiO4 + Na2SiO3 + H2O | -1.647 | -1.749 to -1.647 |
| B: spodumene + 2 NaOH -> 0.5 Li2SiO3 + NaAlSiO4 + 0.5 Na2SiO3 + H2O | -1.487 | -1.588 to -1.487 |
| C: spodumene + 2.667 NaOH -> 0.333 Li3NaSiO4 + NaAlSiO4 + 0.667 Na2SiO3 + 1.333 H2O | -1.675 | -1.776 to -1.675 |

All three release energy. The choice of NaAlSiO4 form moves each result by about 0.1 eV. A, B and C are too close to rank.

## Lessons
- The lowest-energy entry in a database is not always the real material. Check the crystal structure and density.
- One formula can have many crystal forms with different energies. Report the range when the form is uncertain.

## Honest limits
- These are 0 K DFT numbers with no water, no solution and no entropy. They show what is energetically possible, not what happens in hot, strong NaOH, and not how fast.
- The three reactions were chosen by hand. They are examples, not a full list.
- The Materials Project may not contain every solid reported in the papers (for example, LiNaSiO4 was not found, and hydrated sodalite or cancrinite type phases are not modeled).
- Water is modeled as ice in the data used here.
- Comparison with published experiments has not been done yet.

## Next
Fill papers_table.csv from the real papers, compare the solids they report with this map, and add any missing phases.

## How to run
Python with pymatgen, mp-api and pandas. Set MP_API_KEY, then run: python3 naoh_phases.py, then python3 reactions.py.
