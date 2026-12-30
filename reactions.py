import pandas as pd
from pymatgen.core import Composition
from pymatgen.analysis.reaction_calculator import Reaction, ReactionError

EV_TO_KJ_PER_MOL = 96.485

# Choices (Materials Project ids). Check each against the papers.
SPODUMENE = "mp-6340"      # monoclinic C2/c, matches natural alpha-spodumene
NAOH = "mp-23891"          # orthorhombic Cmcm, ordinary solid NaOH
NAALSIO4_MAIN = "mp-1198056"   # hexagonal P6_3, nepheline type
NAALSIO4_OPTIONS = {"mp-560334": "orthorhombic Pca2_1 (lowest energy)", "mp-667374": "hexagonal P6_1",
                    "mp-8351": "cubic P2_13", "mp-1198056": "hexagonal P6_3 (nepheline type)"}

df = pd.read_csv("all_phases.csv")
df["mid"] = df["entry_id"].astype(str).str.split("-").str[:2].str.join("-")
best = df.sort_values("formation_energy_eV_per_atom").drop_duplicates("formula")
BASE = {row.formula: (row.formation_energy_eV_per_atom, row.mid) for row in best.itertuples()}


def pick(formula, mid):
    row = df[(df["formula"] == formula) & (df["mid"] == mid)]
    if len(row) == 0:
        raise SystemExit("Entry " + mid + " not found for " + formula)
    r = row.sort_values("formation_energy_eV_per_atom").iloc[0]
    return (r["formation_energy_eV_per_atom"], mid)


REACTIONS = {
    "A: spodumene + NaOH -> LiOH + NaAlSiO4 + Na2SiO3 + water": (["LiAlSi2O6", "NaOH"], ["LiOH", "NaAlSiO4", "Na2SiO3", "H2O"]),
    "B: spodumene + NaOH -> Li2SiO3 + NaAlSiO4 + Na2SiO3 + water": (["LiAlSi2O6", "NaOH"], ["Li2SiO3", "NaAlSiO4", "Na2SiO3", "H2O"]),
    "C: spodumene + NaOH -> Li3NaSiO4 + NaAlSiO4 + Na2SiO3 + water": (["LiAlSi2O6", "NaOH"], ["Li3NaSiO4", "NaAlSiO4", "Na2SiO3", "H2O"]),
    "D: spodumene + NaOH -> Li2SiO3 + hydroxysodalite + Na2SiO3 + water": (["LiAlSi2O6", "NaOH"], ["Li2SiO3", "Na4Al3Si3HO13", "Na2SiO3", "H2O"]),
}


def run(naalsio4_id):
    fe = dict(BASE)
    fe["LiAl(SiO3)2"] = pick("LiAl(SiO3)2", SPODUMENE)
    fe["NaHO"] = pick("NaHO", NAOH)
    fe["NaAlSiO4"] = pick("NaAlSiO4", naalsio4_id)
    out = {}
    for name, (left, right) in REACTIONS.items():
        rxn = Reaction([Composition(x) for x in left], [Composition(x) for x in right])
        rxn.normalize_to(Composition("LiAlSi2O6"), 1)
        total = 0.0
        for comp, coeff in zip(rxn.all_comp, rxn.coeffs):
            total += coeff * fe[comp.reduced_formula][0] * comp.num_atoms
        out[name] = (str(rxn), total)
    return out


main = run(NAALSIO4_MAIN)
print("MAIN CHOICE: spodumene", SPODUMENE, "| NaOH", NAOH, "| NaAlSiO4", NAALSIO4_MAIN)
for name, (eq, e) in main.items():
    print(name)
    print("   ", eq)
    print("    energy:", round(e, 3), "eV per spodumene,", round(e * EV_TO_KJ_PER_MOL, 1), "kJ/mol")

print()
print("HOW MUCH THE NaAlSiO4 CHOICE MATTERS (eV per spodumene):")
rows = []
for mid, label in NAALSIO4_OPTIONS.items():
    res = run(mid)
    line = {"NaAlSiO4_entry": mid, "form": label}
    for name, (eq, e) in res.items():
        line[name[0]] = round(e, 3)
    rows.append(line)
table = pd.DataFrame(rows)
print(table.to_string(index=False))
for col in ["A", "B", "C"]:
    print("Reaction", col, "range:", round(table[col].min(), 3), "to", round(table[col].max(), 3),
          "(spread", round(table[col].max() - table[col].min(), 3), "eV)")
table.to_csv("reaction_energies_by_form.csv", index=False)
print()
print("Negative = energetically favorable in this simple 0 K DFT picture. Saved reaction_energies_by_form.csv")
