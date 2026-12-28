import pandas as pd
from pymatgen.core import Composition
from pymatgen.analysis.phase_diagram import PhaseDiagram

ELEMENTS = ["Li", "Na", "Al", "Si", "O", "H"]
KEY_FORMULAS = ["LiAlSi2O6", "LiOH", "NaOH", "Li2SiO3", "Na2SiO3", "LiNaSiO4",
                "Li3NaSiO4", "NaAlSiO4", "Na8Al6Si6O24", "Li2O", "Na2O", "H2O"]

# pymatgen writes formulas in its own style (for example LiAl(SiO3)2), so compare by composition
KEY_NAMES = {Composition(f).reduced_formula: f for f in KEY_FORMULAS}


def analyze(entries):
    pd_ = PhaseDiagram(entries)
    rows = []
    for e in entries:
        rows.append({
            "formula": e.composition.reduced_formula,
            "common_name": KEY_NAMES.get(e.composition.reduced_formula, ""),
            "n_elements": len(e.composition.elements),
            "formation_energy_eV_per_atom": round(pd_.get_form_energy_per_atom(e), 4),
            "energy_above_hull_eV_per_atom": round(pd_.get_e_above_hull(e), 4),
            "entry_id": getattr(e, "entry_id", ""),
        })
    df = pd.DataFrame(rows).sort_values(["formula", "energy_above_hull_eV_per_atom"])
    return df


def main():
    from mp_api.client import MPRester
    with MPRester() as mpr:
        entries = mpr.get_entries_in_chemsys(ELEMENTS)
    print("Entries downloaded:", len(entries))
    df = analyze(entries)
    df.to_csv("all_phases.csv", index=False)

    stable = df[df["energy_above_hull_eV_per_atom"] <= 0.0001]
    stable = stable[stable["n_elements"] > 1].drop_duplicates("formula")
    stable.to_csv("stable_phases.csv", index=False)
    print("Stable compounds (on the hull):", len(stable))

    best = df.drop_duplicates("formula")
    key = best[best["common_name"] != ""]
    print()
    print("Key phases (lowest energy entry for each formula):")
    print(key[["common_name", "formula", "formation_energy_eV_per_atom", "energy_above_hull_eV_per_atom"]].to_string(index=False))
    found = set(key["common_name"])
    missing = [f for f in KEY_FORMULAS if f not in found]
    if missing:
        print()
        print("Not found in this system:", missing)
    print()
    print("Saved all_phases.csv and stable_phases.csv")


if __name__ == "__main__":
    main()
