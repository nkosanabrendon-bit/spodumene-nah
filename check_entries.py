import pandas as pd
from pymatgen.core import Composition
from mp_api.client import MPRester

KEY = ["LiOH", "NaOH", "Li2SiO3", "Na2SiO3", "NaAlSiO4", "Li3NaSiO4", "H2O"]
df = pd.read_csv("all_phases.csv")
best = df.sort_values("formation_energy_eV_per_atom").drop_duplicates("formula")
want = {}
for f in KEY:
    row = best[best["formula"] == Composition(f).reduced_formula]
    if len(row):
        want["-".join(str(row.iloc[0]["entry_id"]).split("-")[:2])] = f
with MPRester() as mpr:
    docs = mpr.materials.summary.search(
        material_ids=list(want),
        fields=["material_id", "formula_pretty", "symmetry", "energy_above_hull", "density"],
    )
for d in sorted(docs, key=lambda x: want[str(x.material_id)]):
    print(want[str(d.material_id)], str(d.material_id), str(d.symmetry.crystal_system), d.symmetry.symbol,
          "hull", round(d.energy_above_hull, 4), "density", round(d.density, 3))
