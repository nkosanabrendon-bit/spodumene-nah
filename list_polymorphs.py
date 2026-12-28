import sys
import pandas as pd
from pymatgen.core import Composition
from mp_api.client import MPRester

formula = Composition(sys.argv[1]).reduced_formula
df = pd.read_csv("all_phases.csv")
rows = df[df["formula"] == formula]
ids = sorted({"-".join(str(e).split("-")[:2]) for e in rows["entry_id"]})
print("Entries for", formula, ":", len(ids))
with MPRester() as mpr:
    docs = mpr.materials.summary.search(
        material_ids=ids,
        fields=["material_id", "symmetry", "energy_above_hull", "density"],
    )
for d in sorted(docs, key=lambda x: x.energy_above_hull):
    print(str(d.material_id), str(d.symmetry.crystal_system), d.symmetry.symbol,
          "hull", round(d.energy_above_hull, 4), "density", round(d.density, 3))
