from mp_api.client import MPRester

ids = ["mp-1222469", "mp-558808", "mp-6340", "mp-542874"]
with MPRester() as mpr:
    docs = mpr.materials.summary.search(
        material_ids=ids,
        fields=["material_id", "formula_pretty", "symmetry", "energy_above_hull", "density"],
    )
for d in sorted(docs, key=lambda x: x.energy_above_hull):
    print(d.material_id, d.formula_pretty, str(d.symmetry.crystal_system), d.symmetry.symbol,
          "hull", round(d.energy_above_hull, 4), "density", round(d.density, 3))
