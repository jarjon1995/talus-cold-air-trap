import json
from offset_constraint import one, MAAT

# Does the ANNUAL SWING carry the 3->7 C spread that head and Cd cannot?
# Exact-degeneracy check first: offset must be a function of Cd*sqrt(head) alone.
print("Exact degeneracy check (same Cd*sqrt(head) => same offset?)")
for cd, hd in ((0.01, 100.0), (0.10, 1.0), (0.03, 100.0), (0.30, 1.0)):
    t, su, fo, vm = one(MAAT, 12.0, hd, cd)
    print(f"  Cd {cd:5.2f} head {hd:6.1f} m  product {cd*hd**0.5:6.4f}  offset {MAAT-t:+.4f}")

print(f"\nOffset vs annual amplitude at MAAT {MAAT}, Cd 0.1, head 20 m (a real talus spacing):")
rows = []
for ampl in (4.0, 6.0, 8.0, 10.0, 12.0, 16.0, 20.0):
    t, su, fo, vm = one(MAAT, ampl, 20.0, 0.1)
    rows.append({"ampl": ampl, "off": MAAT - t, "ann": t, "sum": su, "gate": fo})
    print(f"  ampl {ampl:5.1f} C  cavity {t:6.2f} C  offset {MAAT-t:+6.2f} C  summer {su:6.2f} C  gate {fo*100:5.2f}%")
json.dump(rows, open("ampl_offset.json", "w"), indent=1)
