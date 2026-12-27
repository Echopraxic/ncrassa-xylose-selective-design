"""Stdlib-only (run with python -I): sanitise Carrillo et al. 2020 Additional File 1 phenotypes."""
import csv, re, sys
src, dst = sys.argv[1], sys.argv[2]
rows = list(csv.reader(open(src, encoding="utf-8")))
hdr_i = next(i for i, r in enumerate(rows) if r and r[0].strip() == "NCU Number")
hdr = [h.strip() for h in rows[hdr_i]]
def num(x):
    x = x.strip()
    try: return float(x)
    except ValueError: return ""
out = []
ncu_re = re.compile(r"^NCU\d{5}$")
for r in rows[hdr_i + 1:]:
    if not r or not ncu_re.match(r[0].strip()): continue
    d = dict(zip(hdr, r))
    out.append({"ncu": r[0].strip(), "name": re.sub(r"[^A-Za-z0-9_.-]", "", d.get("Consolidated Gene Names", ""))[:20],
                "growth_raw": d.get("Basal hyphae growth rate (mm/day)", "").strip()[:20],
                "growth_mm_day": num(d.get("Basal hyphae growth rate (mm/day)", "")),
                "aerial_mm": num(d.get("Aerial hyphae height (total mm)", "")),
                "conidia": re.sub(r"[^A-Za-z ]", "", d.get("Conidia Number", ""))[:24]})
with open(dst, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
print("rows", len(out), "| header seen:", [h[:30] for h in hdr[:6]])
print("numeric growth:", sum(1 for o in out if o["growth_mm_day"] != ""), "| non-numeric growth entries:",
      sorted({o["growth_raw"] for o in out if o["growth_mm_day"] == ""})[:12])
