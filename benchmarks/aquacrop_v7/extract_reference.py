#!/usr/bin/env python3
"""
Condense AquaCrop daily output (``<case>PRMday.OUT``) into the compact gzipped CSV
files that the benchmark reads (``benchmarks/fao/reference/aquacrop_v7/``).

    python3 benchmarks/aquacrop_v7/extract_reference.py OUTP_DIR DEST_DIR

Keeps, for every simulated day of every run: date, crop stage, water-balance
fluxes, canopy cover, root depth, biomass, HI, yield, profile and root-zone water,
and the water content of each soil compartment (vol %). The compartment mid-point
depths (m) are written in the first comment line. Season files are copied as-is.
"""

import csv
import gzip
import os
import re
import shutil
import sys

KEEP = ["Run", "Day", "Month", "Year", "DAP", "Stage", "WC_profile", "Rain", "Irri", "Infilt", "RO",
        "Drain", "E", "Tr", "GD", "Z", "StExp", "StSto", "StSen", "CC", "Kc(Tr)", "Trx", "Biomass", "HI",
        "Y(dry)", "Wr", "Wr(FC)", "Wr(PWP)", "Rain_in", "ETo", "Tmin", "Tmax", "CO2"]


def parse_day_file(path):
    rows, depths, header = [], None, None
    run = 0
    with open(path, encoding="latin-1") as f:
        for line in f:
            s = line.strip()
            if s.startswith("Run:"):
                run = int(s.split()[1])
                continue
            if s.startswith("Day Month"):
                fixed = re.sub(r"\b(WC|ECe) (\d)\b", r"\g<1>0\2", s)
                header = fixed.split()
                continue
            tok = s.split()
            if header and tok and not tok[0][0].isdigit() and depths is None and tok[0] == "mm":
                nums = [t for t in tok if re.fullmatch(r"\d+\.\d+", t)]
                depths = nums
                continue
            if not header or len(tok) != len(header) or not tok[0].isdigit():
                continue
            seen = {}
            rec = {"Run": run}
            for h, v in zip(header, tok):
                n = seen.get(h, 0)
                seen[h] = n + 1
                key = h
                if h.startswith("WC(") and n == 0:
                    key = "WC_profile"
                elif h == "Wr" and n == 0:
                    key = "Wr"
                elif h == "Rain" and n == 1:
                    key = "Rain_in"
                elif n > 0:
                    continue  # duplicated columns (Trx, Tr, Z, ...) keep their first occurrence
                rec[key] = v
            rows.append(rec)
    wc_cols = sorted(k for k in header if re.fullmatch(r"WC\d\d", k))
    return rows, depths, wc_cols


def main(outp, dest):
    os.makedirs(dest, exist_ok=True)
    for name in sorted(os.listdir(outp)):
        if name.endswith("PRMday.OUT"):
            case = name[: -len("PRMday.OUT")]
            rows, depths, wc_cols = parse_day_file(os.path.join(outp, name))
            with gzip.open(os.path.join(dest, case + "_day.csv.gz"), "wt", newline="") as g:
                g.write("# AquaCrop v7 daily output (KU Leuven / FAO open-source build), condensed; "
                        "compartment mid-point depths m: " + " ".join(depths[: len(wc_cols)]) + "\n")
                w = csv.writer(g)
                cols = KEEP + wc_cols
                w.writerow(cols)
                for r in rows:
                    w.writerow([r.get(c, "") for c in cols])
            print(case, len(rows), "days")
        elif name.endswith("PRMseason.OUT"):
            shutil.copy(os.path.join(outp, name), os.path.join(dest, name))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
