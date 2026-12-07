# Reference data: sources and licences

These files are vendored unchanged so that the benchmark is reproducible offline.
They are third-party data, not part of open-aquacrop's MIT-licensed code.

## AquaCrop 6.1 (Windows) season outputs and climate files

From the AquaCrop-OSPy repository, <https://github.com/aquacropos/aquacrop>,
`aquacrop/data/`, commit `a1a616f97c8ea6911a9f13bdad838775a5b5841c`
(Apache License 2.0, © the AquaCrop-OSPy authors).

| File | Content |
|---|---|
| `tunis_climate.txt` | Daily Tmin, Tmax, rain, ETo, Tunis 1979-2002 (FAO AquaCrop example climate) |
| `brussels_climate.txt` | Daily Tmin, Tmax, rain, ETo, Brussels 1976-2005 (FAO AquaCrop example climate) |
| `tunis_test_1_windows.OUT` | AquaCrop 6.1 season output, Training Handbook Ex. 7.1, local Tunis soil |
| `tunis_test_1_SandyLoam_windows.OUT` | Ex. 7.1 on the default sandy loam |
| `tunis_test_2_long_windows.OUT` | Ex. 7.2, long-cycle local wheat variety |
| `tunis_test_3_30taw_windows.OUT` | Ex. 7.3, initial soil water 30 % TAW |
| `tunis_test_6_windows.OUT` | Ex. 7.6, sown 1 December, net irrigation requirement |
| `potato_windows.OUT` | Ex. 9.1, potato, Brussels, loam |
| `champion_climate.txt` | Daily Tmin, Tmax, rain, ETo, Champion (Nebraska) 1982-2018 (AquaCrop-OSPy example climate) |
| `hyderabad_climate.txt` | Daily Tmin, Tmax, rain, ETo, Hyderabad 2000-2010 (AquaCrop-OSPy example climate) |

The run set-ups (soil, initial conditions, sowing dates, irrigation) follow the
AquaCrop-OSPy comparison notebook `docs/notebooks/05_comparison.ipynb`, which
reproduces these FAO AquaCrop Training Handbook exercises.

`crops.json` holds the FAO default crop parameters (`WheatGDD`, `PotatoLocalGDD`, `MaizeGDD`, `SorghumGDD`)
as transcribed in AquaCrop-OSPy `aquacrop/entities/crops/crop_params.py` (same
commit and licence).

## AquaCrop v7.3 test case (`ottawa_v7/`)

From the official open-source AquaCrop repository of KU Leuven, endorsed by FAO,
<https://github.com/KUL-RSDA/AquaCrop>, `testcase/DATA` and `testcase/OUTP_REF`,
commit `0e653273fff32fdba01c4555a5f6e21adc707094`
(BSD 3-Clause licence, © 2026 KU Leuven).

`OttawaPRMday.OUT` and `OttawaPRMseason.OUT` are the reference outputs that KU
Leuven ships for verifying the AquaCrop executable; the other files are the
inputs of that run (Ottawa 2014-2016 seeded alfalfa).

## AquaCrop v7 daily references (`aquacrop_v7/`)

Generated for this repository by running the official open-source AquaCrop
(<https://github.com/KUL-RSDA/AquaCrop>, commit
`0e653273fff32fdba01c4555a5f6e21adc707094`, BSD 3-Clause licence, © KU Leuven)
with `benchmarks/aquacrop_v7/run_reference.sh`, on the climates and FAO crop
parameters listed above. `*PRMseason.OUT` are AquaCrop's season outputs unchanged;
`*_day.csv.gz` hold selected columns of its daily output (`PRMday.OUT`).
