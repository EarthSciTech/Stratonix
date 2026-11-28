# Utah FORGE well 58-32: data for the 1D MEM example

These files feed `examples/forge_58-32_mem.yaml` (release 2026.5, STX-TN-18 section 15). They are
subsets of public data from the U.S. Department of Energy Geothermal Data Repository (GDR),
published under the Creative Commons Attribution 4.0 licence
(<https://creativecommons.org/licenses/by/4.0/>).

## Sources

- **Logs and survey.** Energy and Geoscience Institute at the University of Utah (2018). *Utah
  FORGE: Well Data for Student Competition.* GDR submission 1111, DOI
  [10.15121/1495406](https://doi.org/10.15121/1495406). Files `58-32_main.las` and
  `58-32_sonic.las` (Schlumberger, logged September 2017), and the well path of the site earth
  model.
- **Stress analysis.** Energy and Geoscience Institute at the University of Utah (2018). *Utah
  FORGE: Stress Logging Data.* GDR submission 1032, DOI
  [10.15121/1452760](https://doi.org/10.15121/1452760). File `58-32 stress logging data.xlsx`,
  sheet `logging`.
- **Interpretation used in the description.** Handwerger, D.A., McLennan, J.D. (2019). Wireline log
  and borehole image interpretation for FORGE well 58-32, Beaver County, Utah, and integration with
  core data. Utah Geological Survey Miscellaneous Publication 169-M: the DFIT minimum stress
  gradient (about 0.62 psi/ft), SHmax at N26E from drilling-induced fractures, and the top of the
  crystalline rock at about 3176 ft MD.

## Files and what was changed

| File | Content | Changes |
|---|---|---|
| `58-32_main_10ft.las` | DEPT, RHOZ, GR, HCAL, NPHI, AT90, GDEV from `58-32_main.las` | curves selected; every 20th sample kept (10 ft steps from 10.5 ft); values rounded; header reduced to the items used |
| `58-32_sonic_10ft.las` | DEPT, DTCO, DTSM, PR from `58-32_sonic.las` | as above, 2150.5 to 7520.5 ft (the constant samples at the bottom of the file left out) |
| `58-32_survey.csv` | MD (m), inclination and azimuth (deg) | dip from horizontal converted to inclination; one station added at 2307.5 m at the direction of the station above it, so the path reaches the deepest log sample |
| `58-32_published_stress_profile.csv` | MD (ft), SHmax, Shmin, Sv (psi) | every 40th row (20 ft) of the sheet; rounded to 1 psi; 15 rows that the extraction lost are left out |

No value was otherwise altered. Depths are measured from the kelly bushing (5557.5 ft above sea
level; ground 5536 ft). The casing shoe is at about 2175 ft: the density above it reads through
casing and the MEM treats it as missing. The drilling fluid of the logging run was a water-based mud
of 8.6 lb/gal (log header).

## Values taken from the sources into the description

- Reservoir pressure 3200 psi at 7427 ft MD (hydrostatic), Shmin 0.62 psi/ft and SHmax
  0.77 psi/ft at 7419 ft TVD, as used in the published stress analysis.
- SHmax azimuth 26 deg (N26E).

## Values that are assumed

The granitoid's unconfined compressive strength (150 MPa) and friction angle (50 deg), the basin
fill's friction angle (30 deg), Biot's coefficient (1) and the static-to-dynamic conversion (Eissa
and Kazi 1988) are labelled `assumed` in the description. The 58-32 core tests (GDR submission
1162) would replace the first two.

The published profile itself exceeds the frictional limit for a friction coefficient of 0.85 at
about a quarter of its depths in the granitoid (a near-critical normal-faulting state); the example
allows 15 % of the MEM's samples beyond that limit in check C41 and says why.
