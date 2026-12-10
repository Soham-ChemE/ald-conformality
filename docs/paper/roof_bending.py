"""Can stress in the deposited film bend the roof of the channel enough to change the front? Orders of magnitude.

Roof: polysilicon membrane, about 1.5 um thick (Danilenko 2023: 1590-1610 nm; Ikonen 2026: 1464 +- 8 nm), on pillars 49 um apart
in a hexagonal array (PillarHall-3 layout v1b). Film: ALD Al2O3 at 300 C, residual stress 180-230 MPa tensile (Ylivaara 2014, 2022).
ALD coats the top of the roof everywhere and its underside as far as the film has penetrated. Where both faces carry the same film
the bending moments cancel and only an in-plane tension remains; beyond the front the top alone is coated. A uniform one-face film on
a periodically supported plate gives a uniform moment and no deflection (as a clamped beam under a uniform thermal gradient stays
straight), so the roof can deflect only where the coating of the underside ends: at the front, where the eigencurvature steps from
0 to the Stoney value kappa. A moment step D kappa on a continuous beam over supports a apart deflects the adjacent spans by between
kappa a^2/216 (step at mid-span, clamped ends) and kappa a^2/39 (step at a support, continuous beam), of alternating sign and
confined to about one pillar spacing either side of the front.
  .venv/bin/python docs/paper/roof_bending.py   -> figures/roof_bending.csv
"""
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; E, NU, A, GAP = 169e9, 0.22, 49e-6, 500e-9; rows = []
for h in (1.46e-6, 1.6e-6):
    for sigma in (115e6, 180e6, 230e6):
        for tf in (26e-9, 55e-9, 99e-9):
            D = E * h ** 3 / (12 * (1 - NU ** 2))                       # flexural rigidity, N m
            kappa = 6 * sigma * tf * (1 - NU) / (E * h ** 2)             # Stoney curvature of a free plate with the film on ONE face, 1/m
            lo, hi = kappa * A ** 2 / 216, kappa * A ** 2 / 39          # deflection next to the front: moment step at mid-span (clamped) to step at a support (continuous beam)
            N = 2 * sigma * tf                                           # tension with the film on BOTH faces, N/m
            # tension stiffens the plate: relative change of a sag of wavelength A is N (A/2pi)^2 / D
            stiffen = N * (A / (2 * np.pi)) ** 2 / D
            rows.append(dict(roof_um=h * 1e6, film_stress_MPa=sigma / 1e6, film_nm=tf * 1e9, rigidity_Nm=float(f"{D:.3g}"), curvature_one_face_per_m=round(kappa, 1), deflection_at_front_nm_low=round(lo * 1e9, 1), deflection_at_front_nm_high=round(hi * 1e9, 1), high_over_gap=round(hi / GAP, 3),
                             net_moment_where_both_faces_coated=0.0, tension_both_faces_N_per_m=round(N, 1), relative_stiffening_by_tension=round(stiffen, 3), change_of_25nm_presag_nm=round(-25 * stiffen / (1 + stiffen), 2)))
R = pd.DataFrame(rows); R.to_csv(ROOT / "figures/roof_bending.csv", index=False); pd.set_option("display.width", 250); print(R.to_string(index=False))
