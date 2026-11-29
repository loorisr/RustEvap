#!/usr/bin/env python3
"""Génère un `table.evp` EVAP pour un fluide pur avec CoolProp.

Usage :
    python3 tools/gen_evp.py R410A data/fluids/R410A.evp
    python3 tools/gen_evp.py R134a data/fluids/R134a.evp

Le format reproduit celui de `TABLE/table.evp` : 50 pressions, 50 nœuds
d'enthalpie, 26 valeurs par nœud + les deux colonnes de saturation.
CoolProp n'est utilisé qu'à la génération ; le moteur Rust lit ensuite le
fichier texte.
"""
import sys
import CoolProp.CoolProp as CP

NP = 50
NH = 50
T_MIN_C = -50.0
T_MAX_C = 60.0


def sat(fluid, p, q):
    return {
        "t": CP.PropsSI("T", "P", p, "Q", q, fluid),
        "h": CP.PropsSI("H", "P", p, "Q", q, fluid),
        "rho": CP.PropsSI("D", "P", p, "Q", q, fluid),
        "mu": CP.PropsSI("VISCOSITY", "P", p, "Q", q, fluid),
        "k": CP.PropsSI("CONDUCTIVITY", "P", p, "Q", q, fluid),
    }


def props(fluid, p, h):
    return {
        "t": CP.PropsSI("T", "P", p, "H", h, fluid),
        "rho": CP.PropsSI("D", "P", p, "H", h, fluid),
        "mu": CP.PropsSI("VISCOSITY", "P", p, "H", h, fluid),
        "k": CP.PropsSI("CONDUCTIVITY", "P", p, "H", h, fluid),
    }


def vmol(fluid, rho):
    return CP.PropsSI("M", fluid) / rho * 1000.0  # L/mol


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    fluid, path = sys.argv[1], sys.argv[2]
    mm = CP.PropsSI("M", fluid)
    pmin = CP.PropsSI("P", "T", T_MIN_C + 273.15, "Q", 0, fluid) / 1000.0
    pmax = CP.PropsSI("P", "T", T_MAX_C + 273.15, "Q", 0, fluid) / 1000.0
    dp = (pmax - pmin) / (NP - 1)
    hmin = sat(fluid, pmin * 1e3, 0)["h"] * mm
    hmax = CP.PropsSI("H", "P", pmin * 1e3, "T", T_MAX_C + 273.15, fluid) * mm
    dh = (hmax - hmin) / (NH - 1)
    t_pmin = CP.PropsSI("T", "P", pmin * 1e3, "Q", 0, fluid)
    t_pmax = CP.PropsSI("T", "P", pmax * 1e3, "Q", 0, fluid)

    out = []
    out.append(f"{fluid}.ev")
    out.append(fluid)
    out.append("    1")
    out.append("    0     0     0     0     0")
    for _ in range(11):
        out.append(" " + " ".join(["0.1000000000000000D+01"] + ["0.0000000000000000D+00"] * 4))
    out.append(
        f" {pmax:.16E} {pmin:.16E} {dp:.16E} {t_pmax:.16E} {t_pmin:.16E} {NP}"
    )
    out.append(f" {hmin:.16E} {hmax:.16E} {dh:.16E} {NH}")
    out.append(f" {NH + 1} {NH + 2}")
    out.append(" 1 C")

    t_lo = T_MIN_C + 273.15
    t_hi = T_MAX_C + 273.15
    for i in range(NP):
        p = (pmin + i * dp) * 1e3
        sl = sat(fluid, p, 0)
        sv = sat(fluid, p, 1)
        hl = sl["h"] * mm
        hv = sv["h"] * mm
        vl = vmol(fluid, sl["rho"])
        vv = vmol(fluid, sv["rho"])
        for j in range(NH):
            h = hmin + j * dh
            x = (h - hl) / (hv - hl)
            if h < hl:
                pr = props(fluid, p, h / mm)
                t, vliq, vvap = pr["t"], vmol(fluid, pr["rho"]), vv
                tr = [pr["mu"], pr["k"], 0.0, 0.0]
            elif h <= hv:
                t, vliq, vvap = sl["t"], vl, vv
                tr = [sl["mu"], sl["k"], sv["mu"], sv["k"]]
            else:
                pr = props(fluid, p, h / mm)
                t, vliq, vvap = pr["t"], vl, vmol(fluid, pr["rho"])
                tr = [0.0, 0.0, pr["mu"], pr["k"]]
            bad = (not (t == t)) or t > t_hi or t < 150.0
            if bad:
                x, vliq, vvap = 999.0, 0.0, 0.0
                tr = [1.0e5, 1.0e5, 1.0e5, 1.0e5]
            out.append(
                " "
                + " ".join(
                    f"{v:.16E}"
                    for v in [p / 1000.0, x, h, t, vliq, vvap]
                    + [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]
                    + [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]
                    + [0.0, 0.0, 0.0, 0.0]
                )
            )
            out.append(" " + " ".join(f"{v:.16E}" for v in tr))
        # colonnes 51/52 : liquide saturé, vapeur saturée
        for h, x, tr in [
            (hl, 0.0, [sl["mu"], sl["k"], sv["mu"], sv["k"]]),
            (hv, 1.0, [sl["mu"], sl["k"], sv["mu"], sv["k"]]),
        ]:
            out.append(
                " "
                + " ".join(
                    f"{v:.16E}"
                    for v in [p / 1000.0, x, h, sl["t"], vl, vv]
                    + [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]
                    + [1.0, 0.0, 0.0, 0.0, 0.0, 0.0]
                    + [0.0, 0.0, 0.0, 0.0]
                    + tr
                )
            )
    out.append(" 0")
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")
    print(f"{path}: {fluid}, p={pmin:.1f}..{pmax:.1f} kPa, h={hmin:.1f}..{hmax:.1f} J/mol")


if __name__ == "__main__":
    main()
