#bell-delaware model equations
import math


# Table S1: Correction factor psi_n for omitted tubes in multipass bundles
PSI_N_TABLE = {
    2: {
        0.7874: 0.034, 0.8382: 0.033, 0.8890: 0.032, 0.9398: 0.030, 0.9906: 0.028,
        1.0668: 0.025, 1.1430: 0.024, 1.2192: 0.0235, 1.3716: 0.020, 1.5240: 0.018,
    },
    4: {
        0.7874: 0.095, 0.8382: 0.090, 0.8890: 0.085, 0.9398: 0.080, 0.9906: 0.075,
        1.0668: 0.073, 1.1430: 0.071, 1.2192: 0.065, 1.3716: 0.060, 1.5240: 0.050,
    },
    6: {
        0.7874: 0.122, 0.8382: 0.118, 0.8890: 0.110, 0.9398: 0.105, 0.9906: 0.098,
        1.0668: 0.090, 1.1430: 0.088, 1.2192: 0.087, 1.3716: 0.080, 1.5240: 0.074,
    },
}

# Table S2: Ideal tube-bank heat transfer parameters (a1, a2, a3, a4)
TABLE_S2 = {
    30: {
        "a3": 1.450, "a4": 0.519,
        "ranges": [
            (0.0, 10.0, 1.400, -0.667),
            (10.0, 20.0, 1.360, -0.657),
            (20.0, 100.0, 1.360, -0.657),
            (100.0, 1000.0, 0.593, -0.477),
            (1000.0, 10000.0, 0.321, -0.388),
            (10000.0, 1e9, 0.321, -0.388),
        ],
    },
    45: {
        "a3": 1.930, "a4": 0.500,
        "ranges": [
            (0.0, 10.0, 1.550, -0.667),
            (10.0, 20.0, 0.498, -0.656),
            (20.0, 100.0, 0.498, -0.656),
            (100.0, 1000.0, 0.730, -0.500),
            (1000.0, 10000.0, 0.370, -0.396),
            (10000.0, 1e9, 0.370, -0.396),
        ],
    },
    90: {
        "a3": 1.187, "a4": 0.370,
        "ranges": [
            (0.0, 10.0, 0.970, -0.667),
            (10.0, 20.0, 0.900, -0.631),
            (20.0, 100.0, 0.900, -0.631),
            (100.0, 1000.0, 0.408, -0.460),
            (1000.0, 10000.0, 0.107, -0.266),
            (10000.0, 1e9, 0.370, -0.395),
        ],
    },
}

# Table S3: Ideal tube-bank friction parameters (b1, b2, b3, b4)
TABLE_S3 = {
    30: {
        "b3": 7.00, "b4": 0.500,
        "ranges": [
            (0.0, 10.0, 35.000, -1.000),
            (10.0, 20.0, 32.100, -0.973),
            (20.0, 100.0, 32.100, -0.973),
            (100.0, 1000.0, 6.090, -0.476),
            (1000.0, 10000.0, 0.0815, -0.152),
            (10000.0, 1e9, 0.391, -0.123),
        ],
    },
    45: {
        "b3": 6.59, "b4": 0.520,
        "ranges": [
            (0.0, 10.0, 32.000, -1.000),
            (10.0, 20.0, 26.200, -0.913),
            (20.0, 100.0, 26.200, -0.913),
            (100.0, 1000.0, 3.500, -0.476),
            (1000.0, 10000.0, 0.333, -0.136),
            (10000.0, 1e9, 0.303, -0.126),
        ],
    },
    90: {
        "b3": 6.30, "b4": 0.378,
        "ranges": [
            (0.0, 10.0, 35.000, -1.000),
            (10.0, 20.0, 32.100, -0.963),
            (20.0, 100.0, 32.100, -0.963),
            (100.0, 1000.0, 6.090, -0.602),
            (1000.0, 10000.0, 0.0815, -0.022),
            (10000.0, 1e9, 0.391, -0.148),
        ],
    },
}


def get_psi_n(Ds, Npt):
    """Look up or linearly interpolate psi_n from Table S1."""
    if Npt == 1:
        return 0.0
    tbl = PSI_N_TABLE[Npt]
    ds_keys = sorted(tbl.keys())
    for k in ds_keys:
        if abs(Ds - k) < 1e-4:
            return tbl[k]
    if Ds <= ds_keys[0]:
        return tbl[ds_keys[0]]
    if Ds >= ds_keys[-1]:
        return tbl[ds_keys[-1]]
    for i in range(len(ds_keys) - 1):
        if ds_keys[i] <= Ds <= ds_keys[i + 1]:
            w = (Ds - ds_keys[i]) / (ds_keys[i + 1] - ds_keys[i])
            return tbl[ds_keys[i]] * (1.0 - w) + tbl[ds_keys[i + 1]] * w
    return 0.0


def _lookup_bank_coeffs(table, angle, Re):
    d = table[angle]
    k3, k4 = ("a3", "a4") if "a3" in d else ("b3", "b4")
    for _lo, hi, c1, c2 in d["ranges"]:
        if Re < hi:
            return c1, c2, d[k3], d[k4]
    _, _, c1, c2 = d["ranges"][-1]
    return c1, c2, d[k3], d[k4]


def bell_delaware_geometry(Ds, dte, rp, lay, Npt, L, Nb, Bc=0.25):
    """Calculate Bell-Delaware shell-side geometry, clearances, flow areas, and row counts (Eqs. S40-S66)."""
    angle = 30 if lay == 1 else 90
    ltp = rp * dte                                              # Eq. S43
    Lbb = 0.0128 + 0.0048 * Ds                                  # Eq. S66 (fixed tubesheet)
    Dctl = Ds - Lbb - dte                                       # Eq. S40
    Dotl = Ds - Lbb                                             # Eq. S41

    C1 = 0.866 if angle == 30 else 1.0
    psi_n = get_psi_n(Ds, Npt)
    Ntt = round((0.78 * Dctl**2) / (C1 * ltp**2) * (1.0 - psi_n))  # Eq. S42
    Ntp = Ntt / Npt
    A = Ntt * math.pi * dte * L                                 # Eq. S28

    # TEMA clearances (Eqs. S62-S65)
    Ltb = 0.8e-3 if dte > 31.75e-3 else 0.4e-3
    Lsb = (3.1 + 0.004 * Ds * 1e3) / 1e3                        # Eq. S65
    lbc = L / (Nb + 1.0)                                        # Eq. S7 rearranged

    # Baffle cut angles (Eqs. S44-S45)
    theta_ds = 2.0 * math.acos(1.0 - 2.0 * Bc)                  # Eq. S44
    theta_ctl = 2.0 * math.acos((Ds / Dctl) * (1.0 - 2.0 * Bc)) # Eq. S45

    # Flow areas (Eqs. S46-S57)
    ltp_eff = ltp if angle in (30, 90) else 0.707 * ltp
    Sm = lbc * (Lbb + (Dctl / ltp_eff) * (ltp - dte))           # Eq. S46
    Swg = (math.pi / 4.0) * Ds**2 * ((theta_ds - math.sin(theta_ds)) / (2.0 * math.pi))  # Eq. S48
    Fw = (theta_ctl - math.sin(theta_ctl)) / (2.0 * math.pi)    # Eq. S51
    Ntw = Ntt * Fw                                              # Eq. S50
    Swt = Ntw * (math.pi / 4.0) * dte**2                        # Eq. S49
    Sw = Swg - Swt                                              # Eq. S47
    Ssb = math.pi * Ds * (Lsb / 2.0) * (1.0 - theta_ds / (2.0 * math.pi))  # Eq. S52
    Stb = Ntt * (1.0 - Fw) * (math.pi / 4.0) * ((dte + Ltb)**2 - dte**2)   # Eq. S53
    Sb = lbc * (Ds - Dotl)                                      # Eq. S54 (Lpl = 0)

    rs = Ssb / (Ssb + Stb)                                      # Eq. S55
    rlm = (Ssb + Stb) / Sm                                      # Eq. S56
    Fsbp = Sb / Sm                                              # Eq. S57

    # Tube rows crossed (Eqs. S58-S61)
    if angle == 30:
        Lpp = 0.866 * ltp
    elif angle == 90:
        Lpp = ltp
    else:
        Lpp = 0.707 * ltp
    Ntcw = (0.8 / Lpp) * (Ds * Bc - (Ds - Dctl) / 2.0)          # Eq. S59
    Ntcc = (Ds / Lpp) * (1.0 - 2.0 * Bc)                        # Eq. S60
    Nc = (Ntcw + Ntcc) * (Nb + 1.0)                             # Eq. S58
    Fc = 1.0 - 2.0 * Fw                                         # Eq. S61

    return {
        "Ds": Ds, "dte": dte, "L": L, "Nb": Nb, "Bc": Bc, "angle": angle,
        "ltp": ltp, "Lbb": Lbb, "Dctl": Dctl, "Dotl": Dotl,
        "Ntt": Ntt, "Ntp": Ntp, "A": A, "lbc": lbc,
        "theta_ds": theta_ds, "theta_ctl": theta_ctl,
        "Sm": Sm, "Sw": Sw, "Ssb": Ssb, "Stb": Stb, "Sb": Sb,
        "Fw": Fw, "Ntw": Ntw, "Fc": Fc,
        "rs": rs, "rlm": rlm, "Fsbp": Fsbp,
        "Ntcw": Ntcw, "Ntcc": Ntcc, "Nc": Nc,
    }


def shell_side_bell_delaware(shell, geom, rss=0.0):
    """Calculate Bell-Delaware shell-side hs and dPs (Eqs. S67-S92)."""
    dte = geom["dte"]
    ltp = geom["ltp"]
    angle = geom["angle"]
    Sm = geom["Sm"]
    Sw = geom["Sw"]
    Nb = geom["Nb"]

    Gs = shell["m_dot"] / Sm                                    # Eq. S68
    vs = Gs / shell["rho"]
    Res = (dte * Gs) / shell["mu"]                              # Eq. S67
    Prs = (shell["cp"] * shell["mu"]) / shell["k"]              # Eq. S10

    # Ideal tube-bank heat transfer (Eqs. S70-S72, Table S2)
    a1, a2, a3, a4 = _lookup_bank_coeffs(TABLE_S2, angle, Res)
    a = a3 / (1.0 + 0.14 * (Res**a4))                           # Eq. S72
    ji = a1 * ((1.33 / (ltp / dte))**a) * (Res**a2)             # Eq. S71
    hi = ji * shell["cp"] * Gs * (Prs**(-2.0 / 3.0))            # Eq. S70

    # Heat transfer correction factors (Eqs. S73-S78)
    Jc = 0.55 + 0.72 * geom["Fc"]                               # Eq. S73
    Jl = 0.44 * (1.0 - geom["rs"]) + (1.0 - 0.44 * (1.0 - geom["rs"])) * math.exp(-2.2 * geom["rlm"])  # Eq. S74
    Cbh = 1.35 if Res <= 100.0 else 1.25
    Jb = math.exp(-Cbh * geom["Fsbp"] * (1.0 - (2.0 * rss)**(1.0 / 3.0)))  # Eq. S75
    if Res <= 20.0:
        Jr = (10.0 / geom["Nc"])**0.18                          # Eq. S76
    elif Res <= 100.0:
        Jr_r = (10.0 / geom["Nc"])**0.18
        Jr = Jr_r + ((20.0 - Res) / 80.0) * (Jr_r - 1.0)        # Eq. S77
    else:
        Jr = 1.0                                                # Eq. S78

    hs = hi * Jc * Jl * Jb * Jr                                 # Eq. S69

    # Shell-side pressure drop (Eqs. S79-S92, Table S3)
    b1, b2, b3, b4 = _lookup_bank_coeffs(TABLE_S3, angle, Res)
    b = b3 / (1.0 + 0.14 * (Res**b4))                           # Eq. S83
    fs = b1 * ((1.33 / (ltp / dte))**b) * (Res**b2)             # Eq. S82
    dPbi = 2.0 * fs * geom["Ntcc"] * (Gs**2 / shell["rho"])     # Eq. S81

    Cbp = 4.5 if Res <= 100.0 else 3.7
    Rb = math.exp(-Cbp * geom["Fsbp"] * (1.0 - (2.0 * rss)**(1.0 / 3.0)))  # Eq. S84
    p_exp = -0.15 * (1.0 + geom["rs"]) + 0.8                    # Eq. S86
    Rl = math.exp(-1.33 * (1.0 + geom["rs"]) * (geom["rlm"]**p_exp))  # Eq. S85
    dPc = dPbi * (Nb - 1.0) * Rb * Rl                           # Eq. S80

    Gw = shell["m_dot"] / math.sqrt(Sm * Sw)                    # Eq. S87
    if Res < 100.0:
        Dw = (4.0 * Sw) / (math.pi * dte * geom["Ntw"] + math.pi * geom["Ds"] * (geom["theta_ds"] / (2.0 * math.pi)))  # Eq. S89
        dPw = Nb * Rl * (
            26.0 * Gw * shell["mu"] / shell["rho"] * (geom["Ntcw"] / (ltp - dte) + geom["lbc"] / Dw**2)
            + 2.0 * Gw**2 / shell["rho"]
        )                                                       # Eq. S88
    else:
        dPw = Nb * Rl * ((2.0 + 0.6 * geom["Ntcw"]) * Gw**2 / (2.0 * shell["rho"]))  # Eq. S90

    Rs = 2.0                                                    # Eq. S92 (equal baffle spacings)
    dPe = dPbi * (1.0 + geom["Ntcw"] / geom["Ntcc"]) * Rb * Rs  # Eq. S91
    dPs_Pa = dPc + dPw + dPe                                    # Eq. S79

    return {
        "Gs": Gs, "vs": vs, "Res": Res, "Prs": Prs,
        "ji": ji, "hi": hi, "Jc": Jc, "Jl": Jl, "Jb": Jb, "Jr": Jr,
        "hs": hs, "fs": fs, "Rb": Rb, "Rl": Rl, "Rs": Rs,
        "dPc_kPa": dPc / 1000.0, "dPw_kPa": dPw / 1000.0, "dPe_kPa": dPe / 1000.0,
        "dPs_kPa": dPs_Pa / 1000.0,
    }


def tube_side_bell_delaware(tube, dti, Ntp, Npt, L):
    """Calculate tube-side ht and dPt using Gnielinski/Hausen/Sieder-Tate (Eqs. S93-S99)."""
    vt = (4.0 * tube["m_dot"]) / (Ntp * math.pi * tube["rho"] * dti**2)  # Eq. S14
    Ret = (dti * vt * tube["rho"]) / tube["mu"]                          # Eq. S13
    Prt = (tube["cp"] * tube["mu"]) / tube["k"]                          # Eq. S19

    # Friction factor (Eqs. S96-S98)
    if Ret <= 1311.0:
        ft = 64.0 / Ret                                                  # Eq. S96
    elif Ret < 3380.0:
        ft = 0.0488                                                      # Eq. S97
    else:
        ft = 0.014 + 1.056 / (Ret**0.42)                                 # Eq. S98

    # Nusselt number (Eqs. S93-S95)
    if Ret > 2300.0:
        Nut = ((ft / 8.0) * (Ret - 1000.0) * Prt) / (
            1.0 + 12.7 * math.sqrt(ft / 8.0) * (Prt**(2.0 / 3.0) - 1.0)
        )                                                                # Eq. S93 (Gnielinski)
    else:
        if Prt > 5.0:
            Nut = 3.66 + (0.0668 * (dti / L) * Ret * Prt) / (
                1.0 + 0.04 * ((dti / L) * Ret * Prt)**(2.0 / 3.0)
            )                                                            # Eq. S94 (Hausen)
        else:
            Nut = 1.86 * (Ret * Prt / (L / dti))**(1.0 / 3.0)            # Eq. S95 (Sieder-Tate)
        Nut = max(Nut, 3.66)

    ht = (Nut * tube["k"]) / dti                                         # Eq. S18

    # Tube-side pressure drop (Eq. S20 minor-loss K = 0.9 / 1.6 matches benchmarks)
    K = 0.9 if Npt == 1 else 1.6
    dPt_Pa = (tube["rho"] * vt**2 / 2.0) * Npt * ((ft * L / dti) + K)

    return {
        "vt": vt, "Ret": Ret, "Prt": Prt, "ft": ft, "Nut": Nut,
        "ht": ht, "dPt_kPa": dPt_Pa / 1000.0,
    }


def check_constraints(geom, sh_res, tb_res, A_req, max_dPs_kPa, max_dPt_kPa, material="steel"):
    """Check geometric, Reynolds, pressure drop, and excess area constraints (Eqs. S29-S32, S39, S100-S103)."""
    Ds, L, lbc, dte = geom["Ds"], geom["L"], geom["lbc"], geom["dte"]
    if material == "steel":
        lb_max = 52.0 * dte + 0.532                                      # Eq. S101
    else:
        lb_max = 46.0 * dte + 0.436

    return {
        "lbc_min_ok": lbc >= 0.2 * Ds,                                   # Eq. S29
        "lbc_max_ok": lbc <= 1.0 * Ds,                                   # Eq. S30
        "L_Ds_min_ok": L >= 3.0 * Ds,                                    # Eq. S31
        "L_Ds_max_ok": L <= 15.0 * Ds,                                   # Eq. S32
        "lbmax_ok": lbc <= lb_max,                                       # Eq. S100
        "Res_ok": sh_res["Res"] <= 1e5,                                  # Eq. S102
        "Ret_ok": tb_res["Ret"] <= 5e6,                                  # Eq. S103
        "dPs_ok": sh_res["dPs_kPa"] <= max_dPs_kPa,                      # Eq. S37
        "dPt_ok": tb_res["dPt_kPa"] <= max_dPt_kPa,                      # Eq. S38
        "area_ok": geom["A"] >= 1.11 * A_req,                            # Eq. S39 (11% excess)
        "lb_max_m": lb_max,
    }