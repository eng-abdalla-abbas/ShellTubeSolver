#kern model equations
import math


def assign_streams(row):
    """Map hot/cold stream data to tube-side and shell-side dictionaries."""
    hot = {
        "m_dot": row["h_m_dot_kg_s"],
        "T_in": row["h_T_in_C"],
        "T_out": row["h_T_out_C"],
        "rho": row["h_rho_kg_m3"],
        "mu": row["h_mu_mPa_s"] * 1e-3,   # mPa·s -> Pa·s
        "cp": row["h_cp_J_kgK"],
        "k": row["h_k_W_mK"],
        "Rf": row["h_Rf_m2K_W"],
    }
    cold = {
        "m_dot": row["c_m_dot_kg_s"],
        "T_in": row["c_T_in_C"],
        "T_out": row["c_T_out_C"],
        "rho": row["c_rho_kg_m3"],
        "mu": row["c_mu_mPa_s"] * 1e-3,   # mPa·s -> Pa·s
        "cp": row["c_cp_J_kgK"],
        "k": row["c_k_W_mK"],
        "Rf": row["c_Rf_m2K_W"],
    }

    if str(row["tube_side_stream"]).strip().lower() == "hot":
        # Hot fluid in tubes -> being cooled (n = 0.3 in Eq. S17)
        return hot, cold, 0.3
    else:
        # Cold fluid in tubes -> being heated (n = 0.4 in Eq. S17)
        return cold, hot, 0.4


def tube_count_and_area(Ds, dte, rp, lay, Npt, L):
    """Calculate tube pitch, bundle diameter, tube count, and area (Eqs. S15, S16, S28, S43)."""
    ltp = rp * dte                                          # Eq. S43
    K_lay = 0.866 if lay == 1 else 1.0                      # 1=square, 2=triangular
    K_Npt = math.sqrt(0.93) if Npt == 1 else math.sqrt(0.9) # Eq. S16 constant
    Db = Ds * K_Npt                                         # Eq. S16
    Ntt = round((math.pi * Db**2) / (4.0 * ltp**2 * K_lay)) # Eq. S15
    Ntp = Ntt / Npt
    A = Ntt * math.pi * dte * L                             # Eq. S28
    return {"ltp": ltp, "Db": Db, "Ntt": Ntt, "Ntp": Ntp, "A": A}


def shell_side_kern(shell, Ds, dte, ltp, lay, L, Nb):
    """Calculate shell-side heat transfer coefficient and pressure drop (Eqs. S1-S12)."""
    if lay == 1: # Triangular pattern (Eq. S3) 
        Deq = (3.46 * ltp**2) / (math.pi * dte) - dte
    else: # Square pattern (Eq. S2) 
        Deq = (4.0 * ltp**2) / (math.pi * dte) - dte

    FAR = (ltp - dte) / ltp                                 # Eq. S6
    lbc = L / (Nb + 1.0)                                    # Eq. S7 rearranged
    Ar = Ds * FAR * lbc                                     # Eq. S5
    vs = shell["m_dot"] / (shell["rho"] * Ar)               # Eq. S4
    Re_s = (Deq * vs * shell["rho"]) / shell["mu"]          # Eq. S1
    Pr_s = (shell["cp"] * shell["mu"]) / shell["k"]         # Eq. S10
    Nu_s = 0.36 * (Re_s**0.55) * (Pr_s ** (1.0 / 3.0))      # Eq. S8
    hs = (Nu_s * shell["k"]) / Deq                          # Eq. S9

    fs = 1.728 * (Re_s**-0.188)                             # Eq. S12
    dPs_Pa = fs * (Ds * (Nb + 1.0) / Deq) * (shell["rho"] * vs**2 / 2.0)  # Eq. S11

    return {
        "Deq": Deq, "lbc": lbc, "Ar": Ar, "vs": vs,
        "Re_s": Re_s, "Pr_s": Pr_s, "Nu_s": Nu_s, "hs": hs,
        "fs": fs, "dPs_kPa": dPs_Pa / 1000.0,
    }


def tube_side_kern(tube, dti, Ntp, Npt, L, n_exp=0.4):
    """Calculate tube-side heat transfer coefficient and pressure drop (Eqs. S13-S21)."""
    vt = (4.0 * tube["m_dot"]) / (Ntp * math.pi * tube["rho"] * dti**2)   # Eq. S14
    Re_t = (dti * vt * tube["rho"]) / tube["mu"]                          # Eq. S13
    Pr_t = (tube["cp"] * tube["mu"]) / tube["k"]                          # Eq. S19
    Nu_t = 0.023 * (Re_t**0.8) * (Pr_t**n_exp)                            # Eq. S17
    ht = (Nu_t * tube["k"]) / dti                                         # Eq. S18

    ft = 0.014 + 1.056 / (Re_t**0.42)                                     # Eq. S21
    K = 0.9 if Npt == 1 else 1.6
    dPt_Pa = (tube["rho"] * vt**2 / 2.0) * Npt * ((ft * L / dti) + K)     # Eq. S20

    return {
        "vt": vt, "Re_t": Re_t, "Pr_t": Pr_t, "Nu_t": Nu_t, "ht": ht,
        "ft": ft, "dPt_kPa": dPt_Pa / 1000.0,
    }


def overall_U(dte, dti, ht, hs, Rft, Rfs, k_tube=50.0):
    """Calculate overall heat transfer coefficient U (Eq. S22)."""
    R_total = (
        (dte / (dti * ht))
        + (Rft * dte / dti)
        + (dte * math.log(dte / dti)) / (2.0 * k_tube)
        + Rfs
        + (1.0 / hs)
    )
    return 1.0 / R_total


def lmtd_and_F(T_hi, T_ho, T_ci, T_co, Npt):
    """Calculate counter-flow LMTD and correction factor F (Eqs. S24-S27)."""
    dT1 = T_hi - T_co
    dT2 = T_ho - T_ci
    LMTD = (dT1 - dT2) / math.log(dT1 / dT2)                              # Eq. S27

    if Npt == 1:
        F = 1.0
    else:
        R = (T_hi - T_ho) / (T_co - T_ci)                                 # Eq. S25
        P = (T_co - T_ci) / (T_hi - T_ci)                                 # Eq. S26
        S = math.sqrt(R**2 + 1.0)
        if abs(R - 1.0) < 1e-9:
            F = (P * S / (1.0 - P)) / math.log((2.0 - P * (2.0 - S)) / (2.0 - P * (2.0 + S)))
        else:
            num = S * math.log((1.0 - P) / (1.0 - R * P))
            den = (R - 1.0) * math.log((2.0 - P * (R + 1.0 - S)) / (2.0 - P * (R + 1.0 + S)))
            F = num / den
    return LMTD, F