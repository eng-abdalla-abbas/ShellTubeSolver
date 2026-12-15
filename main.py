import math
import pandas as pd
import eq_functions as eq
import bell_delaware as bd

file_path = "project_given_data.xlsx"

df_data = pd.read_excel(file_path, sheet_name="Examples_Data").set_index("example")
df_kern = pd.read_excel(file_path, sheet_name="Kern_Benchmarks").set_index("example")
df_bd_area = pd.read_excel(file_path, sheet_name="Bell_Delaware_Min_Area").set_index("example")
df_bd_tac = pd.read_excel(file_path, sheet_name="Bell_Delaware_Min_TAC").set_index("example")


def evaluate_sheet(df_bench, mode="kern"):
    rows = []
    for ex_num, row_bench in df_bench.iterrows():
        row_data = df_data.loc[ex_num]
        tube, shell, n_exp = eq.assign_streams(row_data)

        dte = float(row_bench["dte_m"])
        L = float(row_bench["L_m"])
        Ds = float(row_bench["Ds_m"])
        lay = int(row_bench["lay"])
        Npt = int(row_bench["Npt"])
        rp = float(row_bench["rp"])
        Nb = int(row_bench["Nb"])

        if mode == "kern":
            geom = eq.tube_count_and_area(Ds, dte, rp, lay, Npt, L)
            dti = math.sqrt((4.0 * tube["m_dot"]) / (geom["Ntp"] * math.pi * tube["rho"] * float(row_bench["vt_m_s"])))
            sh_res = eq.shell_side_kern(shell, Ds, dte, geom["ltp"], lay, L, Nb)
            tb_res = eq.tube_side_kern(tube, dti, geom["Ntp"], Npt, L, n_exp=n_exp)
        else:
            Bc = float(row_bench["Bc"])
            geom = bd.bell_delaware_geometry(Ds, dte, rp, lay, Npt, L, Nb, Bc=Bc)
            dti = math.sqrt((4.0 * tube["m_dot"]) / (geom["Ntp"] * math.pi * tube["rho"] * float(row_bench["vt_m_s"])))
            sh_res = bd.shell_side_bell_delaware(shell, geom)
            tb_res = bd.tube_side_bell_delaware(tube, dti, geom["Ntp"], Npt, L)

        U = eq.overall_U(dte, dti, tb_res["ht"], sh_res["hs"], tube["Rf"], shell["Rf"], k_tube=50.0)
        LMTD, F = eq.lmtd_and_F(
            row_data["h_T_in_C"],
            row_data["h_T_out_C"],
            row_data["c_T_in_C"],
            row_data["c_T_out_C"],
            Npt,
        )
        Q_kW = U * geom["A"] * LMTD * F / 1000.0
        U_ref = float(row_bench["U_W_m2K"])
        u_err = ((U - U_ref) / U_ref) * 100.0

        rows.append({
            "Ex": int(ex_num),
            "dti_mm": round(dti * 1000.0, 2),
            "Ntt_calc": geom["Ntt"],
            "Ntt_ref": int(row_bench["Ntt"]),
            "vs_calc": round(sh_res["vs"], 3),
            "vs_ref": float(row_bench["vs_m_s"]),
            "hs_calc": round(sh_res["hs"], 1),
            "hs_ref": float(row_bench["hs_W_m2K"]),
            "ht_calc": round(tb_res["ht"], 1),
            "ht_ref": float(row_bench["ht_W_m2K"]),
            "U_calc": round(U, 1),
            "U_ref": U_ref,
            "U_err_pct": round(u_err, 2),
            "dPs_calc": round(sh_res["dPs_kPa"], 2),
            "dPs_ref": float(row_bench["dPs_kPa"]),
            "dPt_calc": round(tb_res["dPt_kPa"], 2),
            "dPt_ref": float(row_bench["dPt_kPa"]),
            "Q_kW": round(Q_kW, 1),
        })
    return pd.DataFrame(rows)


def print_summary(title, df):
    print("\n" + "=" * 78)
    print(f"  {title}  (Calc / Ref)")
    print("=" * 78)
    print("Ex | dti(mm) |       Ntt |      hs (W/m2K) |       U (W/m2K) |  U Err% | dPs (kPa) | dPt (kPa)")
    print("-" * 78)
    for _, r in df.iterrows():
        print(
            f"{int(r['Ex']):2d} | {r['dti_mm']:7.2f} | "
            f"{int(r['Ntt_calc']):4d}/{int(r['Ntt_ref']):<4d} | "
            f"{r['hs_calc']:7.0f}/{r['hs_ref']:<7.0f} | "
            f"{r['U_calc']:7.1f}/{r['U_ref']:<7.1f} | "
            f"{r['U_err_pct']:+6.2f}% | "
            f"{r['dPs_calc']:4.1f}/{r['dPs_ref']:<4.1f} | "
            f"{r['dPt_calc']:4.1f}/{r['dPt_ref']:<4.1f}"
        )


df_k = evaluate_sheet(df_kern, mode="kern")
df_ba = evaluate_sheet(df_bd_area, mode="bell_delaware")
df_bt = evaluate_sheet(df_bd_tac, mode="bell_delaware")

print_summary("1. KERN MODEL (Min Area)", df_k)
print_summary("2. BELL-DELAWARE MODEL (Min Area)", df_ba)
print_summary("3. BELL-DELAWARE MODEL (Min TAC)", df_bt)

with pd.ExcelWriter("solver_results.xlsx") as writer:
    df_k.to_excel(writer, sheet_name="Kern", index=False)
    df_ba.to_excel(writer, sheet_name="Bell_Delaware_Min_Area", index=False)
    df_bt.to_excel(writer, sheet_name="Bell_Delaware_Min_TAC", index=False)

print("\nSaved all 3 comparison tables to: solver_results.xlsx")