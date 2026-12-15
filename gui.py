import math
import os
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
import pandas as pd
import eq_functions as eq
import bell_delaware as bd


def compute_model_results(file_path, sheet_name, mode="kern"):
    """Run Kern or Bell-Delaware calculations for all examples in a benchmark sheet."""
    df_data = pd.read_excel(file_path, sheet_name="Examples_Data").set_index("example")
    df_bench = pd.read_excel(file_path, sheet_name=sheet_name).set_index("example")

    results = []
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
            lay_label = "Triangular (1)" if lay == 1 else "Square (2)"
            extra_info = f"Deq = {sh_res['Deq']*1000:.2f} mm"
        else:
            Bc = float(row_bench["Bc"])
            geom = bd.bell_delaware_geometry(Ds, dte, rp, lay, Npt, L, Nb, Bc=Bc)
            dti = math.sqrt((4.0 * tube["m_dot"]) / (geom["Ntp"] * math.pi * tube["rho"] * float(row_bench["vt_m_s"])))
            sh_res = bd.shell_side_bell_delaware(shell, geom)
            tb_res = bd.tube_side_bell_delaware(tube, dti, geom["Ntp"], Npt, L)
            lay_label = "30° Tri (1)" if lay == 1 else "90° Sq (2)"
            extra_info = f"Jc={sh_res['Jc']:.3f}, Jl={sh_res['Jl']:.3f}, Jb={sh_res['Jb']:.3f}"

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
        u_err_pct = ((U - U_ref) / U_ref) * 100.0

        results.append({
            "Ex": int(ex_num),
            "lay": lay_label,
            "Ds_m": Ds,
            "L_m": L,
            "dte_mm": dte * 1000.0,
            "dti_mm": dti * 1000.0,
            "Npt": Npt,
            "rp": rp,
            "Nb": Nb,
            "A_m2": geom["A"],
            "LMTD_C": LMTD,
            "F": F,
            "extra_info": extra_info,
            "Ntt_calc": geom["Ntt"],
            "Ntt_ref": int(row_bench["Ntt"]),
            "vs_calc": sh_res["vs"],
            "vs_ref": float(row_bench["vs_m_s"]),
            "vt_calc": tb_res["vt"],
            "vt_ref": float(row_bench["vt_m_s"]),
            "hs_calc": sh_res["hs"],
            "hs_ref": float(row_bench["hs_W_m2K"]),
            "ht_calc": tb_res["ht"],
            "ht_ref": float(row_bench["ht_W_m2K"]),
            "U_calc": U,
            "U_ref": U_ref,
            "U_err_pct": u_err_pct,
            "dPs_calc": sh_res["dPs_kPa"],
            "dPs_ref": float(row_bench["dPs_kPa"]),
            "dPt_calc": tb_res["dPt_kPa"],
            "dPt_ref": float(row_bench["dPt_kPa"]),
            "Q_kW": Q_kW,
        })
    return results


class ModelTab(ttk.Frame):
    """A self-contained tab displaying KPIs, comparison table, and row inspector for one model."""

    def __init__(self, parent, title):
        super().__init__(parent)
        self.title = title
        self.results = []
        self._build_ui()

    def _build_ui(self):
        # KPI Cards Row
        kpi_row = ttk.Frame(self, padding=(12, 10, 12, 4))
        kpi_row.pack(fill="x")

        self.kpi_vars = {
            "count": tk.StringVar(value="—"),
            "avg_err": tk.StringVar(value="—"),
            "max_err": tk.StringVar(value="—"),
            "duty_range": tk.StringVar(value="—"),
        }
        cards = [
            ("Examples Validated", self.kpi_vars["count"]),
            ("Mean |U Error|", self.kpi_vars["avg_err"]),
            ("Max |U Error|", self.kpi_vars["max_err"]),
            ("Heat Duty Range (Q)", self.kpi_vars["duty_range"]),
        ]
        for label, var in cards:
            card = ttk.Frame(kpi_row, style="Card.TFrame", padding=(12, 8))
            card.pack(side="left", fill="x", expand=True, padx=5)
            ttk.Label(card, text=label, style="KPITitle.TLabel").pack(anchor="w")
            ttk.Label(card, textvariable=var, style="KPI.TLabel").pack(anchor="w", pady=(2, 0))

        # Split Pane: Table + Inspector
        pane = ttk.PanedWindow(self, orient="vertical")
        pane.pack(fill="both", expand=True, padx=12, pady=(4, 10))

        table_card = ttk.Frame(pane, style="Card.TFrame", padding=10)
        pane.add(table_card, weight=3)

        ttk.Label(table_card, text=f"{self.title} — Calculated vs. Benchmark", style="Section.TLabel").pack(
            anchor="w", pady=(0, 6)
        )

        cols = ("Ex", "dti", "Ntt", "vs", "hs", "ht", "U_calc", "U_ref", "U_err", "dPs", "dPt", "Q")
        self.tree = ttk.Treeview(table_card, columns=cols, show="headings", selectmode="browse")

        headings = {
            "Ex": ("Ex", 40, "center"),
            "dti": ("dti (mm)", 70, "center"),
            "Ntt": ("Ntt (Calc/Ref)", 95, "center"),
            "vs": ("vs (Calc/Ref)", 105, "center"),
            "hs": ("hs (Calc/Ref)", 115, "center"),
            "ht": ("ht (Calc/Ref)", 115, "center"),
            "U_calc": ("U Calc", 75, "center"),
            "U_ref": ("U Ref", 75, "center"),
            "U_err": ("U Err %", 75, "center"),
            "dPs": ("dPs (Calc/Ref)", 105, "center"),
            "dPt": ("dPt (Calc/Ref)", 105, "center"),
            "Q": ("Q (kW)", 90, "e"),
        }
        for col, (text, width, anchor) in headings.items():
            self.tree.heading(col, text=text)
            self.tree.column(col, width=width, anchor=anchor)

        self.tree.tag_configure("even", background="#FFFFFF")
        self.tree.tag_configure("odd", background="#F8FAFC")

        vsb = ttk.Scrollbar(table_card, orient="vertical", command=self.tree.yview)
        self.tree.configure(yscrollcommand=vsb.set)
        self.tree.pack(side="left", fill="both", expand=True)
        vsb.pack(side="right", fill="y")
        self.tree.bind("<<TreeviewSelect>>", self._on_select)

        # Bottom Inspector
        detail_card = ttk.Frame(pane, style="Card.TFrame", padding=10)
        pane.add(detail_card, weight=2)

        self.detail_title = ttk.Label(
            detail_card, text="Example Details (Click any row above to inspect)", style="Section.TLabel"
        )
        self.detail_title.pack(anchor="w", pady=(0, 6))

        cols_frame = ttk.Frame(detail_card, style="Card.TFrame")
        cols_frame.pack(fill="both", expand=True)

        left = ttk.Frame(cols_frame, style="Card.TFrame")
        left.pack(side="left", fill="both", expand=True, padx=(0, 8))
        self.geom_tree = ttk.Treeview(left, columns=("Param", "Value"), show="headings", height=7)
        self.geom_tree.heading("Param", text="Geometry & Operating Parameter")
        self.geom_tree.heading("Value", text="Value")
        self.geom_tree.column("Param", width=210, anchor="w")
        self.geom_tree.column("Value", width=190, anchor="e")
        self.geom_tree.pack(fill="both", expand=True)

        right = ttk.Frame(cols_frame, style="Card.TFrame")
        right.pack(side="left", fill="both", expand=True)
        self.comp_tree = ttk.Treeview(right, columns=("Metric", "Calc", "Ref", "Diff"), show="headings", height=7)
        self.comp_tree.heading("Metric", text="Performance Metric")
        self.comp_tree.heading("Calc", text="Calculated")
        self.comp_tree.heading("Ref", text="Benchmark")
        self.comp_tree.heading("Diff", text="Diff %")
        self.comp_tree.column("Metric", width=170, anchor="w")
        self.comp_tree.column("Calc", width=105, anchor="e")
        self.comp_tree.column("Ref", width=105, anchor="e")
        self.comp_tree.column("Diff", width=85, anchor="e")
        self.comp_tree.pack(fill="both", expand=True)

    def populate(self, results):
        self.results = results
        for item in self.tree.get_children():
            self.tree.delete(item)

        for idx, r in enumerate(results):
            tag = "even" if idx % 2 == 0 else "odd"
            self.tree.insert(
                "",
                "end",
                iid=str(r["Ex"]),
                tags=(tag,),
                values=(
                    r["Ex"],
                    f"{r['dti_mm']:.2f}",
                    f"{r['Ntt_calc']} / {r['Ntt_ref']}",
                    f"{r['vs_calc']:.3f} / {r['vs_ref']:.3f}",
                    f"{r['hs_calc']:.0f} / {r['hs_ref']:.0f}",
                    f"{r['ht_calc']:.0f} / {r['ht_ref']:.0f}",
                    f"{r['U_calc']:.1f}",
                    f"{r['U_ref']:.1f}",
                    f"{r['U_err_pct']:+.2f}%",
                    f"{r['dPs_calc']:.1f} / {r['dPs_ref']:.1f}",
                    f"{r['dPt_calc']:.1f} / {r['dPt_ref']:.1f}",
                    f"{r['Q_kW']:,.1f}",
                ),
            )

        abs_errs = [abs(r["U_err_pct"]) for r in results]
        qs = [r["Q_kW"] for r in results]
        self.kpi_vars["count"].set(f"{len(results)} / {len(results)}")
        self.kpi_vars["avg_err"].set(f"{sum(abs_errs) / len(abs_errs):.2f}%")
        self.kpi_vars["max_err"].set(f"{max(abs_errs):.2f}%")
        self.kpi_vars["duty_range"].set(f"{min(qs):,.0f} – {max(qs):,.0f} kW")

        if results:
            self.tree.selection_set(str(results[0]["Ex"]))
            self._update_details(results[0])

    def _on_select(self, _event):
        sel = self.tree.selection()
        if not sel:
            return
        ex_id = int(sel[0])
        for r in self.results:
            if r["Ex"] == ex_id:
                self._update_details(r)
                break

    def _update_details(self, r):
        self.detail_title.config(text=f"Example {r['Ex']} — Detailed Breakdown ({self.title})")
        for item in self.geom_tree.get_children():
            self.geom_tree.delete(item)
        geom_rows = [
            ("Layout Pattern", r["lay"]),
            ("Shell Diameter (Ds)", f"{r['Ds_m']:.3f} m"),
            ("Tube Length (L)", f"{r['L_m']:.2f} m"),
            ("Tube OD / ID (dte / dti)", f"{r['dte_mm']:.2f} / {r['dti_mm']:.2f} mm"),
            ("Passes / Pitch Ratio", f"{r['Npt']} passes / rp = {r['rp']:.2f}"),
            ("Number of Baffles (Nb)", f"{r['Nb']}"),
            ("Heat Transfer Area (A)", f"{r['A_m2']:.2f} m²"),
            ("LMTD / Correction F", f"{r['LMTD_C']:.2f} °C / F = {r['F']:.3f}"),
            ("Model Factors", r["extra_info"]),
            ("Heat Duty (Q)", f"{r['Q_kW']:,.2f} kW"),
        ]
        for p, v in geom_rows:
            self.geom_tree.insert("", "end", values=(p, v))

        for item in self.comp_tree.get_children():
            self.comp_tree.delete(item)

        def pct(calc, ref):
            return f"{((calc - ref) / ref) * 100.0:+.2f}%" if ref else "—"

        comp_rows = [
            ("Tube Count (Ntt)", f"{r['Ntt_calc']}", f"{r['Ntt_ref']}", pct(r["Ntt_calc"], r["Ntt_ref"])),
            ("Shell Velocity (vs, m/s)", f"{r['vs_calc']:.3f}", f"{r['vs_ref']:.3f}", pct(r["vs_calc"], r["vs_ref"])),
            ("Tube Velocity (vt, m/s)", f"{r['vt_calc']:.3f}", f"{r['vt_ref']:.3f}", pct(r["vt_calc"], r["vt_ref"])),
            ("Shell HTC (hs, W/m²K)", f"{r['hs_calc']:.1f}", f"{r['hs_ref']:.1f}", pct(r["hs_calc"], r["hs_ref"])),
            ("Tube HTC (ht, W/m²K)", f"{r['ht_calc']:.1f}", f"{r['ht_ref']:.1f}", pct(r["ht_calc"], r["ht_ref"])),
            ("Overall U (W/m²K)", f"{r['U_calc']:.1f}", f"{r['U_ref']:.1f}", f"{r['U_err_pct']:+.2f}%"),
            ("Shell ΔP (dPs, kPa)", f"{r['dPs_calc']:.2f}", f"{r['dPs_ref']:.2f}", pct(r["dPs_calc"], r["dPs_ref"])),
            ("Tube ΔP (dPt, kPa)", f"{r['dPt_calc']:.2f}", f"{r['dPt_ref']:.2f}", pct(r["dPt_calc"], r["dPt_ref"])),
        ]
        for m, c, ref, d in comp_rows:
            self.comp_tree.insert("", "end", values=(m, c, ref, d))


class HeatExchangerGUI:
    def __init__(self, root, default_file="project_given_data.xlsx"):
        self.root = root
        self.root.title("Shell & Tube Heat Exchanger — Kern & Bell-Delaware Solver")
        self.root.geometry("1200x740")
        self.root.minsize(980, 620)
        self.root.configure(bg="#F4F6F9")

        self.file_path = default_file
        self.all_results = {}

        self._setup_styles()
        self._build_layout()

        if os.path.exists(self.file_path):
            self.load_and_run()

    def _setup_styles(self):
        style = ttk.Style()
        style.theme_use("clam")
        style.configure("TFrame", background="#F4F6F9")
        style.configure("Card.TFrame", background="#FFFFFF", relief="flat")
        style.configure("Header.TLabel", background="#1E293B", foreground="#FFFFFF", font=("Segoe UI", 14, "bold"))
        style.configure("SubHeader.TLabel", background="#1E293B", foreground="#CBD5E1", font=("Segoe UI", 9))
        style.configure("Section.TLabel", background="#FFFFFF", foreground="#0F172A", font=("Segoe UI", 11, "bold"))
        style.configure("KPI.TLabel", background="#FFFFFF", foreground="#0F172A", font=("Segoe UI", 13, "bold"))
        style.configure("KPITitle.TLabel", background="#FFFFFF", foreground="#64748B", font=("Segoe UI", 9))
        style.configure("Treeview", background="#FFFFFF", foreground="#1E293B", fieldbackground="#FFFFFF", rowheight=27, font=("Segoe UI", 9))
        style.configure("Treeview.Heading", background="#E2E8F0", foreground="#0F172A", font=("Segoe UI", 9, "bold"), relief="flat")
        style.map("Treeview", background=[("selected", "#DBEAFE")], foreground=[("selected", "#1E3A8A")])
        style.configure("Accent.TButton", font=("Segoe UI", 9, "bold"), padding=(12, 6))
        style.configure("TNotebook.Tab", font=("Segoe UI", 9, "bold"), padding=(14, 6))

    def _build_layout(self):
        header = tk.Frame(self.root, bg="#1E293B", padx=18, pady=12)
        header.pack(fill="x")

        title_box = tk.Frame(header, bg="#1E293B")
        title_box.pack(side="left")
        ttk.Label(title_box, text="Shell & Tube Heat Exchanger Solver", style="Header.TLabel").pack(anchor="w")
        self.file_label = ttk.Label(title_box, text=f"Data file: {self.file_path}", style="SubHeader.TLabel")
        self.file_label.pack(anchor="w", pady=(2, 0))

        btn_box = tk.Frame(header, bg="#1E293B")
        btn_box.pack(side="right")
        ttk.Button(btn_box, text="Open Excel...", command=self.browse_file, style="Accent.TButton").pack(side="left", padx=4)
        ttk.Button(btn_box, text="Recalculate", command=self.load_and_run, style="Accent.TButton").pack(side="left", padx=4)
        ttk.Button(btn_box, text="Export to Excel", command=self.export_excel, style="Accent.TButton").pack(side="left", padx=4)

        self.notebook = ttk.Notebook(self.root)
        self.notebook.pack(fill="both", expand=True, padx=10, pady=8)

        self.tabs = {
            "Kern": ModelTab(self.notebook, "Kern Model (Min Area)"),
            "BD_Area": ModelTab(self.notebook, "Bell-Delaware (Min Area)"),
            "BD_TAC": ModelTab(self.notebook, "Bell-Delaware (Min TAC)"),
        }
        self.notebook.add(self.tabs["Kern"], text="Kern Model (Min Area)")
        self.notebook.add(self.tabs["BD_Area"], text="Bell-Delaware (Min Area)")
        self.notebook.add(self.tabs["BD_TAC"], text="Bell-Delaware (Min TAC)")

    def browse_file(self):
        path = filedialog.askopenfilename(
            title="Select project_given_data.xlsx",
            filetypes=[("Excel files", "*.xlsx *.xls"), ("All files", "*.*")],
        )
        if path:
            self.file_path = path
            self.file_label.config(text=f"Data file: {os.path.basename(path)}")
            self.load_and_run()

    def load_and_run(self):
        try:
            self.all_results["Kern"] = compute_model_results(self.file_path, "Kern_Benchmarks", mode="kern")
            self.all_results["BD_Area"] = compute_model_results(self.file_path, "Bell_Delaware_Min_Area", mode="bell_delaware")
            self.all_results["BD_TAC"] = compute_model_results(self.file_path, "Bell_Delaware_Min_TAC", mode="bell_delaware")
        except Exception as exc:
            messagebox.showerror("Error Loading Data", f"Could not run calculations:\n{exc}")
            return

        for key, tab in self.tabs.items():
            tab.populate(self.all_results[key])

    def export_excel(self):
        if not self.all_results:
            messagebox.showwarning("No Data", "Run calculations first before exporting.")
            return
        out_path = filedialog.asksaveasfilename(
            defaultextension=".xlsx",
            initialfile="solver_results.xlsx",
            filetypes=[("Excel files", "*.xlsx")],
        )
        if out_path:
            with pd.ExcelWriter(out_path) as writer:
                for key, rows in self.all_results.items():
                    pd.DataFrame(rows).to_excel(writer, sheet_name=key, index=False)
            messagebox.showinfo("Export Complete", f"Saved all 3 sheets to:\n{out_path}")


if __name__ == "__main__":
    root = tk.Tk()
    app = HeatExchangerGUI(root)
    root.mainloop()