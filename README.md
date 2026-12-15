# ShellTubeSolver

![Python 3.12+](https://img.shields.io/badge/Python-3.12%2B-3776AB?logo=python&logoColor=white)
[![Benchmark cases](https://img.shields.io/badge/benchmark_cases-30-087F73)](#benchmark-results)
[![License MIT](https://img.shields.io/badge/license-MIT-475569)](LICENSE)

ShellTubeSolver rates shell-and-tube heat exchangers using the **Kern** and **Bell–Delaware** methods. Compare heat transfer coefficients, flow velocities and pressure drops against 10 industrial examples across three design sets. Run all 30 cases from the command line or inspect individual exchangers in the desktop app.

## Benchmark results

Results from [the supplied workbook](project_given_data.xlsx) using Python 3.12, pandas 2.2.3 and openpyxl 3.1.5. Each row summarizes ten examples. U is the overall heat transfer coefficient in W/(m²·K).

| Benchmark design | Mean absolute U error | Max absolute U error | Max shell velocity difference |
| --- | ---: | ---: | ---: |
| Kern · minimum area | 0.153% | 0.71% | 0.004 m/s |
| Bell–Delaware · minimum area | 0.152% | 0.66% | 0.005 m/s |
| Bell–Delaware · minimum total annual cost (TAC) | 0.161% | 0.63% | 0.001 m/s |

Tube counts matched in **30 of 30 cases**. Statistics use the exported values. The CLI reports signed error as `100 × (U_calc − U_ref) / U_ref`. For example, Kern example 1 gives 581.2 versus 584.6 W/(m²·K), or −0.58%.

> **Validation scope**
> The benchmark tables omit tube inner diameter. The solver reconstructs it from reference tube velocity, mass flow rate, density and tubes per pass. Tube velocity therefore cannot serve as an independent check. Tube-side heat transfer and pressure drop also depend on the inferred diameter. Minimum area and minimum TAC identify supplied designs. The solver evaluates those designs without running an optimization.

## Installation

Use Python 3.12 or later. The dependency pins reproduce the Python 3.12 benchmark environment.

```sh
git clone https://github.com/eng-abdalla-abbas/ShellTubeSolver.git
cd ShellTubeSolver
python -m venv .venv
```

Activate the environment with the command for your shell.

| Shell | Command |
| --- | --- |
| Windows PowerShell | `.\.venv\Scripts\Activate.ps1` |
| macOS or Linux (bash/zsh) | `source .venv/bin/activate` |

```sh
python -m pip install -r requirements.txt
```

The desktop app also needs Tk and a graphical display. Run `python -m tkinter` to check that a test window opens. If Tk is missing on Debian or Ubuntu, install `python3-tk`. The CLI works without Tk.

## Usage

Run either command from the repository root.

### Validate all cases

```sh
python main.py
```

The CLI prints calculated and reference values side by side and overwrites `solver_results.xlsx`. Close the workbook in Excel before running. The output contains three sheets named `Kern`, `Bell_Delaware_Min_Area` and `Bell_Delaware_Min_TAC`. Each row includes the inferred diameter in mm, heat duty in kW and pressure drops in kPa.

### Inspect a case

```sh
python gui.py
```

1. Choose **Kern Model**, **Bell–Delaware (Min Area)** or **Bell–Delaware (Min TAC)**.
2. Review the example count, mean and maximum absolute U errors, and heat duty range.
3. Select a row in the scrollable table to inspect geometry, operating conditions and percentage differences.
4. Use **Open Excel...** to select a custom workbook, **Recalculate** to refresh results and **Export to Excel** to save a comparison.

### GUI screenshots

*Dashboard and case inspector screenshots coming soon.*

<!-- Replace the placeholder with these images when available.
![Benchmark dashboard](docs/screenshots/dashboard.png)
![Case inspector](docs/screenshots/inspector.png)
-->

## Workbook format

Copy [project_given_data.xlsx](project_given_data.xlsx) to start a custom dataset. Preserve sheet names, column headers and units. Match each benchmark row to a stream record using the same `example` ID.

| Sheet | Contents |
| --- | --- |
| `Examples_Data` | Hot and cold stream properties and flow conditions |
| `Global_Constants` | Reference constants. The current CLI and GUI do not read this sheet. |
| `Kern_Benchmarks` | Kern geometry and reference results |
| `Bell_Delaware_Min_Area` | Minimum-area geometry and reference results |
| `Bell_Delaware_Min_TAC` | Minimum-cost geometry and reference results |

## Calculation methods

**Kern** uses equivalent diameter, baffle spacing and cross-flow area to estimate shell-side velocity, heat transfer and pressure drop. The tube-side calculation uses the Dittus–Boelter exponent for heating (0.4) or cooling (0.3). Shared utilities handle stream assignment, tube counts, heat transfer area, overall U, log mean temperature difference and the multipass correction factor.

**Bell–Delaware** starts with an ideal tube bank and corrects shell-side heat transfer for baffle cut, leakage, bundle bypass and low Reynolds number effects. The pressure-drop calculation separates cross-flow, window and end zones. The tube-side model covers laminar flow and uses the Gnielinski correlation for turbulent flow. The module also provides `check_constraints()` for geometry, Reynolds numbers, pressure drops, unsupported span and the 11% minimum excess-area criterion.

## Project structure

```text
ShellTubeSolver/
├── main.py                     CLI validation and Excel export
├── gui.py                      Tkinter dashboard and case inspector
├── eq_functions.py             Kern model and shared calculations
├── bell_delaware.py            Bell–Delaware model and constraint checks
├── project_given_data.xlsx     Input data and benchmarks
├── supporting_information.pdf  Model equations and reference tables
├── solver_results.xlsx         Generated comparison workbook
├── requirements.txt            Python dependencies
├── .gitignore                  Local files and generated output
├── LICENSE                     MIT license
└── README.md                   Project guide
```

## References and license

See the [supporting information](supporting_information.pdf) for equations and benchmark tables. Compare individual results with the [input workbook](project_given_data.xlsx) using the same example ID and design set.

The original software and documentation are available under the [MIT License](LICENSE). Third-party reference material remains subject to its own terms.
