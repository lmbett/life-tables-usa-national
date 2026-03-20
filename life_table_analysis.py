import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import re
import argparse
from pathlib import Path
from scipy.optimize import curve_fit
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.cm as cm

colors = cm.tab10.colors   # 10 distinct, colorblind-safe colors


# ------------------------------------------------------------
# FUNCTIONS
# ------------------------------------------------------------

def load_table(fpath):
    df = pd.read_excel(fpath, skiprows=2)
    df.columns = ["Age", "q_x", "l_x", "d_x", "L_x", "T_x", "e_x"]
    df["q_x"] = pd.to_numeric(df["q_x"], errors="coerce")
    df = df.dropna(subset=["Age", "q_x"])
    df["Age_numeric"] = df["Age"].astype(str).str.extract(r"(\d+)")
    df["Age_numeric"] = pd.to_numeric(df["Age_numeric"], errors="coerce")
    df = df.dropna(subset=["Age_numeric"])
    df["Age_numeric"] = df["Age_numeric"].astype(int)
    return df


def parse_metadata(fpath, idx):
    title = str(pd.read_excel(fpath, header=None, nrows=1).iloc[0, 0])

    # Extract year
    m_year = re.search(r",\s*(\d{4})$", title)
    year = int(m_year.group(1)) if m_year else None

    # Extract label from title
    m = re.search(r"the (.*?):", title)
    label = m.group(1).strip() if m else Path(fpath).stem

    # Override labels for male / female (modulo-3 rule)
    r = idx % 3
    if r == 2:
        label = "male"
    elif r == 0:
        label = "female"
    # r == 1 → keep title-based label (e.g. "total population", "Hispanic population")

    # Sex label
    if r == 1:
        sex = "general"
    elif r == 2:
        sex = "male"
    else:
        sex = "female"

    # Style
    group_id = (idx - 1) // 3
    color = colors[group_id % len(colors)]
    if r == 1:        # general population
        ls = '-'
        lw = 2.5
    elif r == 2:      # male
        ls = '--'
        lw = 1.8
    else:             # female
        ls = ':'
        lw = 1.8

    return {"year": year, "label": label, "sex": sex,
            "color": color, "ls": ls, "lw": lw}


def fit_model(ages, log_mu):
    # === STEP 1: TANGENT-FROM-BELOW GOMPERTZ ===
    min_idx = np.argmin(log_mu)
    min_age = ages[min_idx]
    min_log_mu = log_mu[min_idx]

    slopes = []
    for j in range(min_idx + 10, len(ages)):
        x1, y1 = ages[min_idx], log_mu[min_idx]
        x2, y2 = ages[j], log_mu[j]
        slope = (y2 - y1) / (x2 - x1)
        slopes.append(slope)

    gompertz_slope = np.min(slopes)
    gompertz_intercept = min_log_mu - gompertz_slope * min_age
    gompertz_line = gompertz_slope * ages + gompertz_intercept

    # === STEP 2: RESIDUALS ===
    residuals = log_mu - gompertz_line

    # === STEP 3: STRETCHED EXPONENTIAL (EARLY AGES) ===
    def stretched_exp(x, mu0, tau, beta):
        return np.log(mu0) - (x / tau)**beta

    early_ages = ages[ages <= min_age]
    early_residuals = residuals[ages <= min_age]

    p0 = [1e-2, 10.0, 0.25]
    params, pcov = curve_fit(
        stretched_exp, early_ages, early_residuals,
        p0=p0, maxfev=10000
    )
    mu0_fit, tau_fit, beta_fit = params
    perr = np.sqrt(np.diag(pcov))

    # Full-model fit on log_mu scale
    fit_vals_all = (stretched_exp(ages, *params)
                    + gompertz_slope * ages + gompertz_intercept)

    # Stretched-exponential evaluated on residual scale (for residual plot)
    se_residuals_fit = stretched_exp(early_ages, *params)

    return {
        "min_age": min_age,
        "gompertz_slope": gompertz_slope,
        "gompertz_intercept": gompertz_intercept,
        "gompertz_line": gompertz_line,
        "residuals": residuals,
        "early_ages": early_ages,
        "fit_vals_all": fit_vals_all,
        "se_residuals_fit": se_residuals_fit,
        "params": params, "pcov": pcov, "perr": perr,
        "mu0_fit": mu0_fit, "tau_fit": tau_fit, "beta_fit": beta_fit,
    }


def make_plots(ages, log_mu, fit, meta):
    color, ls, lw, label = meta["color"], meta["ls"], meta["lw"], meta["label"]

    # Figure 1 — log mortality + fit
    fig1 = plt.figure(figsize=(10, 6))
    plt.plot(ages, log_mu, linestyle='None', marker='o', color=color, alpha=0.4)
    plt.plot(ages, fit["gompertz_line"], color=color, linestyle='--', lw=1.5, alpha=0.6)
    plt.plot(ages, fit["fit_vals_all"], color=color, linestyle=ls, lw=lw, label=label)
    plt.axvline(fit["min_age"], color='grey', ls=':', alpha=0.7)
    plt.xlabel("Age")
    plt.ylabel("log μ")
    plt.title(f"Mortality curve — {label}")
    plt.legend()
    plt.grid(True, linestyle=':')
    plt.tight_layout()

    # Figure 2 — residuals
    fig2 = plt.figure(figsize=(10, 6))
    plt.plot(ages, fit["residuals"], color=color, linestyle=ls, lw=lw, alpha=0.7, label=label)
    plt.plot(fit["early_ages"], fit["se_residuals_fit"], 'b-', lw=2, label="Stretched exponential")
    plt.axhline(0, color='k', lw=2, alpha=0.6)
    plt.xlabel("Age")
    plt.ylabel("Residual log μ")
    plt.title(f"Residuals — {label}")
    plt.legend()
    plt.grid(True, linestyle=':')
    plt.tight_layout()

    return fig1, fig2


# ------------------------------------------------------------
# MAIN
# ------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Fit Gompertz + stretched-exponential model to US life table data."
    )
    parser.add_argument("--data_dir", default=".",
                        help="Directory containing Table*.xlsx files (default: current dir)")
    parser.add_argument("--out_dir", default=None,
                        help="Output directory (default: pdf_output/<year>)")
    args = parser.parse_args()

    data_dir = Path(args.data_dir)

    # Auto-detect files, exclude Intercensal
    files = sorted([
        f for f in data_dir.glob("Table[0-9]*.xlsx")
        if "Intercensal" not in f.name
    ])

    if not files:
        print(f"No Table*.xlsx files found in {data_dir}")
        return

    # Detect year from first file title
    title0 = str(pd.read_excel(files[0], header=None, nrows=1).iloc[0, 0])
    m_year = re.search(r",\s*(\d{4})$", title0)
    year = m_year.group(1) if m_year else "unknown"

    # Set output directory
    out_dir = Path(args.out_dir) if args.out_dir else Path("pdf_output") / year
    out_dir.mkdir(parents=True, exist_ok=True)

    results = []
    fig_comp, ax_comp = plt.subplots(figsize=(10, 6))

    for fpath in files:
        idx = int(re.search(r"Table(\d+)", fpath.stem).group(1))
        meta = parse_metadata(fpath, idx)
        label = meta["label"]

        print(f"\nProcessing {fpath.name} — {label}")

        df = load_table(fpath)
        ages = df["Age_numeric"].values
        log_mu = np.log(df["q_x"].values)
        ages = ages[:-1]
        log_mu = log_mu[:-1]

        fit = fit_model(ages, log_mu)

        print("best slope:", fit["gompertz_slope"])
        print("Optimal parameters:", fit["params"])
        print("Parameter errors:", fit["perr"])

        results.append({
            "year": meta["year"],
            "table": fpath.stem,
            "population": label,
            "sex": meta["sex"],
            "mu0": np.log(fit["mu0_fit"]),
            "tau": fit["tau_fit"],
            "beta": fit["beta_fit"],
            "gompertz_slope": fit["gompertz_slope"],
            "gompertz_intercept": fit["gompertz_intercept"],
            "min_age": fit["min_age"],
        })

        fig1, fig2 = make_plots(ages, log_mu, fit, meta)

        # Add to composite residuals figure
        ax_comp.plot(
            ages, fit["residuals"],
            color=meta["color"], linestyle=meta["ls"], lw=meta["lw"],
            alpha=0.7, label=label
        )

        # Save per-table PDF (2 pages)
        pdf_path = out_dir / f"{fpath.stem}_{label.replace(' ', '_')}.pdf"
        with PdfPages(pdf_path) as pdf:
            pdf.savefig(fig1)
            pdf.savefig(fig2)
        plt.close(fig1)
        plt.close(fig2)

    # Composite residuals figure
    ax_comp.axhline(0, color='k', lw=2, alpha=0.6)
    ax_comp.set_xlabel("Age")
    ax_comp.set_ylabel("Residual log μ")
    ax_comp.set_title("Residual mortality — all populations")
    ax_comp.legend(fontsize=8)
    ax_comp.grid(True, linestyle=':')
    fig_comp.tight_layout()
    fig_comp.savefig(out_dir / "composite_residuals.pdf")
    plt.close(fig_comp)

    # Save fitted parameters CSV
    param_df = pd.DataFrame(results)
    csv_path = out_dir / "fitted_parameters.csv"
    param_df.to_csv(csv_path, index=False)
    print(f"\nParameter table written to: {csv_path}")
    print("\nAll tables processed successfully.")


if __name__ == "__main__":
    main()
