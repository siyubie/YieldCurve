"""Switching IRF: inputs, grouped responses, posterior bands, saving and plots.

Background run from the project root:
screen -dmS switching_irf bash -c 'exec python -u scripts/switching_regime_irf.py > switching_regime_irf.log 2>&1'

Original local command (retained for reference):
Background run from /home/siyu/YieldCurve/Code_202608:
screen -dmS switching_irf bash -lc 'cd /home/siyu/YieldCurve/Code_202608 && exec /home/siyu/anaconda3/bin/python -u scripts/switching_regime_irf.py > switching_regime_irf.log 2>&1'

The main block computes the center and posterior bands using 12 workers, then saves results and PDFs.
Requires numpy, pandas, openpyxl, rdata, matplotlib. No R or MATLAB is needed.
Axes: A/H=(draw, regime, row, column), mu=(draw, regime, variable),
Q=(draw, observation, observation), states=(draw, month, variable).
Variables: Level, Slope, Curvature, CU, FFR, Inflation. Regimes are zero-based.
"""

from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from time import perf_counter
import os

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                  MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
os.environ["MPLBACKEND"] = "Agg"

import numpy as np
import pandas as pd
import rdata

ROOT = Path(__file__).resolve().parent.parent
RUN_ID = "YieldsMacro_3reg_revised2025_nolag_seed1_cp13_23_min60_rho095"
RUN_DIR = ROOT / "outputs" / "Revised2025_NoLag" / RUN_ID
MCMC_DIR = RUN_DIR / "Onetree_paraMCMCsample"
POSTERIOR = MCMC_DIR / "RData" / "paras_MCMCsample.RData"
MEMBERSHIP = MCMC_DIR / "RegimeOutputs" / "regime_outputs.xlsx"
DATA = ROOT / "Data" / "MacroYields_197108_202512.csv"
HISTORY = ROOT / "DataProcess" / "RawData"
IRF_DIR = RUN_DIR / "postprocessing" / "switching_regime_irf"
RESULTS = IRF_DIR / "switching_regime_irf_results.npz"
PLOT_DIR = IRF_DIR / "figures"
WINDOW = 120
MACRO_COLUMNS = ["CUMFNS", "FEDFUNDS", "PCEPI_PC1"]
VARIABLES = ("Level", "Slope", "Curvature", "CU", "FFR", "Inflation")
PERIODS, REPEATS, WORKERS, SEED = 48, 3, 6, 20261024


def read_posterior(path=POSTERIOR):
    """Read the existing post-burn-in draws directly into NumPy arrays."""
    draws = rdata.read_rda(path)["hat.paras"]["draws"]
    fields = {"A": "Alist", "H": "Hlist", "mu": "mulist", "Q": "Q",
              "states": "F_path"}
    arrays = {name: np.asarray([draw[field] for draw in draws], dtype=float)
        for name, field in fields.items()}
    return arrays

def make_macro_windows(dates, macro, history_dir=HISTORY):
    """CU/FFR windows, oldest to newest, including each origin month."""
    past = pd.concat([pd.read_csv(Path(history_dir) / f"{name}.csv",
                                 index_col=0, parse_dates=True)
                      for name in MACRO_COLUMNS[:2]], axis=1)
    # Prefix 119 presample months so the first origin also has a full 120-month window.
    past = past.loc[past.index < pd.Timestamp(dates[0])].tail(WINDOW - 1)
    values = np.vstack((past.to_numpy(dtype=float), macro[:, :2]))
    # Shape: (origin, 120 months ending at the origin, CU/FFR).
    return np.lib.stride_tricks.sliding_window_view(
        values, WINDOW, axis=0).transpose(0, 2, 1).copy()


def next_regime(window):
    """Next month's zero-based regime from the latest CU/FFR average ranks."""
    latest = window[..., -1:, :]
    # Average rank / window length; ties receive the mean of their occupied ranks.
    scores = ((window < latest).sum(axis=-2)
              + ((window == latest).sum(axis=-2) + 1) / 2) / window.shape[-2]
    # Code labels 0/1/2 = paper regimes 1/2/3: high FFR, low FFR + low CU, low FFR + high CU.
    return np.where(scores[..., 1] > 2 / 3, 0,
                    np.where(scores[..., 0] <= 1 / 3, 1, 2))


def simulate_paths(params, initial_state, windows, initial_regime,
                   seed=SEED, periods=PERIODS, repeats=REPEATS):
    """One parameter set; return (origin, horizon, shock, response).

    Scenarios: baseline followed by six positive one-SD generalized shocks.
    Average over random repeats only; historical-origin averaging comes later.
    Responses are the six state variables in original levels, including mu.
    """
    A, H, mu = params["A"], params["H"], params["mu"]
    # L_g L_g' = H_g; Q[-3:-1, -3:-1] is the CU/FFR observation-error covariance.
    chol = np.linalg.cholesky(H)
    macro_chol = np.linalg.cholesky(params["Q"][-3:-1, -3:-1])
    rng = np.random.default_rng(seed)
    origins, batch = len(initial_state), len(initial_state) * repeats
    # Each origin/repeat starts with identical states/windows in all 7 scenarios: baseline + 6 shocks.
    x = np.broadcast_to(np.repeat(initial_state, repeats, axis=0),
                        (7, batch, 6)).copy()
    history = np.broadcast_to(np.repeat(windows, repeats, axis=0),
                              (7, batch, WINDOW, 2)).copy()
    previous = np.broadcast_to(np.repeat(initial_regime, repeats), (7, batch))
    # k=0 is the impact response (h=0); the 48 outputs cover h=0,...,47.
    response = np.empty((periods, batch, 6, 6))

    for k in range(periods):
        current = next_regime(history)  # z_u = T(q_{u-1}), updated separately for each scenario.
        u = rng.standard_normal((batch, 6))
        # eta_u = L_{z_u} v_u: scenarios share v_u and use their own regime's Cholesky factor.
        eta = np.einsum("...ij,...j->...i", chol[current], u)
        if k == 0:
            # All scenarios share the impact regime because their initial windows are identical.
            cov = H[current[0]]
            var = np.diagonal(cov, axis1=1, axis2=2)
            shift = (np.sqrt(var) - eta[0]) / var
            # Impose eta_j = sqrt(H_jj) once: eta^S_j = eta^B + H[:,j]/H_jj * (sqrt(H_jj) - eta^B_j).
            eta[1:] = eta[0][None] + cov.transpose(2, 0, 1) * shift.T[..., None]
        # F_u = A_{z_{u-1}} F_{u-1} + eta_u; A uses the preceding regime, H uses the current regime.
        x = np.einsum("...ij,...j->...i", A[previous], x) + eta
        # Recover original levels: f_u = F_u + mu_{z_u}.
        levels = x + mu[current]
        # Six shocked scenarios minus their shared baseline; stored as (batch, shock, response).
        response[k] = (levels[1:] - levels[:1]).transpose(1, 0, 2)
        # Draw CU/FFR measurement errors independently of state innovations, shared across scenarios.
        measurement = rng.standard_normal((batch, 2)) @ macro_chol.T
        # Drop the oldest month and append simulated observed CU/FFR for the next regime update.
        history[..., :-1, :] = history[..., 1:, :]
        history[..., -1, :] = levels[..., 3:5] + measurement
        previous = current

    # Average random repeats within each origin; return (origin, horizon, shock, response).
    return response.reshape(periods, origins, repeats, 6, 6).mean(axis=2).transpose(1, 0, 2, 3)


def grouped_irf(params, states, inputs, seed=SEED):
    """Equal-weight average over historical origins within each initial regime."""
    response = simulate_paths(
        params, states, inputs["windows"], inputs["regime"], seed=seed
    )
    # Average origins by their initial regime; later switching leaves group membership unchanged.
    return np.stack([
        response[inputs["regime"] == g].mean(axis=0)
        for g in range(3)
    ])


def init_worker(inputs):
    global worker_inputs
    worker_inputs = inputs


def posterior_one(index):
    """Use matching parameters/states and a seed fixed by the draw index."""
    draws = worker_inputs["draws"]
    # Pair each parameter draw with its own saved state path; seed is independent of worker scheduling.
    params = {name: values[index] for name, values in draws.items()
              if name != "states"}
    return grouped_irf(params, draws["states"][index], worker_inputs,
                       seed=SEED + index + 1)


def posterior_irfs(inputs, workers=WORKERS):
    """Compute posterior responses in draw order; call on the server."""
    count = len(inputs["draws"]["A"])
    posterior = np.empty((count, 3, PERIODS, 6, 6))
    started = reported = perf_counter()
    print(f"Posterior start: {datetime.now().astimezone().isoformat(timespec='seconds')}; "
          f"{count} draws, {workers} workers", flush=True)
    with ProcessPoolExecutor(max_workers=workers, initializer=init_worker,
                             initargs=(inputs,)) as pool:
        for done, response in enumerate(pool.map(posterior_one, range(count)), 1):
            posterior[done - 1] = response
            now = perf_counter()
            if now - reported >= 30 or done == count:
                elapsed = now - started
                print(f"{done}/{count} ({done/count:.1%}); {elapsed:.1f}s; "
                      f"{done/elapsed:.2f} draws/s; "
                      f"remaining {(count-done)*elapsed/done:.1f}s", flush=True)
                reported = now
    print(f"Posterior end: {datetime.now().astimezone().isoformat(timespec='seconds')}; "
          f"elapsed {perf_counter()-started:.1f}s", flush=True)
    return posterior


def save_results(center, posterior, path=RESULTS):
    """Pointwise 95% posterior bands; keep the mean-parameter center unchanged."""
    # Take quantiles across posterior draws after averaging repeats and origins within each draw.
    lower, upper = np.quantile(posterior, [0.025, 0.975], axis=0)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    np.savez(path, center=center, lower=lower, upper=upper, posterior=posterior,
             variables=np.asarray(VARIABLES), horizons=np.arange(center.shape[1]))
    return lower, upper


def plot_irfs(center, lower, upper, output_dir):
    """Fixed-regime plot style; columns are shocks and rows are responses."""
    import matplotlib.pyplot as plt

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    months = np.arange(center.shape[1])
    names = ("L", "S", "C", "CU", "FFR", "INFL")
    groups = (("Y2Y", range(3), range(3)),
              ("M2Y", range(3, 6), range(3)),
              ("Y2M", range(3), range(3, 6)))
    for g in range(3):
        for label, shocks, responses in groups:
            fig, axes = plt.subplots(3, 3, figsize=(7.5, 6), layout="none")
            for row, i in enumerate(responses):
                for col, j in enumerate(shocks):
                    ax = axes[row, col]
                    ax.fill_between(months, lower[g, :, j, i], upper[g, :, j, i],
                                    color=(0.85, 0.90, 0.96))
                    ax.plot(months, center[g, :, j, i],
                            color=(0.12, 0.36, 0.62), linewidth=1.2)
                    ax.axhline(0, color="0.5", linewidth=0.7)
                    ax.set_xlim(0, len(months) - 1)
                    ax.set_xticks([0, 20, 40])
                    ax.set_ylim(-1, 1)
                    ax.set_yticks([-1, 0, 1])
                    ax.tick_params(axis="both", direction="in", length=1.5,
                                   width=0.6, labelsize=9, top=True, right=True)
                    ax.grid(True, alpha=0.25)
                    if row == 0:
                        ax.set_title(f"Shock to {names[j]}", fontsize=10)
                    if col == 0:
                        ax.set_ylabel(f"{names[i]} response", fontsize=10)
                        ax.yaxis.set_label_coords(-0.15, 0.5)
            fig.subplots_adjust(left=0.10, right=0.98, bottom=0.07, top=0.95,
                                wspace=0.30, hspace=0.35)
            fig.savefig(output_dir / f"IRFplot_YieldsMacro_{label}_regime{g+1}_NoLag_switching.pdf",
                        bbox_inches="tight", pad_inches=0.02)
            plt.close(fig)


def read_inputs(posterior=POSTERIOR, data=DATA, membership=MEMBERSHIP):
    """Keep original monthly regime labels aligned with the saved state paths."""
    draws = read_posterior(posterior)
    observed = pd.read_csv(data)
    dates = pd.to_datetime(observed.pop("date").astype(str), format="%Y%m")
    labels = pd.read_excel(membership, sheet_name="month_membership")
    labels.index = pd.to_datetime(labels["date"])
    regime = labels.loc[pd.DatetimeIndex(dates), "regime"].to_numpy(dtype=np.int64) - 1
    if len(dates) != draws["states"].shape[1]:
        raise ValueError("Observation months and saved posterior states do not align.")
    macro = observed[MACRO_COLUMNS].to_numpy(dtype=float)
    return {
        "draws": draws,
        "mean": {name: values.mean(axis=0) for name, values in draws.items()
                 if name != "states"},
        "dates": dates.to_numpy(),
        "windows": make_macro_windows(dates, macro),
        "regime": regime,
    }


if __name__ == "__main__":
    started = stage = perf_counter()
    print(f"Run/input start: {datetime.now().astimezone().isoformat(timespec='seconds')}",
          flush=True)
    inputs = read_inputs()
    print(f"Posterior draws: {len(inputs['draws']['A'])}; months: {len(inputs['dates'])}")
    print("Initial regime counts (1, 2, 3):", np.bincount(inputs["regime"], minlength=3))
    print("CU/FFR windows:", inputs["windows"].shape)
    print(f"Input end: {datetime.now().astimezone().isoformat(timespec='seconds')}; "
          f"elapsed {perf_counter()-stage:.1f}s", flush=True)
    stage = perf_counter()
    print(f"Center start: {datetime.now().astimezone().isoformat(timespec='seconds')}",
          flush=True)
    # Evaluate the center at posterior mean parameters and posterior mean initial state paths.
    mean_states = inputs["draws"]["states"].mean(axis=0)
    center = grouped_irf(inputs["mean"], mean_states, inputs)
    print("Center IRF (regime, horizon, shock, response):", center.shape)
    print(f"Center end: {datetime.now().astimezone().isoformat(timespec='seconds')}; "
          f"elapsed {perf_counter()-stage:.1f}s", flush=True)
    posterior = posterior_irfs(inputs)
    stage = perf_counter()
    print(f"Output start: {datetime.now().astimezone().isoformat(timespec='seconds')}",
          flush=True)
    lower, upper = save_results(center, posterior)
    plot_irfs(center, lower, upper, output_dir=PLOT_DIR)
    print(f"Output end: {datetime.now().astimezone().isoformat(timespec='seconds')}; "
          f"elapsed {perf_counter()-stage:.1f}s", flush=True)
    print(f"Run end: {datetime.now().astimezone().isoformat(timespec='seconds')}; "
          f"total elapsed {perf_counter()-started:.1f}s", flush=True)
