#!/usr/bin/env python3
import os
import numpy as np
import matplotlib.pyplot as plt
import bayesbay as bb
from bayesbay.discretization import Voronoi1D
from disba import PhaseDispersion, GroupDispersion
import time
import threading
import sys

def spinner(stop_event, start_time):
    chars = "⠋⠙⠹⠸⠼⠴⠦⠧⠇⠏"
    i = 0
    while not stop_event.is_set():
        elapsed = time.time() - start_time
        sys.stdout.write(f"\r{chars[i % len(chars)]} Running inversion... {elapsed:.1f}s elapsed")
        sys.stdout.flush()
        i += 1
        time.sleep(0.1)

np.random.seed(30)

dpi = 200

# =================================================
#              CHAINS / SLURM SETUP
# =================================================
slurm_cpus = os.environ.get("SLURM_CPUS_PER_TASK")
print("SLURM_CPUS", slurm_cpus)

if slurm_cpus is not None:
    number_chains = int(slurm_cpus)
    print(f"Detected SLURM_CPUS_PER_TASK={slurm_cpus}. Setting number_chains = {number_chains}.")
else:
    number_chains = 10
    print(f"No SLURM_CPUS_PER_TASK detected. Using default number_chains = {number_chains}.")

# =================================================
#                   PARAMETERS
# =================================================
work_path = "../"
save_path = "./phase_vel/"

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
INPUT_DIR  = os.path.abspath(os.path.join(SCRIPT_DIR, "../dispersion_curves/dispersion_curves_cleaned_final"))  # ← abspath
OUTPUT_DIR = os.path.join(SCRIPT_DIR, "outputs")

DATA_FILE = os.path.abspath(sys.argv[1])

RAYLEIGH_STD = 0.05
VS_PRIOR_STD = 1.5

ENFORCE_INCREASING_VS = False

iter_burning_phase = 400000
iter_main_phase = 800000

dispersion = "phase"  # "group" or "phase"
wave = "Rayleigh"         # "Rayleigh" or "Love"
wave_mode = 1  # 1 for prograde rayleigh 0 for primary (retrograde and primary love)

max_depth = 10.0
print_information = False

THICKNESS = np.array([
    0.250, 0.200, 0.450, 0.500, 0.550,
    0.175, 0.125, 0.112, 0.125, 2.063,
    0.500, 1.050, 1.000,
])

VS = np.array([
    1.1545, 1.7052, 2.1098, 2.2513, 2.4966,
    3.4346, 2.7535, 2.2224, 2.7044, 3.2413,
    3.2200, 3.4100, 3.5100,
])

VP_VS = 1.74
VP = VS * VP_VS
RHO = 0.32 * VP + 0.77

dispersion = dispersion.lower()
tar = wave.lower()

if dispersion not in ("phase", "group"):
    raise ValueError(f"Unsupported dispersion type: {dispersion}")

if tar not in ("rayleigh", "love"):
    raise ValueError(f"Unsupported wave type: {wave}")

# =================================================
#          INPUT FILE FROM COMMAND LINE
# =================================================
if len(sys.argv) < 2:
    raise ValueError("Usage: python bbay_depth_FM.py <dispersion_file>")

print(f"PROCESSING >>> {DATA_FILE}")

# e.g. "TG1A/disp_wave_type.txt"
relative = os.path.relpath(DATA_FILE, INPUT_DIR)

# e.g. "disp_wave_type"
base_name = os.path.splitext(os.path.basename(DATA_FILE))[0]

# e.g. "TG1A"
station_dir = os.path.dirname(relative)

# e.g. "outputs/TG1A/disp_wave_type"
output_dir = os.path.join(OUTPUT_DIR, station_dir, base_name)

os.makedirs(output_dir, exist_ok=True)  # ← makedirs on output_dir directly

fig_dir = os.path.join(output_dir, "fig")
os.makedirs(fig_dir, exist_ok=True)


os.makedirs(fig_dir, exist_ok=True)

# =================================================
#                  LOAD DATA
# =================================================
PERIODS = np.loadtxt(DATA_FILE, usecols=0)
d_obs = np.loadtxt(DATA_FILE, usecols=1)

PERIODS = np.asarray(PERIODS, dtype=float)
d_obs = np.asarray(d_obs, dtype=float)

if PERIODS.ndim == 0:
    PERIODS = PERIODS.reshape(1)

if d_obs.ndim == 0:
    d_obs = d_obs.reshape(1)

if PERIODS.size != d_obs.size:
    raise ValueError(f"PERIODS and d_obs size mismatch: {PERIODS.size} vs {d_obs.size}")

if not np.all(np.isfinite(PERIODS)):
    raise ValueError("Input periods contain non-finite values")

if not np.all(np.isfinite(d_obs)):
    raise ValueError("Observed dispersion data contain non-finite values")

# =================================================
#       SELECT MAX PERIOD TO INVERT Tmax
# =================================================
Tmax = 20.0

mask = PERIODS <= Tmax
PERIODS = PERIODS[mask]
d_obs = d_obs[mask]

if PERIODS.size == 0:
    raise ValueError(f"No periods retained after applying Tmax={Tmax}")

print(f"Using periods up to Tmax={Tmax} s")
print(f"Number of periods retained: {PERIODS.size}")

# =================================================
#       BUILD DEPTH-DEPENDENT PRIOR FROM 1D MODEL
# =================================================
def stepwise_vs_from_reference(depths, thickness, vs_values):
    layer_bottoms = np.cumsum(thickness)
    indices = np.searchsorted(layer_bottoms, depths, side="right")
    indices = np.clip(indices, 0, len(vs_values) - 1)
    return vs_values[indices]


N_PRIOR_DEPTHS = 12
prior_depths = np.linspace(0.0, max_depth, N_PRIOR_DEPTHS)

vs_prior_at_depths = stepwise_vs_from_reference(
    prior_depths,
    THICKNESS,
    VS,
)

vmin_prior_values = vs_prior_at_depths - VS_PRIOR_STD
vmax_prior_values = vs_prior_at_depths + VS_PRIOR_STD
vmin_prior_values = np.maximum(vmin_prior_values, 0.05)

print("Depth-dependent Vs prior:")
for z, v0, vmin, vmax in zip(
    prior_depths,
    vs_prior_at_depths,
    vmin_prior_values,
    vmax_prior_values,
):
    print(f"  depth={z:5.2f} km | Vs_ref={v0:5.2f} | prior=[{vmin:5.2f}, {vmax:5.2f}]")

# =================================================
#            DEFINE PRIOR AND INITIALIZATION
# =================================================
def initialize_vs(param, positions=None):
    vmin, vmax = param.get_vmin_vmax(positions)
    values = np.random.uniform(vmin, vmax, positions.size)

    if ENFORCE_INCREASING_VS:
        values = np.sort(values)

    return values


vs = bb.prior.UniformPrior(
    name="vs",
    vmin=vmin_prior_values,
    vmax=vmax_prior_values,
    position=prior_depths,
    perturb_std=0.15,
)

vs.set_custom_initialize(initialize_vs)

# =================================================
#            FORWARD MODEL FOR REFERENCE MODEL
# =================================================
if dispersion == "phase":
    pd = PhaseDispersion(THICKNESS, VP, VS, RHO)
else:
    pd = GroupDispersion(THICKNESS, VP, VS, RHO)


result = pd(PERIODS, mode = wave_mode, wave = tar)
reference_periods = result.period
reference_vel = result.velocity

# =================================================
#              PLOT PRIOR AND DATA
# =================================================
depth_prior = np.linspace(0, max_depth, 300)
vmin_plot, vmax_plot = vs.get_vmin_vmax(depth_prior)
vs_reference_plot = stepwise_vs_from_reference(depth_prior, THICKNESS, VS)

fig, (ax1, ax2) = plt.subplots(
    1,
    2,
    figsize=(9, 4),
    gridspec_kw={"width_ratios": [1, 2.5]},
)

ax1.fill_betweenx(depth_prior, vmin_plot, vmax_plot, alpha=0.2, label="Prior bounds")
ax1.plot(vs_reference_plot, depth_prior, "k--", lw=1.5, label="1D prior model")

Voronoi1D.plot_tessellation(
    THICKNESS,
    VS,
    label="Reference Vs",
    ax=ax1,
    color="k",
    lw=2,
    input_type="extents",
)

ax1.set_xlabel("Vs [km/s]")
ax1.set_ylabel("Depth [km]")
ax1.set_ylim(max_depth, 0)
ax1.grid()
ax1.legend()

ax2.plot(PERIODS, d_obs, "ro", label=f"{wave} obs.")
ax2.plot(reference_periods, reference_vel, "k--", label="1D prior prediction")
ax2.set_xlabel("Period [s]")
ax2.set_ylabel("Velocity [km/s]")
ax2.grid()
ax2.legend()

plt.tight_layout(w_pad=2)
plt.savefig(os.path.join(fig_dir, "input.pdf"), format="PDF", dpi=dpi)
plt.close(fig)

# =================================================
#            PARAMETERIZATION
# =================================================
voronoi = Voronoi1D(
    name="voronoi",
    vmin=0,
    vmax=max_depth,
    perturb_std=1,
    n_dimensions=None,
    n_dimensions_min=4,
    n_dimensions_max=15,
    parameters=[vs],
    birth_from="neighbour",
)

parameterization = bb.parameterization.Parameterization(voronoi)

# =================================================
#              FORWARD MODEL
# =================================================
def forward_sw(state):
    model = state["voronoi"]

    voronoi_sites = np.asarray(model["discretization"], dtype=float)
    sampled_vs = np.asarray(model["vs"], dtype=float)

    try:
        thickness = np.asarray(
            np.nan_to_num(
                Voronoi1D.compute_cell_extents(voronoi_sites),
                nan=0.0,
                posinf=0.0,
                neginf=0.0,
            ),
            dtype=float,
        )

        sampled_vs = np.asarray(sampled_vs, dtype=float)

        if thickness.size == 0:
            raise ValueError("Empty thickness array")

        if sampled_vs.size == 0:
            raise ValueError("Empty Vs array")

        if not np.all(np.isfinite(thickness)):
            raise ValueError("Non-finite layer thickness encountered")

        if not np.all(np.isfinite(sampled_vs)):
            raise ValueError("Non-finite Vs encountered")

        if np.any(thickness < 0):
            raise ValueError("Negative layer thickness encountered")

        if np.any(sampled_vs <= 0):
            raise ValueError("Non-positive Vs encountered")

        keep = thickness > 0

        if keep.size == sampled_vs.size:
            thickness = thickness[keep]
            sampled_vs = sampled_vs[keep]
        elif thickness.size != sampled_vs.size:
            min_size = min(thickness.size, sampled_vs.size)
            thickness = thickness[:min_size]
            sampled_vs = sampled_vs[:min_size]

            keep = thickness > 0
            thickness = thickness[keep]
            sampled_vs = sampled_vs[keep]

        if thickness.size == 0 or sampled_vs.size == 0:
            raise ValueError("No positive-thickness layers retained")

        if thickness.size != sampled_vs.size:
            raise ValueError(
                f"Vs/thickness size mismatch after cleanup: "
                f"len(vs)={sampled_vs.size}, len(thickness)={thickness.size}"
            )

        if ENFORCE_INCREASING_VS and np.any(np.diff(sampled_vs) < 0):
            raise ValueError("Vs decreases with depth")

        sampled_vp = sampled_vs * VP_VS
        sampled_rho = 0.32 * sampled_vp + 0.77

        if np.any(sampled_vp <= sampled_vs):
            raise ValueError("Vp must be greater than Vs")

        if np.any(sampled_rho <= 0):
            raise ValueError("Non-positive density encountered")

        if dispersion == "phase":
            calculator = PhaseDispersion(
                thickness,
                sampled_vp,
                sampled_vs,
                sampled_rho,
            )
        else:
            calculator = GroupDispersion(
                thickness,
                sampled_vp,
                sampled_vs,
                sampled_rho,
            )

        d_pred = calculator(PERIODS, mode=wave_mode, wave=tar).velocity
        d_pred = np.asarray(d_pred, dtype=float)

        if d_pred.size != PERIODS.size:
            raise ValueError(
                f"Prediction/period size mismatch: len(d_pred)={d_pred.size}, "
                f"len(PERIODS)={PERIODS.size}"
            )

        if not np.all(np.isfinite(d_pred)):
            raise ValueError("Non-finite predicted dispersion values")

        return d_pred

    except Exception:
        return np.full_like(PERIODS, 1.0e9, dtype=float)

# =================================================
#              BAYESIAN INVERSION
# =================================================
target = bb.Target(
    tar,
    d_obs,
    std_min=0.0001,
    std_max=0.1,
    std_perturb_std=0.002,
)

log_likelihood = bb.LogLikelihood(
    targets=target,
    fwd_functions=forward_sw,
)

start = time.time()
stop_event = threading.Event()
t = threading.Thread(target=spinner, args=(stop_event, start))
t.start()

inversion = bb.BayesianInversion(
    parameterization=parameterization,
    log_likelihood=log_likelihood,
    n_chains=number_chains,
)

inversion.run(
    sampler=None,
    n_iterations=iter_main_phase,
    burnin_iterations=iter_burning_phase,
    save_every=10000,
    verbose=print_information,
)

stop_event.set()
t.join()
elapsed = time.time() - start
sys.stdout.write(f"\r✓ Inversion complete in {elapsed:.1f}s\n")
sys.stdout.flush()

for chain in inversion.chains:
    chain.print_statistics()

# =================================================
#                 POST-PROCESSING
# =================================================
results = inversion.get_results(concatenate_chains=True)

sampled_voronoi_nuclei = results["voronoi.discretization"]
sampled_vs = results["voronoi.vs"]

sampled_thickness = []
valid_sampled_vs = []
valid_sampled_nuclei = []

for nuclei, velocities in zip(sampled_voronoi_nuclei, sampled_vs):
    thickness = np.asarray(
        np.nan_to_num(
            Voronoi1D.compute_cell_extents(nuclei),
            nan=0.0,
            posinf=0.0,
            neginf=0.0,
        ),
        dtype=float,
    )

    velocities = np.asarray(velocities, dtype=float)

    if thickness.size == 0:
        continue

    if velocities.size == 0:
        continue

    if not np.all(np.isfinite(thickness)):
        continue

    if not np.all(np.isfinite(velocities)):
        continue

    if np.any(thickness < 0):
        continue

    if np.any(velocities <= 0):
        continue

    keep = thickness > 0

    if keep.size == velocities.size:
        thickness = thickness[keep]
        velocities = velocities[keep]
    elif thickness.size != velocities.size:
        min_size = min(thickness.size, velocities.size)
        thickness = thickness[:min_size]
        velocities = velocities[:min_size]

        keep = thickness > 0
        thickness = thickness[keep]
        velocities = velocities[keep]

    if thickness.size == 0 or velocities.size == 0:
        continue

    if thickness.size != velocities.size:
        continue

    if ENFORCE_INCREASING_VS and np.any(np.diff(velocities) < 0):
        continue

    sampled_thickness.append(thickness)
    valid_sampled_vs.append(velocities)
    valid_sampled_nuclei.append(nuclei)

sampled_vs = valid_sampled_vs
sampled_voronoi_nuclei = valid_sampled_nuclei

print(f"Valid posterior models retained: {len(sampled_thickness)}")

if len(sampled_thickness) == 0:
    raise ValueError(
        "No valid posterior models available for post-processing. "
        "Try setting ENFORCE_INCREASING_VS=False or increasing VS_PRIOR_STD."
    )

interp_depths = np.linspace(0, max_depth, 100)

statistics_vs = Voronoi1D.get_tessellation_statistics(
    sampled_thickness,
    sampled_vs,
    interp_depths,
    input_type="extents",
)

# =================================================
#              PLOT MODEL ENSEMBLE
# =================================================
fig, (ax1, ax2) = plt.subplots(
    1,
    2,
    figsize=(6, 8),
    gridspec_kw={"width_ratios": [2.5, 1]},
)

ax1, cbar = Voronoi1D.plot_tessellation_density(
    sampled_thickness,
    sampled_vs,
    input_type="extents",
    ax=ax1,
    cmap="binary",
    vmin=0,
)

Voronoi1D.plot_tessellation(
    THICKNESS,
    VS,
    ax=ax1,
    color="darkslategray",
    lw=3,
    label="1D prior model",
    input_type="extents",
)

ax1.plot(statistics_vs["mean"], interp_depths, "blue", lw=2, label="Vs Ensemble Mean")
ax1.plot(statistics_vs["median"], interp_depths, "red", lw=2, label="Vs Ensemble Median")
ax1.set_xlabel("Vs [km/s]")
ax1.set_ylabel("Depth [km]")
ax1.set_ylim(max_depth, 0)
ax1.legend()

Voronoi1D.plot_interface_hist(
    sampled_voronoi_nuclei,
    bins=75,
    ec="w",
    ax=ax2,
)

ax2.tick_params(labelleft=False)
ax2.set_ylim(max_depth, 0)

plt.tight_layout()
plt.savefig(os.path.join(fig_dir, "model.pdf"), format="PDF", dpi=dpi)
plt.close(fig)

data = np.column_stack(
    (
        interp_depths,
        statistics_vs["mean"],
        statistics_vs["median"],
    )
)

np.savetxt(
    os.path.join(output_dir, f"model_{base_name}.txt"),
    data,
    header="Depth(km) Vs_mean Vs_median",
)

# =================================================
#          PREDICTED DISPERSION CURVES
# =================================================
d_pred = np.asarray(results[f"{tar}.dpred"])
noise_samples = np.asarray(results[f"{tar}.std"])

percentiles = np.percentile(d_pred, (10, 90), axis=0)

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6, 6))

ax1.plot(PERIODS, d_obs, "ro", label="Observations")

ax1.fill_between(
    PERIODS,
    percentiles[0],
    percentiles[1],
    color="r",
    alpha=0.2,
    label="Inferred Data 10th-90th percentiles",
    zorder=100,
)

ax1.set_xlabel("Period [s]")
ax1.set_ylabel(f"{dispersion} velocity [km/s]")
ax1.grid()
ax1.legend()

ax2.axvline(
    x=RAYLEIGH_STD,
    color="r",
    lw=3,
    alpha=0.3,
    label="Reference data noise",
)

ax2.hist(
    noise_samples,
    density=True,
    bins=20,
    ec="w",
    zorder=100,
    label="Posterior",
)

ax2.fill_between(
    [target.std_min, target.std_max],
    1 / (target.std_max - target.std_min),
    alpha=0.2,
    label="Prior",
)

ax2.set_xlabel("Noise standard deviation")
ax2.ticklabel_format(style="sci", axis="x", scilimits=(0, 0))
ax2.set_ylim(0, 100)
ax2.legend(framealpha=0.9)

plt.tight_layout()
plt.savefig(os.path.join(fig_dir, "disp.pdf"), format="PDF", dpi=dpi)
plt.close(fig)

# =================================================
#                 PLOT CHAINS
# =================================================
def get_subplot_layout(n_subplots):
    rows = int(np.sqrt(n_subplots))
    cols = int(np.ceil(n_subplots / rows))
    return rows, cols


rows, cols = get_subplot_layout(len(inversion.chains))
fig, axes = plt.subplots(rows, cols, figsize=(15, 15))

axes_flat = np.ravel(axes)

for ipanel, (ax, chain) in enumerate(zip(axes_flat, inversion.chains)):
    saved_states = chain.saved_states
    saved_nuclei = saved_states["voronoi.discretization"]
    saved_vs = saved_states["voronoi.vs"]

    Voronoi1D.plot_tessellations(
        saved_nuclei,
        saved_vs,
        ax=ax,
        linewidth=0.1,
        color="k",
        bounds=(0, 10),
    )

    Voronoi1D.plot_tessellation(
        THICKNESS,
        VS,
        color="orange",
        lw=2,
        ax=ax,
        input_type="extents",
    )

    Voronoi1D.plot_tessellation_statistics(
        saved_nuclei,
        saved_vs,
        interp_depths,
        ax=ax,
    )

    ax.set_title(f"Chain {chain.id}")
    ax.set_ylim(max_depth, 0)
    ax.tick_params(direction="in", labelleft=False, labelbottom=False)

    if not ipanel % cols:
        ax.set_ylabel("Depth [km]")
        ax.tick_params(labelleft=True)

    if ipanel >= (rows - 1) * cols:
        ax.set_xlabel("Vs [km/s]")
        ax.tick_params(labelbottom=True)

for ax in axes_flat[len(inversion.chains):]:
    ax.axis("off")

plt.tight_layout()
plt.savefig(os.path.join(fig_dir, "chains.pdf"), format="PDF", dpi=dpi)
plt.close(fig)

print(f"Finished processing {output_dir}")
