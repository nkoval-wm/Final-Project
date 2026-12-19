from pathlib import Path
import io
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from remotezip import RemoteZip
from scipy.stats import chi2
from scipy.optimize.elementwise import find_root
from scipy.optimize import minimize
from scipy.optimize import curve_fit
from scipy.constants import h,hbar,k as k_B ,e

plt.rcParams.update({"figure.figsize": (8, 4.5), "axes.grid": True})

PROJECT_ROOT = Path.cwd()
if PROJECT_ROOT.name == "notebooks":
    PROJECT_ROOT = PROJECT_ROOT.parent

DATA_DIR = PROJECT_ROOT / "data"
RAW_DATA_DIR = DATA_DIR / "raw"
FIGURE_DIR = PROJECT_ROOT / "figures"
OUTPUT_DIR = PROJECT_ROOT / "outputs"

for directory in (RAW_DATA_DIR, FIGURE_DIR, OUTPUT_DIR):
    directory.mkdir(parents=True, exist_ok=True)

url = "https://zenodo.org/records/14608362/files/data.zip"
archive_filename = "measurements/device_d1/microwave_admittance.npz"
DATA_FILE = RAW_DATA_DIR / "device_d1_microwave_admittance.npz"

if not DATA_FILE.exists():
    with RemoteZip(url) as remote_archive:
        DATA_FILE.write_bytes(remote_archive.read(archive_filename))

with np.load(DATA_FILE) as npz_data:
    data = {key: npz_data[key] for key in npz_data.files}

for key, array in data.items():
    print(key, array.shape, array.dtype)

def save_figure(fig, filename):
    path = FIGURE_DIR / filename
    fig.savefig(path, dpi=300, bbox_inches="tight")
    print(f"Saved {path.relative_to(PROJECT_ROOT)}")


def load_or_generate_inputs():
    
    n_T, n_vg, n_phase = data["flux_int"].shape
    n_harmonics = data["A_k"].shape[2]

    df = pd.DataFrame({
        "T": np.repeat(data["T"], n_vg*n_phase),
        "v_g": np.tile(np.repeat(data["v_g"], n_phase), n_T),
        "flux": data["flux_int"].flatten(),
        "Y": data["Y"].flatten(),
        "f_bare_res": np.repeat(data["f_bare_res"].flatten(), n_phase)
    })

    for k in range(n_harmonics):
        df[f"A_{k+1}"] = np.repeat(data["A_k"][:, :, k].flatten(), n_phase)


    T = 20
    v_g = -1.5

    mask = (df["T"] == T) & (np.isclose(df["v_g"], v_g))
    trimmed_data = df[mask].copy().reset_index(drop=True)

    required_columns = ["flux", "Y", "f_bare_res"] + [
        f"A_{k}" for k in range(1, n_harmonics+1)
    ]

    missing_columns = [column for column in required_columns
                    if column not in trimmed_data.columns]

    if missing_columns:
        raise ValueError(f"Missing required columns: {missing_columns}")

    

    Phi0 = h/(2*e)
    L_loop = 251e-12

    phase = trimmed_data["flux"].to_numpy()
    Admittance = trimmed_data["Y"].to_numpy()
    f_bare_res = trimmed_data["f_bare_res"].iloc[0]
    omega = 2*np.pi*f_bare_res

    I_paper = np.zeros(len(phase))

    for k in range(1, n_harmonics+1):
        A_k = trimmed_data[f"A_{k}"].iloc[0]
        I_paper += (-1)**(k+1)*A_k*np.sin(k*phase)


    raw_phase = phase + (2*np.pi/Phi0)*L_loop*I_paper

    Y_imag = np.imag(Admittance)
    dI_dphi = -(omega*Phi0/(2*np.pi))*Y_imag

    trimmed_data["raw_phase"] = raw_phase
    trimmed_data["Y_imag"] = Y_imag
    trimmed_data["dI_dphi"] = dI_dphi
    return trimmed_data,T,n_harmonics,I_paper




def define_observables(inputs):
    trimmed_data,T,n_harmonics,I_paper = inputs
    Y=trimmed_data["Y"].to_numpy()
    f_bare_res = trimmed_data["f_bare_res"].iloc[0]
    M = 9.45e-12
    L_loop = 251e-12
    Z_r = 50
    Q_i = 119616
    omega = 2*np.pi*f_bare_res
    return inputs,Y,M,L_loop,Z_r,Q_i,omega


def analyze(observables):

    inputs,Y,M,L_loop,Z_r,Q_i,omega = observables
    trimmed_data,T,n_harmonics,I_paper = inputs
    phase = trimmed_data["flux"].to_numpy()
    raw_phase = trimmed_data["raw_phase"].to_numpy()
    Y_imag = trimmed_data["Y_imag"].to_numpy()

    Delta = 136e-6 * e   
    T_kelvin = np.unique(T).item()*1e-3  
    Phi0 = h/(2*e)

    def model_I(phase,I_c):
        return I_c*np.sin(phase)

    def model_II(phase,*harmonics):
        func = sum(A_k*np.sin(n*phase) for n,A_k in enumerate(harmonics,start=1))
        return func

    def model_III(phase,N,tau):
        D = np.sqrt(1-tau*np.sin(phase/2)**2)
        A = N*e*Delta*tau/(2*hbar)
        return A*np.sin(phase)/D*np.tanh(Delta*D/(2*k_B*T_kelvin))

    phase_origin = raw_phase[0]
    raw_phase = raw_phase-phase_origin

    
    def model_phase(raw_phase,model,*parameters):
        
        raw_phase = raw_phase + phase_origin
        def equation(phase,raw_phase):
            return phase+2*np.pi/Phi0*L_loop*model(phase,*parameters)-raw_phase
        return find_root(equation,(raw_phase-2*np.pi,raw_phase+2*np.pi),args=(raw_phase,)).x


    def Y_model(raw_phase,model,*parameters):
        phase = model_phase(raw_phase,model,*parameters)
        dx = 1e-4
        dI_dphi = (model(phase+dx,*parameters)-model(phase-dx,*parameters))/(2*dx)
        return -2*np.pi/(Phi0*omega)*dI_dphi



    def NLL_I(parameters, Y_imag=Y_imag):
        I_c,sigma = parameters
        return 0.5*np.sum(np.log(2 * np.pi * sigma**2) + (Y_imag - Y_model(raw_phase,model_I,I_c*1e-6))**2/sigma**2)

    def NLL_II(parameters, Y_imag=Y_imag):
        harmonics,sigma = parameters[:-1],parameters[-1]
        return 0.5*np.sum(np.log(2 * np.pi * sigma**2) + (Y_imag - Y_model(raw_phase,model_II,*(harmonics*1e-6)))**2/sigma**2)

    def NLL_III(parameters, Y_imag=Y_imag):
        tau,N,sigma = parameters
        return 0.5*np.sum(np.log(2 * np.pi * sigma**2) + (Y_imag - Y_model(raw_phase,model_III,N,tau))**2/sigma**2)

    Result_I = minimize(
        NLL_I,
        x0=[0.4,0.01],
        method="L-BFGS-B",
        bounds=[(0,None),(1e-12,None)],
        jac="3-point"
    )

    Result_II = minimize(
        NLL_II,
        x0=[0.5,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1],
        method="L-BFGS-B",
        bounds=[(None,None)]*10+[(1e-12,None)],
        jac="3-point"
    )

    Result_III = minimize(
        NLL_III,
        x0=[0.5,40,0.01],
        method="L-BFGS-B",
        bounds=[(0,0.999999),(0,None),(1e-12,None)],
        jac="3-point"
    )

    full_fit_result = [Result_I,Result_II,Result_III]
    models = ["Conventional","Higher Harmonic","Andreev"]
    parameter_names = [["I_c","sigma"],[f"A_{i+1}" for i in range(n_harmonics)]+["sigma"],["tau","N","sigma"]]

    for i,result in enumerate(full_fit_result):
        print(models[i])
        print("fit success:", result.success)
        print("negative log-likelihood:", result.fun)
        full_fit_parameters = pd.Series(result.x,index=parameter_names[i])
        output_name = f"Results_{models[i].replace(' ', '_')}.csv"
        full_fit_parameters.to_csv(
            OUTPUT_DIR / output_name,
            index=True,
            header=["estimate"],
        )
        phase_mod = raw_phase%(2*np.pi)

    Y_1 = np.interp(phase_mod,raw_phase,Y_imag)
    Y_2 = np.interp(phase_mod+2*np.pi,raw_phase,Y_imag)
    Y_3 = np.interp(phase_mod+4*np.pi,raw_phase,Y_imag)

    Y_err = np.std([Y_1,Y_2,Y_3],axis=0,ddof=1)
    print(f" average sigma = {np.mean(Y_err)}")
    def norm_res(model,parameters,Y=Y_imag,phase=raw_phase,sigma=Y_err):
        return (Y-Y_model(phase,model,*parameters))/sigma

    def goodness_of_fit(data,model_function,parameters):
        chi2_val = np.sum(norm_res(model_function,parameters,Y=data)**2)
        ndf_val = len(data)-parameters.size
        return {
            "model": model_function.__name__.replace("_"," ").title(),
            "chi2": chi2_val,
            "ndf": ndf_val,
            "reduced_chi2": chi2_val/ndf_val,
            "p_value": chi2.sf(chi2_val,ndf_val)
        }

    num_harmonics = n_harmonics
    model_list = [model_I,model_II,model_III]
    initial_guesses = [[400e-9],[400e-9]+[0]*(num_harmonics-1),[40,0.5]]
    bounds_list = [(0,np.inf),(-np.inf,np.inf),([0,0],[np.inf,0.999999])]
    parameter_names = [["I_c"],[f"A_{i+1}" for i in range(num_harmonics)],["N","tau"]]

    optimals = []
    covariances = []
    phase_list = []
    residual_list = []
    chi2_results = []

    for i,model in enumerate(model_list):

        def fit_function(phase,*parameters):
            return Y_model(phase,model,*parameters)

        popt,pcov = curve_fit(
            fit_function,
            raw_phase,
            Y_imag,
            p0=initial_guesses[i],
            sigma=Y_err,
            absolute_sigma=True,
            bounds=bounds_list[i],
            method="trf",
            x_scale="jac",
            diff_step=1e-5,
            max_nfev=10000
        )

        optimals.append(popt)
        covariances.append(pcov)
        phase_list.append(model_phase(raw_phase,model,*popt))
        residual_list.append(norm_res(model,popt))

        result = goodness_of_fit(Y_imag,model,popt)

        for j,name in enumerate(parameter_names[i]):
            result[name] = popt[j]
            result[f"uncertainty_{name}"] = np.sqrt(pcov[j,j])

        chi2_results.append(result)

    print(f"chi2_summary = {pd.DataFrame(chi2_results)}")
    likelihood_ratio_statistic = 2 * (Result_I.fun - Result_II.fun)
    delta_parameters = len(Result_II.x)-len(Result_I.x)
    approx_p_value = chi2.sf(likelihood_ratio_statistic,delta_parameters)

    likelihood_ratio_table = pd.DataFrame([
        {
            "comparison": "Conventional vs Higher Harmonic",
            "q_delta_minus_2_log_L": likelihood_ratio_statistic,
            "delta_parameters": delta_parameters,
            "approximate_p_value": approx_p_value,
        }
    ])
    print(likelihood_ratio_table)
    PARAMETER_NAMES = ["tau","N"]+[f"A_{i+1}" for i in range(n_harmonics)]+["sigma"]

    comparison = pd.DataFrame(
        [[np.nan,np.nan,*Result_II.x],
        [*Result_III.x[:-1]]+[np.nan]*n_harmonics+[Result_III.x[-1]]],
        index = ["Harmonics", "Andreev"],
        columns = PARAMETER_NAMES
    )

    comparison["DOF"] = [len(Result_II.x),len(Result_III.x)]
    comparison["NLL"] = [Result_II.fun,Result_III.fun]

    k = comparison["DOF"]
    comparison["AIC"] = 2 * k + 2 * comparison["NLL"]
    comparison["delta_AIC"] = comparison["AIC"] - comparison["AIC"].min()

    print(comparison)
    rng = np.random.default_rng(42)

    parameter_names = [f"A_{i+1}" for i in range(n_harmonics)]+["sigma"]
    full_fit_parameters = pd.Series(Result_II.x,index=parameter_names)

    def sample_model_II(full_fit_parameters,rng):
        harmonics = full_fit_parameters.iloc[:-1].to_numpy()
        sigma = full_fit_parameters["sigma"]
        simulated_model = Y_model(raw_phase,model_II,*(harmonics*1e-6))
        return pd.DataFrame({"Simulated Admittance":rng.normal(simulated_model,sigma)})

    bootstrap_rows = []
    number_of_bootstrap_samples = 80

    for sample_index in range(number_of_bootstrap_samples):
        bootstrap_data = sample_model_II(full_fit_parameters,rng)
        bootstrap_fit = minimize(
            NLL_II,
            x0=Result_II.x,
            args=(bootstrap_data["Simulated Admittance"].to_numpy(),),
            method="L-BFGS-B",
            bounds=[(None,None)]*n_harmonics+[(1e-12,None)],
            jac="3-point"
        )
        if not bootstrap_fit.success:
            continue
        bootstrap_parameters = pd.Series(bootstrap_fit.x,index=parameter_names)
        bootstrap_rows.append({"sample": sample_index, **bootstrap_parameters.to_dict()})

    
    bootstrap_results = pd.DataFrame(bootstrap_rows)
    print("Successful bootstrap fits:",len(bootstrap_results))


    return phase,I_paper,model_I,model_II,model_III,Result_I,Result_II,Result_III,n_harmonics,bootstrap_results,full_fit_parameters


def save_results(results):
    phase,I_paper,model_I,model_II,model_III,Result_I,Result_II,Result_III,n_harmonics,bootstrap_results,full_fit_parameters = results
    fig, ax = plt.subplots()

    ax.plot(phase, I_paper, ".", label="Reconstructed CPR")

    ax.set_xlabel(r"Phase $\varphi$ (rad)")
    ax.set_ylabel(r"Supercurrent $I$ (A)")
    ax.set_title("Current–Phase Relationship")
    ax.legend()
    ax.grid(alpha=0.3)

    fig.tight_layout()
    save_figure(fig, "reconstructed_cpr.png")
    plt.show()

    fig, ax = plt.subplots()
    ax.plot(phase,I_paper,".",label="Reconstructed CPR")
    ax.plot(phase,model_I(phase,Result_I.x[0]*1e-6),label="Model I")
    ax.plot(phase,model_II(phase,*(Result_II.x[:-1]*1e-6)),label="Model II")
    ax.plot(phase,model_III(phase,Result_III.x[1],Result_III.x[0]),label="Model III")

    ax.set_xlabel(r"Phase $\varphi$ (rad)")
    ax.set_ylabel(r"Supercurrent $I$ (A)")
    ax.set_title("Current–Phase Relationship")
    ax.legend()
    ax.grid(alpha=0.3)

    fig.tight_layout()
    save_figure(fig, "cpr_model_comparison.png")
    plt.show()
    bootstrap_columns_to_summarize = [f"A_{i+1}" for i in range(n_harmonics)]+["sigma"]

    bootstrap_summary_rows = []
    for column in bootstrap_columns_to_summarize:
        values = bootstrap_results[column]
        bootstrap_summary_rows.append(
            {
                "parameter": column,
                "original_fit": full_fit_parameters[column],
                "bootstrap_mean": values.mean(),
                "bootstrap_std": values.std(ddof=1),
                "p16": np.percentile(values, 16),
                "p84": np.percentile(values, 84),
            }
        )

    bootstrap_summary = pd.DataFrame(bootstrap_summary_rows)
    print(bootstrap_summary)

    
    fig, axes = plt.subplots(3, 4, figsize=(16, 10))
    for axis, column in zip(axes.flatten(), bootstrap_columns_to_summarize):
        axis.hist(bootstrap_results[column], bins=20, alpha=0.75)
        axis.axvline(full_fit_parameters[column], color="black", lw=2, label="fit")
        axis.set_xlabel(column)
        axis.set_ylabel("bootstrap samples")
        axis.legend(fontsize=8)
    axes.flatten()[-1].set_visible(False)
    fig.tight_layout()
    fig = axes[0, 0].figure
    save_figure(fig, "fourier_bootstrap_distributions.png")
    plt.show()
    from pandas.plotting import scatter_matrix

    
    pair_plot_columns = [f"A_{i+1}" for i in range(n_harmonics)]+["sigma"]

    
    pair_plot_data = bootstrap_results[pair_plot_columns].copy()
    pair_plot_correlation = pair_plot_data.corr()

    
    axes = scatter_matrix(
        pair_plot_data,
        figsize=(20, 20),
        diagonal="hist",
        alpha=0.65,
        s=18,
    )

    
    for row_index, y_column in enumerate(pair_plot_columns):
        for column_index, x_column in enumerate(pair_plot_columns):
            axis = axes[row_index, column_index]
            if row_index == column_index:
                axis.axvline(full_fit_parameters[x_column], color="black", lw=1.5)
            else:
                axis.axvline(full_fit_parameters[x_column], color="black", lw=0.8, alpha=0.6)
                axis.axhline(full_fit_parameters[y_column], color="black", lw=0.8, alpha=0.6)

            if column_index > row_index:
                rho = pair_plot_correlation.loc[y_column, x_column]
                axis.text(
                    0.05,
                    0.88,
                    rf"$\rho={rho:.2f}$",
                    transform=axis.transAxes,
                    fontsize=10,
                    bbox={"facecolor": "white", "edgecolor": "0.8", "alpha": 0.85},
                )

    fig = axes[0, 0].figure
    fig.suptitle("Bootstrap pair plot for fitted harmonic parameters", y=1.02)
    fig.tight_layout()
    save_figure(fig, "fourier_bootstrap_pairplot.png")
    plt.show()


def main():
    inputs = load_or_generate_inputs()
    observables = define_observables(inputs)
    results = analyze(observables)
    save_results(results)


if __name__ == "__main__":
    main()
