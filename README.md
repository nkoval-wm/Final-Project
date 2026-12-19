## Repository layout

```text
.
├── .github/
│   └── PULL_REQUEST_TEMPLATE.md
├── .gitignore
├── README.md
├── requirements.txt
├── data/
│   └── raw/
│       └── device_d1_microwave_admittance.npz
├── figures/
│   ├── reconstructed_cpr.png
│   ├── cpr_model_comparison.png
│   ├── fourier_bootstrap_distributions.png
│   └── fourier_bootstrap_pairplot.png
├── notebooks/
│   └── Final.ipynb
├── outputs/
│   ├── Results_Andreev.csv
│   ├── Results_Conventional.csv
│   └── Results_Higher_Harmonic.csv
└── scripts/
    └── run_analysis.py
```

## Setup

Open the repository folder in VS Code and use **Terminal > New Terminal**.

On macOS:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

On Windows Git Bash:

```bash
python -m venv .venv
source .venv/Scripts/activate
python -m pip install -r requirements.txt
```

Select the `.venv` kernel for the notebook. Add packages to `requirements.txt` as your project needs them. Record package versions and any nonstandard setup that affects the results.


## Goals/Results

The goal of this project was to evaluate the current-phase relationship (CPR) extracted from Device 1 in Liu et al.'s study of Josephson junctions ([paper](https://arxiv.org/html/2412.17550v1)). The CPR describes the supercurrent as a function of the phase difference across a junction.

The researchers represented the CPR using a Fourier expansion,

$$
I_J(\varphi) = \sum_{k=1}^{10} A_k \sin(k\varphi).
$$

We compared this ten-harmonic model with two alternatives: the conventional sinusoidal CPR and an Andreev bound-state model. We focused on the Device 1 data at \(T=20\ \mathrm{mK}\) and \(V_g=-1.5\ \mathrm{V}\), fitting the models to the imaginary admittance.

For this selected dataset, our results favor the ten-harmonic Fourier model over the Andreev and conventional sinusoidal models. This supports the Fourier model as the best description among the three tested, under the assumptions used in the analysis.

Our analysis included:
- Fitting each model using negative log-likelihood.
- Comparing goodness of fit using a chi-squared analysis, a likelihood-ratio test, and AIC.
- Using a parametric bootstrap to examine uncertainty and correlations in the Fourier coefficients.



## Note on AI usage

AI was used as a learning tool to better understand the mathematics underpinning josephson junctions. 

Furthermore, the Codex extension of VS code was used in several instances to idenitfy syntax errors and to construct the plots in a more aesthethetically pleasing way. 

the branch diagram included in this ReadMe section, the latex for several equations in the Notebook Markdowns, and a clarity/grammar check of the scientific summary was also done with the assistance of AI.

