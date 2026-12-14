# PHYS690 Final Project Template

Use this repository to develop an independent computational physics project. The project is intentionally open-ended: you define the research question, physical observables, data or simulation inputs, analysis procedure, uncertainty treatment, and criteria for evaluating your results. Choose a scope that can be completed and explained clearly.

The notebook is a planning and analysis scaffold, not a prescribed experiment. Adapt or replace its sections as your question requires. You may use public data, course-provided data, or a computational model. Discuss the project scope and data source with the instructor when needed.

## Repository layout

```text
.
├── .github/
│   └── PULL_REQUEST_TEMPLATE.md
├── .gitignore
├── README.md
├── requirements.txt
├── data/
│   └── raw/                 # source data; keep large/private data out of Git
├── figures/                 # final figures
├── notebooks/
│   └── final_project.ipynb
├── outputs/                 # compact tables and generated results
└── scripts/
    └── run_analysis.py      # scaffold for a reproducible workflow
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

## Develop your project

Start by stating a focused physical question and why its answer matters. Then define the observable(s) you will calculate or measure, including units and how they connect to the physical question. Explain the origin and selection of your data or the assumptions in your simulation. Develop a procedure that another student can follow, and justify the model and numerical or statistical methods you choose.

Use methods from the course where they fit your question. Your project should make uncertainty and limitations visible: identify relevant sources of uncertainty, check the behavior of your analysis, compare reasonable choices when useful, and state what your results do and do not establish. The appropriate methods depend on the project; no particular fitting, resampling, Bayesian, or simulation method is required for every topic.

## Final deliverables

Your repository should contain:

- A concise research question, physical motivation, and relevant references.
- Data or simulation provenance, selection choices, and assumptions.
- Defined observables with units and a reproducible analysis procedure.
- A notebook, script, or combination that runs from a clean environment and regenerates the reported results.
- Clear figures and compact tables that support the conclusions.
- Appropriate uncertainty estimates, diagnostics, and checks for sensitivity to important assumptions.
- A discussion of limitations and the interpretation the evidence supports.
- This README updated with exact commands to reproduce the final analysis.

Save final figures in `figures/` and compact generated tables in `outputs/`. Keep exploratory files out of the repository. Do not commit `.venv/`, secrets, or large data files. If your source data are too large or have sharing restrictions, document where they can be obtained and provide code that loads them from `data/raw/` without committing them. Include data and software citations.

The starter script gives a possible structure for a reproducible workflow. Adapt its functions to your project or replace it with an equivalent script. If the notebook alone is the final workflow, state that and provide the command or steps needed to run it from a fresh kernel.

## Submission

Keep your repository private inside the `WM-PHYS690-Fall2026` GitHub organization. Make meaningful commits as you work, then push your final work.

Finally, submit a pull request from the `submission` branch into `main` in your private project repository. This will inform Prof. Stevens that your submission is ready to be evaluated.
