"""Starter structure for a reproducible final-project analysis.

Adapt these functions to your research question, observables, and data source.
The script should run independently of notebook variables and regenerate the
final figures and tables described in README.md.
"""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data" / "raw"
FIGURE_DIR = ROOT / "figures"
OUTPUT_DIR = ROOT / "outputs"


def load_or_generate_inputs():
    """Load source data or generate the inputs for your computational study."""
    # TODO: Document the source, selection, units, and any preprocessing.
    raise NotImplementedError


def define_observables(inputs):
    """Calculate or select the physical observable(s) used in your question."""
    # TODO: State how each observable connects to the physical question.
    raise NotImplementedError


def analyze(observables):
    """Apply and justify the model, numerical method, or statistical analysis."""
    # TODO: Include suitable uncertainty estimates and analysis checks.
    raise NotImplementedError


def save_results(results):
    """Save final figures to figures/ and compact tables to outputs/."""
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    # TODO: Save the results needed to reproduce your conclusions.
    raise NotImplementedError


def main():
    inputs = load_or_generate_inputs()
    observables = define_observables(inputs)
    results = analyze(observables)
    save_results(results)


if __name__ == "__main__":
    main()
