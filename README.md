# Statistical-Mechanics
Computational physics projects in statistical mechanics, phase transitions and numerical simulations using Python.

## Project status

This portfolio is being built step by step. Each project is labelled with one of three states:

| Label | Meaning |
| --- | --- |
| ✅ **Completed** | Code is written, checked against known results, and the results are documented |
| 🚧 **In progress** | Work has started, but it is unfinished or not yet verified |
| 📋 **Planned** | Scope and method are outlined; there is no code and there are no results yet |

| Project | Status | What it covers |
| --- | --- | --- |
| [Ising Model](ising_model/README.md) | 📋 Planned | Monte Carlo simulation of the 2D Ising model, compared with exact results |
| [Lee-Yang Zeros](lee_yang_zeros/README.md) | 📋 Planned | Zeros of the partition function in the complex magnetic-field plane |
| [Phase Transitions](phase_transitions/README.md) | 📋 Planned | Mean-field theory, critical behaviour and finite-size scaling |
| [Statistical Mechanics Notes](statistical_mechanics_notes/README.md) | 🚧 In progress | Draft theory notes supporting the three projects |

No project is completed yet, and this repository does not currently report any numerical results of its own.

## Repository structure

```
Statistical-Mechanics/
├── ising_model/                    project README and figures/
├── lee_yang_zeros/                 project README and figures/
├── phase_transitions/              project README and figures/
├── statistical_mechanics_notes/    theory notes
└── requirements.txt                Python dependencies
```

## Setup

The projects will use Python with NumPy, SciPy and Matplotlib:

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```
