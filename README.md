# Modeling Steam Methane Reforming in Python

Undergraduate research project (CHE411). The goal is to build, step by step, a 1-D model of a **steam methane reforming (SMR)** reactor: a catalyst-packed tube where methane and steam react to form hydrogen. The model predicts how pressure, temperature, conversion and species flows change along the reactor.

The work starts with simple textbook packed-bed reactor (PBR) problems and adds physics one piece at a time, until it reaches a non-isothermal, multi-reaction model of an industrial reformer tube.

## Reactions and kinetics

The model uses the three-reaction Ni-catalyst network and the rate expressions from:

> Xu, J. and Froment, G. F. (1989). *Methane steam reforming, methanation and water-gas shift: I. Intrinsic kinetics.* AIChE Journal, 35(1), 88–96.

| # | Reaction | ΔH°₂₉₈ (kJ/mol) |
|---|----------|-----------------|
| 1 | CH₄ + H₂O ⇌ CO + 3 H₂ (steam reforming) | +206.1 |
| 2 | CO + H₂O ⇌ CO₂ + H₂ (water-gas shift) | −41.15 |
| 3 | CH₄ + 2 H₂O ⇌ CO₂ + 4 H₂ (overall reforming) | +164.9 |

The rate expressions are Langmuir–Hinshelwood–Hougen–Watson (LHHW) type, with the adsorption term

DEN = 1 + K_CO·P_CO + K_H₂·P_H₂ + K_CH₄·P_CH₄ + K_H₂O·P_H₂O / P_H₂

Rates are reported per kg of catalyst, in kmol/(kg_cat·h), with partial pressures in bar.

## Repository contents

The scripts are named for the month they were written and show how the model developed.

| Script | What it models | Status |
|--------|----------------|--------|
| `M1 Model.py` | First attempt at a full SMR tube model (12 m × 0.1 m tube, catalyst bed properties, feed composition) | Unfinished; does not run |
| `Jan.py` | Warm-up: concentration map in a laminar-flow tube with no radial mixing, plus Ergun/PBR helper functions | Runs |
| `Feb.py` | Isothermal PBR with pressure drop (ethane → ethylene + H₂ textbook example) | Runs |
| `Mar.py` | Isothermal SMR PBR using Xu & Froment kinetics; mole balances on 5 species plus pressure drop | Runs, but the solver stops early (see Known issues) |
| `Apr.py` | Non-isothermal SMR PBR: adds an energy balance with an external heater, temperature-dependent ΔH_rxn, and real tube dimensions | Runs to completion; results not yet validated |

## Requirements

- Python 3.9 or newer
- NumPy
- SciPy (`scipy.integrate.solve_ivp`)
- Matplotlib

Install with:

```bash
pip install numpy scipy matplotlib
```

It is a good idea to add a `requirements.txt` with these three packages.

## How to run

Each script runs on its own and opens its plots in a window, one after another (close one to see the next):

```bash
python Jan.py
python Feb.py
python Mar.py
python Apr.py
```

Quote the file name for the first model, because it has a space: `python "M1 Model.py"` (this script is not finished yet).

What each script plots:

- `Jan.py`: concentration across the tube radius and along its length (heat map)
- `Feb.py`: pressure ratio and conversion against catalyst weight
- `Mar.py`: pressure ratio, CH₄ conversion and species molar flows against catalyst weight
- `Apr.py`: the same as `Mar.py`, plus temperature and the H₂ produced / CH₄ consumed ratio

## Model assumptions

- Steady state, 1-D plug flow (no axial dispersion, no radial gradients)
- Ideal gas
- Pseudo-homogeneous bed: gas and catalyst at the same temperature, intrinsic kinetics (effectiveness factor = 1)
- Pressure drop from the simplified PBR form, dp/dW = −(α / 2p)·(F_T / F_T0)·(T / T0)
- Constant heat capacities (Cp/R at 298 K)
- Heat input from the furnace modeled as U·a·(T_a − T) with a constant wall temperature T_a
- Independent variable is catalyst weight W; tube length is L = 4W / (ρ_cat·π·D²)

## Main parameters (`Apr.py`)

| Parameter | Value |
|-----------|-------|
| Tube inner diameter | 0.1 m |
| Tube length | 12 m |
| Catalyst bulk density | 2355.2 kg/m³ |
| Inlet temperature | 1000 K |
| Inlet pressure | 1 bar |
| Feed (CH₄ / H₂O / CO / CO₂ / H₂) | 10 / 30 / 0.1 / 0.1 / 0.1 kmol/s |
| Heater temperature, U·a | 1500 K, 1 |

## Current status

The isothermal and non-isothermal SMR models run, but their results are not yet physically trustworthy. `Apr.py` currently predicts about 12% CH₄ conversion, which is far below equilibrium for these conditions. The issues below explain most of that gap.

## Known issues

1. **Species order (`Mar.py`).** The rate function reads flows in the order CH₄, H₂O, CO, H₂, CO₂, but the initial conditions and derivatives use CH₄, H₂O, CO, CO₂, H₂. CO₂ is treated as H₂, and the solver fails partway through.
2. **Adsorption constants.** The pre-exponential factors and the adsorption enthalpies are paired with the wrong species in DEN. The enthalpies are in kJ/mol, but R is in J/(kmol·K), so they need to be multiplied by 10⁶.
3. **Reaction 3 equilibrium term.** It should use P_CO₂, not P_CO: (P_CH₄·P_H₂O² − P_H₂⁴·P_CO₂ / K₃).
4. **Energy balance sign.** dT/dW should be [Σ rᵢ·(−ΔH_rxn,i) + U·a·(T_a − T)] / Σ Fᵢ·Cp,ᵢ. The current code adds +ΔH, so the endothermic reactions heat the gas.
5. **Heat capacity typo.** `Cp_data[i]**8.314` should be `Cp_data[i]*8.314`.
6. **ΔH_rxn(T) correction.** It should be ΔH_rxn(T) = ΔH_rxn(T_ref) + Σⱼ νᵢⱼ·Cp,ⱼ·(T − T_ref), summed over species j. The code indexes Cp by reaction instead of species. The adsorption enthalpies should not get a Cp correction.
7. **Units.** Rates are in kmol/(kg_cat·h), but feeds are in kmol/s. Convert one so that they match.
8. **Operating pressure.** Industrial reformers run at about 20–30 bar. `Apr.py` uses 1 bar.
9. **Pressure-drop parameter.** α is set by hand. It should be calculated from the Ergun equation using the bed porosity, particle size and gas properties.
10. **Plots.** The species legend does not match the array order. The H₂/CH₄ ratio uses the wrong columns. Most x-axes are labeled catalyst weight even where length is plotted.
11. **`M1 Model.py`** has syntax errors and placeholder functions.

## Next steps

1. Fix the issues above, starting with units, species order and the kinetic constants.
2. Check the model:
   - Compare the outlet composition with an equilibrium calculation at the outlet T and P.
   - Reproduce a published case, such as the industrial reformer in Xu & Froment (1989) Part II or a textbook SMR example.
3. Run at realistic conditions (about 25–30 bar, steam/carbon ≈ 3, realistic per-tube flows).
4. Add the Ergun pressure drop and a catalyst effectiveness factor.
5. Run parameter studies on wall temperature, steam/carbon ratio and pressure.
6. Clean up the code: one shared module for kinetics and properties, a single main model file, consistent units in comments, a `requirements.txt` and short, descriptive commit messages.

## References

- Xu, J. and Froment, G. F. (1989). Methane steam reforming, methanation and water-gas shift: I. Intrinsic kinetics. *AIChE Journal*, 35(1), 88–96.
- Xu, J. and Froment, G. F. (1989). Methane steam reforming: II. Diffusional limitations and reactor simulation. *AIChE Journal*, 35(1), 97–103.
- Fogler, H. S. *Elements of Chemical Reaction Engineering* (packed-bed reactors with pressure drop).
