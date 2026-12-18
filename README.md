# Heating values and exergy in pre-combustion reforming

Habib Hamam · v1.0.0 · MIT

Five reformate heating values, a water-gas shift cycle check, reaction balances, equilibrium conventions and the distinction between chemical exergy recovery and a Carnot-factor ratio. No plant performance is simulated.

[Open the calculator](https://hamamh66.github.io/reforming-thermochemistry/) or download index.html and open it in a browser. All calculations run locally.

Run python3 verify.py with assertions enabled or run all cells in [Hamam_Reforming_Checks.ipynb](Hamam_Reforming_Checks.ipynb) in Python 3.9 or later. Compare with results.txt. No external packages or downloads are needed for the checks.

## Inputs and scope

[Review under discussion](https://doi.org/10.1016/j.pecs.2026.101311). Standard gas data from [NIST SRD 69](https://doi.org/10.18434/T4D303) for water, CO and CO2. The molar masses are 16.04246, 32.04186 and 17.03052 g/mol for methane, methanol and ammonia. The temperature comparison uses [Fuel 429, 140722](https://doi.org/10.1016/j.fuel.2026.140722). Standard chemical exergies are from Moran and Shapiro, Fundamentals of Engineering Thermodynamics, 5th ed., Table A-26, Model II. The related [ammonia benchmark](https://doi.org/10.5281/zenodo.25363564) covers the source calculation. The present release evaluates the review tables independently.

The license applies to the original software. Source publications are excluded.
