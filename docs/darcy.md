# A coupled step with Darcy

[This example](../python/rumbal/darcy.py) solves a production rate and bottomhole pressure (BHP) together. Darcy advances a compressible rock volume for one day under an imposed BHP. Rumbal calculates the BHP required to lift that oil to a fixed outlet pressure. The driver changes the imposed pressure until the two agree.

## Reproduce

Use the CPU command from a separate Darcy checkout. The paths below assume it is next to Rumbal. Both projects build independently. Use only the supplied [trusted deck template](../examples/darcy/dead_oil.DATA.in), since Darcy supports file includes and the driver assumes the exact geometry, fluid and controls in this example.

```sh
cargo build --locked
cargo build --locked --release --manifest-path ../darcy/Cargo.toml --bin darcy

export PYTHONPATH=python
export RUMBAL_BIN=target/debug/rumbal
export DARCY_BIN=../darcy/target/release/darcy
python3 -m rumbal.darcy examples/darcy/dead_oil.DATA.in
python3 -m unittest discover -s tests -p test_darcy.py -v
```

The command accepts `--darcy` and `--rumbal` executable paths and `--outlet-pa` in absolute pascals. It returns one JSON report on stdout. The bridge tests that invoke both executables run only when both environment variables are set. For a pressure sweep use the same function in Python.

```python
from rumbal.darcy import PSI_PA, solve_example

for pressure in [200, 500]:
    report = solve_example("examples/darcy/dead_oil.DATA.in",
                           outlet_pressure_pa=pressure * PSI_PA)
    print(pressure, report["volume_produced_m3"], report["pressure_residual_pa"])
```

## Physical boundary

The cell is 1000 × 1000 × 50 ft with porosity 0.2 and initial pressure 3000 psia. Its sole perforation, the BHP reference and the tubing inlet coincide at a depth of 5000 ft. Darcy handles the completion. Rumbal adds only the 1524 m vertical tubing, with 70 mm internal diameter and 45 µm roughness. This counts drawdown and hydrostatic head exactly once each.

Oil fills all pore space, with unit relative permeability, unit formation volume factor and viscosity 1 cP. The required gas table is inactive. Darcy's reported field oil rate is the rate of this one producer. Because the oil volume factor is one, the stock tank and flowing volumes coincide. A second well, free gas, gas in solution, changing fluid properties or a second time step would require a different adapter.

| Darcy datum | Quantity passed to or returned by the bridge |
|---|---|
| `WBHP_P1`, `FPR` in psia | Absolute pressure in Pa, multiplied by 6894.757293168 |
| `FOPR` in STB/day | End rate in m³/s, multiplied by 0.158987294928 / 86400 |
| `FOPT` in STB | Actual integrated volume in m³, multiplied by 0.158987294928 |
| `DENSITY` oil value 50 lb/ft³ | Density of 50 × 0.45359237 / 0.3048³ kg/m³ |

The conversion factors follow the pound, standard gravity, international inch and 42 US gallon petroleum barrel definitions. [NIST Guide to the SI, Appendix B.8](https://www.nist.gov/pml/special-publication-811/nist-guide-si-appendix-b-conversion-factors/nist-guide-si-appendix-b8)

For a trial pressure $b$, start a fresh Darcy process from the same initial state. For its end rate $q(b)$, evaluate

$$
R(b) = b - p_{out} - \rho g H - \Delta p_f(q(b)).
$$

Bisection on 15 to 3000 psia stops when $|R| \leq 1$ Pa. As BHP increases the rate falls and lift friction falls, so the residual increases. Zero flow at the static limit is a valid endpoint. Excess backpressure gives a bracket error. Every trial is discarded except the accepted report. This costs repeated process launches but ensures that numerical iterations never deplete the reservoir multiple times.

The driver checks the CSV and stderr JSON produced by Darcy's CPU command. It requires one cell, one accepted step, one day, one reported well, no gas or water flow, consistent BHP and a relative oil inventory error at most $10^{-10}$. In a **single backward Euler step**, production equals end rate times duration. The adapter checks this against `FOPT` and rejects subdivisions. In general an end rate cannot recover cumulative production.

## Independent check of the discrete equations

An [independent calculation](../tests/test_darcy.py) eliminates the unknown reservoir pressure and solves directly in **rate**. It runs even without either executable. This tests numerical coupling and implementation of the stated laws. It does not measure model error against observations.

Let $q$ be in m³/s, $U = 86400 q$ the one-day withdrawal in m³ and $V_0 = 10^7(0.3048)^3$ the initial pore volume in m³. In Darcy's quadratic rock law $V/V_0 = 1+x+x^2/2$, where $x = 8\times 10^{-6}(p-3000)$ and $p$ is in psia. Conservation gives $U=V_0-V$. The physical root continuous from $x=0$ gives

$$
x = \frac{-2U/V_0}{1+\sqrt{1-2U/V_0}},\qquad
p=3000+\frac{x}{8\times 10^{-6}},\qquad
b_{\mathrm{psia}} = p - \frac{86400q}{4\,(0.158987294928)}.
$$

The last equality follows from the specified completion productivity of 4 STB/day/psi. Convert $b$ back to Pa, then subtract the required inlet pressure. For reproduction of the two reference values below, bisect the rate on [0, 0.02] m³/s for 60 iterations. At both flowing roots the Reynolds number exceeds 60,000. For each trial use $v=4q/(\pi D^2)$, $Re=\rho v D/\mu$, $f_0=0.02$ and twenty fixed-point updates

$$
f_{k+1} = \left[-2\log_{10}\left(\frac{\epsilon}{3.7D}+\frac{2.51}{Re\sqrt{f_k}}\right)\right]^{-2},\qquad
\Delta p_f = f_{20}\frac{L}{D}\frac{\rho v^2}{2}.
$$

This uses a different unknown and friction iteration from the two executables. For these two pressures all trial midpoints are turbulent.

| Outlet (psia) | Reference rate (m³/s) | Reference BHP (psia) | Coupled volume (m³) | Coupled residual (Pa) |
|---:|---:|---:|---:|---:|
| 200 | 0.0057650601349 | 1996.68724 | 498.101258 | −0.964 |
| 500 | 0.0041968319254 | 2269.64967 | 362.606296 | −0.266 |

The table shows one local CPU run. The adjacent Darcy checkout had uncommitted changes. Use the equations and tolerances for comparison across versions. The 1 Pa residual implies at most 1 Pa BHP error for the monotone exact discrete model. The completion productivity bounds the corresponding rate sensitivity by about $1.07\times10^{-9}$ m³/s/Pa. The test allows $1.2\times10^{-9}$ m³/s for the rate, plus a separate $4\times10^{-6}$ m³ limit on the volume residual, slightly above the requested $10^{-11} V_0$ Darcy balance tolerance. The 1 Pa threshold is a numerical choice for this example. It says nothing about uncertainty in viscosity, productivity, tubing roughness or time discretization.

## Contract for a general adapter

For efficient multiwell forecasts a future Darcy API would need to expose the following operations. This example implements the single-step experiment above. The [multiphase driver](darcy-production.md) also supports small multiwell forecasts by replaying entire schedule prefixes.

1. Start from an immutable accepted reservoir state and propose a common end time, limited by the next control change.
2. Supply trial pressures by stable well ID at agreed datum elevations. Return per-well signed component rates, cumulative component increments, control status and residual diagnostics. Agree on oil, water and gas order, surface reference conditions and the sign of production. Field sums cannot identify individual rates.
3. Return optional derivatives of well rates with respect to **all** trial BHPs, including reservoir interference. A shared surface network adds another source of off-diagonal terms.
4. Match the pressures and component balances at a common time. If a participant needs a shorter step, restore both to the same checkpoint and retry. Commit exactly once after both converge. Check globally integrated component closure using the accepted increments.
5. Test rollback, changes in active controls, shared manifolds, datum shifts, subdivisions and restart equivalence before extending the single-well evidence to field forecasts.
