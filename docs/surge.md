# Rapid closure on an elastic line

Use [Surge](../src/surge.rs) with a specified effective acoustic speed incorporating wall compliance. The [worked tests](../tests/surge.rs) give examples. Inputs are absolute pressure in Pa, velocity and celerity in m/s, density in kg/m³, time in s and lengths in m. The coordinate starts at the fixed pressure inlet and ends at the closing valve. The discharge velocity decreases linearly to zero, or steps to zero immediately after the initial sample. Valve area would require a different boundary condition.

With constant density ρ in the coefficients and wave speed a, the small Mach number equations are

    p_t + ρ a² u_x = 0
    u_t + p_x / ρ = −f u |u| / (2 D)

The characteristic variables p ± ρ a u advance one cell per step, with Δt = Δx/a. Integrate the signed Darcy friction source explicitly at the foot of each characteristic. Initial pressure includes the steady friction gradient. The supply reflects with fixed pressure and the closed end with zero velocity. The first sample is pre-closure, so a step reaches a grid sensor on the first step after the theoretical arrival. Refine to resolve short ramps.

A synthetic 1,200 m frictionless line at 3.5 MPa with ρ = 1,000, u = 0.85 and a = 1,000 gives the Joukowsky increment ρ a u = 850,000 Pa. The wave crosses the line in 1.2 s. The valve sees an opposite increment after 2.4 s and a 4.8 s ramp halves the peak. Run `cargo test --test surge` to check the valve trace and midpoint arrival on 60, 120 and 240 cells.

This model omits variable void fraction, gas breakout, vapor cavities, thermal effects, unsteady friction and line branches. Rejecting nonpositive pressure does not detect vapor pressure crossing. Check the applicable pressure range separately. The observer can receive valid early states before a later failure.
