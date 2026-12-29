# Well and separator inventories

The Rust functions in [inventory](../src/inventory.rs) advance one interval and return a new state. Failed trials leave the accepted state unchanged. See [executable examples](../tests/inventory.rs). All pressures are absolute Pa, times are seconds and component amounts are standard m³. Both APIs use backward Euler.

For constant wellbore storage C in m³/Pa, the effective volume change is ΔV = Δt (q_in − q_out) and Δp = ΔV / C. Supply both volumetric rates in m³/s on a single effective volume basis, with consistent standard component feed. The outlet composition is (U_old + Δt F_in) / (V_old + Δt q_in). A closed wellhead permits positive afterflow. A negative net rate draws on storage. The driver must balance this pressure with the formation and production controls. This lumped model omits segregation and temperature change.

For a pressure-controlled vessel with common residence time τ, discharge is F_out = (U_old + Δt F_in) / (τ + Δt). Retained amounts are τ F_out. The equilibrium flash splits the outlet into three streams at vessel pressure. There is no separate level or pressure controller. An initially empty vessel receiving constant feed for one residence time discharges half the inlet rate in this discretization. With zero feed the next equal step halves the retained inventory.

The tests compare a 1 m³ volume increment to a 1 MPa pressure rise and check oil, water and total gas independently through filling, withdrawal and drain-down. These are numerical checks on synthetic data.
