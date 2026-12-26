# Signed producer crossflow

Use `Session::new(&deck, &options)?.with_producer_crossflow()?` for the Cartesian FIELD solver. The same method follows `Session::new_cuda`. Select the policy before accepting any interval. Changing the policy invalidates outstanding trials. Without this call, reversed connections close and the existing startup rule applies.

An open producer may deliver part of its inflow to another completion. Positive rates withdraw components from a cell. Negative rates return them to the cell. The well rate is the signed sum. Integrate each connection over the accepted interval in days to obtain its signed volume. Only the net well production enters the field ledger. Shut wells have zero flux. Injectors retain one-way flow.

## Eliminating the mixed well

Let $b$ be bottomhole pressure at the well datum, $h_j$ the hydrostatic correction at connection $j$, and $d_j=p_{o,j}-h_j-b$ in psi. Write $a_k=1/B_k$ and $m_k=k_{rk}/(\mu_k B_k)$ for oil, water and gas. $WI_j$ converts mobility times pressure to a reservoir volume rate. For $d_j>0$ the local component rates are

$$
q_j=WI_j d_j (m_o+R_v m_g,\ m_w,\ m_g+R_s m_o).
$$

Let $Q=(O,W,G)$ sum the positive inflows in STB/day, STB/day and Mscf/day. Assume instantaneous homogeneous mixing without wellbore storage. Removing any fraction of $Q$ leaves the same composition. To convert $Q$ to reservoir barrels per day at a returning cell, invert the local oil and gas component transformation using that cell's $R_s,R_v$ and formation volume factors

$$
V_j(Q)=\frac{(O-R_v G)/a_o+(G-R_s O)/a_g}{1-R_s R_v}+W/a_w.
$$

The receiving connection uses total reservoir mobility $M_j=\sum_k m_k/a_k$. Its signed rate for $d_j\le0$ is

$$
q_j=Q\frac{WI_j M_j d_j}{V_j(Q)}.
$$

The conversion requires a positive determinant and positive total reservoir volume. This is a local black-oil conversion. It does not model compositional equilibrium along a tubing string. A producer with no available inflow, or unable to sustain net production at the pressure floor, closes all connections. This model excludes internal circulation in a shut well.

For rate control, first solve the ordinary one-way well. Its pressure bounds the mixed solve from above because returns reduce surface production. If a return is present, bracket the target between the producer floor and this upper bound, taking the floor when the target is unavailable. For a binding target $k$ define $F=\sum_j q_{j,k}-q_{\mathrm{target}}$. For each cell variable $x$, the implicit pressure derivative is $db/dx=-F_x/F_b$. Differentiate the mixed fluxes again with this derivative to include the dependence of every receiver on the upstream composition. Fixed-pressure control uses $db/dx=0$.

## Column initialization and history

For a new rate-controlled producer, seed the datum at 0.99 times the pressure of the first completed cell. For fixed bottomhole pressure use the specified pressure. Start with a pure target-phase column and cell pressures at the perforations. Solve the well once at frozen initial conditions, then flash the predicted mixture at the mean of the two pressures bounding each segment. The prediction contributes no storage or ledger increment. Later steps use accepted flows and pressures. Accumulate signed rates from the lowest completion up, then use absolute component magnitudes to compute segment density. This supports a downward-flowing lower segment. For no flow the fallback is local target-phase density. The head increment is $\rho\,\Delta z/144$ psi with signed depth changes in ft and density in lb/ft³.

OPM Flow release 2024.10 supplied the comparison conventions. `SingleWellState.cpp` and `WellState.cpp` describe cold-start pressures and rates. `StandardWellConnections.cpp` computes column mixtures, and `StandardWell_impl.hpp` contains the producing and receiving connection laws. Darcy eliminates the pressure and mixed composition within each reservoir residual evaluation. Agreement with Flow depends on control handling, fluid properties and convergence tolerances.

## Verification

`cargo test --release --locked --test crossflow` checks two hydraulically isolated layers with constant formation factors, explicit rate and pressure controls, shut-in, rollback, signed segment heads and independent cell inventories. Add `--features cuda` on an NVIDIA host for the matching device test. `cargo test --release --locked --lib mixed_live_oil` checks a live-oil and wet-gas mixture with two source cells and one receiver. It verifies the reservoir-volume conversion and compares all nine three-by-three Jacobian blocks to centered finite differences under oil rate, gas rate and pressure control.
