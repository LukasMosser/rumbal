# Coupled Modeling of Multiphase Flow in Subsurface Reservoirs and Surface Production Networks

## Abstract

We investigate the effect of the operating conditions of a surface production network on the production of hydrocarbons from a subsurface reservoir. We represent the reservoir by a number of communicating, spatially averaged volumes or, alternatively, by a spatial distribution of rock and fluid properties defined on a computational grid. For a given set of bottom-hole pressures we obtain the rates at which the individual components of the reservoir fluids enter the wells. We use these rates to compute the pressures required to transport the fluids to a common separator. We solve the resulting system of non-linear equations for the bottom-hole pressures. We illustrate the coupling procedure on a set of synthetic examples and investigate to what extent agreement in the production of a well implies agreement in the rates obtained from the individual layers intersected by the well. Furthermore, we consider the estimation of reservoir properties from a limited number of pressure measurements and the selection of operating conditions in the presence of uncertainty in the model parameters.

## Introduction

In producing hydrocarbons from the subsurface we are usually interested in the amount of oil and gas which may be recovered from a given geological formation. A considerable amount of information concerning the properties of the rocks may be available in the immediate vicinity of a well. The production measured at the surface, on the other hand, may be due to the flow of fluids into the well from a number of spatially separated regions of the subsurface. The relative contribution of each of these regions to the total production of the well is usually unknown.

Consider, for example, a well intersecting two permeable layers. We may measure the volume of water injected into the well with a high degree of accuracy. A large number of distributions of the injected water amongst the two layers will, however, yield the same measurement. If only one of the two layers is in communication with a neighboring production well, these distributions may lead to considerably different predictions of the water production at the neighboring well.

An additional difficulty in interpreting production data arises due to the fact that a number of wells may be connected to the same surface facilities. A change in the production of one well leads to a change in the pressure loss along the common flow-line and consequently in the production of the remaining wells. We may therefore observe interference between two wells in the absence of any communication between the geological formations from which the wells produce.

In this work we consider both mechanisms of well interference. We first formulate the forward problem in terms of the amounts of oil, water and gas contained within a volume of porous rock. We subsequently relax the assumption of a spatially uniform pressure distribution and allow for the exchange of fluids between a number of such volumes. We combine the solution of the resulting material balance equations with a calculation of the pressure distribution along the wells and the surface production network. This allows us to vary the representation of the subsurface while retaining the same description of the production facilities.

We use the implementation in Rumbal {{tag}} and the reservoir simulator Darcy throughout this work. The numerical examples, with the exception of the comparisons to laboratory measurements, are synthetic.

## Problem Definition

### The forward problem

Let $\mathbf m(\mathbf x)$ denote the spatial distribution of the model parameters, such as the porosity and the permeability of the rocks, and let $\mathbf u(t)$ denote a set of imposed operating conditions. We denote by $\mathbf d$ a set of observations of the production system. We may write

<!-- equation forward -->
$$
\mathbf d=\mathcal S(\mathbf m,\mathbf u)+\boldsymbol\epsilon ,
$$

where $\mathcal S$ is the forward modeling operator and $\boldsymbol\epsilon$ represents the error in the observations. The quantities which constitute the observations depend on the manner in which the wells are operated. In the case of a well producing at a prescribed rate we may, for example, use the measured bottom-hole pressure as an observation. If we prescribe this pressure in our simulation, we are interested in the corresponding rate of production.

We denote by $\mathbf b$ the bottom-hole pressures of the production wells at a given time. For brevity we omit the dependence on the previously obtained state of the reservoir. We obtain a set of component rates $\mathbf Q$ by solving the reservoir problem $\mathcal R$. The pressure required to lift the fluids from the reservoir to the separator is obtained by solving a second forward problem $\mathcal P$. Consequently,

<!-- equation couple -->
$$
\begin{aligned}
\mathbf Q &= \mathcal R(\mathbf b,\mathbf m,\mathbf u),\\
\mathbf r(\mathbf b) &= \mathbf b-\mathcal P(\mathbf Q,\mathbf u)=\mathbf 0 .
\end{aligned}
$$

In Eq. @couple the pressures computed in the two simulations refer to the same locations along the wells. We have omitted, for the time being, additional constraints on the bottom-hole pressures. An advantage of this formulation is that the number of unknowns in the second of Eqs. @couple is equal to the number of producing wells, independent of the number of grid cells used to represent the reservoir.

### Conservation of the individual components

We make a distinction between the components of a fluid and the phases in which these components occur. A quantity of gas dissolved in the oil phase may, due to a reduction in pressure, form a separate gas phase. In the absence of production the total mass of the gas component remains unchanged during this process.

We divide the mass of each component $c$ by its density $\rho_c^*$ at a fixed set of standard conditions. In the following we express the resulting quantities in standard cubic meters (Sm³). Unless stated otherwise we use SI units and absolute pressures. Let $a_c$ denote the amount of component $c$ per unit bulk volume, $\mathbf f_c$ the corresponding flux and $s_c$ a source term. Conservation of mass requires

<!-- equation local -->
$$
\frac{\partial a_c}{\partial t}+\nabla\cdot\mathbf f_c=s_c.
$$

Integrating Eq. @local over a volume $\Omega_i$ of porous rock and applying the divergence theorem we obtain

<!-- equation integral -->
$$
\frac{d U_{ic}}{dt}
=q_{ic}^{\mathrm{inj}}-q_{ic}^{\mathrm{prod}}-\sum_j F_{ij,c},
$$

where $U_{ic}=\int_{\Omega_i}a_c\,dV$ and $F_{ij,c}$ is the integrated flux per unit time across the common boundary of volumes $i$ and $j$, positive in the direction from $i$ to $j$. We take both the production and the injection rates to be positive in their respective directions. As $F_{ij,c}=-F_{ji,c}$, we obtain an equation for the material balance of the entire reservoir by summing Eq. @integral over the individual volumes. In doing so we lose all information concerning the magnitude of the internal fluxes.

## Material Balance of a Reservoir

### Production of gas from a closed reservoir

A particularly simple example is given by the production of gas from a reservoir of constant pore volume $V_p$ at a constant temperature $T$. The equation of state of the gas is $pV_p=ZnRT$, where $n$ is the number of moles of gas, $R$ the gas constant and $Z$ the compressibility factor of the gas. At fixed standard conditions and for a constant composition of the gas, $n$ is proportional to the volume of gas remaining in the reservoir expressed at standard conditions. Dividing the equation of state by the corresponding equation prior to production we obtain

<!-- equation gas -->
$$
y=\frac{p}{Z(p)}=\frac{p_i}{Z_i}
\left(1-\frac{G_p}{G_i}\right),
$$

where $G_i$ is the initial volume of gas and $G_p$ the cumulative volume of gas produced.

We illustrate the effect of the pressure dependence of $Z$ by considering the production of gas from a reservoir initially containing $10^8$ Sm³ of gas at a pressure of 20 MPa. We perform two simulations. In the first simulation we assume the gas to be ideal. In the second simulation we linearly interpolate the values of $Z$ given at a discrete number of pressures. Within an interval for which $Z=a+bp$ we can invert Eq. @gas directly to obtain $p=ay/(1-by)$. We require $p/Z$ to increase with $p$ and restrict our calculation to the range covered by the table.

After producing a quarter of the initial volume of gas we obtain $p/Z=15$ MPa in both simulations. At the corresponding pressures the tabulated relation is $Z=0.6+0.02p$, where $p$ is expressed in MPa. The pressures obtained for the ideal and the real gas are 15 and 12.857 MPa, respectively (Fig. 3.1).

<!-- figure gas -->

### Estimation of the initial volume of gas

If a number of measurements of pressure are available we may use Eq. @gas to estimate the volume of gas initially present in the reservoir. For measurements $x_j=G_{p,j}$ and $y_j=p_j/Z_j$ we treat the cumulative production as known and minimize the sum of the squared differences between $y_j$ and $A+Bx_j$. Differentiation with respect to $A$ and $B$ yields

<!-- equation ols -->
$$
\begin{aligned}
B&=\frac{\sum_j(x_j-\bar x)(y_j-\bar y)}
        {\sum_j(x_j-\bar x)^2},\\
A&=\bar y-B\bar x,\qquad \widehat G_i=-A/B .
\end{aligned}
$$

We have used a second set of synthetic data to illustrate this procedure (Fig. 3.2). The largest cumulative production for which a pressure measurement is available corresponds to only 30% of the initial gas in place. We obtain an estimate of $10^8$ Sm³ and a root mean square error of 0.1 MPa in $p/Z$. The estimate is obtained by extrapolation of the linear relationship well beyond the range of the observations. An influx of water into the reservoir during production would reduce the volume occupied by the gas and invalidate the assumption used in deriving Eq. @gas.

<!-- figure surveys -->

### Representation of oil, water and gas

We now consider a pore volume $V_p=\phi V$ containing a liquid hydrocarbon phase, an aqueous phase and a gas phase. We use a black-oil description of the fluids. We allow gas to be dissolved in the oil phase and oil to be present in the gas phase, whereas the water component occurs in the aqueous phase only. We denote the corresponding solution gas-oil and vaporized oil-gas ratios by $R_s$ and $R_v$, respectively.

The formation volume factor $B_\alpha$ of phase $\alpha$ relates its volume at reservoir conditions to the volume of its principal component at standard conditions. Denoting its reciprocal by $b_\alpha$ and the fraction of pore volume occupied by each phase by $S_\alpha$, we obtain

<!-- equation storage -->
$$
\begin{pmatrix}O\\ W\\ G\end{pmatrix}
=V_p
\begin{pmatrix}
S_o b_o+R_v S_g b_g\\
S_w b_w\\
S_g b_g+R_s S_o b_o
\end{pmatrix}.
$$

Here $O$, $W$ and $G$ denote the amounts of the three components. A further constraint is given by $S_o+S_w+S_g=1$. In a spatially averaged reservoir, referred to in the following as a tank, we assume a common pressure for the three phases and a uniform temperature.

At a given pressure, let $X$ be the amount of oil in the oil phase and $Y$ the amount of gas in the gas phase. If both hydrocarbon phases are present, $O=X+R_vY$ and $G=Y+R_sX$. Inverting this set of equations for the saturated values of $R_s$ and $R_v$ gives

<!-- equation split -->
$$
X=\frac{O-R_vG}{1-R_sR_v},\quad
Y=\frac{G-R_sO}{1-R_sR_v}.
$$

We denote the saturation limits at pressure $p$ by $R_s^*(p)$ and $R_v^*(p)$. In the case where $O>0$ and $G\leq R_s^*O$, all of the gas is dissolved in the oil phase. We therefore set $Y=0$, $X=O$ and $R_s=G/O$. Similarly, for $G>0$ and $O\leq R_v^*G$, we set $X=0$, $Y=G$ and $R_v=O/G$. A volume containing water only is treated separately. We require $1-R_s^*R_v^*>10^{-8}$ over the entire pressure interval to ensure that the transformation in Eq. @split remains well defined.

In order to determine the pressure corresponding to a given set of component volumes we solve

<!-- equation fill -->
$$
H(p)=B_oX+B_wW+B_gY-V_p(p)=0.
$$

Consequently a change in the amount of free gas may lead to a considerable change in pressure even if the amount of gas produced is small. If, on the other hand, neither the volume of the pores nor the volume occupied by the fluids depends on pressure, Eq. @fill alone is insufficient to determine the pressure.

### Pressure dependent rock and fluid properties

We tabulate the quantities $b_\alpha$ and $b_\alpha/\mu_\alpha$ required for the computation of the accumulation and flux terms, respectively, where $\mu_\alpha$ is the dynamic viscosity. In the case of dead oil and dry gas both quantities are functions of pressure only. For live oil we perform the interpolation between two values of $R_s$ at the same pressure difference with respect to the corresponding bubble point pressures. For wet gas we interpolate between adjacent isobars at a constant value of $R_v/R_v^*$. In this manner the saturated state on one curve is mapped onto the saturated state on the neighboring curve.

For a constant logarithmic compressibility we obtain an exponential dependence on pressure. We retain the first three terms of its Taylor series and denote the resulting polynomial by $D(x)=1+x+x^2/2$. The expressions used for the pore volume and the water properties are

<!-- equation pvt -->
$$
\begin{aligned}
V_p &=V_{p0}D(c_f\Delta p_f),\\
b_w &=b_{w0}D(c_w\Delta p_w),\\
b_w/\mu_w &=(b_{w0}/\mu_{w0})D((c_w-c_v)\Delta p_w),
\end{aligned}
$$

where $c_f$ and $c_w$ are the pore volume and water compressibilities, $c_v$ is the logarithmic derivative of the water viscosity with respect to pressure and the pressure differences refer to the respective reference states. This approximation requires the products of compressibility and pressure difference to be small.

### A material balance calculation for an oil reservoir

We consider a special case of Eq. @storage in which $R_v=0$. Let $N$, $W_i$ and $G_{fi}$ denote the initial oil, water and free gas volumes, respectively. Denoting cumulative production less injection by $N_p,W_p,G_p$ and the influx of water by $W_e$, the remaining component volumes are

<!-- equation amounts -->
$$
\begin{aligned}
O &=N-N_p, \qquad W=W_i-W_p+W_e,\\
G &=NR_{si}+G_{fi}-G_p .
\end{aligned}
$$

Substitution in Eq. @fill and subtraction of the initial volume balance yields $H=E-F$, with

<!-- equation audit -->
$$
\begin{aligned}
F={}&N_pB_o+(G_p-N_pR_s)B_g+W_pB_w,\\
E={}&N[B_o-B_{oi}+(R_{si}-R_s)B_g]\\
 &+ G_{fi}(B_g-B_{gi})+V_{pi}-V_p\\
 &+ W_i(B_w-B_{wi})+W_eB_w .
\end{aligned}
$$

The quantity $F$ represents the net withdrawal at reservoir conditions. The contributions to $E$ correspond to the expansion of the oil and the gas initially dissolved in the oil, expansion of the gas cap, changes in pore and water volumes and influx of water, respectively.

We initially place 1,000 Sm³ of oil, 500 Sm³ of water and 30,000 Sm³ of free gas in a reservoir at 20 MPa. A further 100,000 Sm³ of gas are dissolved in the oil. During a period of ten days we produce 200 Sm³ of oil and 29,500 Sm³ of gas, inject 10 Sm³ of water and allow for an influx of 90 Sm³ of water. At a measured pressure of 15 MPa the solution gas-oil ratio is 80. Of the remaining 100,500 Sm³ of gas, $800\times80=64{,}000$ Sm³ are dissolved in the oil. Using the formation volume factors at this pressure we obtain a volume of

<!-- equation fluids -->
$$
\begin{aligned}
V_{\mathrm{fluids}}&=800(1.17)+600(1.01)\\
 &\quad+36{,}500(0.012)=1{,}980\ {\mathrm{m}}^3 .
\end{aligned}
$$

This volume is equal to the pore volume at the measured pressure. Independently, we obtain $E=F=385.9$ m³ from Eq. @audit. In this calculation the pressure constitutes an observation. We subsequently combine the two contributions of water into a prescribed addition of 100 Sm³ and withhold the pressure from the simulation. Solving Eq. @fill we recover a pressure of 15 MPa and oil, water and gas saturations of 0.4727, 0.3061 and 0.2212, respectively. The latter calculation illustrates the use of the material balance as a forward model.

## Flow of Fluids in Porous Media

### Communication between reservoir volumes

In Eq. @audit we have represented the reservoir by a single pressure. We have obtained an estimate of the amount of each fluid present in the reservoir without determining its spatial distribution. In order to predict the rate at which the individual fluids are produced from a well, we require information concerning the distribution of the fluids in the vicinity of this well.

At small velocities we assume the viscous resistance to flow to be proportional to the velocity of the fluid relative to the rock. Balancing this resistance with the pressure gradient and the body force due to gravity gives the multiphase form of Darcy's law

<!-- equation darcy -->
$$
\mathbf v_\alpha=-\frac{k k_{r\alpha}}{\mu_\alpha}
\left(\nabla p_\alpha-\rho_\alpha g\nabla z\right),
$$

where $\mathbf v_\alpha$ is the local volumetric flow rate per unit cross-sectional area, $k$ the permeability in the direction of flow, $k_{r\alpha}$ the relative permeability, $\rho_\alpha$ the density of the phase and $g=9.80665$ m/s² the gravitational acceleration. We measure depth $z$ positive downwards. In the absence of flow the pressure gradient in a column of a single fluid is equal to the hydrostatic pressure gradient.

We obtain the phase densities from the masses of the components contained within a unit volume of the phase. From Eq. @storage it follows that

<!-- equation density -->
$$
\begin{aligned}
\rho_o &= b_o(\rho_o^*+R_s\rho_g^*),\\
\rho_g &= b_g(\rho_g^*+R_v\rho_o^*),\quad
\rho_w=b_w\rho_w^* .
\end{aligned}
$$

Consider two adjacent grid cells having a common interface. The volume of fluid leaving one cell across this interface must equal the volume entering the second cell at the interface. Integrating Eq. @darcy from the center of each cell to the interface and adding the two pressure losses gives the geometrical transmissibility

<!-- equation trans -->
$$
T_{ij}=\left(\frac{\ell_i}{k_i A_i}+
                 \frac{\ell_j}{k_j A_j}\right)^{-1},
$$

where $\ell$ denotes the distance to the interface and $A$ the area available for flow. For the tank model we may prescribe this transmissibility directly. This allows us, for example, to vary the degree of communication between two compartments separated by a fault for which the internal distribution of permeability is unknown.

We compute the rate $u_{\alpha,ij}$ of the principal component associated with phase $\alpha$ at standard conditions according to

<!-- equation face -->
$$
\begin{aligned}
\Phi_{\alpha,ij}&=p_{\alpha i}-p_{\alpha j}
 -\bar\rho_\alpha g(z_i-z_j),\\
u_{\alpha,ij}&=T_{ij}\Phi_{\alpha,ij}
 \left(\frac{k_{r\alpha}b_\alpha}{\mu_\alpha}\right)_{\mathrm{up}}.
\end{aligned}
$$

The density $\bar\rho_\alpha$ is the arithmetic mean of the densities in the two cells. The subscript $\mathrm{up}$ denotes the cell from which a particular phase originates, determined by the sign of $\Phi_{\alpha,ij}$. As the densities of the fluids differ, the direction of flow may be different for each phase. Suppressing the cell indices we obtain the component fluxes

<!-- equation flux -->
$$
\mathbf F=\begin{pmatrix}
u_o+R_v^{(g)}u_g\\ u_w\\ u_g+R_s^{(o)}u_o
\end{pmatrix},
$$

where the superscripts indicate that the vaporized oil-gas ratio is evaluated in the cell upstream with respect to the gas phase and the dissolved gas-oil ratio in the cell upstream with respect to the oil phase.

We specify the relative permeabilities of water and gas by tabulated functions of their respective saturations. In the case of three mobile phases we interpolate between the oil relative permeabilities obtained for a water-oil and a gas-oil system. Let $S_{wc}$ denote the connate water saturation, $a=\max(S_w-S_{wc},0)$ and $h=a+S_g$. For $h>0$ the mixing rule used in the tank model is

<!-- equation relperm -->
$$
k_{ro}=\frac{a k_{row}(S_{wc}+h)+S_g k_{rog}(h)}{h}.
$$

In the vicinity of $h=0$ we use the average of the two oil relative permeabilities. If the oil phase is absent its mobility is set to zero. The dependence of the relative permeabilities on the saturations constitutes an additional assumption concerning the flow of the fluids at a scale smaller than the volume used in the simulation.

### Representation of an aquifer

The influx of water in Eq. @amounts was assumed to be known at the time of the pressure measurement. In a prediction of the future production this quantity is in general unknown. We consider two representations of an aquifer. In the first case we assign a number of water-filled cells to the aquifer and calculate the exchange of water between these cells and the reservoir using Eq. @face. In the second case we represent the aquifer by a single pressure $p_a$, a storage coefficient $C_a=dW_a/dp_a$ and a productivity $J_a$.

Let $p_b$ denote the reservoir pressure at the boundary with the aquifer. The decrease in the amount of water contained in the aquifer is equal to the influx of water into the reservoir. Consequently,

<!-- equation aquifer -->
$$
C_a\frac{dp_a}{dt}=-J_a(p_a-p_b).
$$

If $p_b$ is constant over an interval of duration $\Delta t$ we may integrate Eq. @aquifer analytically. Alternatively, we may approximate the time derivative by a first order backward difference. Defining $\xi=J_a\Delta t/C_a$ we obtain

<!-- equation aquiferdis -->
$$
\begin{aligned}
\Delta W_a &=C_a(p_a^n-p_b)f(\xi),\\
f_{\mathrm{exp}}(\xi)&=1-\exp(-\xi),\\
f_{\mathrm{BE}}(\xi)&=\xi/(1+\xi).
\end{aligned}
$$

In both cases $p_a^{n+1}=p_a^n-\Delta W_a/C_a$. We use the pressure of the adjacent tank at the end of the time interval for $p_b$. In the absence of backflow we set a negative influx to zero. For small $\xi$ both expressions yield an influx of $J_a(p_a^n-p_b)\Delta t$ to first order. As $\xi$ tends to infinity the influx approaches the amount required to equilibrate the two pressures for a fixed $p_b$. The analytical solution is exact for the assumed constant boundary pressure. The pressure at the boundary of the aquifer will, however, vary during production.

### Numerical solution

We discretize Eq. @integral implicitly in time. Denoting by $\mathbf e_w$ the unit vector corresponding to water we solve

<!-- equation discrete -->
$$
\begin{aligned}
\mathbf 0={}&\mathbf U_i^{n+1}-\mathbf U_i^n-\mathbf e_w\Delta W_{a,i}\\
&+\Delta t\left(\mathbf q_i^{\mathrm{prod}}-\mathbf q_i^{\mathrm{inj}}
+\sum_j\mathbf F_{ij}\right)^{n+1}.
\end{aligned}
$$

The term $\Delta W_{a,i}$ is only required for the analytical representation of an aquifer. For each communicating tank we have four unknowns, the pressure and the three component volumes. The fourth equation is given by Eq. @fill. We use a scaled Newton iteration to solve the resulting set of non-linear equations. We approximate the derivatives of the residuals by finite differences, solve the linearized system using elimination with partial pivoting and successively halve the step length if the residual is insufficiently reduced. Both the component volumes and pressures are restricted to their respective admissible ranges.

For the connected tank calculation we require the maximum absolute scaled residual and the corresponding scaled Newton correction to be smaller than or equal to $3\times10^{-14}$ and $2\times10^{-11}$, respectively. We subsequently reconstruct the component amounts from the phase saturations and evaluate the material balance for each time step as well as the cumulative material balance. The dense formulation is restricted to a maximum of 128 cells.

For a single tank and prescribed transfers we may eliminate the three component volumes and determine the pressure by bisection of Eq. @fill. We bracket the solution over the pressure range of the fluid properties and check for indications of multiple roots. An increase in pressure should decrease the excess volume of the fluids relative to the pore volume.

In the case of a spatially resolved reservoir we use the finite volume simulator Darcy. We may additionally account for capillary pressure by setting $p_w=p_o-P_{cow}$ and $p_g=p_o+P_{cgo}$. We use the oil pressure and the water saturation together with a third variable which depends on the presence of the hydrocarbon phases. The third variable is the gas saturation when both hydrocarbon phases are present, $R_s$ in the absence of free gas and $R_v$ in the absence of liquid oil. This allows us to describe the variation in composition of an undersaturated fluid for which one of the saturations remains zero.

The three component equations are solved simultaneously for the active grid cells. The linearization of the accumulation, flux and well terms results in a sparse block matrix. In the CPU implementation the linear system is solved using a preconditioned bi-conjugate gradient stabilized method (BiCGSTAB). We evaluate convergence locally for individual cells and globally for the material balance. The latter measure alone would allow for the cancellation of errors of opposite sign in different parts of the reservoir.

### Pressure build-up following shut-in

We consider two tanks at a depth of 1,500 m, initially at a pressure of 20 MPa and having pore volumes of 2,000 and 3,000 m³, respectively. We connect an aquifer to the larger, eastern tank. The two tanks communicate through a connection of transmissibility $2\times10^{-13}$ m³. We produce oil from the western tank for five days at a target rate of 4.32 Sm³/day subject to a minimum bottom-hole pressure of 12 MPa. We subsequently shut in the well for a period of five days.

Using a time step of one day, we obtain pressures of 18.168 and 18.991 MPa in the western and eastern tanks at the time of shut-in. Although production has ceased, the pressure difference between the tanks leads to a continued transfer of fluids into the western tank. At the end of the simulation the pressure in this tank has increased to 18.993 MPa. The pressure of the aquifer has decreased to 19.535 MPa, corresponding to an influx of 92.947 Sm³ of water.

Reducing the time step to 1.5 hours leads to an influx of 94.213 Sm³. Both calculations satisfy the component balances. In this example the difference of approximately 1.27 Sm³ is due to the temporal discretization of the coupled problem.

## Flow into Production and Injection Wells

### Production from a single layer

For a well of radius $r_w$ intersecting a horizontal layer of thickness $h$, the cross-sectional area available for radial flow at a distance $r$ from the well axis is $2\pi rh$. Assuming a constant mobility and integrating Eq. @darcy between $r_w$ and an effective drainage radius $r_e$, we obtain the connection factor

<!-- equation index -->
$$
I=\frac{2\pi kh}{\log(r_e/r_w)+s},
$$

where $s$ represents an additional resistance to flow in the vicinity of the well, commonly referred to as the skin factor. For single phase flow the rate at reservoir conditions is proportional to the difference between the reservoir and the bottom-hole pressure. In the tank model we specify $I$ directly. In a gridded model we may use a specified value or compute a well index taking into account the dimensions of the grid cell and the permeabilities in the plane normal to the well.

We denote by $d=[p-p_{\mathrm{bh}}]_+$ the drawdown, where $[x]_+=\max(0,x)$. The rate of production of the principal component of phase $\alpha$ is

<!-- equation inflow -->
$$
u_\alpha=I d\,k_{r\alpha} b_\alpha/\mu_\alpha .
$$

In a single, uniformly mixed tank the composition of a phase produced during an implicit time step is equal to that of the same phase remaining in the tank at the end of the time step. We can therefore perform the phase separation of the combined amount of fluid prior to subtracting the unknown production. Denoting the three resulting phase volumes divided by $V_p$ by $T_\alpha$, we obtain

<!-- equation eliminate -->
$$
S_\alpha+\frac{\Delta t\,I d}{V_p\mu_\alpha}
k_{r\alpha}=T_\alpha .
$$

For a given pressure and drawdown the left hand side of Eq. @eliminate is an increasing, piecewise linear function of the water and gas saturation for the respective phases. We invert these functions by interpolation and subsequently compute the oil saturation. For an imposed oil or gas component rate we determine the drawdown by bisection up to the maximum drawdown allowed by the lower bound on the bottom-hole pressure. The remaining scalar equation for the reservoir pressure is given by $\sum_\alpha S_\alpha=1$.

In the connected tank formulation the saturations are already determined by the trial values of pressure and component volumes. If the rate of a component at this state is $L_c d$, we can obtain the drawdown for a positive target $Q_c^*$ and $L_c>0$ directly as $\min(Q_c^*/L_c,[p-p_{\min}]_+)$. If the requested component is immobile, other mobile components may still be produced at the pressure limit. An imposed rate of zero shuts in the well.

### Completion of a well in a number of layers

The pressure measured at a single depth in a well is in general different from the pressure at each of the locations at which fluids enter the well. Let $b$ denote the pressure at the reference depth $z_0$. We compute the pressure at the $j$th completion as $b+h_j$, where

<!-- equation head -->
$$
h_j=h_{j-1}+\rho_{{\mathrm{col}},j}g(z_j-z_{j-1}),\quad h_0=0 .
$$

For a flowing well we obtain the density of the fluid column from the combined stream flowing through the corresponding well segment. In Darcy we use the previous accepted column, evaluating the fluid properties using the average of the pressures at the ends of each segment. For a stagnant segment we use the local density of the designated phase. In order to initialize the column of a newly operated injection well we first compute an approximate distribution of the injected fluid amongst the completions. The resulting estimate of the column density is used to update the pressure correction prior to the first Newton iteration. The amounts used to estimate the initial distribution do not enter the material balance.

In Eq. @inflow we now set $d_j=[p_{o,j}-b-h_j]_+$ and use the properties of each individual grid cell. We transform the rates to component rates according to Eq. @flux prior to summing over the completions. Were we to perform this transformation after summation, a single value of $R_s$ would be required to describe the oil produced from all the layers. This value would itself depend on the unknown distribution of production.

We consider the injection of either water or gas, denoted by $\beta$. The fluid displaced by the injected phase may consist of oil, water and gas. We therefore use the total mobility of the fluids in the receiving cell to compute the injectivity. For each completion

<!-- equation inject -->
$$
\begin{aligned}
K_j&=\frac{I_j}{B_{\beta,j}}\sum_\alpha
        \frac{k_{r\alpha,j}}{\mu_{\alpha,j}},\\
Q_j^{\mathrm{inj}}&=K_j[b+h_j-p_{o,j}]_+ .
\end{aligned}
$$

For a specified rate $Q^*$ we can express the pressure required to inject this amount of fluid in terms of the set $\mathcal A$ of open completions,

<!-- equation target -->
$$
b=\frac{Q^*+\sum_{j\in\mathcal A}K_j(p_{o,j}-h_j)}
        {\sum_{j\in\mathcal A} K_j}.
$$

The set $\mathcal A$ depends on $b$ and is updated accordingly. If the required pressure exceeds the maximum allowable pressure, we prescribe the latter and compute the actual injection rate from Eq. @inject. For injection at a fixed pressure we may use Eq. @inject directly. In the coupled simulations we close each completion for which the direction of flow would be reversed. We discuss the effect of allowing flow between layers through a producing well in Chapter 7.

## Modeling of the Production Network

### Flow of a single liquid

Consider a pipe of diameter $D$, length $L$ and cross-sectional area $A=\pi D^2/4$. Let $\Delta z$ denote the difference in elevation of the outlet and the inlet, positive for an increase in elevation. For the steady flow of a liquid of constant density through a pipe of constant diameter, the momentum transported across the inlet is equal to that transported across the outlet. Balancing the pressure forces acting on the area $A$, the shear stress $\tau_w$ acting on the surface $\pi DL$ and the component of gravity along the pipe, we obtain

<!-- equation pipe -->
$$
\begin{aligned}
p_i-p_o&=\rho g\Delta z+\Delta p_f(q),\\
\Delta p_f(q)&=\frac{4L}{D}\tau_w
=f_D\frac{L}{D}\frac{\rho q|q|}{2A^2},
\end{aligned}
$$

where $q$ is the signed volumetric flow rate at local conditions and $f_D$ the Darcy friction factor. Reversal of the flow changes the sign of the frictional pressure loss whereas the hydrostatic pressure difference remains unchanged.

For laminar flow the shear stress at a distance $r$ from the axis is $r\Delta p_f/(2L)=-\mu\,du/dr$. Integrating subject to a vanishing velocity at the wall, followed by integration of the velocity over the cross-sectional area, yields

<!-- equation laminar -->
$$
q=\frac{\pi D^4\Delta p_f}{128\mu L},\qquad
f_D=\frac{64}{Re},\quad Re=\frac{\rho |q|D}{\mu A}.
$$

We use the linear pressure loss directly in the vicinity of $q=0$. For $Re\geq4{,}000$ we determine the friction factor from the Colebrook equation

<!-- equation colebrook -->
$$
\frac{1}{\sqrt{f_D}}=-2\log_{10}
\left(\frac{\varepsilon}{3.7D}+\frac{2.51}{Re\sqrt{f_D}}\right),
$$

where $\varepsilon$ is the absolute roughness of the pipe. Between Reynolds numbers of 2,000 and 4,000 we interpolate the pressure losses using a weight of $t^2(3-2t)$ for the turbulent contribution, with $t=(Re-2{,}000)/2{,}000$. This allows for a continuous derivative of the pressure loss with respect to rate.

We first prescribe a rate of 0.01 m³/s of a liquid of density 850 kg/m³ through a tubing string of length 1,800 m and a vertical extent of 1,500 m. For an outlet pressure of 2 MPa we obtain an inlet pressure of 15.15484 MPa, of which 12.50348 MPa correspond to the weight of the column and 0.65136 MPa to friction. A change in the inclination of the tubing at constant length would affect only the first of these contributions for this liquid at a given rate.

We subsequently consider a well for which the rate is unknown. Denoting by $J_w$ the productivity of the well in terms of the actual liquid volume and by $p_r$ the reservoir pressure, we have $q=J_w(p_r-p_{\mathrm{bh}})$. The bottom-hole pressure corresponds to the pressure at the inlet of the tubing in Eq. @pipe. Eliminating this pressure we obtain

<!-- equation liquidwell -->
$$
q/J_w+\Delta p_f(q)=p_r-p_o-\rho g\Delta z.
$$

We solve this equation using a bracketed Newton method. For a positive right hand side the rate is unique and its derivative with respect to outlet pressure is $-(1/J_w+\Delta p_f'(q))^{-1}$. If the available pressure is insufficient to support the liquid column, the well closes. The pressure on the reservoir side of the closed valve is then equal to $p_r$.

For $p_r=21$ MPa and $J_w=2\times10^{-9}$ m³/(s Pa), increasing the outlet pressure from 2 to 5 MPa reduces the rate from 980.73 to 553.90 m³/day. At an outlet pressure of 9 MPa we obtain no production from this well.

### A network of wells producing a single liquid

We use the single liquid model to illustrate the interaction between the storage of a fluid within the reservoir and its transport along a network of pipes. For an equivalent liquid volume $U=V_p\rho/\rho^*$ the storage coefficient is $C=dU/dp=U(c_f+c_l)$, where $c_l$ is the liquid compressibility. For small changes in pressure we assume $C$ to be constant and use a constant density for the transport of the liquid. At a junction the storage coefficient is zero.

Let $B$ denote the incidence matrix of the network. We assign the values $+1$ and $-1$ to the initial and final node of each link, respectively. Using depth $z$ positive downwards and defining the potential $\varphi=p-\rho gz$, we obtain the driving pressures $\boldsymbol\Delta=B^T\boldsymbol\varphi$. We compute the rates in the individual links either from a linear conductance, by inversion of Eq. @pipe or from the well relationship given by Eq. @liquidwell. Pipes and inter-tank connections allow for flow in both directions.

For nodes for which the pressure is unknown we obtain the residual and its derivative with respect to pressure as

<!-- equation network -->
$$
\begin{aligned}
R_i&=C_i\frac{p_i^{n+1}-p_i^n}{\Delta t}
       +(B\mathbf q)_i-s_i,\\
\mathcal J&={\mathrm{diag}}(C_i/\Delta t)
+B_F\,{\mathrm{diag}}(dq_e/d\Delta_e)\,B_F^T,
\end{aligned}
$$

where $s_i$ is the imposed source rate and $B_F$ contains the rows of $B$ corresponding to the unknown pressures. We solve the linearized problem by Cholesky factorization and reduce the length of the Newton step if required. A connected group of nodes without storage or a specified pressure would admit an arbitrary additive constant in pressure.

In a seven-day simulation of two communicating tanks producing into a common manifold we obtain a cumulative production of 7,861.90 m³, of which 6,997.90 m³ are accounted for by the decrease in storage and 864 m³ by injection. In this example we prescribe the pressure at the separator without performing a separation of the liquid into its individual constituents.

### Multiphase flow along a well

We now consider the production of oil containing dissolved gas. A reduction in pressure along the length of the well may result in the formation of a gas phase. Furthermore, the volume occupied by a given mass of gas may increase considerably as the gas approaches the surface. In order to determine the weight of the column of fluid in the well we require an estimate of the fraction of the well occupied by the gas at each depth.

In the absence of additional sources of fluid the rates of transport of the individual components, $\mathbf Q=(Q_o,Q_w,Q_g)$, are independent of position along the well. We apply Eq. @split to the rates $Q_o$ and $Q_g$ at the local pressure and denote the resulting rates by $\dot X$ and $\dot Y$. The phase volume rates and the total mass flow rate are given by

<!-- equation localrates -->
$$
\begin{aligned}
(q_o,q_w,q_g)&=(B_o\dot X,B_w Q_w,B_g\dot Y),\\
\dot m&=\sum_\alpha\rho_\alpha q_\alpha=\sum_c\rho_c^* Q_c ,
\end{aligned}
$$

where the latter equality follows from Eq. @density. We denote by $H_\alpha$ the fraction of a cross-section of the well occupied by phase $\alpha$. The superficial velocity $j_\alpha=q_\alpha/A$ is related to the average velocity $u_\alpha$ of the phase by $j_\alpha=H_\alpha u_\alpha$.

If all phases travel at the same velocity, $j=\sum_\alpha j_\alpha$, the fraction of the well occupied by the gas is simply $j_g/j$. Consider now the case where the gas rises more rapidly than the liquid. For the same production of gas a smaller fraction of the well is occupied by the gas. Consequently, allowing for a difference in the velocities of the two phases may increase the bottom-hole pressure required to produce a given amount of fluid.

We use a drift-flux model to describe the relative motion of the gas and the liquid. We assume the oil and water to travel at the same velocity $u_l$ and write

<!-- equation slip -->
$$
u_g=C_0j+V_{gj},\quad H_g=\frac{j_g}{u_g},\quad
u_l=\frac{j_o+j_w}{1-H_g}.
$$

Here $C_0$ accounts for the distribution of the gas and the velocity over the cross-section of the well and $V_{gj}$ is the drift velocity. For a single phase the entire cross-section is occupied by the flowing phase.

In addition to prescribing a constant drift velocity, we consider two approximations to $V_{gj}$. In the case of small bubbles, equating the forces due to buoyancy and surface tension $\sigma$ yields a characteristic length proportional to $[\sigma/(g\Delta\rho)]^{1/2}$, where $\Delta\rho=\rho_l-\rho_g$. Equating the buoyancy and inertial forces at this length scale gives the dependence of the rise velocity on the fluid properties. For an elongated bubble occupying most of the cross-section of a tube the characteristic length is the diameter of the tube. The two expressions used in this work are given by

<!-- equation drifts -->
$$
\begin{aligned}
V_{\mathrm{b}}&=1.53\left(\frac{g\sigma\Delta\rho}{\rho_l^2}\right)^{1/4}\sin\theta,\\
V_{\mathrm{T}}&=\sqrt{gD}\,(0.542\cos\theta+0.345\sin\theta),
\end{aligned}
$$

where $\theta$ is the inclination of the tube with respect to the horizontal and $\sin\theta=\Delta z/L$. The numerical coefficients are obtained empirically. We restrict the use of these relations to horizontal or upward flow with $\Delta\rho>0$ and, in the case of Taylor bubbles, to $j/\sqrt{gD}\leq 3.5$. We specify the flow regime in each experiment. The passage of individual bubbles through the well is not resolved.

### Pressure distribution along the well

On summing the momentum equations for the individual phases, the forces exerted by one phase on another cancel. We denote the average density in a section of the pipe, the flux of axial momentum per unit area and the density obtained by dividing the mass rate by the volume rate by $\rho_h$, $M$ and $\rho_b$, respectively, where

<!-- equation densities -->
$$
\begin{aligned}
\rho_h&=\sum_\alpha H_\alpha\rho_\alpha, \qquad
\rho_b=\frac{\dot m}{\sum_\alpha q_\alpha},\\
M&=\sum_\alpha\rho_\alpha j_\alpha u_\alpha .
\end{aligned}
$$

The two densities are identical in the case of homogeneous flow. For a section of length $\Delta s$ we obtain

<!-- equation momentum -->
$$
\begin{aligned}
p_i-p_o={}&\rho_{h,m}g\Delta z
+f_{D,m}\frac{\Delta s}{D}\frac{\rho_{b,m}j_m^2}{2}\\
&+M_o-M_i ,
\end{aligned}
$$

where $i$, $o$ and $m$ refer to the inlet, outlet and midpoint of the section, respectively. We evaluate the wall friction using $\rho_b$ and a viscosity weighted by the phase volume rates. The difference in the flux of momentum at the ends of the section accounts for the acceleration of the fluid. On summing Eq. @momentum over a number of sections only the values of $M$ at the two ends of the well remain.

Given the pressure at the wellhead we solve Eq. @momentum successively for the inlet pressure of each section. We require $d(p+M)/dp>10^{-5}$ at the faces and midpoints sampled in the calculation in order to follow the subcritical solution. At zero production the composition of the static column cannot be inferred from the rates and we prescribe its density.

For a well of length 2,200 m we observe the formation of a gas phase as the pressure decreases below 15 MPa. At the wellhead, at a pressure of 5 MPa, 58.52% of the cross-section is occupied by gas. We obtain a bottom-hole pressure of 18.069 MPa. Of the pressure difference along the well approximately 12.788 MPa is due to the weight of the column, 0.281 MPa to wall friction and only 834 Pa to acceleration. In this example the principal effect of gas coming out of solution is therefore associated with the change in the weight of the column.

### Heat transfer

In a separate experiment we allow the fluid to exchange heat with its surroundings at a constant temperature $T_a$. The area of the wall of an element of length $ds$ is $\pi D\,ds$. Assuming a constant specific heat capacity $c_p$ and an overall heat transfer coefficient $U$, we obtain

<!-- equation heat -->
$$
\begin{aligned}
\dot m c_p\frac{dT}{ds}&=-U\pi D(T-T_a),\\
T(s)&=T_a+(T_i-T_a)\exp\left(-\frac{U\pi Ds}{\dot m c_p}\right).
\end{aligned}
$$

We account for the change in temperature $\Delta T=T-T_{\mathrm{ref}}$ by multiplying the liquid formation volume factors by $\exp(\alpha_\alpha\Delta T)$, the gas formation volume factor by $T/T_{\mathrm{ref}}$ and the viscosities by $\exp(\beta_\alpha\Delta T)$. Here $\alpha_\alpha$ and $\beta_\alpha$ are prescribed temperature coefficients for each phase. The solution ratios remain functions of pressure alone. We neglect latent heat, pressure work and the Joule–Thomson effect.

For a mass flow rate of 3.662 kg/s and an inlet temperature of 345 K we obtain an outlet temperature of 315.696 K, corresponding to a rate of heat loss of 343.4 kW. In the absence of heat exchange, i.e. for $U=0$, the temperature remains at 345 K throughout the well.

### Commingling and separation of the produced fluids

At the junction of two flow-lines the component rates of the individual streams are added. We compute the phase composition of the resulting stream at the pressure of the junction. Starting at the separator and proceeding towards the wells, we compute the pressure at each junction from Eq. @momentum, including, where specified, an additional pressure loss $K\rho_bj^2/2$ at the outlet of a pipe. In a gathering network with a single path from each well to the separator these two operations determine the required bottom-hole pressures.

It is of interest to consider what is measured at the individual outlets of the separator. We consider a mixture with $\mathbf Q=(0.0046,0.002,0.7)$ Sm³/s at a separator pressure of 5 MPa. For $R_s=100$ and $R_v=0.002$ we obtain $\dot X=0.004$ and $\dot Y=0.3$ Sm³/s. The oil phase leaving the separator contains 0.4 Sm³/s of dissolved gas, whereas the gas phase contains 0.0006 Sm³/s of oil. Of the 397.44 Sm³ of oil produced in one day, 51.84 Sm³ leave the separator in the gas phase. An oil production measurement made at the liquid outlet alone would therefore underestimate the oil removed from the reservoir by approximately 13%.

### Distribution of flow along parallel flow-lines

If two flow-lines connect the same pair of junctions, the pressure difference computed along each flow-line has to be the same. For a perfectly mixed stream we denote the fraction entering branch $e$ by $x_e$. The corresponding component rates are $x_e\mathbf Q$, where $x_e>0$ and $\sum_e x_e=1$. For $k$ unrestricted branches we vary $k-1$ fractions by damped Newton iteration in order to equate the pressures obtained at the upstream junction. In this manner we may separate a stream and subsequently recombine it. We prescribe the directions of flow and exclude directed recirculation.

For a liquid pump we use a quadratic approximation to the head as a function of the suction rate $q$. Denoting the ratio of the operating speed to the reference speed by $s$, the shut-off head and runout rate at the reference speed by $H_0$ and $q_0$, and the efficiency by $\eta$, we obtain

<!-- equation pump -->
$$
H=H_0\left[s^2-(q/q_0)^2\right],\qquad
\dot W_p=q\rho gH/\eta .
$$

We increase the pressure by $\rho gH$ and require the absence of free gas at the inlet. For the compression of a dry gas we integrate the specific volume with respect to pressure along $pv^k=\mathrm{constant}$. For a suction pressure $p_s$, a suction volume rate $q_s$ and a discharge pressure $p_d$ the shaft power is given by

<!-- equation power -->
$$
\dot W_c=\frac{p_s q_s}{a\eta}\left[(p_d/p_s)^a-1\right],
\qquad a=\frac{k-1}{k},
$$

where $k$ is the ratio of specific heat capacities. In the case of gas lift we add a prescribed gas rate at a specified junction provided the available pressure exceeds the junction pressure by at least the required valve pressure drop. This gas has to be subtracted from the gas recovered at the separator in estimating the production of gas from the reservoir.

We approximate the pressure drop across a choke of effective area $A_e$ by $\rho(q/A_e)^2/2$ for a liquid which remains in a single phase. For the isentropic expansion of a dry gas from a pressure $p_0$ and density $\rho_0$ we obtain

<!-- equation choke -->
$$
\begin{aligned}
\dot m^2&=A_e^2\frac{2k p_0\rho_0}{k-1}
      \left[b^{2/k}-b^{(k+1)/k}\right],\\
b&=\max\left\{\frac{p_d}{p_0},
       \left(\frac{2}{k+1}\right)^{k/(k-1)}\right\}.
\end{aligned}
$$

Differentiating the expression in square brackets with respect to $b$ gives the critical pressure ratio in the second of Eqs. @choke. A further reduction in downstream pressure leaves the mass rate unchanged. Neither expression describes flashing of a multiphase mixture.

A limit on the mass rate in an individual branch may be imposed by means of a regulating valve. Denoting the additional pressure drop by $\Delta p_v$ we require

<!-- equation valve -->
$$
\begin{aligned}
\dot m&\leq\dot m_{\max},\qquad \Delta p_v\geq 0,\\
(\dot m_{\max}-\dot m)\Delta p_v&=0 .
\end{aligned}
$$

The valve introduces a pressure drop only when the maximum rate has been attained. In a calculation with two parallel flow-lines we obtain a pressure drop of 44.885 kPa across the valve in the shorter branch at a mass rate of 2 kg/s. The total shaft power is 18.250 kW. We check the resulting solution against the specified limits on separator capacity and power consumption.

The general network can be coupled to a reservoir model by supplying the reservoir response as a function of the bottom-hole pressures through the Rust interface. In the following coupled production examples we use the isothermal gathering network with a single route from each well to the separator.

## Coupled Reservoir and Network Simulations

### Determination of the bottom-hole pressures

We return to the problem of determining the production of a number of wells connected to the same separator. We first consider the case of one well producing a single fluid from a reservoir at pressure $p_r$. We approximate the pressure loss between the well and the separator by $Rq$ and neglect differences in elevation. Equating the two expressions for the bottom-hole pressure, $p_r-q/J_w$ and $p_s+Rq$, we obtain

<!-- equation simple -->
$$
q=\frac{J_w(p_r-p_s)}{1+J_wR},
$$

where $p_s$ now refers to the separator pressure. For $J_w=10^{-8}$ m³/(s Pa), $R=5\times10^7$ Pa s/m³ and $p_r-p_s=1.5$ MPa we obtain a production rate of 0.01 m³/s. Prescribing the separator pressure at the bottom of the well would lead to an estimate of 0.015 m³/s, overestimating the production by 50%.

In the general case we have to determine both the pressure in the reservoir at the end of the time step and the pressure loss along each of the flow-lines. For a trial set of bottom-hole pressures we solve Eq. @discrete starting from the state of the reservoir at the beginning of the time step. We use the resulting component rates in the calculation of the pressures $P_i$ required at the reference depths of the wells. Allowing for a lower bound $l_i$ on the producing pressure we may write Eq. @couple as

<!-- equation coupled -->
$$
r_i(\mathbf b)=b_i-\max\{P_i(\mathbf Q(\mathbf b),p_s),l_i\}=0.
$$

If the lower bound is attained we assume that the excess pressure may be dissipated across a restriction. The pressure drop between the reservoir and a completion has already been accounted for in the determination of $\mathbf Q$. We compare absolute pressures at the same depth in the two calculations.

We approximate each column of the Jacobian $\mathbf J$ by perturbing the corresponding pressure and repeating both simulations. In the absence of an active constraint, on a differentiable part of the solution, we have

<!-- equation jacobian -->
$$
\mathbf J=\mathbf I-
\frac{\partial\mathbf P}{\partial\mathbf Q}
\frac{\partial\mathbf Q}{\partial\mathbf b},\qquad
\mathbf J\delta\mathbf b=-\mathbf r .
$$

Even in the case of wells producing from isolated reservoirs a change in either rate may affect both required pressures. Conversely, wells connected to separate surface facilities may interact through the dependence of the reservoir response on both pressures.

We bound the pressure correction and reduce the step length when required. A change from a static to a flowing column may lead to an abrupt change in the pressure required to lift the fluids. We allow for this transition in the iteration. We require $\max_i|r_i|\leq 10^{-4}$ Pa within 32 iterations. In the presence of multiple solutions the convergence of this procedure alone gives no information concerning the stability of production following a restart.

We denote by $\mathbf E$ the cumulative amount of each component leaving all outlets of the separator, by $\mathbf W$ the amount produced from the reservoir and by $\mathbf A$ the amount added to it from external sources. In the absence of storage in the wells and flow-lines, and accounting separately for any externally supplied gas, we require

<!-- equation ledger -->
$$
\begin{aligned}
\mathbf E-\mathbf W&=\mathbf 0,\\
\mathbf U-\mathbf U^0+\mathbf E-\mathbf A&=\mathbf 0 .
\end{aligned}
$$

Here $\mathbf U$ is the total inventory in the modeled reservoir. For an aquifer external to this volume we include its signed contribution in $\mathbf A$. We check the increments as well as the cumulative quantities in Eq. @ledger. Only after convergence and a satisfactory material balance do we advance the initial conditions for the subsequent time step.

### Effect of a change in the separator pressure

We consider three communicating tanks arranged in series. Production wells P1 and P2 are located in the first and third tanks, respectively. The fluids produced from the two wells are commingled prior to entering a common flow-line. We simulate production over a period of eight days using a time step of one day. In the first simulation we maintain the separator pressure at 3 MPa. In the second simulation we increase the pressure from 3 to 5 MPa at the end of the third day and reduce it to 3 MPa at the end of the sixth day.

<!-- figure schedule -->

In Fig. 7.1 we show the total rate of oil production obtained for the two simulations. The production at the end of the third day is 74.612 Sm³/day. In order to estimate the effect of increasing the pressure we are interested in the difference in the production obtained at the end of the fourth day, starting with identical distributions of fluids in the reservoir. A comparison of the rates on the third and fourth days of the second simulation would include the effect of depleting the reservoir over a period of one day.

For separator pressures of 3 and 5 MPa we obtain bottom-hole pressures of 4.749 and 6.684 MPa at P1 and field oil production rates of 73.692 and 63.456 Sm³/day, respectively. From the unrounded rates we obtain a difference of 10.237 Sm³ in the amount of oil produced during this time step.

At the end of the sixth day we have produced an additional 30.211 Sm³ of oil in the first simulation (Fig. 7.2). We now impose identical boundary conditions on the two systems. In the second simulation we have retained a larger amount of fluid in the reservoir. On the seventh day we obtain a production rate of 71.551 Sm³/day in this simulation, compared to 71.178 Sm³/day in the first simulation. The ordering of the two rates has therefore been reversed. The cumulative amounts produced after eight days are 586.821 and 557.341 Sm³, respectively. The difference has decreased to 29.481 Sm³. The duration of this experiment is insufficient to draw a conclusion concerning the difference in ultimate recovery.

<!-- figure cumulative -->

### Distribution of production and injection amongst layers

The tank representation allows us to assign a producer to each producing tank and to prescribe the injection into individual tanks. We replace this representation by a gridded reservoir in order to investigate the contribution of several layers to a common well. For prescribed cell states and well pressures, application of Eq. @inflow to the two producers of the completion example gives oil rates of 31.58 and 20.43 Sm³/day. The gas production includes the gas dissolved in the oil entering each completion.

We now consider the two-layer water injection problem introduced in Chapter 1. During the first half day a requested injection rate of 510 stock tank barrels per day (STB/day) corresponds to 81.084 Sm³/day. During the final half day the requested rate is 1,700 STB/day and the well reaches the pressure limit of 3,500 psia. Using the CPU implementation of Darcy we obtain injection rates of 19.6186 and 23.1599 Sm³/day into the two layers. The amount of water to be added to the reservoir during this time step is consequently $0.5(19.6186+23.1599)=21.3893$ Sm³ to the precision reported. In converting the rates we use 0.158987294928 m³ per STB for the liquids and 28.316846592 m³ per thousand standard cubic feet for the gas.

In the command line implementation we repeat the accepted production history for each trial set of pressures. For several producers with one completion each we reconstruct the individual rates from the reported cell states and compare the sum of these rates with the field production. In the native implementation we retain the last accepted state of Darcy and obtain the well and completion rates directly. An unsuccessful trial leaves the initial state unchanged. Each accepted time interval corresponds to one reservoir time step.

In the CUDA implementation the grid and well equations, Newton updates and solution of the linear system are evaluated on the GPU. The surface calculation and the determination of the matching bottom-hole pressures are performed on the host. The archived comparison of the CPU and NVIDIA H100 implementations comprises 17 coupled systems and 95 time intervals. In comparing the tank and grid representations we use the same surface model. Agreement in these experiments therefore provides a limited test of the surface equations.

### Comparison with OPM Flow

We consider a further example in which an independent implementation of the reservoir equations is available. The ninth SPE comparative solution problem (SPE9) consists of 9,000 active cells, 25 producers completed in three layers each and a water injector completed in five layers. We use the well controls specified in the input data without coupling the reservoir to a surface network. The injector operates at its pressure limit of 4,000 psia throughout the simulation. The quantity of interest is therefore the rate of injection.

In an initial simulation we obtained a rate of 667.795 STB/day after ten days, compared to 620.979704 STB/day using OPM Flow. The first two time steps used in Darcy were four and six days. Repeating the calculation using the time steps of one, three and six days used in Flow reduced the estimate to 645.935009 STB/day. This difference is obtained without changing any of the parameters describing the reservoir.

A second difference was associated with the initialization of pressure below the oil-water contact. Once the maximum water saturation is reached we obtain the oil pressure from

<!-- equation capillary -->
$$
p_o(z)=p_w(z)+P_{cow}(S_{w,\max}).
$$

Continuing the oil pressure gradient into this region while holding the water saturation constant underestimates the pressure in the cells surrounding the injection well. From Eq. @inject this leads to an overestimate of the rate of injection. In SPE9, $S_{w,\max}=0.88149$ and $P_{cow}(S_{w,\max})=-2.75$ psi. Applying Eq. @capillary affected 2,550 cells and reduced the injection rate on day ten to 620.955716 STB/day. Smaller changes resulted from evaluating the column density at the midpoint pressure of each segment and estimating the initial flowing column.

The SPE9 calculation additionally allows fluids entering a producer from one layer to re-enter the reservoir in another layer. Let $\mathbf Q^+=(O,W,G)$ denote the sum of the positive component inflows per unit time. At the conditions of the receiving cell $j$ this mixture occupies a volume per unit time

<!-- equation mixed -->
$$
\begin{aligned}
V_j(\mathbf Q^+)&=B_wW+\frac{B_o(O-R_vG)}{1-R_sR_v}\\
&\quad+\frac{B_g(G-R_sO)}{1-R_sR_v}.
\end{aligned}
$$

Denoting the total mobility by $M_j=\sum_\alpha k_{r\alpha,j}/\mu_{\alpha,j}$, we obtain for negative drawdown $d_j=p_{o,j}-b-h_j$ the signed rate

<!-- equation crossflow -->
$$
\mathbf Q_j=\frac{I_j M_j d_j}{V_j(\mathbf Q^+)}\mathbf Q^+ .
$$

The returning fluid has the composition of the mixed inflow. Only the signed sum of the completion rates is produced at the surface. We retain one-way connections in the coupled network interface.

For both implementations of Darcy the resulting rate at day ten is 620.979191 STB/day. We compare the pressures, saturations, well and completion rates and component balances over 93 matched time intervals extending to 900 days. The largest absolute differences in water and gas saturation with respect to Flow are 0.000385 and 0.002710, respectively. The maximum cumulative component imbalances, normalized by the larger of the initial amount plus injection, cumulative production and one field unit, are $1.17\times10^{-11}$ and $1.01\times10^{-11}$ for the CPU and GPU calculations and $1.82\times10^{-6}$ for Flow.

On day 400 we observe a difference in pressure of 12.06 psi in cell 3374. Of particular interest is producer PRODU17 for which we obtain nearly identical total oil production rates. The rate of oil entering the well from cell 975 differs by 23.85 STB/day. This is an example of the ambiguity discussed in Chapter 1. A comparison restricted to the total production of the well would have failed to identify this difference.

## Estimation of Reservoir Properties from Production Data

### Formulation of the inverse problem

In the preceding examples we have assumed that the parameters describing the reservoir and the production facilities are known. In practice, we may have measurements of the pressure in a number of wells at different times during the production of a reservoir. We would like to use these measurements to constrain, for example, the initial pressure and the volume of fluids in place.

We denote by $\boldsymbol\theta$ the subset of the model parameters which we wish to estimate and by $f_i(\boldsymbol\theta)$ the $i$th observation obtained by solving the forward problem in Eq. @forward. We assume independent, normally distributed errors with zero mean and standard deviations $\sigma_i$. The likelihood of observing $y_i$ for a particular choice of the model parameters is then proportional to $\exp[-(f_i-y_i)^2/(2\sigma_i^2)]$. Assuming further that independent Gaussian prior distributions with means $\mu_j$ and standard deviations $s_j$ are available for a subset $\mathcal B$ of the parameters, we obtain, up to an additive constant, the negative logarithm of the posterior density multiplied by two,

<!-- equation posterior -->
$$
\begin{aligned}
\chi^2(\boldsymbol\theta)
={}&\sum_{i\in\mathcal D}
 \left(\frac{f_i(\boldsymbol\theta)-y_i}{\sigma_i}\right)^2\\
 &+\sum_{j\in\mathcal B}\left(\frac{\theta_j-\mu_j}{s_j}\right)^2 ,
\end{aligned}
$$

within the prescribed bounds on the parameters. Here $\mathcal D$ denotes the observations used in the inversion. Normalization by the standard deviations allows us to combine measurements of pressure and production in the same objective function. A series of closely spaced pressure measurements may contain strongly correlated errors. In this case the product of independent likelihoods would overestimate the information contained in the data.

### Minimization of the objective function

We transform each parameter to the unit interval by setting $x_j=(\theta_j-l_j)/(u_j-l_j)$, where $l_j$ and $u_j$ are its lower and upper bounds, respectively. Let $\mathbf r$ be the vector of normalized residuals in Eq. @posterior. We compute the Jacobian $\mathbf J$ of $\mathbf r$ with respect to $\mathbf x$ by finite differences, repeating the simulation from the initial conditions for each perturbation.

Substituting the first order approximation $\mathbf r(\mathbf x+\mathbf d)\simeq\mathbf r(\mathbf x)+\mathbf J\mathbf d$ into Eq. @posterior and adding a term $\lambda\mathbf d^{\mathsf T}\mathbf D\mathbf d$ penalizing large changes in the parameters, we obtain on differentiation with respect to $\mathbf d$

<!-- equation damp -->
$$
\begin{aligned}
(\mathbf J^{\mathsf T}\mathbf J+\lambda\mathbf D)\mathbf d
 &=-\mathbf J^{\mathsf T}\mathbf r,\\
D_{jj}&=\max\{1,(\mathbf J^{\mathsf T}\mathbf J)_{jj}\}.
\end{aligned}
$$

The matrix $\mathbf D$ is diagonal. We hold a parameter fixed at a bound if the descent direction points out of the admissible region and project trial solutions onto the bounds. We reduce $\lambda$ for a successful step and increase it if the objective function fails to decrease.

A prior distribution can constrain a direction in parameter space along which the observations vary very little. In order to investigate which combinations of the parameters are constrained by the data we compute the rank of the Jacobian of the observations separately, omitting the rows associated with the prior distributions.

For a solution in the interior of the admissible region and a full rank Jacobian, a local linear approximation yields the following estimates of the parameter covariance and the standard error of a scalar prediction $g$,

<!-- equation covariance -->
$$
\begin{aligned}
\mathbf C_x&=(\mathbf J^{\mathsf T}\mathbf J)^{-1},\\
\mathbf C_\theta&=\mathbf S\mathbf C_x\mathbf S^{\mathsf T},\\
\mathrm{SE}(g)&=\left[(\nabla_xg)^{\mathsf T}
\mathbf C_x(\nabla_x g)\right]^{1/2},
\end{aligned}
$$

where $\mathbf S=\mathrm{diag}(u_j-l_j)$ and $\mathbf J$ includes the prior information, where available. We assume the uncertainties in the measurements to be known. We omit the covariance estimate if the inversion has failed to converge, the system remains singular or a bound is active. The linear approximation may be poor in the vicinity of a change in the number of phases or in the operating conditions of a well.

### Prediction of the pressure of a gas reservoir

We illustrate the distinction between fitting a set of observations and predicting a further observation using a third gas production example. We assume an ideal gas and use cumulative production $x$ in millions of Sm³. For $x=(0,10,25)$ we prescribe a set of pressure measurements $y=(20,18,15)$ MPa with a standard deviation of 0.1 MPa each. From Eq. @gas we obtain the straight line $y=20-0.2x$ and an initial gas volume of $10^8$ Sm³. Had we made all three pressure measurements prior to production, we could have obtained an estimate of the initial pressure without obtaining any information concerning the initial gas volume.

We withhold a fourth measurement of 9.8 MPa at $x=50$ from the inversion. The predicted pressure is 10 MPa and the contribution of this observation to the sum of squared normalized residuals, had we evaluated it at the fitted parameters, is four. For $x=70$ the predicted pressure is 6 MPa. In this particular case we can evaluate Eq. @covariance analytically using the two columns $1$ and $x$ of the linear regression,

<!-- equation prediction -->
$$
\begin{aligned}
\mathrm{SE}(\hat p(70))&=0.1\sqrt{\frac{1}{3}+
 \frac{(70-\bar x)^2}{\sum_i(x_i-\bar x)^2}}\\
&\simeq 0.333\ \mathrm{MPa}.
\end{aligned}
$$

Although all three observations used in the inversion are reproduced exactly, the uncertainty in the estimate of the mean pressure increases with the distance from the mean cumulative production at which the measurements were made. This estimate excludes the error in a future pressure measurement and errors in the assumed model of the reservoir.

## Optimization of Production

We now consider the case where we have a number of possible descriptions of the reservoir and wish to determine a single set of operating conditions to be applied irrespective of which description is correct. For a model $s$ and a sequence of controls $\mathbf u$ we denote the component rates obtained by summing over the outlets of the separator during time step $k$ by $\mathbf Q_{s,k}$. We denote the corresponding rates of fluid supplied for injection by $\mathbf I_{s,k}$. We exclude transfers between tanks and the influx of water from an aquifer from the purchased quantities.

Let $\mathbf c_s$ denote the net revenue per unit volume of each produced component and $\mathbf a$ the non-negative unit costs of injection. A negative element of $\mathbf c_s$ may, for example, represent the cost of disposing of produced water. Discounting the cash flow at the end of each time step gives the net present value

<!-- equation npv -->
$$
V_s(\mathbf u)=\sum_k e^{-rt_k/Y}\Delta t_k
\left(\mathbf c_s\cdot\mathbf Q_{s,k}
-\mathbf a\cdot\mathbf I_{s,k}\right),
$$

where $r$ is the annual discount rate and $Y=31\,557\,600$ s. We may maximize the expected value $\sum_s w_sV_s(\mathbf u)$, where the weights $w_s$ sum to unity, or the minimum value $\min_s V_s(\mathbf u)$. In both cases the operating constraints have to be satisfied for each realization at every simulated time step. We may constrain the liquid and gas rates, water cut, injection, reservoir and well pressures and the changes in the separator pressure.

### Effect of a constraint on liquid production

We consider a second production model consisting of a single producer operated over a period of four days. We specify the same separator pressure for the first and third periods. During the intermediate period we either continue production or shut in the producer and inject 8.64 Sm³ of water. We assign probabilities of 0.75 and 0.25 to two reservoir descriptions, respectively. In the second description we increase the well connection factor by 30%. For three possible separator pressures we therefore perform twelve forward simulations.

<!-- ECONOMICS -->

The two schedules with a separator pressure of 3 MPa yield the largest expected values (Table 9.1). In the case of the larger connection factor, however, we obtain a liquid production rate of 0.00126093 Sm³/s during the first time step. The prescribed upper limit of 0.00123 Sm³/s is exceeded by approximately 2.67 Sm³/day. Both schedules are therefore inadmissible. Of the four remaining schedules we obtain the largest expected value for a separator pressure of 5 MPa and continuous production.

We enumerate the specified sequences of controls using a fixed time discretization. We use compensated summation in accumulating the discounted cash flows and select the first of two alternatives of equal value. A failure to obtain a solution for one of the realizations leaves the comparison incomplete. The resulting optimum is conditional on the specified alternatives, the realizations and the costs included in Eq. @npv. Energy consumption in the surface facilities is not charged automatically.

In a separate set of experiments the selected controls were applied to 14 corresponding native Darcy cases over 77 time steps on the CPU. For three additional cases the distribution amongst completions could not be represented by the tank optimization model. Repeating a simulation for the selected controls gives no information concerning the ordering of the remaining alternatives in the gridded model.

## Discussion

The observations considered in this work differ considerably in their sensitivity to the processes taking place within the reservoir and the wells. In summing Eq. @discrete over the reservoir we eliminate precisely the fluxes between cells which determine the redistribution of fluids during shut-in. Similarly, summing over the completions of a well eliminates the contribution of fluid entering the well in one layer and returning to the reservoir in another. In both cases we can satisfy a material balance for the entire system while obtaining different distributions of fluids within the reservoir.

The effect of discretization can be investigated independently by successively decreasing the duration of a time step or the length of a pipe section and comparing the solutions at the same time or position. For smooth solutions the backward Euler approximation is first order accurate in time. In the aquifer example we observe a change in cumulative influx even though the expression for the response of the aquifer to a constant boundary pressure can be integrated analytically. The pressure at the boundary itself varies during production.

A further source of uncertainty is associated with the constitutive relations used in the forward model. We consider four measurements of the vertical pressure gradient for air and water obtained by [Ohnuki and Akimoto](https://www.sciencedirect.com/science/article/abs/pii/S0301932299000245) in a pipe of diameter 0.2 m. At superficial air and water velocities of 0.26 and 0.18 m/s, respectively, the measured gradient is 7.00 kPa/m. Assuming homogeneous flow we obtain 4.005 kPa/m. Accounting for slip using a prescribed drift velocity increases this estimate to 5.949 kPa/m. The corresponding underestimates are 42.8% and 15.0%. Using the expression for small bubbles in Eq. @drifts we underestimate the gradient by 7.1% at the same point.

In a second comparison we consider nine measurements of the dimensionless rise velocity $V_{gj}/\sqrt{gD}$ of elongated air bubbles in stagnant water. For an inclination of 45° the value of 0.627 computed from Eq. @drifts exceeds the value of 0.491 reported by [Ando, Muzzo and Lima](https://www.sistema.abcm.org.br/articleFiles/download/32212). For the measurements of Gómez-Bueno the largest relative overestimate is 32.1% at an inclination of 15°. These observations give an indication of the errors associated with the choice of a drift velocity even in the absence of the additional complexity of a producing oil well.

The comparisons with laboratory measurements are restricted to the fluids, geometries and flow regimes investigated in these experiments. The CPU and GPU results reported here are taken from the archived numerical comparisons. They do not constitute a new GPU evaluation of this release candidate. Independent review and comparison with field measurements are required prior to production qualification.

## Conclusions

We have investigated the coupled production of fluids from a subsurface reservoir through a network of wells and flow-lines. By using the bottom-hole pressures to couple the two forward problems we were able to vary the spatial representation of the reservoir while retaining the same description of the gathering system.

In two simulations differing only in the pressure imposed at the separator over a period of three days we obtained a reversal in the relative rates of oil production on returning to identical operating conditions. Consequently, the rate measured at a given separator pressure depends on the conditions under which the reservoir was previously produced. In a separate experiment the operating conditions yielding the largest expected revenue exceeded the capacity of the facilities for one of the two descriptions of the reservoir.

We have shown that the production of a well may be reproduced to a high degree of accuracy in two simulations in which the contributions of the individual layers differ appreciably. If we are interested in predicting the displacement of oil by injected water, a measurement of the distribution of injection amongst the layers may therefore provide information which is unavailable from additional measurements of the total rate alone.

## Reproduction of the Numerical Examples

The input data, an interactive guide and a Jupyter notebook are distributed with [Rumbal {{tag}}](https://github.com/LukasMosser/rumbal/releases/tag/{{tag}}). In the directory containing `build.json` in an extracted CPU distribution we may run all seventeen examples using

    python3 examples/usage/examples.py

An individual calculation may be repeated by appending its name to the command, e.g. `production`. On Windows we use `python`. The links below refer to the corresponding implementation and data in the private repository at the release tag.

**Reservoirs.** The [gas balance](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/gas.md) and [oil balance](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/oil-balance.md) are illustrated by `gas`, `gas_history` and `oil_balance`. The [fluid properties](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/tank-pvt.md), [individual tank](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/tank.md) and [communicating tanks](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/connected.md) are used in `black_oil` and `connected_black_oil`.

**Wells and facilities.** The [liquid well](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/liquid.md) and [network](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/network.md) examples are `lift`, `well` and `network`. The [pressure traverse](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/traverse.md), [gathering system](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/gathering.md) and [equipment models](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/surface.md) are illustrated by `multiphase_lift`, `thermal_lift`, `gathering` and `surface`.

**Coupling.** The examples `completion_rates`, `production` and `vertical_flood` illustrate the [completion and production calculations](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/production.md), [command line coupling](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/darcy-production.md) and [native interface](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/native.md). The [Darcy source](https://github.com/LukasMosser/rumbal/tree/{{tag}}/native/vendor/darcy/src) is included in the distribution of the source code.

**Inversion and optimization.** The examples `history_match` and `optimize` contain the [observations](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/history.md) and [operating constraints](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/integration.md), respectively. A separate [replay calculation](https://github.com/LukasMosser/rumbal/blob/{{tag}}/examples/native_optimizer.py) applies the selected controls in Darcy.

**Comparisons.** The [SPE9 results](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/spe9-native.md), [CPU and CUDA calculations](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/native-verification.md), [laboratory data and references](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/validation-data.md) and [qualification criteria](https://github.com/LukasMosser/rumbal/blob/{{tag}}/docs/qualification.md) specify the conditions and limitations of the comparisons reported in this work.
