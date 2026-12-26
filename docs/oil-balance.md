# Audit an oil material balance

Use `oil_balance` to check whether reported withdrawals and fluid properties account for the available pore space at each survey. It evaluates the [single-tank equations in section 4](black-oil.md#4-recovering-the-classical-oil-material-balance) twice. Both calculations use your survey pressure, pore volume and PVT data. Neither solves for a new pressure or adjusts the observations.

```sh
cargo run --locked -- run examples/oil_balance.json
cargo test --locked --lib oil::tests
```

## Inputs

The [example](../examples/oil_balance.json) uses one connected, isothermal tank with a common pressure datum. Gas dissolves in oil, only free gas occupies gas-phase volume and the gas phase carries no vaporized oil. All `_sm3` fields are standard component volumes with a common reference convention for each component. The `_m3` fields are at local reservoir conditions.

| Field | Meaning |
|---|---|
| `initial` | Positive standard oil $N$, nonnegative water $W_i$ and nonnegative **free** gas $G_{fi}$. The initial total gas is $NR_{si}+G_{fi}$. |
| `pvt` | Supply at the initial state and each survey. Give absolute `pressure_pa`, positive `bo`, `bw` and `bg` in local m³ per standard m³ of principal component, and `rs` in standard gas m³ per standard oil m³. |
| `surveys` | One or more snapshots at strictly increasing positive `elapsed_s`. Each `pore_volume_m3` is the connected pore volume at that pressure. |
| `net_*_produced_sm3` | Cumulative production minus injection since the initial state, signed separately for oil, water and total gas including solution gas. |
| `aquifer_influx_sm3` | Additional cumulative standard water from a one-way aquifer. Must be nonnegative and nondecreasing. Exclude it from net water production. |

The caller must select consistent PVT factors and pore volume at each pressure. Pressure and elapsed time identify the survey. No PVT interpolation, phase-equilibrium check or rock law is applied. The code rejects non-finite quantities, negative inventories and cases in which the specified $R_s$ requires more gas than remains.

## Two ways to calculate the volume discrepancy

**Count what remains.** Subtract net production from initial component inventories and add aquifer water. Subtract gas in solution from total remaining gas. Multiply remaining oil, water and free gas by their respective formation volume factors. Their sum minus the current pore volume is `inventory_error_m3`.

**Account for what changed.** Compute `withdrawal_m3` as $F$ from the classical equation. The `support_m3` terms are

| Output | Quantity in reservoir m³ |
|---|---|
| `oil_expansion_m3` | $N[B_o-B_{oi}+(R_{si}-R_s)B_g]$ |
| `gas_cap_expansion_m3` | $G_{fi}(B_g-B_{gi})$ |
| `rock_and_water_expansion_m3` | $V_{pi}-V_p+W_i(B_w-B_{wi})$ |
| `aquifer_volume_m3` | $W_eB_w$ |

Their sum minus $F$ is `balance_error_m3`. Both routes should agree to rounding error even for unbalanced data. Positive means the computed phases overfill the prescribed pore space. Negative means a deficit. `max_abs_relative_volume_error` is the largest absolute inventory error divided by the corresponding survey pore volume.

A valid input may yield a nonzero discrepancy. Compare the reported errors to measurement uncertainty and a tolerance appropriate to your application. Agreement between the two routes checks algebra and units under common assumptions. It cannot detect every mistake in shared input data.

## Hand check

In the supplied example the initial phase volumes are 1200, 500 and 300 m³ in oil, water and gas order. After 10 days there are 800 standard m³ of oil, 600 of water and 100,500 of total gas. Of the latter, $800\times80=64{,}000$ remain in solution. The phase volumes are 936, 606 and 438 m³. Their sum equals the prescribed 1980 m³.

The expansion and influx terms are 210, 60, 25 and 90.9 m³, totaling 385.9 m³. Net withdrawal in reservoir m³ is

$$
200(1.17)+(29{,}500-200\times80)(0.012)-10(1.01)=385.9.
$$

Increasing net gas production by 1000 standard m³ while holding everything else fixed gives a deficit of 12 m³ by either route. The tests check both cases and the limit of zero free gas.
