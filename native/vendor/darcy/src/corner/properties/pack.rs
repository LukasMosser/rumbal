//! Layout for cuda/metric.cuh. Region offsets count doubles, as in gpu_fluid.
//! Consecutive threads visit consecutive cells in each coefficient plane.
use super::{scaling::Ends, Curves, Properties};
use crate::gpu_fluid::{pack_fluid, table};

impl Ends {
    fn values(self) -> [f64; 5] {
        [self.swl, self.swcr, self.sowcr, self.sgcr, self.sogcr]
    }
}

impl Curves {
    fn packed(&self) -> Vec<f64> {
        // Keep OilWater and GasOil at the same offsets as in Fluid::Slot
        // to reuse the CUDA saturation interpolator. Slots 0..5 hold the
        // original table endpoints in place of unused PVT constants.
        let mut data = self.ends.values().to_vec();
        data.resize(13, 0.);
        data[11] = table(&mut data, &self.ow);
        data[12] = table(&mut data, &self.go);
        data
    }
}

impl Properties {
    pub(crate) fn pack_metric(&self) -> Result<Vec<f64>, String> {
        // Header, 14 per-cell planes, then shared PVT and saturation tables.
        const FIELDS: usize = 14;
        let n = self.laws.len();
        if n > (i32::MAX as usize - 3) / FIELDS {
            return Err("metric cell data exceeds CUDA indexing limits".into());
        }
        let mut buf = vec![n as f64, self.vappars[0], self.vappars[1]];
        buf.resize(3 + n * FIELDS, 0.);
        let mut append = |region: Vec<f64>| {
            let offset = buf.len() as f64;
            buf.extend(region);
            offset
        };
        let pvt: Vec<_> = self
            .fluids
            .iter()
            .map(pack_fluid)
            .map(&mut append)
            .collect();
        let sat: Vec<_> = self.curves.iter().map(Curves::packed).map(append).collect();
        if buf.len() > i32::MAX as usize {
            return Err("metric tables exceed CUDA indexing limits".into());
        }
        for (i, law) in self.laws.iter().enumerate() {
            let k = &law.scaling;
            let header = [
                pvt[law.pvt],
                sat[k.drainage],
                if k.hysteresis { sat[k.imb] } else { 0. },
                k.pcow_scale,
            ];
            let row = header
                .into_iter()
                .chain(k.drain.values())
                .chain(k.wet.values());
            for (field, x) in row.enumerate() {
                buf[3 + field * n + i] = x;
            }
        }
        Ok(buf)
    }

    /// Update only the accepted extrema and the two Carlson curve shifts.
    pub(crate) fn pack_history(&self, out: &mut Vec<f64>) {
        let n = self.laws.len();
        out.resize(4 * n, 0.);
        for (i, law) in self.laws.iter().enumerate() {
            out[i] = law.max_oil;
            out[n + i] = law.max_gas;
            out[2 * n + i] = law.scaling.oil_shift;
            out[3 * n + i] = law.scaling.gas_shift;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        corner::{
            equil::initialize,
            properties::{primary, tests::fixture},
            Grid, Reservoir,
        },
        fluid::{Hydrocarbon, State, D},
        gpu_fluid::{tests::compare_header, State as DeviceState},
        linear::V,
    };
    use std::fmt::Write;

    const PROBE: &str = r#"
#define __host__
#define __device__
#include "fluid.cuh"
#include <iostream>
#include <vector>
namespace bo {
#include "metric.cuh"
}
using namespace bo;
int main() {
    std::cout.precision(17);
    int n, m, count;
    while (std::cin >> n >> m >> count) {
        std::vector<double> data(n), history(m);
        for (auto &v : data) std::cin >> v;
        for (auto &v : history) std::cin >> v;
        for (int k = 0; k < count; ++k) {
            int i;
            State s{};
            if (!(std::cin >> i >> s.p >> s.sw >> s.x >> s.phase)) return 1;
            Props a = metric_eval(data.data(), history.data(), s, i);
            auto emit = [](D x) {
                std::cout << x.v << ' ' << x.d[0] << ' ' << x.d[1] << ' ' << x.d[2] << ' ';
            };
            for (const D *field : {a.pressure, a.rho, a.b, a.mob, a.mass})
                for (int j = 0; j < 3; ++j) emit(field[j]);
            emit(a.rs);
            emit(a.rv);
            std::cout << '\n';
        }
    }
}
"#;

    fn cases(
        props: &Properties,
        states: &[(usize, State)],
        input: &mut String,
        reference: &mut Vec<Vec<f64>>,
    ) {
        let data = props.pack_metric().unwrap();
        let mut history = Vec::new();
        props.pack_history(&mut history);
        assert_eq!(history.len(), 4 * props.laws.len());
        writeln!(input, "{} {} {}", data.len(), history.len(), states.len()).unwrap();
        for v in data.into_iter().chain(history) {
            write!(input, "{v} ").unwrap();
        }
        for &(i, s) in states {
            let v = props.eval(i, s);
            let state = DeviceState::from(s);
            writeln!(
                input,
                "{i} {} {} {} {}",
                state.p, state.sw, state.x, state.phase
            )
            .unwrap();
            let mut row = vec![];
            for D(x, V(grad)) in [v.pressure, v.rho, v.b, v.mob, v.mass]
                .into_iter()
                .flatten()
                .chain([v.rs, v.rv])
            {
                row.push(x);
                row.extend(grad);
            }
            reference.push(row);
        }
    }

    #[test]
    fn metric_header_matches_regional_pvt_scanning_curves_and_derivatives() {
        use Hydrocarbon::*;
        let mut d = fixture();
        let grid = Grid::build(&d).unwrap();
        let initial = initialize(&d, &grid).unwrap();
        let mut states = initial
            .iter()
            .enumerate()
            .map(|(i, s)| (i, primary(s)))
            .collect::<Vec<_>>();
        let state = |phase, sw, x| State {
            p: 61.,
            sw,
            x,
            phase,
        };
        for i in 0..initial.len() {
            for s in [
                state(Oil, 0.25, 13.),
                state(Gas, 0.22, 0.0009),
                state(Both, 0.24, 0.18),
                state(Both, 0.10, 7e-6),
                state(Both, 1., 0.),
            ] {
                states.push((i, s));
            }
        }
        let (mut input, mut reference) = (String::new(), vec![]);
        for vappars in [[0.5, 0.], [0.5, 0.3], [0., 0.]] {
            if vappars == [0., 0.] {
                d.keywords.remove("SATOPTS");
            }
            let mut props = Properties::new(&d, &grid, &initial, vappars).unwrap();
            cases(&props, &states, &mut input, &mut reference);
            let packed = props.pack_metric().unwrap();
            props.accept(1, state(Both, 0.25, 0.45));
            props.accept(2, state(Oil, 0.2, 12.));
            assert_eq!(packed, props.pack_metric().unwrap());
            cases(&props, &states, &mut input, &mut reference);
        }
        compare_header(PROBE, input, reference);
    }

    #[test]
    #[ignore = "fetch the Norne deck with python3 bench/norne/fetch.py"]
    fn metric_header_matches_norne_samples() {
        let r = Reservoir::read(".data/norne/NORNE_ATW2013.DATA").unwrap();
        let initial = r.initialize().unwrap();
        let props = Properties::new(&r.input, &r.grid, &initial, [0.5, 0.]).unwrap();
        let states = initial
            .iter()
            .enumerate()
            .step_by(127)
            .map(|(i, s)| (i, primary(s)))
            .collect::<Vec<_>>();
        let (mut input, mut reference) = (String::new(), vec![]);
        cases(&props, &states, &mut input, &mut reference);
        compare_header(PROBE, input, reference);
    }
}
