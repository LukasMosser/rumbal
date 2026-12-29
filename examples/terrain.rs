use rumbal::riser::Riser;
fn main() -> Result<(), String> {
    let p = Riser {
        diameter_m: 0.15,
        height_m: 80.,
        feed_length_m: 800.,
        decline_rad: 0.04,
        density_kg_m3: 850.,
        rt_j_kg: 140000.,
        separator_pa: 500000.,
        gas_in_kg_s: 0.09,
        liquid_in_kg_s: 2.,
        choke_m2: 0.0006,
        bend_cd: 0.45,
        flooding_m_s: 0.28,
    };
    let mut state = p.initial(0.65)?;
    println!("time_s,feed_pa,top_pa,holdup,exposed,transfer_kg_s,liquid_out_kg_s,gas_out_kg_s");
    for k in 0..=54000 {
        if k % 10 == 0 {
            let f = p.flow(state)?;
            println!(
                "{},{},{},{},{},{},{},{}",
                k / 10,
                f.feed_pa,
                f.top_pa,
                f.riser_holdup,
                f.exposed,
                f.transfer_kg_s,
                f.liquid_out_kg_s,
                f.gas_out_kg_s
            );
        }
        if k < 54000 {
            state = p.step(state, 0.1)?.next;
        }
    }
    Ok(())
}
