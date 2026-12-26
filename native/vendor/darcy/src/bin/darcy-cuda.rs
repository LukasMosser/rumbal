//! Run the CUDA black-oil solver or the specialized waterflood path.
#[path = "../cli.rs"]
mod cli;
fn main() {
    if let Err(e) = cli::run(true) {
        eprintln!("darcy-cuda: {e}");
        std::process::exit(1);
    }
}
