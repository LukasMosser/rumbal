mod cli;
fn main() {
    if let Err(e) = cli::run(false) {
        eprintln!("darcy: {e}");
        std::process::exit(1);
    }
}
