//! Print what `ingest::read` makes of a file: `cargo run --example inspect_file -- <path>`.
fn main() {
    let path = std::env::args().nth(1).expect("path");
    match phospho_velocity::ingest::read(&path) {
        Ok(ing) => {
            println!("{}", serde_json::to_string_pretty(&ing).unwrap());
            println!("rows: {}", ing.rows.len());
            for r in ing.rows.iter().take(3) {
                println!("{r:?}");
            }
        }
        Err(e) => println!("ERROR: {e}"),
    }
}
