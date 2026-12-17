fn main() {
    println!("cargo:rerun-if-changed=ui");
    println!("cargo:rerun-if-changed=assets/fonts");
    if let Err(error) = slint_build::compile("ui/app.slint") {
        panic!("Không thể biên dịch giao diện Slint: {error}");
    }
}
