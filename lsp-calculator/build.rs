fn main() {
    let target = std::env::var("CARGO_CFG_TARGET_OS").unwrap();
    if target == "windows" {
        vcpkg::Config::new()
            .find_package("gdal")
            .unwrap();
    }
}
