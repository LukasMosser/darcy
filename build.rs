use std::{env, process::Command};
fn main() {
    if env::var_os("CARGO_FEATURE_METAL").is_some()
        && env::var("CARGO_CFG_TARGET_OS").unwrap() == "macos"
    {
        println!("cargo:rerun-if-changed=metal");
        let out = env::var("OUT_DIR").unwrap();
        let object = format!("{out}/metal.o");
        let arch = match env::var("CARGO_CFG_TARGET_ARCH").unwrap().as_str() {
            "aarch64" => "arm64",
            "x86_64" => "x86_64",
            other => panic!("unsupported macOS target for Metal: {other}"),
        };
        assert!(Command::new("xcrun")
            .args([
                "clang",
                "-arch",
                arch,
                "-O3",
                "-fobjc-arc",
                "-c",
                "metal/driver.m",
                "-o",
                &object
            ])
            .status()
            .expect("Metal requires Xcode command line tools")
            .success());
        assert!(Command::new("ar")
            .args(["rcs", &format!("{out}/libdarcy_metal.a"), &object])
            .status()
            .unwrap()
            .success());
        println!("cargo:rustc-link-search=native={out}");
        println!("cargo:rustc-link-lib=static=darcy_metal");
        println!("cargo:rustc-link-lib=framework=Foundation");
        println!("cargo:rustc-link-lib=framework=Metal");
        println!("cargo:rustc-link-lib=objc");
    }
    if env::var_os("CARGO_FEATURE_CUDA").is_none() {
        return;
    }
    println!("cargo:rerun-if-changed=cuda");
    println!("cargo:rerun-if-env-changed=CUDA_HOME");
    println!("cargo:rerun-if-env-changed=CUDA_ARCH");
    let toolkit = env::var("CUDA_HOME").unwrap_or_else(|_| "/usr/local/cuda".into());
    let arch = env::var("CUDA_ARCH").unwrap_or_else(|_| "native".into());
    let out = env::var("OUT_DIR").unwrap();
    let status = Command::new(format!("{toolkit}/bin/nvcc"))
        .args([
            "-O3",
            "-std=c++17",
            "--default-stream",
            "per-thread",
            "-arch",
            &arch,
            "-lib",
            "cuda/solver.cu",
            "cuda/blackoil.cu",
            "-o",
            &format!("{out}/libdarcy_gpu.a"),
        ])
        .status()
        .expect("CUDA feature requires nvcc (set CUDA_HOME)");
    assert!(status.success(), "nvcc failed");
    println!("cargo:rustc-link-search=native={out}");
    println!("cargo:rustc-link-search=native={toolkit}/lib64");
    println!("cargo:rustc-link-lib=static=darcy_gpu");
    println!("cargo:rustc-link-lib=cudart");
    println!("cargo:rustc-link-lib=cublas");
    println!("cargo:rustc-link-lib=stdc++");
}
