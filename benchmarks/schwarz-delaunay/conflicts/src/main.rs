//! Replay identical cavity plans through native CUDA and CubeCL's CUDA backend.
mod kernels;
mod wave;

use std::time::Instant;

use cubecl::{cuda::CudaRuntime, future::block_on, prelude::*};
use cudarc::{
    driver::{CudaContext, CudaFunction, LaunchConfig, PushKernelArg},
    nvrtc::{CompileOptions, compile_ptx_with_opts},
};
use serde_json::json;
use wave::Wave;

const BLOCK: u32 = 32;
const PAIRS: usize = 12;

fn main() {
    let ctx = CudaContext::new(0).unwrap();
    let (major, minor) = ctx.compute_capability().unwrap();
    let suffix = if major >= 9 { "a" } else { "" };
    let ptx = compile_ptx_with_opts(
        include_str!("../native.cu"),
        CompileOptions {
            options: vec![
                format!("--gpu-architecture=sm_{major}{minor}{suffix}"),
                "-lineinfo".into(),
            ],
            ..Default::default()
        },
    )
    .unwrap();
    let module = ctx.load_module(ptx).unwrap();
    let claim = module.load_function("claim").unwrap();
    let resolve = module.load_function("resolve").unwrap();

    replay(&Wave::fixture(), &ctx, &claim, &resolve, false);
    for path in std::env::args_os().skip(1) {
        let wave = Wave::decode(&std::fs::read(path).unwrap());
        replay(&wave, &ctx, &claim, &resolve, true);
    }
}

fn replay(
    wave: &Wave,
    ctx: &std::sync::Arc<CudaContext>,
    claim: &CudaFunction,
    resolve: &CudaFunction,
    measure: bool,
) {
    let oracle = wave.reference();
    let plans = wave.plans.as_flattened();
    let mesh = wave.mesh.as_flattened();
    let owners = vec![0u32; wave.mesh.len()];
    let flags = vec![u32::MAX; wave.plans.len()];
    let n = flags.len() as u32;
    let blocks = n.div_ceil(BLOCK);

    let stream = ctx.default_stream();
    let cfg = LaunchConfig {
        grid_dim: (blocks, 1, 1),
        block_dim: (BLOCK, 1, 1),
        shared_mem_bytes: 0,
    };
    let np = stream.clone_htod(plans).unwrap();
    let nm = stream.clone_htod(mesh).unwrap();
    let mut no = stream.clone_htod(&owners).unwrap();
    let mut nf = stream.clone_htod(&flags).unwrap();
    stream.synchronize().unwrap();

    let client = CudaRuntime::client(&Default::default());
    let cp = client.create_from_slice(u32::as_bytes(plans));
    let cm = client.create_from_slice(u32::as_bytes(mesh));
    let co = client.create_from_slice(u32::as_bytes(&owners));
    let cf = client.create_from_slice(u32::as_bytes(&flags));
    block_on(client.sync()).unwrap();

    let mut native = |base: u32, repeats: u32, wait_each: bool| {
        let start = Instant::now();
        for j in 1..=repeats {
            let stamp = base + j * n;
            // SAFETY: ABI matches native.cu. Decode bounds every plan, cell and
            // neighbour. Both launches guard the tail and share one stream.
            unsafe {
                stream
                    .launch_builder(claim)
                    .arg(&np)
                    .arg(&mut no)
                    .arg(&n)
                    .arg(&stamp)
                    .launch(cfg)
                    .unwrap();
                stream
                    .launch_builder(resolve)
                    .arg(&np)
                    .arg(&nm)
                    .arg(&no)
                    .arg(&mut nf)
                    .arg(&n)
                    .arg(&stamp)
                    .launch(cfg)
                    .unwrap();
            }
            if wait_each || j == repeats {
                stream.synchronize().unwrap();
            }
        }
        let elapsed = start.elapsed();
        let got = stream.clone_dtoh(&no).unwrap();
        let result = stream.clone_dtoh(&nf).unwrap();
        stream.synchronize().unwrap();
        oracle.check(base + repeats * n, &got, &result);
        elapsed.as_secs_f64() * 1e6 / f64::from(repeats)
    };
    let cube = |base: u32, repeats: u32, wait_each: bool| {
        let start = Instant::now();
        for j in 1..=repeats {
            let stamp = base + j * n;
            // SAFETY: Same validated indices and launch bounds as native.
            // Each handle covers the specified number of u32 elements.
            unsafe {
                kernels::claim::launch_unchecked::<CudaRuntime>(
                    &client,
                    CubeCount::Static(blocks, 1, 1),
                    CubeDim::new_1d(BLOCK),
                    ArrayArg::from_raw_parts(cp.clone(), plans.len()),
                    ArrayArg::from_raw_parts(co.clone(), owners.len()),
                    n,
                    stamp,
                );
                kernels::resolve::launch_unchecked::<CudaRuntime>(
                    &client,
                    CubeCount::Static(blocks, 1, 1),
                    CubeDim::new_1d(BLOCK),
                    ArrayArg::from_raw_parts(cp.clone(), plans.len()),
                    ArrayArg::from_raw_parts(cm.clone(), mesh.len()),
                    ArrayArg::from_raw_parts(co.clone(), owners.len()),
                    ArrayArg::from_raw_parts(cf.clone(), flags.len()),
                    n,
                    stamp,
                );
            }
            if wait_each || j == repeats {
                block_on(client.sync()).unwrap();
            }
        }
        let elapsed = start.elapsed();
        let got = client.read_one(co.clone()).unwrap();
        let result = client.read_one(cf.clone()).unwrap();
        oracle.check(
            base + repeats * n,
            u32::from_bytes(&got),
            u32::from_bytes(&result),
        );
        elapsed.as_secs_f64() * 1e6 / f64::from(repeats)
    };

    // As in the resident loop, priorities of a new wave exceed every old
    // stamp. No clearing, compilation, upload or audit in measured intervals.
    let mut base = 0;
    for (repeats, wait_each) in [(1, true), (64, true), (64, false)] {
        let mut samples = Vec::new();
        for round in 0..PAIRS + 2 {
            let pair = if round % 2 == 0 {
                [
                    native(base, repeats, wait_each),
                    cube(base, repeats, wait_each),
                ]
            } else {
                let b = cube(base, repeats, wait_each);
                [native(base, repeats, wait_each), b]
            };
            base += repeats * n;
            if !measure {
                return;
            }
            if round >= 2 {
                samples.push(pair);
            }
        }
        println!(
            "{}",
            json!({
                "gpu": ctx.name().unwrap(), "wave": wave.index, "candidates": n,
                "slots": owners.len(), "retries": wave.retries, "adjacent_only": oracle.adjacent_only,
                "deferred": oracle.decisions.iter().filter(|&&d| d == 0).count(),
                "records": wave.plans.iter().map(|p| p[0]).sum::<u32>(),
                "repeats": repeats, "wait_each": wait_each, "paired_us_native_cubecl": samples,
            })
        );
    }
}
