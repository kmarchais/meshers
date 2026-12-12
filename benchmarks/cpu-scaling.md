# CPU scaling for periodic Fourier bands

The CPU implementation parallelizes field evaluation even when optimization is disabled. The previous core evaluated the same batches sequentially. This comparison fixes the field and grid for each row and varies the CPU worker limit. It includes pool creation, sampling, clipping and validation. It makes no claim about solver accuracy.

## Reproduce

Use the release build with the repository lockfile. The arguments select the number of cells per axis, the number of sine terms, optimization passes and measured rounds.

```sh
cargo run --release --locked -p meshers-core --example cpu_scaling -- 12 6 2 3
cargo run --release --locked -p meshers-core --example cpu_scaling -- 16 96 0 5
cargo run --release --locked -p meshers-core --example cpu_scaling -- 24 96 0 3
cargo run --release --locked -p meshers-core --example cpu_scaling -- 18 24 1 3
```

The example discards round zero for timings and rotates the starting worker count. It measures the same gyroid with small periodic perturbations generated from seed 451, a band of ±0.35 in field units and a tolerance of 0.03 in a periodic unit cube. The six-term case has no perturbations. Each run compares coordinates, Tet4 nodes and connectivity, skin triangles, boundary tags and periodic pairs with the serial mesh. It checks every orientation. The [measurements](cpu-scaling.csv) include signed volume, minimum and first percentile MMG quality, sampled surface and coverage errors and the individual timings. No repair or solver runs are included.

## Results

11–12 December 2026. Windows 11 Pro x86-64 build 26300, Core i7-12700H, 20 logical processors and 31.7 GiB of RAM. The code under test is f57d7638, based on 04b23328. The serial column uses the candidate with one worker so it includes the same checks as automatic mode. The CPU-only package has no GPU setup cost.

The initial policy allowed one worker per 256 grid cells, rounded up, with at least two when available. It chose seven workers on the 12³ gyroid. The median was 252 ms compared with 213 ms at twelve workers. The revised policy allows one worker per 128 cells, up to the available CPUs and any enclosing Rayon pool limit. It distributes eligible batches of at least 512 samples by work stealing. The limit estimates useful parallelism without running extra meshes. No single thread count wins on every input.

The 24³ case already used the full 20 workers under both policies. It returned 56,754 tetrahedra and 15,911 nodes. Automatic mode took 2.184 s versus 4.734 s with one worker. A second 20-worker measurement took 2.227 s. That difference shows the run-to-run variation at identical settings.

| Grid | Modes | Passes | One worker | Auto limit | Auto | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 12³ | 6 | 2 | 807 ms | 14 | 211 ms | 3.83× |
| 16³ | 96 | 0 | 2,055 ms | 20 | 996 ms | 2.06× |
| 24³ | 96 | 0 | 4,734 ms | 20 | 2,184 ms | 2.17× |
| 18³ | 24 | 1 | 3,512 ms | 20 | 772 ms | 4.55× |

The 18³ case was held out when choosing the worker policy. It returned 28,152 tetrahedra with identical coordinates, connectivity, periodic pairs and boundary tags across worker counts. On the 16³ case, 12 workers took 989 ms, about 0.8% less time than automatic mode. The 24³ timing came from the initial sweep, where both formulas select the same limit. Other CPU and OS combinations and comparative FEA runs are pending for this build.
