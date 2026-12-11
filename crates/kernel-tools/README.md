# ephetron-kernel-tools

`ephetron-kernel`: list the segments of a JPL SPK kernel, and write a
subset with fewer bodies and a shorter time span (for web and mobile apps).

```sh
cargo run -p ephetron-kernel-tools --release -- info de440s.bsp
cargo run -p ephetron-kernel-tools --release -- subset de440s.bsp de440s-1900-2100.bsp --start 1900 --end 2100
```

See [docs/kernels.md](../../docs/kernels.md).
