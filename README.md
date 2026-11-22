# world-builder

A pure, deterministic Rust library that generates planets and worlds — tessellation, tectonics, elevation, climate, hydrology, biomes and regions — on regular, jittered and Voronoi topologies, through a single pipeline on a metric graph built with [`bergraph`](https://github.com/Berack96/bergraph). It depends on no rendering or game engine and reads no files.

The design, the algorithms and the roadmap are in the [technical specification](docs/specification.md).

## Development

The toolchain is managed by [mise](https://mise.jdx.dev):

```bash
mise install      # install the pinned Rust toolchain
mise run setup    # configure git (rules and hooks)
mise run lint     # format and run clippy, with and without optional features
mise run test     # run the tests, with and without optional features
cargo run --release --example debug_export -- --out debug  # one PNG per layer (add --obj elevation for a mesh)
```

## License

MIT, see [LICENSE](LICENSE).
