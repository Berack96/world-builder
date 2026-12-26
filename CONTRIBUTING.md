# Contributing

Bugs and ideas go in the [issues](https://github.com/Berack96/world-builder/issues). For a large change, open an issue before writing the code.

## Setup

The toolchain is managed by [mise](https://mise.jdx.dev). Fork the repository (or clone it directly if you have write access), then from its root:

```bash
mise trust        # allow the configuration of this repository
mise install      # install the pinned Rust toolchain
mise run setup    # configure git (rules and hooks)
```

The hooks block commits with unformatted code and direct pushes to `main`.

## Development

```bash
mise run lint     # format and run clippy, with and without optional features
mise run test     # run the tests, with and without optional features
cargo test <name> # run a single test
```

To look at the generated worlds:

```bash
cargo run --release --example debug_export -- --out debug  # one PNG per layer (add --obj elevation for a mesh)
cargo run --release --example gallery  # redraw the images of docs/gallery.md
```

### Determinism

The same seed, tessellation and configuration must give the same bits on every platform:

- Use `libm` for transcendental functions, never `std`.
- Do not use `HashMap` or `HashSet`.
- Sort floats with `total_cmp`, with the cell id as tie-breaker.

The golden hashes in `tests/determinism.rs` check this. If a change alters the generated worlds on purpose, update the hashes, increment `PIPELINE_VERSION`, and say so in the pull request. If the hashes change and you did not expect it, it is a bug.

## Pull requests

1. Create a branch from an up-to-date `main`.
2. Keep the change to one topic, without unrelated cleanups. Code, comments and documentation are in English.
3. Run `mise run lint` and `mise run test`.
4. Open the pull request against `main`. Describe the problem, the solution, and how you verified it. Add `Closes #<number>` if it resolves an issue.
5. Wait for the checks to pass and resolve the review comments. Checks do not run on drafts.

Pull requests are squash-merged: the title becomes the commit on `main` and decides the next version, so it follows [Conventional Commits](https://www.conventionalcommits.org):

```text
<type>(<scope>): <subject>
fix(hydrology): keep rivers inside their basin
```

- **Types**: `feat`, `fix`, `refactor`, `docs`, `test`, `chore`, `ci`. Add `!` before the colon for a breaking change.
- **Scopes**: `crate`, `graph`, `tectonics`, `elevation`, `climate`, `hydrology`, `biome`, `region`, `placement`, `spec`.
