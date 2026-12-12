# AETHER — Operator & CLI Manual

## Building from Source
Requires a C++20 compiler (`g++` 11+ or `clang++` 14+) and GNU `make`. Zero external libraries are required.

```bash
make          # Compiles optimized binary to bin/aether
make test     # Compiles and executes the physics verification suite
make clean    # Removes compiled objects, binaries, and generated frames
```

## Command-Line Flags
Run `./bin/aether` with optional parameters to control simulation scale and numerical precision:

| Flag | Default | Description |
| :--- | :--- | :--- |
| `--preset <name>` | `collision` | Cosmic scenario: `collision` (two spiral galaxies), `bigbang` (Hubble expansion + dark matter seeds), or `cluster` (globular cluster). |
| `--stars <N>` | `4000` | Total number of simulated bodies. |
| `--ticks <N>` | `180` | Total simulation steps to execute. |
| `--theta <val>` | `0.55` | Barnes-Hut opening angle ($\theta$). Lower values increase exactness; `0.0` forces exact $O(N^2)$ behavior. |
| `--dt <val>` | `0.025` | Symplectic integration time step ($\Delta t$). |
| `--yaw <deg>` | `0.0` | 3D camera yaw rotation angle in degrees. |
| `--pitch <deg>` | `25.0` | 3D camera pitch tilt angle in degrees. |
| `--load <file>` | — | Resumes simulation from a saved `.aether` binary checkpoint. |
| `--headless` | `off` | Disables ANSI terminal animation for pure CPU throughput benchmarking. |
| `--help` | — | Prints CLI usage summary. |

## Output Artifacts
Every simulation run populates the `output/` directory:
- **`output/frame_XXXX.ppm`:** Raw binary RGB (`P6`) 800×800 deep-space projections saved at tick `0`, every `60` ticks, and the final tick. Viewable with any Linux image viewer (`xdg-open`, `eog`, `feh`, `gimp`).
- **`output/universe_final.aether`:** Binary state checkpoint containing full mass, position, velocity, and FNV-1a integrity checksum data.

