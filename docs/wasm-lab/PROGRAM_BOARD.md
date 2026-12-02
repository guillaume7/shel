# SHEL WASM Numerical Laboratory — Multi-Session Program Board

- **Last Updated**: 2026-12-01
- **Coordinator Conversation**: `818b9f42-1fde-4c34-ad92-6bcdf6e8632d`
- **Architecture**: [ARCHITECTURE.md](./ARCHITECTURE.md)
- **Frozen Contracts**: [CONTRACTS.md](./CONTRACTS.md)

---

## Execution Waves & Dependency DAG

```mermaid
flowchart LR
  S0["Stream 0: Foundation\nContracts + Rust Toolchain\n+ Golden Fixtures + Scaffolding"]
  S1["Stream 1: Rust WASM Engine\nsrc/wasm-engine/"]
  S2["Stream 2: Model Builder Kit\nsrc/web-lab/src/features/builder/"]
  S3["Stream 3: Telemetry & 2D/3D Viz\nsrc/web-lab/src/features/telemetry/"]
  S4["Stream 4: Lexicon & Stencil Lab\nsrc/web-lab/src/features/{lexicon,stencil-lab}/"]
  S5["Stream 5: Integration, E2E & Deploy\nWASM Worker + Full App + Playwright QA"]

  S0 --> S1 & S2 & S3 & S4
  S1 & S2 & S3 & S4 --> S5
```

---

## Live Stream Status Table

| Stream | Title | Wave | Owned Paths (Exclusive) | Dependencies | Status | Session ID | Handoff |
|---|---|---|---|---|---|---|---|
| **S0** | Foundation, Contracts & Golden Fixtures | Wave 0 | `docs/wasm-lab/*`, `tests/golden_wasm/*`, `src/web-lab/src/contracts/*`, `src/web-lab/src/worker/mockWorkerClient.ts`, `src/wasm-engine/Cargo.toml` | None | `DONE` | `818b9f42-1fde-4c34-ad92-6bcdf6e8632d` | (Coordinator) |
| **S1** | Rust WASM Shallow-Water Engine | Wave 1 (Parallel) | `src/wasm-engine/src/*`, `src/wasm-engine/tests/*` | S0 | `DONE` (8/8 cargo tests pass, 4/4 golden `<= 8.7e-15`, wet-dry vol `2.55e-15`, WASM 118 KB gz) | `18fefbb0-1fd1-4559-87ee-6d3bd56529e1` | [STREAM-01](./handoffs/STREAM-01-wasm-engine.md) |
| **S2** | Model Builder Construction Kit | Wave 1 (Parallel) | `src/web-lab/src/features/builder/*` | S0 | `DONE` (14/14 Vitest, tsc + build clean) | `c9f0547e-862f-4031-a86a-6344f104934a` | [STREAM-02](./handoffs/STREAM-02-model-builder.md) |
| **S3** | Telemetry, 2D WebGL2 & 3D Three.js | Wave 1 (Parallel) | `src/web-lab/src/features/telemetry/*` | S0 | `DONE` (`typecheck`, 10/10 Vitest, `vite build` pass) | `4d10ee65-1ce9-4051-8a02-521af3ec667b` | [STREAM-03](./handoffs/STREAM-03-telemetry-viz.md) |
| **S4** | Embedded Lexicon & C-Grid Stencil Lab | Wave 1 (Parallel) | `src/web-lab/src/features/lexicon/*`, `src/web-lab/src/features/stencil-lab/*` | S0 | `DONE` (48 Lexicon entries, 484-matrix 10/10 Vitest, tsc + build clean) | `8b0232ab-177f-4096-8f04-f310bf8aac17` | [STREAM-04](./handoffs/STREAM-04-lexicon-stencil-lab.md) |
| **S5** | WASM Integration, E2E QA & Static Build | Wave 2 (Final) | `src/web-lab/src/worker/sim.worker.ts`, `src/web-lab/src/worker/wasmWorkerClient.ts`, `src/web-lab/src/App.tsx`, `src/web-lab/src/state/*`, `src/web-lab/tests/e2e/*` | S1, S2, S3, S4 | `DONE` (44/44 Vitest incl. IC-G WASM parity `<= 1e-12`, 128×128 `463.9 steps/s`, 4-tab browser E2E on `vite preview` 60 FPS / 0 page errors, `122 KB` gz `.wasm` static `dist/`) | `1a2c3463-76f9-492c-a960-954f14fe88a6` | [STREAM-05](./handoffs/STREAM-05-integration-qa.md) |

---

## Multi-Session Coordination & Safety Rules

1. **Strict File Ownership**: Never modify files owned by another active stream. In particular, Wave 1 streams MUST NOT edit `src/web-lab/src/contracts/*`, `src/web-lab/package.json`, or `src/web-lab/src/App.tsx` (each Wave 1 feature exports a top-level React component + optional unit tests in its own folder, and mounts cleanly via a stub slot already wired in `App.tsx` by Stream 0).
2. **Contract Amendments**: If a Wave 1 stream discovers a missing field in `src/web-lab/src/contracts/`, log a request in its handoff status section and avoid breaking existing signatures.
3. **Verification Before Sign-Off**:
   - Stream 1: `cargo test --release` (all 4 golden Octave/Python parity tests `<= 1e-12` + wetting/drying mass conservation) AND `wasm-pack build --target web --release`.
   - Streams 2, 3, 4: `npm run typecheck` (`tsc --noEmit`), `npm run test` (Vitest unit tests for owned feature), and `npm run build` (`vite build`) all exit `0`.
   - Stream 5: Real WASM Worker end-to-end run + Playwright browser verification across all 4 tabs + performance benchmark (`>= 55 FPS`) + static production bundle check.
4. **Progress Updates**: Upon completing a stream, update your row in this `PROGRAM_BOARD.md` (`DONE` + summary of tests/artifacts) and append a short log entry to `/home/guillaume-riflet/ov/vault01/vault01/wiki/log.md`.
