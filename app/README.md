# FastNLR Desktop

Tauri 2 + React desktop application for DNA-only or DNA + GFF3 joint NLR annotation.
The backend calls `nlr-service` directly and does not start a local HTTP server.

When a GFF3 path is supplied, the desktop app runs the DNA genome stage first, then
uses the 23 embedded Pfam HMMs for GFF3-guided protein classification, and finally
writes Rule V2 comparison summaries and locus/pair tables. LRR is accepted as
C-terminal evidence only when it occurs after NB-ARC.

Canceling a running genome job stops after the current scan batch, skips result
finalization, and never writes a reusable checkpoint from the partial scan.
Completed jobs remain the only runs exposed through the result view.

## Supported targets

- Windows 10/11 x64: NSIS installer.
- macOS 12+ Apple Silicon: DMG installer.

The current unsigned builds are intended for evaluation. Public warning-free distribution requires
Windows code signing and Apple Developer ID signing plus notarization.

## Requirements

- Node.js 22+
- Rust 1.90+
- Windows: WebView2
- macOS: Xcode command-line tools

## Development

```bash
cd app
npm ci
npm run dev
```

Run the native desktop shell:

```bash
npm run tauri dev
```

## Validation

```bash
npm run check:versions
npm run typecheck
npm test
npm run build
cargo test --manifest-path src-tauri/Cargo.toml --locked
cargo clippy --manifest-path src-tauri/Cargo.toml --all-targets -- -D warnings
```

## Packaging

```bash
# Windows x64
npm run tauri build -- --bundles nsis

# macOS Apple Silicon
npm run tauri build -- --target aarch64-apple-darwin --bundles dmg
```

Tagged releases are built by `.github/workflows/release.yml`. Branch and pull-request artifacts
are produced by `.github/workflows/desktop-ci.yml`.

Both DNA-only and joint jobs require an explicit monocot/dicot selection. The desktop app uses
that choice for both the TIR significance threshold and TIR-only locus filtering.

## Signing credentials

The current release uses an ad-hoc macOS signature and no Windows certificate. When credentials
are available, add them as GitHub Actions secrets and configure Tauri signing rather than
committing certificate files:

- Apple: Developer ID Application certificate, certificate password, signing identity, Apple ID
  or App Store Connect API key, team ID, and notarization settings.
- Windows: Authenticode certificate or a cloud signing command supported by Tauri.

## Project layout

- `src/`: React pages, workflow state, result tables, and charts.
- `src/components/ChromosomePanorama.tsx`: interactive physical-position map, filtered NLR family
  blocks, smoothed density curves, and locus detail dialogs.
- `src-tauri/src/lib.rs`: Tauri commands, parameter validation, job control, and result adapters.
  Joint results expose DNA loci, GFF3 NLR candidates, comparison metrics, unique-locus rows, and
  overlap pairs. Legacy GFF3-only result folders remain readable.
- `src-tauri/capabilities/default.json`: minimal dialog, opener, and store permissions.
