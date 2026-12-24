# Ecological State Toolkit dependency migrations

## Current release 0.18.0

Update both the toolkit and Workflow when exchanging `StateSchemaProvider`.
Workflow 0.20.1 exposes the provider through its runtime feature. The model
can select its own adapter. Use `StateSimulation` and a schema 3 study
for a native state-backed simulation. The embedded schema, provider ID,
ecological formats, algorithms and exact PiP 4.2.0-alpha pin stay unchanged.

On Rust 1.97, all 32 Rust tests and four doctests passed. One illustrative
trait fragment is ignored. Formatting, Clippy and rustdoc passed with
warnings denied. The dependency tree contained one Workflow 0.20.1 and
one PiP 4.2.0-alpha. Workflow resolved the embedded provider. A comparison
against the 0.17.0 tag found identical schema bytes.

## Previous release 0.17.0

Toolkit 0.17.0 is a breaking dependency generation for Workflow 0.18.1, which
consolidates Workflow's runtime, protocol, client, tools and Python bridge in
one `scientific-workflow` package and moves progress persistence off model
stepping. The toolkit uses only the neutral `StateSchemaProvider`; its schemas,
artifact formats, algorithms and the exact PiP 4.2.0-alpha pin are unchanged.

Validation: formatting; all 32 Rust tests; four doctests (one illustrative
fragment ignored); Clippy and rustdoc with warnings denied; dependency tree with
one Workflow 0.18.1; `cargo publish --dry-run --locked`.

## Previous release: 0.16.0

Toolkit 0.16.0 is a breaking dependency generation: it consumes published
Workflow 0.17.1 and PiP 4.2.0-alpha. Models exchanging `StateSchemaProvider`
values or PiP lattice types must update their Workflow, PiP and toolkit
dependencies together. Ecological schemas, initial-state and interaction v2
artifact formats, terminal products, and scientific algorithms are unchanged.

Following the PiP generalization review, the toolkit's private uniform
apportionment was replaced by PiP's `counts_from_frequencies`. It yields the same
counts (largest remainders, ties to earlier taxa); the shuffle that places them
still uses PiP's `ShuffledValues` lattice initialization, so balanced-uniform
lattices are unchanged for a given seed.

### Validation

- `cargo fmt --all -- --check`;
- `cargo test --locked --all-targets`: all 32 Rust tests passed;
- `cargo test --locked --doc`: four passed, one illustrative fragment ignored;
- `cargo clippy --locked --all-targets -- -D warnings`;
- `RUSTDOCFLAGS='-D warnings' cargo doc --locked --no-deps`;
- `cargo publish --dry-run --locked`.

## Previous dependency patch: 0.15.1

Toolkit 0.15.1 consumes published Workflow 0.16.1, whose converter preflight
accepts compatible Python 0.6.x releases. The current companion is published
Python 0.6.1. The Workflow minimum and lockfile were updated after registry
availability was confirmed. Ecological schemas, artifact formats, algorithms,
and PiP 4.1.1-alpha remain unchanged.

The published-dependency qualification passed all 32 Rust tests and four
documentation tests (one incomplete illustrative fragment ignored), formatting,
Clippy and rustdoc with warnings denied, and registry package verification of
all 21 packaged files. Dependency trees resolve one Workflow 0.16.1 and exactly
PiP 4.1.1-alpha without source overrides. The release procedure merges the
validated branch into `main` and pushes `main` plus annotated tag `v0.15.1`
successfully before Cargo publication.

## Previous release: 0.15.0

Toolkit 0.15.0 consumes published Workflow 0.16.0 and retains the exact PiP
4.1.1-alpha pin. This supersedes the 0.14 generation's Workflow 0.15 integration:
models exchanging `StateSchemaProvider` values must update their direct Workflow
dependency and toolkit dependency together. No compatibility alias bridges
those Rust dependency generations.

The ecological schema/provider identity, initial-state and interaction v2
artifact formats, terminal products, and scientific algorithms are unchanged.
The Rust library's only Workflow integration remains the neutral embedded
schema-provider descriptor; no Workflow task parser, runtime, or recording
converter is added.

The README, package description, source annotations, and design document now
describe the current boundary. Obsolete packaging/design claims about a
nonexistent toolkit Python converter have been removed. Applications that use
Workflow conversion install the published Python 0.6.0 companion themselves.
Workflow creates NPY v3 and v2 receipt/program metadata with verified captured
task snapshots, while raw recording formats remain 7 and 8. Historical results
remain a downstream analysis responsibility.

### Validation

Validation against the published crates.io dependencies passed:

- `cargo fmt --all -- --check`;
- `cargo test --locked --all-targets`: all 32 Rust tests passed;
- `cargo test --locked --doc`: four passed, with the incomplete illustrative
  execution-unit fragment intentionally ignored;
- `cargo clippy --locked --all-targets -- -D warnings`;
- `RUSTDOCFLAGS='-D warnings' cargo doc --locked --no-deps`;
- inverse dependency-tree checks: exactly Workflow 0.16.0 and PiP 4.1.1-alpha;
- `cargo publish --dry-run --locked --allow-dirty`: the 21-file registry
  package compiled successfully without source overrides.

No repository CI workflow is tracked. The release procedure merges the
validated branch into `main`, pushes `main` and annotated tag `v0.15.0`
successfully before publication, then confirms registry availability.

## Historical releases

The following records describe their named releases and older dependency pins;
use the current release settings above for new integrations.

### Dependency update: 0.14.0

Version 0.14.0 consumes published Workflow 0.15.0. Its public Workflow types
require downstream migration to the same version; ecological schemas and PiP
4.1.0-alpha are unchanged. Rust tests, Clippy/rustdoc with warnings denied,
doctests, and registry package verification passed. Commit and tag were pushed
before publication. Downstream GLV and Simulator now consume this online release.

### Previous dependency update: 0.13.3

Version 0.13.3 consumes published Workflow 0.13.7. Public APIs, ecological
state schemas, and PiP 4.1.0-alpha are unchanged. All 32 Rust tests, formatting,
Clippy with warnings denied, and registry package verification passed.

The earlier migration and validation history follows.

Initial audit on 2026-09-05: local `main`, commit
`6ca9e6afb3b76d8dbbd7cd343b9f5781daacc554`, reviewed without source edits and
validated in an isolated copy. The subsequent 0.13.2 migration and validation
are recorded below.

### Coordinated release requirements

[Workflow v0.13.5](https://github.com/dingyisun0101/Scientific-Workflow/releases/tag/v0.13.5)
publishes Rust `scientific-workflow` **0.13.5** and Python companion
`scientific-workflow` **0.4.3** (import `scientific_workflow`). Macros stay 0.2.1.
**The requested patch release contains breaking changes; no old Python aliases exist.**

**LINUX ONLY. Workflow's Python utilities require Python 3.14+. Upgrade older
Python versions. ACTIVATE THE ENVIRONMENT BEFORE EVERY LAUNCH, INCLUDING EACH
NEW SHELL. Cargo does not install or activate Python.**

```sh
python3.14 -m venv .venv
source .venv/bin/activate
python -m pip install \
  'scientific-workflow[npy] @ git+https://github.com/dingyisun0101/Scientific-Workflow.git@v0.13.5#subdirectory=python'
```

Omit `[npy]` for core recording readers without conversion/NPY views. Python is
published through the Git tag and GitHub wheel/source assets, not claimed on PyPI.
Rust 0.13.5 is published on crates.io.

**REQUIRED LAYOUT: `<study>/wf_configs/study.json` and `parameters.json`.
DO NOT RENAME OR RELOCATE THEM.** Accessors assume the standard layout. Programs
should read resolved parameter snapshots through the supported accessors, so
sweeps and overrides are respected.

Periodic recordings remain format 7; explicit `initial_and_final` recordings use
format 8. Both new readers accept 7 and 8. **NPY remains v2** and project schema
remains 1. Read the [upstream migration guide](https://github.com/dingyisun0101/Scientific-Workflow/blob/v0.13.5/docs/migration-0.13.5.md)
and [API references](https://github.com/dingyisun0101/Scientific-Workflow/blob/v0.13.5/README.md#subsystem-contracts).

### Implemented dependency updates

`ecological-state-toolkit` 0.13.2 updates its Workflow dependency declaration and
lockfile from 0.13.4 to 0.13.5 to provide ecological state schema integration.
Downstream application lockfiles must also be refreshed; verify the actual
resolved version rather than relying only on the manifest's semver range.

The release also pins `physics_in_parallel = "=4.1.0-alpha"`, following the
upstream PiP release and yanking of earlier versions. Existing lockfiles can
still use the yanked 4.0.0-alpha.2, but fresh resolution cannot. Downstream
applications exchanging PiP types with Eco Core must migrate to the same PiP
version. PiP retains the schema-v2 tensor wire format; its stricter validation
and numerical changes are described in the
[PiP migration notes](https://github.com/dingyisun0101/Physics-in-Parallel/blob/v4.1.0-alpha/docs/RELEASES.md).

State schemas, static providers, payload ownership, and ordinary observation
interfaces are unchanged. Eco Core has no current raw dependency-context parser
or old Workflow Python import requiring migration. Do not add a Python runtime
dependency to the Rust library solely for this refactor. The environment setup
above applies when an application uses `$npy` or the Python companion.

Keep ecological schemas and conversion rules in Eco Core. New Workflow typed
selectors and project helpers belong at application orchestration boundaries;
there is no reason to thread those mechanisms through schema providers.

### Validation evidence and limits

The initial isolated audit with the qualified Workflow 0.13.5 source override
passed **all 32 Rust tests**, without changing Eco Core source.

The 0.13.2 migration on 2026-09-05 also passed **all 32 Rust tests** with
`cargo test --locked --workspace --all-targets` against the published crates.io
Workflow 0.13.5 and PiP 4.1.0-alpha packages, without source overrides. Dependency
tree checks confirm one version of each. `cargo test --locked --doc` passed
four documentation tests, with one illustrative example ignored. Formatting
validation passed with `cargo fmt --all -- --check`.

`cargo publish --dry-run --locked --allow-dirty` verified the release package.
`cargo publish --locked --allow-dirty` then published `ecological-state-toolkit`
0.13.2 to crates.io and confirmed registry availability on 2026-09-05.

GLV and Simulator's own lockfiles may select a different Eco Core patch; check
the coordinated application graph separately when migrating those applications.
