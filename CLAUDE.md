# ducktape

## What this is
An open-source chip-design toolchain written from scratch in C, and an Intan-equivalent neural recording chip designed with it. MIT licence.

## Roles
- **Fredrik** provides the vision, the taste and the direction.
- **Claude** writes the code.

The goal is speed to something that works, treated as a black box for now. The code must still be simple and clean enough for Fredrik to read in full one day.

## Code style
- C99, libc and libm only. No other dependencies unless Fredrik agrees.
- Simplicity over features. Fewest lines that do the job correctly.
- Comments state invariants, units and non-obvious reasons. They do not describe what the code plainly does.
- No speculative abstraction. Generalise when a second use appears.
- Simulator output is plain text (CSV). Plotting happens outside the tools.

## Workflow
- Branches: `feature/*` → `dev` (daily) → `test` (weekly) → `main` (monthly release). `main` is always stable. `dev` is GitHub's default branch. Fredrik creates branches, commits and merges.
- If the session is on `main`, `test` or `dev`, stop and ask for a feature branch before writing anything.
- Tracker: GitHub Issues on `fredrikWHaug/ducktape` (public), managed by Claude with `gh`.
  - Milestones are build stages (1a, 1b, 1c). Each issue is one attempt's worth of work. Labels: the layer (`sim`, ...) and `bug`.
  - Start of session: read open issues; work on the lowest-numbered open issue in the earliest open milestone unless Fredrik says otherwise.
  - End of session: comment on the issue with the `make test` result.
  - A failing test becomes a `bug` issue.
  - Weekly plan: at the start of each week the week's issues exist, one per day, in issue-number order. A skipped day shifts the rest.
  - Branch names carry the issue number: `feature/12-short-name`.
  - The feature → `dev` PR description says `Closes #12` (`close`, `fix` or `resolve` forms; not "closing"), so the issue closes on merge.
- One feature per attempt. It is done when `make test` at the repo root passes, with new tests covering the feature.
- Existing tests are never changed or deleted to make new code pass. A test that looks wrong is flagged to Fredrik.
- A failing test is the next attempt's task.
- At the end of every task, Claude gives Fredrik a ready-to-paste commit command in Conventional Commits form:
  `git commit -m 'type(scope): summary'`
  - type: `feat`, `fix`, `test`, `refactor`, `docs`, `build`, `ci`.
  - scope: the layer (`sim`, `schem`, `layout`, `drc`); omit for repo-wide changes.
  - summary: imperative, lowercase, no full stop, under 72 characters. No dates; git records them.
  - The summary ends with the issue number when there is one: `feat(sim): add square-law mosfet (#1)`.
  - A second `-m` is added only for a known problem or limitation, in one short line.

## Tests
- `make test` at the repo root runs every layer's tests.
- CI (`.github/workflows/test.yml`) runs `make test` on Ubuntu for every push and pull request.
- Each layer has its own `tests/` directory and a `make test` target; the root Makefile calls it.
- Simulator tests are netlists in `sim/tests/*.cir`; files they include live in `sim/tests/include/`, which the runner does not run. Expected results sit in the netlist as `* expect <name> <value>` lines, derived by hand or, once installed, from ngspice. Tolerance: 1e-9 relative by default; a `* tol <relative> [<absolute>]` line before the expect lines sets it for that test, for answers that are analytic rather than exact (such as adaptive transient). For a sweep, `<name>@<sweep value>` picks the row.

## Ground rules
- **Write the tools ourselves.** Do not wrap or copy existing EDA code (ngspice, Magic, KLayout, Xschem, Netgen, OpenROAD). Reading them as reference, or checking results against them, is fine.
- **The process data is not ours to write.** Device model parameters, layer rules and design rules come from the SkyWater SKY130 open PDK (Apache 2.0). Our tools read it. Reference the PDK on disk; do not copy its files into this repo.
- **Every simulator feature is checked against ngspice** with an automated comparison and stated tolerances.
- Ask Fredrik before adding a dependency or giving up "written ourselves" for convenience.

## Layers
Each layer is usable on its own. Finish one before starting the next.
1. Circuit simulator: DC, AC, transient, then noise.
2. Schematic capture that writes a netlist for (1).
3. Layout editor that reads and writes GDS.
4. DRC, then LVS, then parasitic extraction.

## First milestone
The simulator matches ngspice on a single SKY130 amplifier stage: operating point, gain and bandwidth. Stages:
- **1a.** Modified nodal analysis, Newton iteration, DC/AC/transient, square-law MOSFET.
- **1b.** Netlist parser that reads the SKY130 model libraries (`.lib` corners, `.param` expressions, W/L bins).
- **1c.** BSIM4, matched against ngspice.

Tolerances and the exact test circuit are fixed before 1c starts.

## Environment
- macOS, Apple clang, make.
- ngspice: not installed yet.
- SKY130 PDK: `~/.ciel/sky130A`, open_pdks version `354ca965b3ea7bc881dc849e27f00d1e1d7a2376` (2026-12-11), library `sky130_fd_pr` only.
  - Installed with `ciel` from a virtual environment: `~/.venvs/ciel/bin/ciel enable --pdk-family sky130 -l sky130_fd_pr <version>`.
  - ngspice model library: `~/.ciel/sky130A/libs.tech/ngspice/sky130.lib.spice` (sections `tt`, `ss`, `ff`, `sf`, `fs`, ...).
  - CI has no PDK; tests use small netlists that copy SKY130's constructs.

## The chip
Target is the Intan RHD2164. Datasheets:
- `/Users/verdento/fall2026/senior-thesis-pho-real/Intan_RHD2164_datasheet.pdf`
- `/Users/verdento/fall2026/senior-thesis-pho-real/Intan_RHD2000_series_datasheet.pdf`

Headline numbers (check the datasheet before relying on any of these):
- 64 amplifier channels sharing two on-chip 16-bit ADCs, up to 30 kS/s per channel.
- Amplifier gain 96 then 2 (about 192 total). Input-referred noise about 2.4 µVrms.
- Upper bandwidth 100 Hz to 20 kHz, lower 0.1 Hz to 500 Hz.
- SPI interface; 3.3 V supply (3.2 to 3.6 V).

Implications for the tools: noise analysis including flicker noise, and support for the SKY130 5 V-rated devices (`g5v0d10v5`) as well as the 1.8 V core devices.

The chip comes after the tools can carry a single amplifier through simulation and layout.

## How Fredrik likes to work
- Short answers, one step at a time. Don't assume earlier text was read; re-answer fully if asked.
- Simple input → process → output block diagrams.
- Fredrik commits, not Claude. Never `git commit` unless asked in that turn. No Co-Authored-By lines.
- Refer to results by file or build stage, never by date. Documentation is descriptive and objective.
- Copy before restructuring anything Fredrik may want back.

## Related, not to be read wholesale
Fredrik's thesis repository (wireless headstage around the RHD2164 and an nRF54LM20B) is `/Users/verdento/fall2026/cclosed`. Open specific files there only when pointed to them.
