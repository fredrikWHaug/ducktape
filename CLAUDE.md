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
- SKY130 PDK: not installed yet. Record its path and pinned version here once installed.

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
