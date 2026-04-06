# AGENTS.md (Cursor / coding-agent guide)

This repository contains a C++/ROOT analysis package for **charged DY / high-pT** workflows. The code you’ll modify most often lives in:

- `chargedDY/include/`: public headers (analysis framework + physics object wrappers)
- `chargedDY/src/`: implementations (`*.cc`) + the executable entrypoint (`Main.cc`)

The build is CMake-based and expects CERN LCG ROOT + `correctionlib`.
It also supports YAML-based runtime configuration via `yaml-cpp` (available in LCG_107).

---

## Project layout (high-signal)

- `chargedDY/`
  - `include/`: headers
    - `Data.h`: NanoAOD reader built on `TChain` + `TTreeReader*`
    - `DYanalyzer.h`: main analysis class (event loop, histograms, corrections)
    - `Muon.h`, `Jet.h`, `Electron.h`, `MET.h`, `GenPtc.h`: per-event object helpers
    - `PU.h`: pileup weights
    - `EfficiencySF.h`: (ROOT-histogram-based) efficiency SF helper (some parts are being migrated to `correctionlib`)
    - `RoccoR.h`: Rochester correction implementation
    - `Config.h`: YAML configuration loader + resolved era inputs (used by `Main.cc`, `DYanalyzer`, and object helpers)
  - `src/`: implementations; **`Main.cc` is the only TU that builds the executable**
  - `CMakeLists.txt`: builds one static library per `src/*.cc` except `Main.cc`, then links `DYanalysis`
  - `setEnv.sh`: sources LCG view (ALMA9) and sets `LD_LIBRARY_PATH` for `install/lib`
  - `buildNinstall.sh`: (re)configures `build/` and installs into `chargedDY/install/`
  - `fileList/`: text lists of NanoAOD ROOT files (one file path per line)
  - `muonSF/`, `pileup/`, `kFactor/`, `RoccoR/`: external inputs (JSON/ROOT/txt)
  - `config/`: YAML configs (recommended runtime configuration)
  - `condor/`: batch submission scripts (not documented here; local-dev focused guide)

**Generated / build outputs** (don’t hand-edit):
- `chargedDY/build/`
- `chargedDY/install/`

---

## Supported eras (canonical)

The only era strings expected/used in this repo are:

- `2016APV`
- `2016`
- `2017`
- `2018`

---

## Build & run (local)

### Environment

The repo expects LCG on CVMFS (ALMA9 path is currently enabled):

- `chargedDY/setEnv.sh` sources: `LCG_107/x86_64-el9-gcc14-opt`

### Configuration (recommended)

The recommended way to configure and run is via a YAML config file parsed with `yaml-cpp`.

- Config files live in: `chargedDY/config/`
  - Example: `chargedDY/config/run_test_2018.yaml`
  - Template: `chargedDY/config/template.yaml`

### Build & install

From `chargedDY/`:

- Run `./buildNinstall.sh`

This configures CMake, builds, and installs the executable to:

- `chargedDY/install/DYanalysis`

### Runtime working directory (important)

The code is expected to be run from:

- **`chargedDY/install/`**

Many correction/input paths are hardcoded as relatives like `../muonSF/...`, `../kFactor/...`, `../RoccoR/...`.

You may write outputs anywhere, but keep input relative paths working from `chargedDY/install/`.

### Run (single job)

#### Run mode A: YAML config (recommended)

From `chargedDY/install/`:

- `./DYanalysis <config.yaml> <fileList> <processName> <isMC> <output.root>`

Example:

- `./DYanalysis ../config/run_test_2018.yaml ../fileList/2018/WJetsToLNu/WJetsToLNu_0.txt WJetsToLNu 1 ../test/Test.root`

This mode currently configures:
- **Muon object selection** (tight/loose): thresholds + which 4-vector to use (`smeared/org/rocco`)
- **Electron object selection** (loose): thresholds + supercluster \(|\eta|\) + ECAL gap veto + cut-based ID
- **Jet b-tagging**: DeepJet (`Jet_btagDeepFlavB`) working point cut selected by era
- **Correction switches**: PU / L1 prefiring / muon MC smearing / muon SF toggles
- **Muon SF inputs** (correctionlib JSON + table names), optionally per era
- **Rochester file** and **k-factor ROOT file**
- **Event selection** (inside `DYanalyzer::Analyze()`): MET cut / W transverse mass cut / b-veto (enable + logic version)

For debugging, the code prints:
- A YAML config summary at startup (see `Config::Print()` in `chargedDY/src/Config.cc`)
- The **effective muon object selection config** inside the event loop (first event only; see `Muons::Init()` in `chargedDY/src/Muon.cc`)

#### Run mode B: legacy argv (still supported)

The executable can still be invoked with **12 arguments** after argv[0], in the order defined in `chargedDY/src/Main.cc`:

- `./DYanalysis <fileList> <era> <processName> <isMC> <doPU> <doL1PreFiring> <doMuonMCSmearing> <doRecoSF> <doIDSF> <doIsoSF> <doTrigSF> <output.root>`

See `chargedDY/run_test.sh` for a concrete example invocation.

---

## Current configuration design (important)

### One-time YAML load (no per-event file I/O)

- `Config::Init()` reads the YAML file **once** and stores the parsed `YAML::Node` tree internally.
- During the event loop, object selection reads `YAML::Node` **in memory** (cheap), not file reads.

### Ownership + flow

- **`Main.cc`** constructs a single `Config`, calls `Init()`, prints a summary, and passes it to the analyzer.
- **`DYanalyzer`** receives `const Config*` in its constructor in YAML mode, caches all required era-wide values (era, switches, SF files/tables, Rocco, kfactor, and event-selection thresholds), and passes the same pointer to per-event object helpers.
- **Object helpers (example: `Muons`)**:
  - receive `const Config*`
  - on the first `Init()` call only: read the relevant YAML nodes from `config->Root()`, validate required keys once, and print the effective config once
  - per event: run selection using the cached `YAML::Node` values

### Key rule: keep YAML access conventional

- Avoid dot-path string lookup utilities for YAML.
- Prefer direct access patterns like:
  - `const YAML::Node tight = config->Root()["object_selection"]["muon"]["tight"];`
  - `tight["pt_min"].as<double>()`

---

## How to add a new configurable class / feature (the “soul”)

This repo is evolving toward: **YAML config → analyzer owns config pointer → object helpers pull their own config in `Init()`**.

### When creating a new object helper class

- **Header (`include/NewObj.h`)**
  - follow the existing pattern: `NewObjHolder` + `NewObjs`
  - `NewObjs` should accept `Data*` and optionally `const Config*`:
    - `NewObjs(Data* data, const Config* cfg = nullptr)`
- **Source (`src/NewObj.cc`)**
  - `Reset()` clears per-event vectors and flags (**no config work** here)
  - `Init()`:
    - on the first call only, load config nodes from `cfg->Root()`, validate required keys, and print the effective config once
    - every event, build holders from `Data` branches
  - `DoObjSel()` uses the cached config and applies it per object

### When adding a new YAML key

- Add the key under a clear block:
  - `object_selection/<object>/<working_point>/...`
  - `event_selection/...`
  - `switches/...`
  - `inputs/...`
  - `corrections/...`
- Only the component that needs the key should read it.
- If the key is **required in YAML mode**, validate it once in that component’s `Init()` and fail fast with a clear `std::runtime_error`.

### Default behavior rules

- **YAML mode (`argc==6`)**: required keys should be explicitly present in YAML (fail fast if missing).
- **Legacy argv mode (`argc==13`)**: object helpers should construct explicit in-memory defaults matching existing behavior.

---

## Current YAML keys added recently (high-signal)

### Electron selection

- `object_selection.electron.loose`:
  - `pt_min` (double)
  - `abs_eta_max` (double) computed with supercluster eta: `ele.Eta() + deltaEtaSC`
  - `ecal_gap_veto` (bool) to remove \(1.444 < |\eta_{SC}| < 1.566\)
  - `id` (string): `none|loose|medium|tight` (NanoAOD `Electron_cutBased`)

### Jet b-tagging (DeepJet)

- `object_selection.jet.btag_cut.<era>`:
  - Map key by era string (`2016APV/2016/2017/2018`)
  - Selected at runtime using `Config::Era()`

### Event selection (in `DYanalyzer::Analyze()`)

- `event_selection`:
  - `met_pt_min` (double): PUPPI MET \(p_T\) minimum
  - `w_mt_min` (double): W transverse mass minimum
  - `b_veto.enabled` (bool): apply b-veto or not
  - `b_veto.version` (int): `1` (veto if leading jet is b-jet) or `2` (veto if any b-jet exists)

## How the core code works (so you change it safely)

### `Data` = NanoAOD branch reader (ROOT `TTreeReader`)

`Data` owns:

- a `TChain("Events")`
- a `TTreeReader`
- many `TTreeReaderValue<T>*` and `TTreeReaderArray<T>*` branch handles

**Convention**: branch handles are allocated with `new` in `Data::LoadBranches()` and freed in `Data::Clear()`. If you add a branch:

- add the pointer member in `chargedDY/include/Data.h`
- construct it in `chargedDY/src/Data.cc::LoadBranches()`
- delete it in `chargedDY/src/Data.cc::Clear()`

`Data::ReadNextEntry()` drives the event loop via `fReader->Next()`.

### `DYanalyzer` = analysis driver + event loop

`DYanalyzer::Analyze()`:

- creates per-event helper objects (e.g. `Muons`, `Electrons`, `MET`, `Jets`, optionally `GenPtcs`)
- loops: `while (cData->ReadNextEntry()) { ... }`
- per event:
  - calls `Reset()` then `Init()` on object helpers
  - applies corrections (PU, L1 pre-firing, Rochester or high-pT smearing, MET XY corrections, etc.)
  - does object selection (`DoObjSel()`)
  - fills histograms and writes them out via `WriteHistograms(TFile*)`

**Important lifecycle convention**:
- Object helpers are expected to be **Reset per event**, then **Init per event**, then selection/filling.

### Physics-object helper pattern (`*Holder` + plural manager)

Many objects follow a consistent pattern:

- `XHolder`: a single reconstructed/gen object with cached kinematics + ID flags + SFs
- `Xs`: manager that owns a `std::vector<XHolder>` and is constructed with `Data*`
- common methods: `Reset()`, `Init()`, `DoObjSel()`, and getters like `GetTightMuons()`

Examples:

- `MuonHolder` + `Muons` (`chargedDY/include/Muon.h`)
- `JetHolder` + `Jets` (`chargedDY/include/Jet.h`)

---

## Coding conventions used in this repo (follow these when editing)

- **Language**: C++20 (`chargedDY/CMakeLists.txt` sets `CXX_STANDARD 20`)
- **Dependencies**: ROOT (Core/Tree/RIO/Hist) + `correctionlib`
- **Style**:
  - Many classes use raw owning pointers + explicit `Clear()`/destructors.
  - Prefer matching existing patterns for consistency (unless you’re doing a focused refactor).
- **Errors**:
  - Initialization checks commonly throw `std::runtime_error` (e.g. `DYanalyzer::Analyze()`).
  - Some APIs return `false` and print an error (e.g. `Data::ReadNextEntry()` before init).
- **Logging**: `[Info]`, `[Warning]`, `[Error]` prefixes are commonly used.

---

## What an AI agent should (and should not) do here

- **Do**
  - Make changes primarily in `chargedDY/include/` and `chargedDY/src/`
  - Keep the `Main.cc` argv contract consistent (or update the usage + scripts if you change it)
  - When adding NanoAOD branches, update `Data.h` + `Data.cc::LoadBranches()` + `Data.cc::Clear()`
  - Keep relative paths working from `chargedDY/install/`
  - Respect the per-event lifecycle: `Reset()` → `Init()` → selection → usage

- **Don’t**
  - Commit or modify generated build outputs under `chargedDY/build/` or `chargedDY/install/`
  - Rewrite large subsystems without asking first (this analysis code is tightly coupled to branch names and run-era quirks)

