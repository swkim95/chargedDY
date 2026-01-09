# AGENTS.md (Cursor / coding-agent guide)

This repository contains a C++/ROOT analysis package for **charged DY / high-pT** workflows. The code you’ll modify most often lives in:

- `chargedDY/include/`: public headers (analysis framework + physics object wrappers)
- `chargedDY/src/`: implementations (`*.cc`) + the executable entrypoint (`Main.cc`)

The build is CMake-based and expects CERN LCG ROOT + `correctionlib`.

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
  - `src/`: implementations; **`Main.cc` is the only TU that builds the executable**
  - `CMakeLists.txt`: builds one static library per `src/*.cc` except `Main.cc`, then links `DYanalysis`
  - `setEnv.sh`: sources LCG view (ALMA9) and sets `LD_LIBRARY_PATH` for `install/lib`
  - `buildNinstall.sh`: (re)configures `build/` and installs into `chargedDY/install/`
  - `fileList/`: text lists of NanoAOD ROOT files (one file path per line)
  - `muonSF/`, `pileup/`, `kFactor/`, `RoccoR/`: external inputs (JSON/ROOT/txt)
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

The executable is invoked with **12 arguments** after argv[0], in the order defined in `chargedDY/src/Main.cc`:

- `./DYanalysis <fileList> <era> <processName> <isMC> <doPU> <doL1PreFiring> <doMuonMCSmearing> <doRecoSF> <doIDSF> <doIsoSF> <doTrigSF> <output.root>`

See `chargedDY/run_test.sh` for a concrete example invocation.

---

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

