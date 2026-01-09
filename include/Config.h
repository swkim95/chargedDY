#ifndef Config_h
#define Config_h

#include <string>
#include <unordered_map>

// Analysis-level configuration loaded from YAML.
//
// Design goals:
// - Keep it small and header-only for the "shape" (parsing lives in src/Config.cc).
// - Provide reasonable defaults matching the current hardcoded behavior.
// - Allow per-era overrides for file paths / table names.
struct MuonObjSelConfig {
    // Which 4-vector to use for object selection
    // - "smeared": MuonSmearedVec (current default)
    // - "org":     MuonOrgVec
    // - "rocco":   MuonRoccoVec (if populated)
    std::string vec = "smeared";

    double pt_min = 0.0;
    double abs_eta_max = 999.0;

    // ID / flags
    bool require_glb_highPtId = false;
    bool require_highPurity = false;
    bool require_looseId = false;

    // Isolation
    double tkRelIso_max = 999.0;
};

struct MuonSFConfig {
    // correctionlib JSON file paths
    std::string reco_file;
    std::string id_file;
    std::string iso_file;
    std::string trig_file;

    // correctionlib table names inside JSON
    std::string reco_table;
    std::string id_table;
    std::string iso_table;
    std::string trig_table;
};

struct RunSwitchesConfig {
    bool do_pu = false;
    bool do_l1prefire = false;
    bool do_muon_mc_smearing = false;
    bool do_reco_sf = false;
    bool do_id_sf = false;
    bool do_iso_sf = false;
    bool do_trig_sf = false;

    // Still present in DYanalyzer but currently not wired from Main.cc in this branch.
    bool do_rocco = false;
};

struct AnalysisConfig {
    // Core run identity
    std::string input_file_list;
    std::string era;
    std::string process;
    bool is_mc = false;
    std::string output_file;

    // Object selection
    MuonObjSelConfig muon_tight;
    MuonObjSelConfig muon_loose;

    // Corrections / inputs
    std::string rocco_file;
    std::string kfactor_file;

    // Switches
    RunSwitchesConfig switches;

    // Muon efficiency SF configuration
    // - If `muon_sf_by_era` contains the current era, it will be used.
    // - Otherwise code should fall back to the existing hardcoded mapping (for now).
    std::unordered_map<std::string, MuonSFConfig> muon_sf_by_era;
};

class Config {
  public:
    static AnalysisConfig LoadFromYAML(const std::string& path);
};

#endif

