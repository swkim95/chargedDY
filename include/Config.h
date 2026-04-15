#ifndef Config_h
#define Config_h

#include <string>
#include <vector>

// yaml-cpp is available in LCG_107 and used for runtime configuration.
#include <yaml-cpp/yaml.h>

// Config
//
// Design goal:
// - Keep configuration extensible without adding new C++ structs/parsers for every new YAML key.
// - Store the YAML tree inside this class, and let other components query what they need via getters.
class Config {
  public:
    Config() = default;
    explicit Config(const std::string& path) : sCfgPath(path) {}
    ~Config() = default;

    // Load YAML from the configured path (or from an explicit path).
    void Init();
    void Init(const std::string& path);

    bool IsInit() const { return bIsInit; }
    const std::string& Path() const { return sCfgPath; }
    const YAML::Node& Root() const { return aRoot; }

    // Basic run keys
    const std::string& Era() const { return sEra; }
    bool TestRun() const { return bTestRun; }

    // Switches (read once at Init time)
    bool DoPU() const { return bDoPU; }
    bool DoL1Prefire() const { return bDoL1Prefire; }
    bool DoMuonMCSmearing() const { return bDoMuonMCSmearing; }
    bool DoRecoSF() const { return bDoRecoSF; }
    bool DoIDSF() const { return bDoIDSF; }
    bool DoIsoSF() const { return bDoIsoSF; }
    bool DoTrigSF() const { return bDoTrigSF; }
    bool DoJetPUIDSF() const { return bDoJetPUIDSF; }
    bool DoBtaggingEffSF() const { return bDoBtaggingEffSF; }
    bool DoRealRate() const { return bDoRealRate; }
    bool DoFakeRate() const { return bDoFakeRate; }
    bool IsFakeOrRealRateTight() const { return bIsFakeOrRealRateTight; }
    bool DoMatrixMethod() const { return bDoMatrixMethod; }
    bool DoMatrixMethod_ClosureTest() const { return bDoMatrixMethod_ClosureTest; }

    const std::string& FakeRateFile() const { return sFakeRateFile; }
    const std::string& FakeRateHistName() const { return sFakeRateHistName; }
    const std::string& RealRateFile() const { return sRealRateFile; }
    const std::string& RealRateHistName() const { return sRealRateHistName; }

    // Resolved era-dependent inputs (computed at Init time)
    const std::string& MuonSFRecoFile() const { return sMuonSFRecoFile; }
    const std::string& MuonSFIDFile() const { return sMuonSFIDFile; }
    const std::string& MuonSFIsoFile() const { return sMuonSFIsoFile; }
    const std::string& MuonSFTrigFile() const { return sMuonSFTrigFile; }
    const std::string& MuonSFRecoTable() const { return sMuonSFRecoTable; }
    const std::string& MuonSFIDTable() const { return sMuonSFIDTable; }
    const std::string& MuonSFIsoTable() const { return sMuonSFIsoTable; }
    const std::string& MuonSFTrigTable() const { return sMuonSFTrigTable; }

    const std::string& JetPUIDSFFile() const { return sJetPUIDSFFile; }
    const std::string& JetPUIDTable() const { return sJetPUIDTable; }
    const std::string& BtaggingEffSFFile() const { return sBtaggingEffSFFile; }
    const std::string& BtaggingEffTable() const { return sBtaggingEffTable; }
    const std::string& BtaggingEffTableLight() const { return sBtaggingEffTableLight; }
    const std::string& BtaggingEff_b_File() const { return sBtaggingEff_b_File; }
    const std::string& BtaggingEff_c_File() const { return sBtaggingEff_c_File; }
    const std::string& BtaggingEff_light_File() const { return sBtaggingEff_light_File; }

    const std::string& RoccoFileName() const { return sRoccoFileName; }
    const std::string& KFactorFilePath() const { return sKFactorFilePath; }
    const std::string& PileupDataFile() const { return sPileupDataFile; }
    const std::string& PileupMCFile() const { return sPileupMCFile; }

    // Event selection (read once at Init time)
    double METPtMin() const { return dMETPtMin; }
    double METPtMax() const { return dMETPtMax; }
    double METSignificanceMin() const { return dMETSignificanceMin; }
    double METSignificanceMax() const { return dMETSignificanceMax; }
    double DeltaPhiMin() const { return dDeltaPhiMin; }
    double DeltaPhiMax() const { return dDeltaPhiMax; }
    double PTOverMETMin() const { return dPTOverMETMin; }
    double PTOverMETMax() const { return dPTOverMETMax; }
    double WMTMin() const { return dWMTMin; }
    double WMTMax() const { return dWMTMax; }
    const std::string& WMTType() const { return sWMTType; } // "PUPPI", "PFMET", "ResoDeepMET", "RespDeepMET"
    bool DoBVeto() const { return bDoBVeto; }
    int BVetoVersion() const { return iBVetoVersion; } // 1: leading jet b-jet veto, 2: any b-jet veto

    // ABCD method X-axis variable selection
    const std::string& ABCDVariable() const { return sABCDVariable; }  // "dxy", "dz", "ip3d", "sip3d", or "none"
    double ABCDVariableCut() const { return dABCDVariableCut; }

    // Debug printouts
    void Print() const;

  private:
    void RequireInit_(const char* where) const;
    void ResolveInputs_();

    YAML::Node aRoot;
    std::string sCfgPath;
    bool bIsInit = false;

    // Cached common keys
    std::string sEra;
    bool bTestRun = false;

    bool bDoPU = false;
    bool bDoL1Prefire = false;
    bool bDoMuonMCSmearing = false;
    bool bDoRecoSF = false;
    bool bDoIDSF = false;
    bool bDoIsoSF = false;
    bool bDoTrigSF = false;
    bool bDoJetPUIDSF = false;
    bool bDoBtaggingEffSF = false;
    bool bDoRealRate = false;
    bool bDoFakeRate = false;
    bool bIsFakeOrRealRateTight = false;
    bool bDoMatrixMethod = false;
    bool bDoMatrixMethod_ClosureTest = false;

    std::string sFakeRateFile;
    std::string sFakeRateHistName;
    std::string sRealRateFile;
    std::string sRealRateHistName;

    // Event selection cached values
    double dMETPtMin = 0.0;
    double dMETPtMax = 9999.0;
    double dMETSignificanceMin = -9999.0;
    double dMETSignificanceMax = 9999.0;
    double dDeltaPhiMin = -9999.0;
    double dDeltaPhiMax = 9999.0;
    double dPTOverMETMin = -99999.0;
    double dPTOverMETMax = 99999.0;
    double dWMTMin = 0.0;
    double dWMTMax = 9999.0;
    std::string sWMTType = "PUPPI"; // default: PUPPI MET
    bool bDoBVeto = false;
    int iBVetoVersion = 2;

    // ABCD method
    std::string sABCDVariable = "none"; // "dxy", "dz", "ip3d", "sip3d", or "none" (disabled)
    double dABCDVariableCut = 0.0;

    // Resolved per-era inputs (paths/tables)
    std::string sMuonSFRecoFile;
    std::string sMuonSFIDFile;
    std::string sMuonSFIsoFile;
    std::string sMuonSFTrigFile;
    std::string sMuonSFRecoTable;
    std::string sMuonSFIDTable;
    std::string sMuonSFIsoTable;
    std::string sMuonSFTrigTable;

    std::string sJetPUIDSFFile;
    std::string sJetPUIDTable;
    std::string sBtaggingEffSFFile;
    std::string sBtaggingEffTable;       // table for b/c jets (e.g. deepJet_comb)
    std::string sBtaggingEffTableLight;  // table for light jets (e.g. deepJet_incl)

    std::string sBtaggingEff_b_File;
    std::string sBtaggingEff_c_File;
    std::string sBtaggingEff_light_File;

    std::string sRoccoFileName;
    std::string sKFactorFilePath;
    std::string sPileupDataFile;
    std::string sPileupMCFile;
};

#endif
