#include "Config.h"

#include <stdexcept>
#include <iostream>

namespace {
void RequireKey(const YAML::Node& node, const std::string& key, const std::string& context) {
    if (!node || !node[key]) {
        throw std::runtime_error("[Runtime Error] " + context + " - missing required key '" + key + "'");
    }
}
} // namespace

void Config::RequireInit_(const char* where) const {
    if (!bIsInit) {
        throw std::runtime_error(std::string("[Runtime Error] Config::") + where + " - Config is not initialized");
    }
}

void Config::Init() {
    Init(sCfgPath);
}

void Config::Init(const std::string& path) {
    if (path.empty()) {
        throw std::runtime_error("[Runtime Error] Config::Init - empty config path");
    }
    sCfgPath = path;

    aRoot = YAML::LoadFile(sCfgPath);
    const YAML::Node run = aRoot["run"];
    sEra = run["era"].as<std::string>();
    
    bTestRun = run["test_run"] ? run["test_run"].as<bool>() : false;

    const YAML::Node sw = aRoot["switches"];
    bDoPU = sw["do_pu"] ? sw["do_pu"].as<bool>() : false;
    bDoL1Prefire = sw["do_l1prefire"] ? sw["do_l1prefire"].as<bool>() : false;
    bDoMuonMCSmearing = sw["do_muon_mc_smearing"] ? sw["do_muon_mc_smearing"].as<bool>() : false;
    bDoRecoSF = sw["do_reco_sf"] ? sw["do_reco_sf"].as<bool>() : false;
    bDoIDSF = sw["do_id_sf"] ? sw["do_id_sf"].as<bool>() : false;
    bDoIsoSF = sw["do_iso_sf"] ? sw["do_iso_sf"].as<bool>() : false;
    bDoTrigSF = sw["do_trig_sf"] ? sw["do_trig_sf"].as<bool>() : false;
    bDoJetPUIDSF = sw["do_jet_pu_id_sf"] ? sw["do_jet_pu_id_sf"].as<bool>() : false;
    bDoBtaggingEffSF = sw["do_btagging_eff_sf"] ? sw["do_btagging_eff_sf"].as<bool>() : false;
    bDoRealRate = sw["do_real_rate"] ? sw["do_real_rate"].as<bool>() : false;
    bDoFakeRate = sw["do_fake_rate"] ? sw["do_fake_rate"].as<bool>() : false;
    bIsFakeOrRealRateTight = sw["is_fake_or_real_rate_tight"] ? sw["is_fake_or_real_rate_tight"].as<bool>() : false;
    bDoMatrixMethod = sw["do_matrix_method"] ? sw["do_matrix_method"].as<bool>() : false;
    bDoMatrixMethod_ClosureTest = sw["do_matrix_method_closure_test"] ? sw["do_matrix_method_closure_test"].as<bool>() : false;

    // Event selection (fail-fast in YAML mode)
    {
        const YAML::Node ev = aRoot["event_selection"];
        RequireKey(ev, "met_pt_min", "Config::Init() event_selection");
        RequireKey(ev, "w_mt_min", "Config::Init() event_selection");
        RequireKey(ev, "b_veto", "Config::Init() event_selection");
        const YAML::Node bv = ev["b_veto"];
        RequireKey(bv, "enabled", "Config::Init() event_selection.b_veto");
        RequireKey(bv, "version", "Config::Init() event_selection.b_veto");

        dMETPtMin = ev["met_pt_min"].as<double>();
        dMETPtMax = ev["met_pt_max"] ? ev["met_pt_max"].as<double>() : 9999.0;
        dMETSignificanceMin = ev["PFmet_significance_min"] ? ev["PFmet_significance_min"].as<double>() : -9999.0;
        dMETSignificanceMax = ev["PFmet_significance_max"] ? ev["PFmet_significance_max"].as<double>() : 9999.0;
        dDeltaPhiMin = ev["delta_phi_min"] ? ev["delta_phi_min"].as<double>() : -9999.0;
        dDeltaPhiMax = ev["delta_phi_max"] ? ev["delta_phi_max"].as<double>() : 9999.0;
        dPTOverMETMin = ev["pTOverMET_min"] ? ev["pTOverMET_min"].as<double>() : -99999.0;
        dPTOverMETMax = ev["pTOverMET_max"] ? ev["pTOverMET_max"].as<double>() : 99999.0;
        dWMTMin = ev["w_mt_min"].as<double>();
        dWMTMax = ev["w_mt_max"] ? ev["w_mt_max"].as<double>() : 9999.0;
        sWMTType = ev["w_mt_type"] ? ev["w_mt_type"].as<std::string>() : "PUPPI";
        // Validate w_mt_type
        if (sWMTType != "PUPPI" && sWMTType != "PFMET" && sWMTType != "ResoDeepMET" && sWMTType != "RespDeepMET") {
            throw std::runtime_error("[Runtime Error] Config::Init() event_selection.w_mt_type - must be one of: PUPPI, PFMET, ResoDeepMET, RespDeepMET (got: " + sWMTType + ")");
        }
        bDoBVeto = bv["enabled"].as<bool>();
        iBVetoVersion = bv["version"].as<int>();
        if (iBVetoVersion != 1 && iBVetoVersion != 2) {
            throw std::runtime_error("[Runtime Error] Config::Init() event_selection.b_veto.version - must be 1 or 2");
        }

        // ABCD method X-axis variable (optional; defaults to "none" = disabled)
        sABCDVariable = ev["abcd_variable"] ? ev["abcd_variable"].as<std::string>() : "none";
        if (sABCDVariable != "none" && sABCDVariable != "dxy" && sABCDVariable != "dz"
            && sABCDVariable != "ip3d" && sABCDVariable != "sip3d") {
            throw std::runtime_error("[Runtime Error] Config::Init() event_selection.abcd_variable - must be one of: none, dxy, dz, ip3d, sip3d (got: " + sABCDVariable + ")");
        }
        if (sABCDVariable != "none") {
            RequireKey(ev, "abcd_variable_cut", "Config::Init() event_selection");
            dABCDVariableCut = ev["abcd_variable_cut"].as<double>();
        }
    }

    ResolveInputs_();
    bIsInit = true;
}

void Config::ResolveInputs_() {
    // Defaults assume runtime from chargedDY/install (relative paths).

    // --- Muon SF (correctionlib) ---
    // YAML location: corrections.muon_sf  (flat, one config file per era)
    {
        sMuonSFRecoFile.clear();
        sMuonSFIDFile.clear();
        sMuonSFIsoFile.clear();
        sMuonSFTrigFile.clear();
        sMuonSFRecoTable.clear();
        sMuonSFIDTable.clear();
        sMuonSFIsoTable.clear();
        sMuonSFTrigTable.clear();

        const YAML::Node muonSF = aRoot["corrections"]["muon_sf"];
        if (muonSF) {
            // nested blocks: reco/id/iso/trig: { file, table }
            if (muonSF["reco"]) {
                const YAML::Node reco = muonSF["reco"];
                if (reco["file"]) sMuonSFRecoFile = reco["file"].as<std::string>();
                if (reco["table"]) sMuonSFRecoTable = reco["table"].as<std::string>();
            }
            if (muonSF["id"]) {
                const YAML::Node id = muonSF["id"];
                if (id["file"]) sMuonSFIDFile = id["file"].as<std::string>();
                if (id["table"]) sMuonSFIDTable = id["table"].as<std::string>();
            }
            if (muonSF["iso"]) {
                const YAML::Node iso = muonSF["iso"];
                if (iso["file"]) sMuonSFIsoFile = iso["file"].as<std::string>();
                if (iso["table"]) sMuonSFIsoTable = iso["table"].as<std::string>();
            }
            if (muonSF["trig"]) {
                const YAML::Node trig = muonSF["trig"];
                if (trig["file"]) sMuonSFTrigFile = trig["file"].as<std::string>();
                if (trig["table"]) sMuonSFTrigTable = trig["table"].as<std::string>();
            }
        }
    }
    // --- Jet SF / B-tagging ---
    // YAML location: corrections.jet_sf  (flat, one config file per era)
    {
        sJetPUIDSFFile.clear();
        sJetPUIDTable.clear();
        sBtaggingEffSFFile.clear();
        sBtaggingEffTable.clear();
        sBtaggingEffTableLight.clear();
        sBtaggingEff_b_File.clear();
        sBtaggingEff_c_File.clear();
        sBtaggingEff_light_File.clear();

        const YAML::Node jetSF = aRoot["corrections"]["jet_sf"];
        if (jetSF) {
            if (jetSF["jet_pu_id"]) {
                const YAML::Node jetPUID = jetSF["jet_pu_id"];
                if (jetPUID["file"]) sJetPUIDSFFile = jetPUID["file"].as<std::string>();
                if (jetPUID["table"]) sJetPUIDTable = jetPUID["table"].as<std::string>();
            }
            if (jetSF["btagging_eff_sf"]) {
                const YAML::Node btaggingSF = jetSF["btagging_eff_sf"];
                if (btaggingSF["file"]) sBtaggingEffSFFile = btaggingSF["file"].as<std::string>();
                if (btaggingSF["table"]) sBtaggingEffTable = btaggingSF["table"].as<std::string>();
                if (btaggingSF["table_light"]) sBtaggingEffTableLight = btaggingSF["table_light"].as<std::string>();
            }
            if (jetSF["btagging_eff_b"]) sBtaggingEff_b_File = jetSF["btagging_eff_b"].as<std::string>();
            if (jetSF["btagging_eff_c"]) sBtaggingEff_c_File = jetSF["btagging_eff_c"].as<std::string>();
            if (jetSF["btagging_eff_light"]) sBtaggingEff_light_File = jetSF["btagging_eff_light"].as<std::string>();
        }
    }
    // --- Rochester file ---
    {
        const YAML::Node inputs = aRoot["inputs"];
        if (inputs && inputs["rocco_file"]) {
            sRoccoFileName = inputs["rocco_file"].as<std::string>();
        } else {
            sRoccoFileName.clear();
        }
        if (sRoccoFileName.empty()) {
            if (sEra == "2016APV") sRoccoFileName = "../RoccoR/RoccoR2016aUL.txt";
            else if (sEra == "2016") sRoccoFileName = "../RoccoR/RoccoR2016bUL.txt";
            else if (sEra == "2017") sRoccoFileName = "../RoccoR/RoccoR2017UL.txt";
            else if (sEra == "2018") sRoccoFileName = "../RoccoR/RoccoR2018UL.txt";
        }
    }

    // --- k-factor file ---
    {
        const YAML::Node inputs = aRoot["inputs"];
        std::string k;
        if (inputs && inputs["kfactor_file"]) {
            k = inputs["kfactor_file"].as<std::string>();
        }
        sKFactorFilePath = k.empty() ? "../kFactor/evj_pTV_K_NNLO.root" : k;
    }

    // --- Fake rate / Real rate inputs (for matrix method) ---
    {
        const YAML::Node inputs = aRoot["inputs"];
        if (inputs) {
            if (inputs["fakeRate_file"]) sFakeRateFile = inputs["fakeRate_file"].as<std::string>();
            if (inputs["fakeRate_histName"]) sFakeRateHistName = inputs["fakeRate_histName"].as<std::string>();
            if (inputs["realRate_file"]) sRealRateFile = inputs["realRate_file"].as<std::string>();
            if (inputs["realRate_histName"]) sRealRateHistName = inputs["realRate_histName"].as<std::string>();
        }
        if (bDoMatrixMethod || bDoMatrixMethod_ClosureTest) {
            const std::string who = bDoMatrixMethod ? "do_matrix_method" : "do_matrix_method_closure_test";
            if (sFakeRateFile.empty() || sFakeRateHistName.empty())
                throw std::runtime_error("[Runtime Error] Config::ResolveInputs_() - " + who + " is true but inputs.fakeRate_file / fakeRate_histName is missing");
            if (sRealRateFile.empty() || sRealRateHistName.empty())
                throw std::runtime_error("[Runtime Error] Config::ResolveInputs_() - " + who + " is true but inputs.realRate_file / realRate_histName is missing");
        }
    }

    // --- pileup files ---
    {
        const YAML::Node inputs = aRoot["inputs"];
        std::string dataPU;
        std::string mcPU;
        if (inputs && inputs["pileup_data_file"]) {
            dataPU = inputs["pileup_data_file"].as<std::string>();
        }
        if (inputs && inputs["pileup_mc_file"]) {
            mcPU = inputs["pileup_mc_file"].as<std::string>();
        }

        std::string eraForDefault = sEra;
        if (eraForDefault.find("2016") != std::string::npos) {
            eraForDefault = "2016";
        }

        sPileupDataFile = dataPU.empty()
            ? ("../pileup/PileupHistogram-goldenJSON-13tev-" + eraForDefault + "-69200ub-99bins.root")
            : dataPU;
        sPileupMCFile = mcPU.empty()
            ? ("../pileup/pileup_" + eraForDefault + "_UL_MC_99bins.root")
            : mcPU;
    }
}

void Config::Print() const {
    RequireInit_("Print");
    std::cout << "---------------------------------------------------------" << std::endl;
    std::cout << "[Info] Config - YAML configuration loaded" << std::endl;
    std::cout << "[Info] Config - Config path: " << sCfgPath << std::endl;
    std::cout << "[Info] Config - run.era: " << sEra << std::endl;
    std::cout << "[Info] Config - run.test_run: " << bTestRun << std::endl;

    std::cout << "[Info] Config - switches.do_pu: " << bDoPU << std::endl;
    std::cout << "[Info] Config - switches.do_l1prefire: " << bDoL1Prefire << std::endl;
    std::cout << "[Info] Config - switches.do_muon_mc_smearing: " << bDoMuonMCSmearing << std::endl;
    std::cout << "[Info] Config - switches.do_reco_sf: " << bDoRecoSF << std::endl;
    std::cout << "[Info] Config - switches.do_id_sf: " << bDoIDSF << std::endl;
    std::cout << "[Info] Config - switches.do_iso_sf: " << bDoIsoSF << std::endl;
    std::cout << "[Info] Config - switches.do_trig_sf: " << bDoTrigSF << std::endl;
    std::cout << "[Info] Config - switches.do_real_rate: " << bDoRealRate << std::endl;
    std::cout << "[Info] Config - switches.do_fake_rate: " << bDoFakeRate << std::endl;
    std::cout << "[Info] Config - switches.is_fake_or_real_rate_tight: " << bIsFakeOrRealRateTight << std::endl;
    std::cout << "[Info] Config - switches.do_matrix_method: " << bDoMatrixMethod << std::endl;
    std::cout << "[Info] Config - switches.do_matrix_method_closure_test: " << bDoMatrixMethod_ClosureTest << std::endl;

    std::cout << "[Info] Config - event_selection.met_pt_min: " << dMETPtMin << std::endl;
    std::cout << "[Info] Config - event_selection.w_mt_min: " << dWMTMin << std::endl;
    std::cout << "[Info] Config - event_selection.pTOverMET_min: " << dPTOverMETMin << std::endl;
    std::cout << "[Info] Config - event_selection.pTOverMET_max: " << dPTOverMETMax << std::endl;
    std::cout << "[Info] Config - event_selection.b_veto.enabled: " << bDoBVeto << std::endl;
    std::cout << "[Info] Config - event_selection.b_veto.version: " << iBVetoVersion << std::endl;
    std::cout << "[Info] Config - event_selection.abcd_variable: " << sABCDVariable << std::endl;
    if (sABCDVariable != "none") {
        std::cout << "[Info] Config - event_selection.abcd_variable_cut: " << dABCDVariableCut << std::endl;
        if (sABCDVariable == "dxy" || sABCDVariable == "dz") {
            std::cout << "[Info] Config - ABCD X-axis pass condition: -" << dABCDVariableCut << " < " << sABCDVariable << " < " << dABCDVariableCut << std::endl;
        } else {
            std::cout << "[Info] Config - ABCD X-axis pass condition: " << sABCDVariable << " < " << dABCDVariableCut << std::endl;
        }
    }

    // Summarize a few high-signal object selection keys
    const YAML::Node tight = aRoot["object_selection"]["muon"]["tight"];
    const YAML::Node loose = aRoot["object_selection"]["muon"]["loose"];
    std::cout << "[Info] Config - object_selection.muon.tight:"
              << " vec=" << (tight && tight["vec"] ? tight["vec"].as<std::string>() : "(missing)")
              << " pt_min=" << (tight && tight["pt_min"] ? tight["pt_min"].as<double>() : -1.0)
              << " abs_eta_max=" << (tight && tight["abs_eta_max"] ? tight["abs_eta_max"].as<double>() : -1.0)
              << " id=" << (tight && tight["id"] ? tight["id"].as<std::string>() : "(missing)")
              << " iso_var=" << (tight && tight["iso_var"] ? tight["iso_var"].as<std::string>() : "(missing)")
              << " iso_max=" << (tight && tight["iso_max"] ? tight["iso_max"].as<double>() : -1.0)
              << std::endl;
    std::cout << "[Info] Config - object_selection.muon.loose:"
              << " vec=" << (loose && loose["vec"] ? loose["vec"].as<std::string>() : "(missing)")
              << " pt_min=" << (loose && loose["pt_min"] ? loose["pt_min"].as<double>() : -1.0)
              << " abs_eta_max=" << (loose && loose["abs_eta_max"] ? loose["abs_eta_max"].as<double>() : -1.0)
              << " id=" << (loose && loose["id"] ? loose["id"].as<std::string>() : "(missing)")
              << " iso_var=" << (loose && loose["iso_var"] ? loose["iso_var"].as<std::string>() : "(missing)")
              << " iso_max=" << (loose && loose["iso_max"] ? loose["iso_max"].as<double>() : -1.0)
              << std::endl;

    std::cout << "[Info] Config - Effective resolved inputs for era=" << sEra << std::endl;
    std::cout << "  [Reco] file=" << sMuonSFRecoFile << " table=" << sMuonSFRecoTable << std::endl;
    std::cout << "  [ID]   file=" << sMuonSFIDFile   << " table=" << sMuonSFIDTable   << std::endl;
    std::cout << "  [Iso]  file=" << sMuonSFIsoFile  << " table=" << sMuonSFIsoTable  << std::endl;
    std::cout << "  [Trig] file=" << sMuonSFTrigFile << " table=" << sMuonSFTrigTable << std::endl;
    std::cout << "  rocco_file=" << sRoccoFileName << std::endl;
    std::cout << "  kfactor_file=" << sKFactorFilePath << std::endl;
    std::cout << "  pileup_data_file=" << sPileupDataFile << std::endl;
    std::cout << "  pileup_mc_file=" << sPileupMCFile << std::endl;

    std::cout << "  [Jet PU ID] file=" << sJetPUIDSFFile << " table=" << sJetPUIDTable << std::endl;
    std::cout << "  [B-tagging Eff SF] file=" << sBtaggingEffSFFile << " table=" << sBtaggingEffTable << " table_light=" << sBtaggingEffTableLight << std::endl;
    std::cout << "  [B-tagging Eff b] file=" << sBtaggingEff_b_File << std::endl;
    std::cout << "  [B-tagging Eff c] file=" << sBtaggingEff_c_File << std::endl;
    std::cout << "  [B-tagging Eff light] file=" << sBtaggingEff_light_File << std::endl;
    if (bDoMatrixMethod || bDoMatrixMethod_ClosureTest) {
        std::cout << "  [FakeRate] file=" << sFakeRateFile << " hist=" << sFakeRateHistName << std::endl;
        std::cout << "  [RealRate] file=" << sRealRateFile << " hist=" << sRealRateHistName << std::endl;
    }
    std::cout << "---------------------------------------------------------" << std::endl;
}

