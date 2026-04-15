#include "Muon.h"

//////////////////////////////////////////////////////////////
///////////////// MuonHolder functions ///////////////////////
//////////////////////////////////////////////////////////////

// For highPt muons, MuonOrgVec is already set to have TuneP pT (Defined in Muon::Init())
// TODO: Need to update the cut values flexibly
namespace {
void RequireKey(const YAML::Node& node, const std::string& key, const std::string& context) {
    if (!node || !node[key]) {
        throw std::runtime_error("[Runtime Error] " + context + " - missing required key '" + key + "'");
    }
}
} // namespace

Bool_t MuonHolder::DoTightObjSel(const YAML::Node& selNode) {
    // Tight obj sel components : 
    // 1. muon highPt ID (global)
    // 2. muon isolation (trk rel Iso)
    // 3. muon high-purity flag
    // 4. muon TuneP pT
    // 5. muon eta
    // If RoccoSF is not set, use the original muon fourvector
    // TLorentzVector vec = (dMuonRoccoSF == -1) ? MuonOrgVec : MuonOrgVec * dMuonRoccoSF;

    // In YAML-config mode, required keys are validated once in Muons::Init().
    // Here we assume keys exist and read them directly.
    const std::string vecChoice = selNode["vec"].as<std::string>();
    const double ptMin = selNode["pt_min"].as<double>();
    const double absEtaMax = selNode["abs_eta_max"].as<double>();
    const std::string id = selNode["id"].as<std::string>();
    const bool requireHighPurity = selNode["require_highPurity"].as<bool>();
    const std::string isoVar = selNode["iso_var"].as<std::string>();
    const double isoMax = selNode["iso_max"].as<double>();
    const bool invertIso = selNode["invert_iso"].as<bool>();

    const TLorentzVector* vecPtr = &MuonSmearedVec;
    if (vecChoice == "org") vecPtr = &MuonOrgVec;
    else if (vecChoice == "rocco") vecPtr = &MuonRoccoVec;

    TLorentzVector vec = *vecPtr;

    bool pass_pT = false; 
    bool pass_eta = false;
    bool pass_id = false;
    bool pass_iso = false;
    bool pass_highPurity = false;

    pass_pT = (vec.Pt() > ptMin);
    pass_eta = (std::abs(vec.Eta()) < absEtaMax);
    // ID selection
    if (!id.empty()) {
        if (id == "none") {
            // no-op
        } else if (id == "loose") {
            pass_id = bLooseId;
        } else if (id == "medium") {
            pass_id = bMediumId;
        } else if (id == "tight") {
            pass_id = bTightId;
        } else if (id == "trkHighPt") {
            pass_id = bTrkHighPtId;
        } else if (id == "glbHighPt") {
            pass_id = bGlbHighPtId;
        } else {
            // Unknown string: fail closed to avoid silently changing selection.
            pass_id = false;
        }
    }
    if (requireHighPurity) pass_highPurity = bIsHighPurity;

    // Isolation selection
    if (!isoVar.empty()) {
        if (isoVar == "none") {
            pass_iso = true;
        } else {
            double isoVal = 0.0;
            if (isoVar == "tkRelIso") isoVal = fTkRelIso;
            else if (isoVar == "pfRelIso03_all") isoVal = fPfRelIso03_all;
            else if (isoVar == "pfRelIso03_chg") isoVal = fPfRelIso03_chg;
            else if (isoVar == "pfRelIso04_all") isoVal = fPfRelIso04_all;
            else if (isoVar == "pfAbsIso03_all") isoVal = fPFAbsIso03_all;
            else if (isoVar == "pfAbsIso03_chg") isoVal = fPFAbsIso03_chg;
            else if (isoVar == "pfAbsIso04_all") isoVal = fPFAbsIso04_all;
            else if (isoVar == "tkAbsIso") isoVal = fTkAbsIso;
            else pass_iso = false; // Unknown iso variable

            if (invertIso) pass_iso = (isoVal > isoMax); // For background estimation using ABCD method
            else pass_iso = (isoVal < isoMax); // For event selection
        }
    }

    // FIXME: This should be configured in other functions, not here
    // FIXME: For now, leave it here for while
    // For matrix method, we need to know if the muon is loose, loose-not-tight, or tight
    if (pass_pT && pass_eta && pass_id && pass_highPurity) {
        bIsLooseMuon_fakeRate = true; // Passing pT, eta, id, and high-purity -> Loose muon
        if (pass_iso) bIsTightMuon_fakeRate = true; // Also passing iso cut -> Tight muon
        else bIsLnTMuon_fakeRate = true; // Failing iso only -> Loose-not-tight muon
    }

    if (pass_pT && pass_eta && pass_id && pass_iso && pass_highPurity) {
        return true;
    }
    else {
        return false;
    }
}

Bool_t MuonHolder::DoLooseObjSel(const YAML::Node& selNode) {
    // Loose obj sel components : 
    // 1. muon TuneP pT
    // 2. muon eta
    // 3. muon ID (loose)
    // If RoccoSF is not set, use the original muon fourvector
    // TLorentzVector vec = (dMuonRoccoSF == -1) ? MuonOrgVec : MuonOrgVec * dMuonRoccoSF;

    // In YAML-config mode, required keys are validated once in Muons::Init().
    // Here we assume keys exist and read them directly.
    const std::string vecChoice = selNode["vec"].as<std::string>();
    const double ptMin = selNode["pt_min"].as<double>();
    const double absEtaMax = selNode["abs_eta_max"].as<double>();
    const std::string id = selNode["id"].as<std::string>();
    const bool requireHighPurity = selNode["require_highPurity"].as<bool>();
    const std::string isoVar = selNode["iso_var"].as<std::string>();
    const double isoMax = selNode["iso_max"].as<double>();

    const TLorentzVector* vecPtr = &MuonSmearedVec;
    if (vecChoice == "org") vecPtr = &MuonOrgVec;
    else if (vecChoice == "rocco") vecPtr = &MuonRoccoVec;

    TLorentzVector vec = *vecPtr;

    bool pass = true;
    pass &= (vec.Pt() > ptMin);
    pass &= (std::abs(vec.Eta()) < absEtaMax);
    // ID selection
    if (!id.empty()) {
        if (id == "none") {
            // no-op
        } else if (id == "loose") {
            pass &= bLooseId;
        } else if (id == "medium") {
            pass &= bMediumId;
        } else if (id == "tight") {
            pass &= bTightId;
        } else if (id == "trkHighPt") {
            pass &= bTrkHighPtId;
        } else if (id == "glbHighPt") {
            pass &= bGlbHighPtId;
        } else {
            pass = false;
        }
    }
    if (requireHighPurity) pass &= bIsHighPurity;

    // Isolation selection
    if (!isoVar.empty()) {
        if (isoVar == "none") {
            // no-op
        } else {
            double isoVal = 0.0;
            if (isoVar == "tkRelIso") isoVal = fTkRelIso;
            else if (isoVar == "pfRelIso03_all") isoVal = fPfRelIso03_all;
            else if (isoVar == "pfRelIso03_chg") isoVal = fPfRelIso03_chg;
            else if (isoVar == "pfRelIso04_all") isoVal = fPfRelIso04_all;
            else if (isoVar == "pfAbsIso03_all") isoVal = fPFAbsIso03_all;
            else if (isoVar == "pfAbsIso03_chg") isoVal = fPFAbsIso03_chg;
            else if (isoVar == "pfAbsIso04_all") isoVal = fPFAbsIso04_all;
            else if (isoVar == "tkAbsIso") isoVal = fTkAbsIso;
            else pass = false;

            pass &= (isoVal < isoMax);
        }
    }

    if (pass) {
        return true;
    }
    else {
        return false;
    }
}

//////////////////////////////////////////////////////////////
///////////////////// Muons functions ////////////////////////
//////////////////////////////////////////////////////////////

void Muons::Init() {
    // Check if muons are already initialized
    if (bIsInit) {
        std::cerr << "[Warning] Muons::Init() - Muons are already initialized" << std::endl;
        return;
    }

    // Initialize (and print) the effective muon selection config once.
    if (!bDidConfigInit) {
        if (cCfg) {
            nTightSel = (cCfg->Root())["object_selection"]["muon"]["tight"];
            nLooseSel = (cCfg->Root())["object_selection"]["muon"]["loose"];
            // Fail fast: if you're in YAML mode, these must be explicitly configured.
            RequireKey(nTightSel, "vec", "Muons::Init() tight selection");
            RequireKey(nTightSel, "pt_min", "Muons::Init() tight selection");
            RequireKey(nTightSel, "abs_eta_max", "Muons::Init() tight selection");
            RequireKey(nTightSel, "id", "Muons::Init() tight selection");
            RequireKey(nTightSel, "iso_var", "Muons::Init() tight selection");
            RequireKey(nTightSel, "iso_max", "Muons::Init() tight selection");
            RequireKey(nTightSel, "require_highPurity", "Muons::Init() tight selection");

            RequireKey(nLooseSel, "vec", "Muons::Init() loose selection");
            RequireKey(nLooseSel, "pt_min", "Muons::Init() loose selection");
            RequireKey(nLooseSel, "abs_eta_max", "Muons::Init() loose selection");
            RequireKey(nLooseSel, "id", "Muons::Init() loose selection");
            RequireKey(nLooseSel, "iso_var", "Muons::Init() loose selection");
            RequireKey(nLooseSel, "iso_max", "Muons::Init() loose selection");
            RequireKey(nLooseSel, "require_highPurity", "Muons::Init() loose selection");
        } else {
            // Legacy argv mode (no YAML): define explicit legacy defaults in-memory.
            nTightSel = YAML::Node();
            nTightSel["vec"] = "smeared";
            nTightSel["pt_min"] = 53.0;
            nTightSel["abs_eta_max"] = 2.4;
            nTightSel["id"] = "glbHighPt";
            nTightSel["iso_var"] = "tkRelIso";
            nTightSel["iso_max"] = 0.1;
            nTightSel["require_highPurity"] = true;

            nLooseSel = YAML::Node();
            nLooseSel["vec"] = "smeared";
            nLooseSel["pt_min"] = 10.0;
            nLooseSel["abs_eta_max"] = 2.4;
            nLooseSel["id"] = "loose";
            nLooseSel["iso_var"] = "none";
            nLooseSel["iso_max"] = 999.0;
            nLooseSel["require_highPurity"] = false;
        }
        bDidConfigInit = true;

        std::cout << "-----------------------------------------------------------" << std::endl;
        std::cout << "[Info] Muons::Init() - Muon object selection config (effective)" << std::endl;
        std::cout << "[Info] Muons::Init() - tight:"
                  << " vec=" << nTightSel["vec"].as<std::string>()
                  << " pt_min=" << nTightSel["pt_min"].as<double>()
                  << " abs_eta_max=" << nTightSel["abs_eta_max"].as<double>()
                  << " id=" << nTightSel["id"].as<std::string>()
                  << " iso_var=" << nTightSel["iso_var"].as<std::string>()
                  << " iso_max=" << nTightSel["iso_max"].as<double>()
                  << " require_highPurity=" << nTightSel["require_highPurity"].as<bool>()
                  << std::endl;
        std::cout << "[Info] Muons::Init() - loose:"
                  << " vec=" << nLooseSel["vec"].as<std::string>()
                  << " pt_min=" << nLooseSel["pt_min"].as<double>()
                  << " abs_eta_max=" << nLooseSel["abs_eta_max"].as<double>()
                  << " id=" << nLooseSel["id"].as<std::string>()
                  << " iso_var=" << nLooseSel["iso_var"].as<std::string>()
                  << " iso_max=" << nLooseSel["iso_max"].as<double>()
                  << " require_highPurity=" << nLooseSel["require_highPurity"].as<bool>()
                  << std::endl;
        std::cout << "-----------------------------------------------------------" << std::endl;
    }

    // Loop over all muons, set their properties and collect them in a vector
    vMuonVec.clear();
    for (Int_t idx = 0; idx < **(cData->nMuon); idx++) {
        // Define muon fourvector
        // Use TuneP pT instead of pT for highPt muons
        TLorentzVector vec;
        vec.SetPtEtaPhiM(cData->Muon_pt->At(idx) * cData->Muon_tunepRelPt->At(idx), cData->Muon_eta->At(idx), cData->Muon_phi->At(idx), cData->Muon_mass->At(idx));
        // Define muon holder
        MuonHolder muon(vec, idx, cData->Muon_charge->At(idx));
        // Set muon TuneP pT
        muon.SetTunePRelPt(cData->Muon_tunepRelPt->At(idx));
        // Set muon type
        muon.SetMuonType(cData->Muon_isGlobal->At(idx), cData->Muon_isPFcand->At(idx), cData->Muon_isStandalone->At(idx), cData->Muon_isTracker->At(idx));
        // Set muon ID
        muon.SetMuonID(cData->Muon_looseId->At(idx), cData->Muon_mediumId->At(idx), cData->Muon_tightId->At(idx), cData->Muon_highPtId->At(idx));
        // Set muon isolation
        muon.SetTkRelIso(cData->Muon_tkRelIso->At(idx));
        muon.SetPfRelIso03_all(cData->Muon_pfRelIso03_all->At(idx));
        muon.SetPfRelIso03_chg(cData->Muon_pfRelIso03_chg->At(idx));
        muon.SetPfRelIso04_all(cData->Muon_pfRelIso04_all->At(idx));
        // FIXME: Need to verify whether should I use non-corrected muon pT for abs. iso. calculation
        // FIXME: Also need to know if I should use TuneP pT or not
        // Currently using normal muon pT for abs. iso. calculation
        muon.SetPFAbsIso03_all(cData->Muon_pt->At(idx) * cData->Muon_pfRelIso03_all->At(idx));
        muon.SetPFAbsIso03_chg(cData->Muon_pt->At(idx) * cData->Muon_pfRelIso03_chg->At(idx));
        muon.SetPFAbsIso04_all(cData->Muon_pt->At(idx) * cData->Muon_pfRelIso04_all->At(idx));
        muon.SetTkAbsIso(cData->Muon_pt->At(idx) * cData->Muon_tkRelIso->At(idx));
        // Set muon nStations and tracker layers
        muon.SetNStations(cData->Muon_nStations->At(idx));
        muon.SetTrackerLayers(cData->Muon_nTrackerLayers->At(idx));
        muon.SetDxy(cData->Muon_dxy->At(idx));
        muon.SetDz(cData->Muon_dz->At(idx));
        muon.SetPtErr(cData->Muon_ptErr->At(idx));
        muon.SetIp3d(cData->Muon_ip3d->At(idx));
        muon.SetSip3d(cData->Muon_sip3d->At(idx));
        // Set high-purity flag
        muon.SetHighPurity(cData->Muon_highPurity->At(idx));
        // RoccoSF and EffSF should be calculated in the event loop
        if (cData->IsMC()) {
            muon.SetGenPartFlav(cData->Muon_genPartFlav->At(idx));
            muon.SetGenPartIdx(cData->Muon_genPartIdx->At(idx));
        }
        
        vMuonVec.push_back(muon);

        // // For debug
        // std::cout << "-----------------------------------------------------------" << std::endl;
        // std::cout << "Muon idx: " << idx << std::endl;
        // std::cout << "Muon dxy: " << muon.GetDxy() << std::endl;
        // std::cout << "Muon dz: " << muon.GetDz() << std::endl;
        // std::cout << "Muon ip3d: " << muon.GetIp3d() << std::endl;
        // std::cout << "Muon sip3d: " << muon.GetSip3d() << std::endl;
        // std::cout << "-----------------------------------------------------------" << std::endl;
    }

    
    bIsInit = true;
}

void Muons::DoObjSel() {
    // Check if muons are initialized
    if (!bIsInit) {
        std::cerr << "[ERROR] Muons::DoObjSel() - Muons are not initialized" << std::endl;
        return;
    }

    // Check if object selection is already done
    if (bDidObjSel) {
        std::cerr << "[Warning] Muons::DoObjSel() - Object selection is already done" << std::endl;
        return;
    }

    // Do object selection
    for (auto& muon : vMuonVec) {
        // Set obj sel
        if (muon.DoTightObjSel(nTightSel)) { 
            if (muon.IsFakeRateLooseMuon()) {
                // (tight, loose_fake, loose_obj) = (1, 1, 0)
                muon.SetObjSel(true, true, false);
            }
            else {
                // (tight, loose_fake, loose_obj) = (1, 0, 0)
                // This can't happen as tight obj sel muon = tight fake rate muon
                // Thus passing tight obj sel = passing loose fake rate sel
                // But just in case...
                muon.SetObjSel(true, false, false);
                std::cout << "---------------------------------------------------------------------------------------------" << std::endl;
                std::cout << "[Warning] MuonHolder::DoObjSel() - Found muon passing tight obj sel but not passing LnT" << std::endl;
                std::cout << "---------------------------------------------------------------------------------------------" << std::endl;
            }   
        }
        else if (muon.IsFakeRateLooseMuon()) {
            // Is not T muon
            // (tight, loose_fake, loose_obj) = (0, 1, 0)
            // This means the muon is LnT muon
            muon.SetObjSel(false, true, false);
        }
        else if (muon.DoLooseObjSel(nLooseSel)) {
            // Is not T or LnT muon
            // (tight, loose_fake, loose_obj) = (0, 0, 1)
            muon.SetObjSel(false, false, true); // Is loose muon
        }
        else {
            // (tight, loose_fake, loose_obj) = (0, 0, 0)
            muon.SetObjSel(false, false, false);
        }
    }   
    bDidObjSel = true;
}

// Get all muons
std::vector<MuonHolder>& Muons::GetMuons() {
    // Check if muons are initialized
    if (!bIsInit) {
        std::cerr << "[ERROR] Muons::GetMuons() - Muons are not initialized" << std::endl;
        return vMuonVec;
    }
    return vMuonVec;
}

std::vector<MuonHolder> Muons::GetTightMuons() {
    // Check if object selection is done
    if (!bDidObjSel) {
        std::cerr << "[ERROR] Muons::GetTightMuons() - Object selection is not done" << std::endl;
        return std::vector<MuonHolder> {};
    }

    std::vector<MuonHolder> selectedMuons;
    for (auto& muon : vMuonVec) {
        if (muon.PassTightObjSel()) {
            selectedMuons.push_back(muon);
        }
    }
    return selectedMuons;
}

std::vector<MuonHolder> Muons::GetLooseMuons() {
    // Check if object selection is done
    if (!bDidObjSel) {
        std::cerr << "[ERROR] Muons::GetLooseMuons() - Object selection is not done" << std::endl;
        return std::vector<MuonHolder> {};
    }

    std::vector<MuonHolder> looseMuons;
    for (auto& muon : vMuonVec) {
        if (muon.PassLooseObjSel()) {
            looseMuons.push_back(muon);
        }
    }
    return looseMuons;
}

std::vector<MuonHolder> Muons::GetFakeRateMuons() {
    // Check if object selection is done
    if (!bDidObjSel) {
        std::cerr << "[ERROR] Muons::GetFakeRateMuons() - Object selection is not done" << std::endl;
        return std::vector<MuonHolder> {};
    }

    std::vector<MuonHolder> selectedMuons;
    for (auto& muon : vMuonVec) {
        // if (muon.IsFakeRateLooseMuon()) {
        if (muon.PassLooseFakeRateSel()) {
            selectedMuons.push_back(muon);
        }
    }
    return selectedMuons;
}

//////////////////////////////////////////////////////////////
///////////////// MuonSmearing functions /////////////////////
//////////////////////////////////////////////////////////////

void MuonSmearing::Init() {
    // Check if smearing is already initialized
    if (bIsInit) {
        return;
    }

    // Check if era is valid
    if (sEra == "2016APV" || sEra == "2016" || sEra == "2017" || sEra == "2018") {
        // Initialize smearing functions
        if (sEra == "2016APV") {
            fMuonBarrelSmearingFunction = new TF1("fMuonBarrelSmearingFunction", sBarrel_sigma_2016APV.c_str(), 0, 5000);
            fMuonEndcapSmearingFunction = new TF1("fMuonEndcapSmearingFunction", sEndcap_sigma_2016APV.c_str(), 0, 5000);
        }
        else if (sEra == "2016") {
            fMuonBarrelSmearingFunction = new TF1("fMuonBarrelSmearingFunction", sBarrel_sigma_2016.c_str(), 0, 5000);
            fMuonEndcapSmearingFunction = new TF1("fMuonEndcapSmearingFunction", sEndcap_sigma_2016.c_str(), 0, 5000);
        }
        else if (sEra == "2017") {
            fMuonBarrelSmearingFunction = new TF1("fMuonBarrelSmearingFunction", sBarrel_sigma_2017.c_str(), 0, 5000);
            fMuonEndcapSmearingFunction = new TF1("fMuonEndcapSmearingFunction", sEndcap_sigma_2017.c_str(), 0, 5000);
        }
        else if (sEra == "2018") {
            fMuonBarrelSmearingFunction = new TF1("fMuonBarrelSmearingFunction", sBarrel_sigma_2018.c_str(), 0, 5000);
            fMuonEndcapSmearingFunction = new TF1("fMuonEndcapSmearingFunction", sEndcap_sigma_2018.c_str(), 0, 5000);
        }
    }
    PrintInitInfo();
    bIsInit = true;
}

void MuonSmearing::PrintInitInfo() {
    std::cout << "-----------------------------------------------------------" << std::endl;
    std::cout << "[Info] MuonSmearing::PrintInitInfo() - Muon smearing is initialized" << std::endl;
    std::cout << "[Info] MuonSmearing::PrintInitInfo() - Era: " << sEra << std::endl;
    
    // Print sigma values for current era
    if (sEra == "2016APV") {
        std::cout << "[Info] Barrel sigma: " << sBarrel_sigma_2016APV << std::endl;
        std::cout << "[Info] Endcap sigma: " << sEndcap_sigma_2016APV << std::endl;
    }
    else if (sEra == "2016") {
        std::cout << "[Info] Barrel sigma: " << sBarrel_sigma_2016 << std::endl;
        std::cout << "[Info] Endcap sigma: " << sEndcap_sigma_2016 << std::endl;
    }
    else if (sEra == "2017") {
        std::cout << "[Info] Barrel sigma: " << sBarrel_sigma_2017 << std::endl;
        std::cout << "[Info] Endcap sigma: " << sEndcap_sigma_2017 << std::endl;
    }
    else if (sEra == "2018") {
        std::cout << "[Info] Barrel sigma: " << sBarrel_sigma_2018 << std::endl;
        std::cout << "[Info] Endcap sigma: " << sEndcap_sigma_2018 << std::endl;
    }
    
    // Print factor values for current era
    Double_t barrelFactor = GetBarrelFactor();
    Double_t endcapFactor = GetEndcapFactor();
    std::cout << "[Info] Barrel factor: " << barrelFactor << std::endl;
    std::cout << "[Info] Endcap factor: " << endcapFactor << std::endl;
    
    std::cout << "-----------------------------------------------------------" << std::endl;    
}

Double_t MuonSmearing::GetBarrelFactor() {
    if (sEra == "2016APV") {
        return dBarrel_factor_2016APV;
    }
    else if (sEra == "2016") {
        return dBarrel_factor_2016;
    }
    else if (sEra == "2017") {
        return dBarrel_factor_2017;
    }
    else if (sEra == "2018") {
        return dBarrel_factor_2018;
    }
    else {
        return -1.;
    }
}

Double_t MuonSmearing::GetEndcapFactor() {
    if (sEra == "2016APV") {
        return dEndcap_factor_2016APV;
    }
    else if (sEra == "2016") {
        return dEndcap_factor_2016;
    }
    else if (sEra == "2017") {
        return dEndcap_factor_2017;
    }
    else if (sEra == "2018") {
        return dEndcap_factor_2018;
    }
    else {
        return -1.;
    }
}

Double_t MuonSmearing::GetBarrelSigma(Double_t muon_momentum) {
    return fMuonBarrelSmearingFunction->Eval(muon_momentum);
}

Double_t MuonSmearing::GetEndcapSigma(Double_t muon_momentum) {
    return fMuonEndcapSmearingFunction->Eval(muon_momentum);
}