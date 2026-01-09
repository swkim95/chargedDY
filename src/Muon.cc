#include "Muon.h"

//////////////////////////////////////////////////////////////
///////////////// MuonHolder functions ///////////////////////
//////////////////////////////////////////////////////////////

// For highPt muons, MuonOrgVec is already set to have TuneP pT (Defined in Muon::Init())
// TODO: Need to update the cut values flexibly
Bool_t MuonHolder::DoTightObjSel() {
    // Tight obj sel components : 
    // 1. muon highPt ID (global)
    // 2. muon isolation (trk rel Iso)
    // 3. muon high-purity flag
    // 4. muon TuneP pT
    // 5. muon eta
    // If RoccoSF is not set, use the original muon fourvector
    // TLorentzVector vec = (dMuonRoccoSF == -1) ? MuonOrgVec : MuonOrgVec * dMuonRoccoSF;
    TLorentzVector vec = MuonSmearedVec;
    if (   (vec.Pt() > 53.0)
        && (std::abs(vec.Eta()) < 2.4)
        && (bGlbHighPtId)
        && (bIsHighPurity)
        && (fTkRelIso < 0.1) ) {
        return true;
    }
    else {
        return false;
    }
}

Bool_t MuonHolder::DoLooseObjSel() {
    // Loose obj sel components : 
    // 1. muon TuneP pT
    // 2. muon eta
    // 3. muon ID (loose)
    // If RoccoSF is not set, use the original muon fourvector
    // TLorentzVector vec = (dMuonRoccoSF == -1) ? MuonOrgVec : MuonOrgVec * dMuonRoccoSF;
    TLorentzVector vec = MuonSmearedVec;
    if (   (vec.Pt() > 10.0)
        && (std::abs(vec.Eta()) < 2.4)
        && (bLooseId) ) {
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
        // Set high-purity flag
        muon.SetHighPurity(cData->Muon_highPurity->At(idx));
        // RoccoSF and EffSF should be calculated in the event loop
        if (cData->IsMC()) {
            muon.SetGenPartFlav(cData->Muon_genPartFlav->At(idx));
        }
        
        vMuonVec.push_back(muon);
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
        if (muon.DoTightObjSel()) { 
            muon.SetObjSel(true, false); // Is tight muon
        }
        else if (muon.DoLooseObjSel()) {
            muon.SetObjSel(false, true); // Is loose muon
        }
        else {
            muon.SetObjSel(false, false);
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