#include "Electron.h"

//////////////////////////////////////////////////////////////
///////////////// ElectronHolder functions //////////////////
//////////////////////////////////////////////////////////////

namespace {
void RequireKey(const YAML::Node& node, const std::string& key, const std::string& context) {
    if (!node || !node[key]) {
        throw std::runtime_error("[Runtime Error] " + context + " - missing required key '" + key + "'");
    }
}
} // namespace

Bool_t ElectronHolder::DoLooseObjSel(const YAML::Node& selNode) {
    // Loose electron object selection (configurable via YAML)
    // Required YAML keys:
    // - pt_min (double)
    // - abs_eta_max (double)
    // - ecal_gap_veto (bool): remove 1.444 < |etaSC| < 1.566 if true
    // - id (string): "loose", "medium", "tight", or "none"

    RequireKey(selNode, "pt_min", "ElectronHolder::DoLooseObjSel() loose selection");
    RequireKey(selNode, "abs_eta_max", "ElectronHolder::DoLooseObjSel() loose selection");
    RequireKey(selNode, "ecal_gap_veto", "ElectronHolder::DoLooseObjSel() loose selection");
    RequireKey(selNode, "id", "ElectronHolder::DoLooseObjSel() loose selection");

    const double ptMin = selNode["pt_min"].as<double>();
    const double absEtaMax = selNode["abs_eta_max"].as<double>();
    const bool ecalGapVeto = selNode["ecal_gap_veto"].as<bool>();
    const std::string id = selNode["id"].as<std::string>();

    const double pT = ElectronOrgVec.Pt();
    // deltaEtaSC + ele.Eta() == eta of the SC
    const double absEtaSC = std::abs(ElectronOrgVec.Eta() + fElectronDeltaEtaSC);

    bool pass = true;
    pass &= (pT > ptMin);
    pass &= (absEtaSC < absEtaMax);
    if (ecalGapVeto) {
        pass &= (absEtaSC < 1.444 || absEtaSC > 1.566);
    }

    // ID requirement
    if (id == "none") {
        // no-op
    } else if (id == "loose") {
        pass &= bLooseId;
    } else if (id == "medium") {
        pass &= bMediumId;
    } else if (id == "tight") {
        pass &= bTightId;
    } else {
        // Unknown string: fail closed
        pass = false;
    }

    return pass ? true : false;
}

//////////////////////////////////////////////////////////////
///////////////// Electrons functions ///////////////////////
//////////////////////////////////////////////////////////////

void Electrons::Init() {
    if (bIsInit) {
        std::cerr << "[Warning] Electrons::Init() - Electrons are already initialized" << std::endl;
        return;
    }

    // Initialize (and print) the effective electron selection config once.
    if (!bDidConfigInit) {
        if (cCfg) {
            const YAML::Node& root = cCfg->Root();
            nLooseSel = root["object_selection"]["electron"]["loose"];
            RequireKey(nLooseSel, "pt_min", "Electrons::Init() loose selection");
            RequireKey(nLooseSel, "abs_eta_max", "Electrons::Init() loose selection");
            RequireKey(nLooseSel, "ecal_gap_veto", "Electrons::Init() loose selection");
            RequireKey(nLooseSel, "id", "Electrons::Init() loose selection");
        } else {
            // Legacy argv mode defaults (match previous hard-coded behavior)
            nLooseSel = YAML::Node();
            nLooseSel["pt_min"] = 10.0;
            nLooseSel["abs_eta_max"] = 2.5;
            nLooseSel["ecal_gap_veto"] = true;
            nLooseSel["id"] = "loose";
        }
        bDidConfigInit = true;

        std::cout << "-----------------------------------------------------------" << std::endl;
        std::cout << "[Info] Electrons::Init() - Electron object selection config (effective)" << std::endl;
        std::cout << "[Info] Electrons::Init() - loose:"
                  << " pt_min=" << nLooseSel["pt_min"].as<double>()
                  << " abs_eta_max=" << nLooseSel["abs_eta_max"].as<double>()
                  << " ecal_gap_veto=" << nLooseSel["ecal_gap_veto"].as<bool>()
                  << " id=" << nLooseSel["id"].as<std::string>()
                  << std::endl;
        std::cout << "-----------------------------------------------------------" << std::endl;
    }

    vElectronVec.clear();
    for (Int_t idx = 0; idx < **(cData->nElectron); idx++) {
        // Define electron fourvector
        TLorentzVector vec;
        vec.SetPtEtaPhiM(cData->Electron_pt->At(idx), cData->Electron_eta->At(idx), cData->Electron_phi->At(idx), cData->Electron_mass->At(idx));
        // Define electron holder
        ElectronHolder electron(vec, idx, cData->Electron_charge->At(idx));
        // Set electron ID
        electron.SetCutBasedIds(cData->Electron_cutBased->At(idx));
        // Set electron deltaEtaSC
        electron.SetDeltaEtaSC(cData->Electron_deltaEtaSC->At(idx));
        // Add electron to vector
        vElectronVec.push_back(electron);
    }
    bIsInit = true;
}

void Electrons::DoObjSel() {
    // Check if electrons are initialized
    if (!bIsInit) {
        std::cerr << "[ERROR] Electrons::DoObjSel() - Electrons are not initialized" << std::endl;
        return;
    }

    // Check if object selection is already done
    if (bDidObjSel) {
        std::cerr << "[Warning] Electrons::DoObjSel() - Object selection is already done" << std::endl;
        return;
    }

    // Do object selection
    for (auto& electron : vElectronVec) {
        if (electron.GetCutBased() == -1) {
            std::cerr << "[ERROR] Electrons::DoObjSel() - Cut based ID is not set for electron " << electron.GetIndex() << std::endl;
            continue;
        }
        if (electron.DoLooseObjSel(nLooseSel)) {
            electron.SetObjSel(true);
        }
        else {
            electron.SetObjSel(false);
        }
    }
    bDidObjSel = true;
}

std::vector<ElectronHolder>& Electrons::GetElectrons() {
    if (!bIsInit) {
        std::cerr << "[ERROR] Electrons::GetElectrons() - Electrons are not initialized" << std::endl;
        return vElectronVec;
    }
    return vElectronVec;
}

std::vector<ElectronHolder> Electrons::GetLooseElectrons() {
    if (!bDidObjSel) {
        std::cerr << "[ERROR] Electrons::GetLooseElectrons() - Object selection is not done" << std::endl;
        return vElectronVec;
    }

    std::vector<ElectronHolder> selectedElectrons;
    for (auto& electron : vElectronVec) {
        if (electron.PassLooseObjSel()) {
            selectedElectrons.push_back(electron);
        }
    }
    return selectedElectrons;
}