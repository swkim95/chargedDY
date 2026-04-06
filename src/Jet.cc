#include "Jet.h"

namespace {
void RequireKey(const YAML::Node& node, const std::string& key, const std::string& context) {
    if (!node || !node[key]) {
        throw std::runtime_error("[Runtime Error] " + context + " - missing required key '" + key + "'");
    }
}
} // namespace

//////////////////////////////////////////////////////////////
///////////////// JetHolder functions ///////////////////////
//////////////////////////////////////////////////////////////

void JetHolder::DoBJetTagging(const YAML::Node& selNode) {
    if (bDidBJetTagging) {
        std::cerr << "[Warning] JetHolder::DoBJetTagging() - Bjet tagging is already done" << std::endl;
        return;
    }
    // Do bjet tagging
    const double btag_cut = selNode["btag_cut"].as<double>();
    this->SetIsBJet(fJet_btagDeepFlavB > btag_cut);
    bDidBJetTagging = true;
}

void JetHolder::DoObjSel(const YAML::Node& selNode) {
    if (bDidObjSelection) {
        std::cerr << "[Warning] JetHolder::DoObjSel() - Jet object selection is already done" << std::endl;
        return;
    }
    // In YAML-config mode, required keys are validated once in Jets::Init().
    // Here we assume keys exist and read them directly.
    const double ptMin = selNode["pt_min"].as<double>();
    const double absEtaMax = selNode["abs_eta_max"].as<double>();
    const int jetID_cut = selNode["jet_id"].as<int>();
    const int jetPUID_cut = selNode["pu_id"].as<int>();

    this->SetJetID_cut(jetID_cut);
    this->SetJetPUID_cut(jetPUID_cut);

    // pT cut
    bool passPt = JetVec.Pt() > ptMin;
    // eta cut
    bool passEta = std::abs(JetVec.Eta()) < absEtaMax;
    // Jet ID cut
    bool passJetID = iJetID >= jetID_cut;
    // Jet PU ID cut -> Only apply PU ID to Jet with pT < 50 GeV
    bool passJetPUID = true;
    if (JetVec.Pt() < 50.) {
        passJetPUID = iJetPUID >= jetPUID_cut;
    }

    // Candidate for PU ID SF calculation
    bIsPUIDCandidate = passPt && passEta && passJetID;
    // Jet obj selection: pT, eta, Jet ID, Jet PU ID
    bPassObjSelection = passPt && passEta && passJetID && passJetPUID;

    // // For Jet related selections, corrections validation
    // std::cout << "-----------------------------------------------------------" << std::endl;
    // std::cout << "[Debug] JetHolder::DoObjSel() - Jet object selection summary" << std::endl;
    // std::cout << "[Debug] JetHolder::DoObjSel() - Jet pT: " << JetVec.Pt() << " Jet eta: " << JetVec.Eta() << std::endl;
    // std::cout << "[Debug] JetHolder::DoObjSel() - Jet ID: " << iJetID << " Jet PU ID: " << iJetPUID << " B-tagging score: " << fJet_btagDeepFlavB << std::endl;
    // std::cout << "[Debug] JetHolder::DoObjSel() - Jet pass pT: " << passPt << " Jet pass eta: " << passEta << " Jet pass ID: " << passJetID << " Jet pass PU ID: " << passJetPUID << std::endl;
    // std::cout << "[Debug] JetHolder::DoObjSel() - Jet pass obj selection: " << bPassObjSelection << std::endl;
    // std::cout << "-----------------------------------------------------------" << std::endl;

    bDidObjSelection = true;

    // // For debug
    // if (iJetID >= 7) {
    //     std::cout << "-----------------------------------------------------------" << std::endl;
    //     std::cout << "[Debug] JetHolder::DoObjSel() - Jet pT: " << JetVec.Pt() << " Jet eta: " << JetVec.Eta() << " Jet ID: " << iJetID << " Jet PU ID: " << iJetPUID << " B-tagging score: " << fJet_btagDeepFlavB << std::endl;
    //     std::cout << "[Debug] JetHolder::DoObjSel() - Jet pass pT: " << passPt << " Jet pass eta: " << passEta << " Jet pass ID: " << passJetID << " Jet pass PU ID: " << passJetPUID << std::endl;
    //     std::cout << "[Debug] JetHolder::DoObjSel() - Jet pass obj selection: " << bPassObjSelection << std::endl;
    //     std::cout << "[Debug] JetHolder::DoObjSel() - Jet is PU ID candidate: " << bIsPUIDCandidate << std::endl;
    //     std::cout << "[Debug] JetHolder::DoObjSel() - Jet is B-jet: " << bIsBJet << std::endl;
    //     std::cout << "-----------------------------------------------------------" << std::endl;
    // }
}

//////////////////////////////////////////////////////////////
///////////////// Jets functions /////////////////////////////
//////////////////////////////////////////////////////////////
void Jets::Init() {
    // Check if jets are already initialized
    if (bIsInit) {
        std::cerr << "[Warning] Jets::Init() - Jets are already initialized" << std::endl;
        return;
    }

    // Initialize (and print) the effective b-tagging cut once.
    if (!bDidConfigInit) {
        if (cCfg) {
            const YAML::Node& root = cCfg->Root();
            nJetSel = root["object_selection"]["jet"];
            RequireKey(nJetSel, "btag_cut", "Jets::Init() btagging");
            RequireKey(nJetSel, "jet_id", "Jets::Init() Jet ID");
            RequireKey(nJetSel, "pu_id", "Jets::Init() Jet PU ID");
            RequireKey(nJetSel, "pt_min", "Jets::Init() Jet pT");
            RequireKey(nJetSel, "abs_eta_max", "Jets::Init() Jet eta");
        } else {
            throw std::runtime_error("[Runtime Error] Jets::Init() - No config provided");
        }
        bDidConfigInit = true;

        std::cout << "-----------------------------------------------------------" << std::endl;
        std::cout << "[Info] Jets::Init() - Jet object selection config (effective)" << std::endl;
        std::cout << "[Info] Jets::Init() - btag_cut=" << nJetSel["btag_cut"].as<double>() << std::endl;
        std::cout << "[Info] Jets::Init() - jet_id=" << nJetSel["jet_id"].as<int>() << std::endl;
        std::cout << "[Info] Jets::Init() - pu_id=" << nJetSel["pu_id"].as<int>() << std::endl;
        std::cout << "[Info] Jets::Init() - pt_min=" << nJetSel["pt_min"].as<double>() << std::endl;
        std::cout << "[Info] Jets::Init() - abs_eta_max=" << nJetSel["abs_eta_max"].as<double>() << std::endl;
        std::cout << "-----------------------------------------------------------" << std::endl;
    }

    // Loop over all jets, set their properties and collect them in a vector
    vJetVec.clear();
    vBJetVec.clear();

    for (Int_t idx = 0; idx < **(cData->nJet); idx++) {
        // Define jet fourvector
        TLorentzVector vec;
        vec.SetPtEtaPhiM(cData->Jet_pt->At(idx), cData->Jet_eta->At(idx), cData->Jet_phi->At(idx), cData->Jet_mass->At(idx));
        // Define jet holder
        JetHolder jet(vec, idx);
        // Set jet btagDeepFlavB
        jet.SetJet_btagDeepFlavB(cData->Jet_btagDeepFlavB->At(idx));
        // Set jet puId
        jet.SetJetPUID(cData->Jet_puId->At(idx));
        // Set jet jetId
        jet.SetJetID(cData->Jet_jetId->At(idx));
        // Set jet genJetIdx
        if (cData->IsMC()) {
            jet.SetGenJetIdx(cData->Jet_genJetIdx->At(idx));
            jet.SetHadronFlavour(cData->Jet_hadronFlavour->At(idx));
            jet.SetPartonFlavour(cData->Jet_partonFlavour->At(idx));
        }
        // Add jet to vector
        vJetVec.push_back(jet);
        if (iLeadingJetIdx == -1 || jet.GetJetVec().Pt() > vJetVec[iLeadingJetIdx].GetJetVec().Pt()) { iLeadingJetIdx = idx; }
    }
    iNJet = vJetVec.size();
    iTotalNJet = iNJet;
    iNJet_after_PUID = 0;
    iNJet_after_objSel = 0;
    bIsInit = true;
}

void Jets::DoObjSel() {
    if (!bIsInit) {
        std::cerr << "[Warning] Jets::DoObjSel() - Jets are not initialized" << std::endl;
        return;
    }
    if (bDidObjSel) {
        std::cerr << "[Warning] Jets::DoObjSel() - Jet object selection is already done" << std::endl;
        return;
    }
    // Loop over all jets, do object selection
    for (auto& jet : vJetVec) {
        jet.DoObjSel(nJetSel);
        // For debugging Jet selection
        if (jet.GetPassPUID()) {
            iNJet_after_PUID++;
        }
        if (jet.PassObjSelection()) {
            iNJet_after_objSel++;
        }
    }
    bDidObjSel = true;

    // // For debugging Jet selection
    // std::cout << "-----------------------------------------------------------" << std::endl;
    // std::cout << "[Debug] Jets::DoObjSel() - Jet object selection summary" << std::endl;
    // std::cout << "[Debug] Jets::DoObjSel() - Total jets: " << iTotalNJet << std::endl;
    // std::cout << "[Debug] Jets::DoObjSel() - Jets after PU ID: " << iNJet_after_PUID << std::endl;
    // std::cout << "[Debug] Jets::DoObjSel() - Jets after obj sel: " << iNJet_after_objSel << std::endl;
    // std::cout << "-----------------------------------------------------------" << std::endl;
}

void Jets::DoBJetTagging() {
    // Check if jets are already initialized
    if (!bIsInit) {
        std::cerr << "[Warning] Jets::DoBJetTagging() - Jets are not initialized" << std::endl;
        return;
    }

    // Check if bjet tagging is already done
    if (bDidBJetTagging) {
        std::cerr << "[Warning] Jets::DoBJetTagging() - Bjet tagging is already done" << std::endl;
        return;
    }

    // Loop over all jets, do bjet tagging
    for (auto& jet : vJetVec) {
        jet.DoBJetTagging(nJetSel);
    }
    bDidBJetTagging = true;
}

std::vector<JetHolder> Jets::GetJets() {
    if (!bIsInit) {
        std::cerr << "[Warning] Jets::GetJets() - Jets are not initialized" << std::endl;
        static std::vector<JetHolder> empty;
        return empty;
    }
    if (!bDidObjSel) {
        std::cerr << "[Warning] Jets::GetJets() - Jet object selection is not done" << std::endl;
        static std::vector<JetHolder> empty;
        return empty;
    }
    std::vector<JetHolder> selectedJets;
    for (auto& jet : vJetVec) {
        if (jet.PassObjSelection()) {
            selectedJets.push_back(jet);
        }
    }
    return selectedJets;
}

// This should be called for only MC
std::vector<JetHolder> Jets::GetPUIDCandidateJets() {
    if (!bIsInit) {
        std::cerr << "[Warning] Jets::GetPUIDCandidateJets() - Jets are not initialized" << std::endl;
        static std::vector<JetHolder> empty;
        return empty;
    }
    if (!bDidObjSel) {
        std::cerr << "[Warning] Jets::GetPUIDCandidateJets() - Jet object selection is not done" << std::endl;
        static std::vector<JetHolder> empty;
        return empty;
    }
    if (!cData->IsMC()) {
        std::cerr << "[Warning] Jets::GetPUIDCandidateJets() - Not MC, should not be called" << std::endl;
        static std::vector<JetHolder> empty;
        return empty;
    }

    std::vector<JetHolder> selectedJets;
    for (auto& jet : vJetVec) {
        // For Jet with pT < 50 GeV and hard scattered jets (== has Gen-matched jet within dR 0.4)
        // Also should pass basic jet object selection on pT, eta, Jet ID (not applying PU ID cut yet)
        if (jet.GetJetVec().Pt() < 50. && jet.IsPUIDCandidate() && jet.GetGenJetIdx() != -1) {
            selectedJets.push_back(jet);
        }
    }
    return selectedJets;
}

std::vector<JetHolder> Jets::GetBJets() {
    if (!bIsInit) {
        std::cerr << "[Warning] Jets::GetBJets() - Jets are not initialized" << std::endl;
        return std::vector<JetHolder>();
    }
    if (!bDidObjSel) {
        std::cerr << "[Warning] Jets::GetBJets() - Jet object selection is not done" << std::endl;
        static std::vector<JetHolder> empty;
        return empty;
    }
    if (!bDidBJetTagging) {
        std::cerr << "[Warning] Jets::GetBJets() - Bjet tagging is not done" << std::endl;
        return std::vector<JetHolder>();
    }
    return vBJetVec;
}

void Jets::CollectBJet() {
    if (!bIsInit) {
        std::cerr << "[Warning] Jets::CollectBJet() - Jets are not initialized" << std::endl;
        return;
    }

    if (!bDidObjSel) {
        std::cerr << "[Warning] Jets::CollectBJet() - Jet object selection is not done" << std::endl;
        return;
    }

    if (!bDidBJetTagging) {
        std::cerr << "[Warning] Jets::CollectBJet() - Bjet tagging is not done" << std::endl;
        return;
    }
    vBJetVec.clear();
    for (auto& jet : vJetVec) {
        if (jet.IsBJet() && jet.PassObjSelection()) { 
            vBJetVec.push_back(jet); 
            if (iLeadingBJetIdx == -1 || jet.GetJetVec().Pt() > vBJetVec[iLeadingBJetIdx].GetJetVec().Pt()) { iLeadingBJetIdx = jet.GetIndex(); }
        }
    }
    iNBJet = vBJetVec.size();
    if (iNBJet == 0) {
        iLeadingBJetIdx = -1;
    }
}