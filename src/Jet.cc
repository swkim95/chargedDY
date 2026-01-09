#include "Jet.h"

//////////////////////////////////////////////////////////////
///////////////// JetHolder functions ///////////////////////
//////////////////////////////////////////////////////////////

Bool_t JetHolder::DoBJetTagging() {
    // Check if jet is already btagged
    this->bIsBJet = (fJet_btagDeepFlavB > fJet_bJetTaggerCut);
    return this->bIsBJet;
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

    // Loop over all jets, set their properties and collect them in a vector
    vJetVec.clear();
    std::string sEra = cData->GetEra();
    float fJet_bJetTaggerCut = -999.;
    if (sEra == "2016APV") {
        fJet_bJetTaggerCut = 0.2489;
    } else if (sEra == "2016") {
        fJet_bJetTaggerCut = 0.2598;
    } else if (sEra == "2017") {
        fJet_bJetTaggerCut = 0.3040;
    } else if (sEra == "2018") {
        fJet_bJetTaggerCut = 0.2783;
    }

    for (Int_t idx = 0; idx < **(cData->nJet); idx++) {
        // Define jet fourvector
        TLorentzVector vec;
        vec.SetPtEtaPhiM(cData->Jet_pt->At(idx), cData->Jet_eta->At(idx), cData->Jet_phi->At(idx), cData->Jet_mass->At(idx));
        // Define jet holder
        JetHolder jet(vec, idx);
        // Set jet btagDeepFlavB
        jet.SetJet_btagDeepFlavB(cData->Jet_btagDeepFlavB->At(idx));
        // Set jet bJetTaggerCut
        jet.SetJet_bJetTaggerCut(fJet_bJetTaggerCut);
        // Add jet to vector
        vJetVec.push_back(jet);
        if (iLeadingJetIdx == -1 || jet.GetJetVec().Pt() > vJetVec[iLeadingJetIdx].GetJetVec().Pt()) { iLeadingJetIdx = idx; }
    }
    iNJet = vJetVec.size();
    bIsInit = true;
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
        jet.DoBJetTagging();
    }
    bDidBJetTagging = true;
}

std::vector<JetHolder>& Jets::GetJetVec() {
    if (!bIsInit) {
        std::cerr << "[Warning] Jets::GetJetVec() - Jets are not initialized" << std::endl;
        static std::vector<JetHolder> empty;
        return empty;
    }
    return vJetVec;
}

std::vector<JetHolder> Jets::GetBJetVec() {
    if (!bIsInit) {
        std::cerr << "[Warning] Jets::GetBJetVec() - Jets are not initialized" << std::endl;
        return std::vector<JetHolder>();
    }
    if (!bDidBJetTagging) {
        std::cerr << "[Warning] Jets::GetBJetVec() - Bjet tagging is not done" << std::endl;
        return std::vector<JetHolder>();
    }
    return vBJetVec;
}

void Jets::CollectBJet() {
    if (!bIsInit) {
        std::cerr << "[Warning] Jets::CollectBJet() - Jets are not initialized" << std::endl;
        return;
    }

    if (!bDidBJetTagging) {
        std::cerr << "[Warning] Jets::CollectBJet() - Bjet tagging is not done" << std::endl;
        return;
    }
    vBJetVec.clear();
    for (auto& jet : vJetVec) {
        if (jet.IsBJet()) { 
            vBJetVec.push_back(jet); 
            if (iLeadingBJetIdx == -1 || jet.GetJetVec().Pt() > vBJetVec[iLeadingBJetIdx].GetJetVec().Pt()) { iLeadingBJetIdx = jet.GetIndex(); }
        }
    }
    iNBJet = vBJetVec.size();
    if (iNBJet == 0) {
        iLeadingBJetIdx = -1;
    }
}