#ifndef Jet_h
#define Jet_h

// DYanalysis classes
#include "Data.h"

// ROOT classes
#include "TLorentzVector.h"
#include "TF1.h"

// Config
#include "Config.h"

// C++ classes
#include <string>
#include <vector>
#include <iostream>

// Class of a single jet
class JetHolder {
    private :
        // Basic infos
        TLorentzVector JetVec; // Jet fourvector without Rocco
        Int_t iJetIdx = -1;

        Int_t iJetPUID = -1; // PU ID of current reco jet
        Int_t iJetID = -1; // ID of current reco jet

        Int_t iJetID_cut = -1;
        Int_t iJetPUID_cut = -1;

        Int_t iJet_genJetIdx = -1;
        Int_t iJet_hadronFlavour = -1;
        Int_t iJet_partonFlavour = -1;

        // DeepJet
        Float_t fJet_btagDeepFlavB = -1.;
        // nJets
        // True if passed obj selection
        Bool_t bIsBJet = false; // Obj sel components : how to configure them?

        Bool_t bDidBJetTagging = false;
        Bool_t bDidObjSelection = false;

        Bool_t bIsPUIDCandidate = false;

        Bool_t bPassObjSelection = false;

        // For debugging Jet selection
        Bool_t bPassPUID = -1;

    public :

        JetHolder() {};
        ~JetHolder() {};

        JetHolder(const TLorentzVector& vec, Int_t idx)
            : JetVec(vec), iJetIdx(idx)
        {};

        void SetIndex(Int_t idx) { iJetIdx = idx; }
        void SetJetID_cut(Int_t jetID_cut) { iJetID_cut = jetID_cut; }
        void SetJetPUID_cut(Int_t jetPUID_cut) { iJetPUID_cut = jetPUID_cut; }
        void SetJetPUID(Int_t jetPUID) { iJetPUID = jetPUID; }
        void SetJetID(Int_t jetID) { iJetID = jetID; }
        void SetGenJetIdx(Int_t genJetIdx) { iJet_genJetIdx = genJetIdx; }
        void SetHadronFlavour(Int_t hadronFlavour) { iJet_hadronFlavour = hadronFlavour; }
        void SetPartonFlavour(Int_t partonFlavour) { iJet_partonFlavour = partonFlavour; }
        void SetIsBJet(Bool_t isBJet) { bIsBJet = isBJet; }
        void SetJet_btagDeepFlavB(Float_t btagDeepFlavB) { fJet_btagDeepFlavB = btagDeepFlavB; }
        void SetDidBJetTagging(Bool_t didBJetTagging) { bDidBJetTagging = didBJetTagging; }
        void SetDidObjSelection(Bool_t didObjSelection) { bDidObjSelection = didObjSelection; }
        void SetPassObjSelection(Bool_t PassObjSelection) { bPassObjSelection = PassObjSelection; }
        Float_t GetJet_btagDeepFlavB() { return fJet_btagDeepFlavB; }
        Int_t GetJetID_cut() { return iJetID_cut; }
        Int_t GetJetPUID_cut() { return iJetPUID_cut; }
        Int_t GetJetPUID() { return iJetPUID; }
        Int_t GetJetID() { return iJetID; }
        Int_t GetGenJetIdx() { return iJet_genJetIdx; }
        Int_t GetHadronFlavour() { return iJet_hadronFlavour; }
        Int_t GetPartonFlavour() { return iJet_partonFlavour; }
        Bool_t DidBJetTagging() { return bDidBJetTagging; }
        Bool_t IsBJet() { return bIsBJet; }
        Bool_t IsPUIDCandidate() { return bIsPUIDCandidate; }
        Bool_t DidObjSelection() { return bDidObjSelection; }
        Bool_t PassObjSelection() { return bPassObjSelection; }
        Bool_t GetPassPUID() { return bPassPUID; }

        // Object selection
        void DoBJetTagging(const YAML::Node& selNode);
        void DoObjSel(const YAML::Node& selNode);

        // Jet fourvector
        const TLorentzVector& GetJetVec() { return JetVec; }

        // Jet index
        Int_t GetIndex() { return iJetIdx; }
};

// TODO: For safety, add a function to sort the jet and bjet by pT -> also, need to check if the order changes after applying any corrections
// Class of all jets in an event
// Jets will be stored in a vector of JetHolder
class Jets {
    private :
        std::vector<JetHolder> vJetVec;
        std::vector<JetHolder> vBJetVec;
        Data* cData;
        // Flags for the class
        Bool_t bIsInit = false;
        Bool_t bDidObjSel = false;
        Bool_t bDidBJetTagging = false;

        Int_t iTotalNJet = -1;
        Int_t iNJet_after_PUID = -1;
        Int_t iNJet_after_objSel = -1;

        Int_t iNJet = -1;
        Int_t iNBJet = -1;

        Int_t iLeadingJetIdx = -1;
        Int_t iLeadingBJetIdx = -1;

        // Config (optional)
        const Config* cCfg = nullptr;
        YAML::Node nJetSel;
        Bool_t bDidConfigInit = false;

    public :
        Jets(Data* data, const Config* cfg = nullptr)
            : cData(data), cCfg(cfg)
        {};
        ~Jets() {};

        void Init();
        void Reset() {
            vJetVec.clear();
            vBJetVec.clear();
            iNJet = -1;
            iNBJet = -1;
            iLeadingJetIdx = -1;
            iLeadingBJetIdx = -1;
            bIsInit = false;
            bDidObjSel = false;
            bDidBJetTagging = false;
        };
        void SetNJet(Int_t nJet) { iNJet = nJet; }
        void SetNBJet(Int_t nBJet) { iNBJet = nBJet; }
        void SetLeadingJetIdx(Int_t leadingJetIdx) { iLeadingJetIdx = leadingJetIdx; }
        void SetLeadingBJetIdx(Int_t leadingBJetIdx) { iLeadingBJetIdx = leadingBJetIdx; }
        void DoBJetTagging();
        void CollectBJet();
        void DoObjSel();

        std::vector<JetHolder> GetJets();
        std::vector<JetHolder> GetBJets();
        std::vector<JetHolder> GetPUIDCandidateJets();
        Int_t GetNJet() { return iNJet; }
        Int_t GetNBJet() { return iNBJet; }
        Int_t GetLeadingJetIdx() { return iLeadingJetIdx; }
        Int_t GetLeadingBJetIdx() { return iLeadingBJetIdx; }
};

#endif