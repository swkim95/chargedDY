#ifndef Jet_h
#define Jet_h

// DYanalysis classes
#include "Data.h"

// ROOT classes
#include "TLorentzVector.h"
#include "TF1.h"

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

        // DeepJet
        Float_t fJet_btagDeepFlavB = -1.;
        Float_t fJet_bJetTaggerCut = -999.;
        // nJets
        // True if passed obj selection
        Bool_t bIsBJet = false; // Obj sel components : how to configure them?

    public :

        JetHolder() {};
        ~JetHolder() {};

        JetHolder(const TLorentzVector& vec, Int_t idx)
            : JetVec(vec), iJetIdx(idx)
        {};

        void SetIndex(Int_t idx) { iJetIdx = idx; }
        void SetIsBJet(Bool_t isBJet) { bIsBJet = isBJet; }
        void SetJet_btagDeepFlavB(Float_t btagDeepFlavB) { fJet_btagDeepFlavB = btagDeepFlavB; }
        void SetJet_bJetTaggerCut(Float_t bJetTaggerCut) { fJet_bJetTaggerCut = bJetTaggerCut; }

        Float_t GetJet_btagDeepFlavB() { return fJet_btagDeepFlavB; }
        Float_t GetJet_bJetTaggerCut() { return fJet_bJetTaggerCut; }
        Bool_t IsBJet() { return bIsBJet; }

        // Object selection
        Bool_t DoBJetTagging();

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
        Bool_t bDidBJetTagging = false;

        Int_t iNJet = -1;
        Int_t iNBJet = -1;

        Int_t iLeadingJetIdx = -1;
        Int_t iLeadingBJetIdx = -1;

    public :
        Jets(Data* data) 
            : cData(data)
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
            bDidBJetTagging = false;
        };
        void SetNJet(Int_t nJet) { iNJet = nJet; }
        void SetNBJet(Int_t nBJet) { iNBJet = nBJet; }
        void SetLeadingJetIdx(Int_t leadingJetIdx) { iLeadingJetIdx = leadingJetIdx; }
        void SetLeadingBJetIdx(Int_t leadingBJetIdx) { iLeadingBJetIdx = leadingBJetIdx; }
        void DoBJetTagging();
        void CollectBJet();

        std::vector<JetHolder>& GetJetVec();
        std::vector<JetHolder> GetBJetVec();
        Int_t GetNJet() { return iNJet; }
        Int_t GetNBJet() { return iNBJet; }
        Int_t GetLeadingJetIdx() { return iLeadingJetIdx; }
        Int_t GetLeadingBJetIdx() { return iLeadingBJetIdx; }
};

#endif