#ifndef MET_h
#define MET_h

#include "Data.h"

#include <string>
#include <utility>
#include <cmath>

#include "TMath.h"

class MET {
    private :
        Data* cData;
        Bool_t bIsInit = false;

        Float_t fMET_pt = -999;
        Float_t fMET_phi = -999;
        Float_t fMET_sumEt = -999;
        Float_t fMET_significance = -999;

        Float_t fPuppiMET_pt = -999;
        Float_t fPuppiMET_phi = -999;
        Float_t fPuppiMET_sumEt = -999;

        Float_t fResoDeepMET_pt = -999;
        Float_t fResoDeepMET_phi = -999;

        Float_t fRespDeepMET_pt = -999;
        Float_t fRespDeepMET_phi = -999;

    public :
        MET(Data* data) 
            : cData(data)
        {};
        ~MET() {};
        
        void Init();
        void Reset() {
            bIsInit = false;
            fMET_pt = -999;
            fMET_phi = -999;
            fMET_sumEt = -999;
            fMET_significance = -999;
            fPuppiMET_pt = -999;
            fPuppiMET_phi = -999;
            fPuppiMET_sumEt = -999;
            fResoDeepMET_pt = -999;
            fResoDeepMET_phi = -999;
            fRespDeepMET_pt = -999;
            fRespDeepMET_phi = -999;
        };
        
        Float_t GetMET_pt() { return fMET_pt; }
        Float_t GetMET_phi() { return fMET_phi; }
        Float_t GetMET_sumEt() { return fMET_sumEt; }
        Float_t GetMET_significance() { return fMET_significance; }

        Float_t GetPuppiMET_pt() { return fPuppiMET_pt; }
        Float_t GetPuppiMET_phi() { return fPuppiMET_phi; }
        Float_t GetPuppiMET_sumEt() { return fPuppiMET_sumEt; }

        Float_t GetResoDeepMET_pt() { return fResoDeepMET_pt; }
        Float_t GetResoDeepMET_phi() { return fResoDeepMET_phi; }

        Float_t GetRespDeepMET_pt() { return fRespDeepMET_pt; }
        Float_t GetRespDeepMET_phi() { return fRespDeepMET_phi; }

        std::pair<Double_t, Double_t> GetPFMETXYCorr(std::string processName, std::string era, Bool_t isMC, Int_t NPV);
        std::pair<Double_t, Double_t> GetDeepMETResoXYCorr(std::string processName, std::string era, Bool_t isMC, Int_t NPV);
        std::pair<Double_t, Double_t> GetDeepMETRespXYCorr(std::string processName, std::string era, Bool_t isMC, Int_t NPV);
};

#endif