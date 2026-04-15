#ifndef Muon_h
#define Muon_h

// DYanalysis classes
#include "Data.h"

// ROOT classes
#include "TLorentzVector.h"
#include "TF1.h"

// Config
#include "Config.h"
namespace YAML { class Node; }

// C++ classes
#include <string>
#include <vector>
#include <iostream>

// Class of a single muon
class MuonHolder {
    private :
        // Basic infos
        TLorentzVector MuonOrgVec; // Muon fourvector without corrections
        TLorentzVector MuonSmearedVec; // Muon fourvector with smearing
        TLorentzVector MuonRoccoVec; // Muon fourvector with Rocco
        Int_t iMuonIdx = -1;
        Int_t iMuonCharge = -1;
        // Variables used for IDs
        Int_t iNStations = -1;
        Int_t iTrackerLayers = -1;
        Float_t fDxy = -1;
        Float_t fDz = -1;
        Float_t fPtErr = -1;
        Float_t fIp3d = -1;
        Float_t fSip3d = -1;
        // Isolation
        Float_t fPfRelIso03_all = -1;
        Float_t fPfRelIso03_chg = -1;
        Float_t fPfRelIso04_all = -1;
        Float_t fTkRelIso = -1; // dR 0.3 for highPt, trkIso/tunePpt
        // Absolute isolation
        Float_t fPFAbsIso03_all = -1;
        Float_t fPFAbsIso03_chg = -1;
        Float_t fPFAbsIso04_all = -1;
        Float_t fTkAbsIso = -1;
        // For TuneP pT
        Float_t fTunePRelPt = -1; // tunePpT / pt -> multiply with muon pT will return TuneP pT
        // Rochester correction
        Double_t dMuonRoccoSF = -1;
        // Muon momentum smearing
        Double_t dMuonSmearingFactor = -1;
        // Efficiency SFs
        Float_t fMuonRecoSF = -1;
        Float_t fMuonIDSF = -1;
        Float_t fMuonIsoSF = -1;
        Float_t fMuonTrigSF = -1;
        // What muon is this?
        Bool_t bIsGlobal = false;
        Bool_t bIsPFcand = false;
        Bool_t bIsStandalone = false;
        Bool_t bIsTracker = false;
        Bool_t bIsHighPurity = false;
        // Muon IDs
        Bool_t bLooseId = false;
        Bool_t bMediumId = false;
        Bool_t bMediumPromptId = false;
        Bool_t bSoftId = false;
        Bool_t bTightId = false;
        Bool_t bTrkHighPtId = false;
        Bool_t bGlbHighPtId = false;
        // True if passed obj selection
        // Possible option of (T, L_fake, L_obj) :
        // (1, 0, 0) : Only pass tight obj sel -> This can't happen as tight obj sel muon is a subset of loose fake rate sel muon
        // (1, 1, 0) : Pass tight obj sel and loose fake rate sel (doesn't matter if it passes loose obj sel, set it as 0)
        // (0, 1, 0) : Fail tight obj sel but pass loose fake rate sel (doesn't matter if it passes loose obj sel, set it as 0)
        // (0, 0, 1) : Only pass loose obj sel
        // (0, 0, 0) : Fail all selections
        // -> Only accept (1, 0, 0) for nominal event selection
        // -> For measuring fake rate, and estimating fake bkg, allow all (1, 0, 0), (1, 1, 0) and (0, 1, 0)
        Bool_t bTightObjSel = false; // true if passes tight obj sel,
        Bool_t bLooseObjSel = false; // true if passes loose obj sel, false if passing tight obj sel (even if it passes loose obj sel, make two boolean orthogonal) 
        Bool_t bLooseFakeRateSel = false; // true if passes loose fake rate selection, also true even if passing tight obj selection
        // Matrix method
        Bool_t bIsLooseMuon_fakeRate = false;
        Bool_t bIsLnTMuon_fakeRate = false;
        Bool_t bIsTightMuon_fakeRate = false;

        // Gen part flavor
        UChar_t iGenPartFlav = 255; // 255 = null for UChar_t
        Int_t iGenPartIdx = -1;

    public :

        MuonHolder() {};
        ~MuonHolder() {};

        MuonHolder(const TLorentzVector& vec, Int_t idx, Int_t charge)
            : MuonOrgVec(vec), iMuonIdx(idx), iMuonCharge(charge)
        {};

        void SetIndex(Int_t idx) { iMuonIdx = idx; }
        void SetCharge(Int_t charge) { iMuonCharge = charge; }
        void SetNStations(Int_t nStations) { iNStations = nStations; }
        void SetTrackerLayers(Int_t trackerLayers) { iTrackerLayers = trackerLayers; }
        void SetDxy(Float_t dxy) { fDxy = dxy; }
        void SetIp3d(Float_t ip3d) { fIp3d = ip3d; }
        void SetSip3d(Float_t sip3d) { fSip3d = sip3d; }
        void SetDz(Float_t dz) { fDz = dz; }
        void SetPtErr(Float_t ptErr) { fPtErr = ptErr; }
        void SetPfRelIso03_all(Float_t iso) { fPfRelIso03_all = iso; }
        void SetPfRelIso03_chg(Float_t iso) { fPfRelIso03_chg = iso; }
        void SetPfRelIso04_all(Float_t iso) { fPfRelIso04_all = iso; }
        void SetTkRelIso(Float_t iso) { fTkRelIso = iso; }
        void SetPFAbsIso03_all(Float_t iso) { fPFAbsIso03_all = iso; }
        void SetPFAbsIso03_chg(Float_t iso) { fPFAbsIso03_chg = iso; }
        void SetPFAbsIso04_all(Float_t iso) { fPFAbsIso04_all = iso; }
        void SetTkAbsIso(Float_t iso) { fTkAbsIso = iso; }
        void SetTunePRelPt(Float_t pt) { fTunePRelPt = pt; }
        void SetRoccoSF(Double_t sf) { dMuonRoccoSF = sf; }
        // TODO: implement this later
        // void SetRoccoVec(const TLorentzVector& vec) { MuonRoccoVec = vec; }
        // void SetRoccoVec(Double_t px, Double_t py, Double_t pz, Double_t e) { MuonRoccoVec = TLorentzVector(px, py, pz, e); }
        // TODO: No need to hold both smeared 4vector and smearing factor. Choose one and remove the other.
        void SetMuonSmearingFactor(Double_t smearingFactor) { dMuonSmearingFactor = smearingFactor; }
        void SetMuonSmearedVec(const TLorentzVector& vec) { MuonSmearedVec = vec; }
        void SetMuonSmearedVec(Double_t px, Double_t py, Double_t pz, Double_t e) { MuonSmearedVec = TLorentzVector(px, py, pz, e); }
        void SetEfficiencySF(std::vector<double>& sf) { fMuonIDSF = sf[0]; fMuonIsoSF = sf[1]; fMuonTrigSF = sf[2]; }
        void SetRecoSF(Double_t sf) { fMuonRecoSF = sf; }
        void SetIDSF(Double_t sf) { fMuonIDSF = sf; }
        void SetIsoSF(Double_t sf) { fMuonIsoSF = sf; }
        void SetTrigSF(Double_t sf) { fMuonTrigSF = sf; }
        // Set high-purity flag
        void SetHighPurity(Bool_t isHighPurity) { bIsHighPurity = isHighPurity; }
        // Set high-pT cut-based ID, 1 = tracker high pT, 2 = global high pT, which includes tracker high pT, else both are false
        void SetMuonHighPtId(UChar_t id) { 
            bTrkHighPtId = (id == 1);   
            bGlbHighPtId = (id == 2); 
        }
        void SetMuonType(Bool_t isGlobal, Bool_t isPFcand, Bool_t isStandalone, Bool_t isTracker) {
            bIsGlobal = isGlobal; bIsPFcand = isPFcand; bIsStandalone = isStandalone; bIsTracker = isTracker;
        }
        void SetMuonID(Bool_t looseId, Bool_t mediumId, Bool_t mediumPromptId, Bool_t softId, Bool_t tightId, UChar_t highPtId) {
            bLooseId = looseId; bMediumId = mediumId; bMediumPromptId = mediumPromptId; bSoftId = softId; bTightId = tightId;
            SetMuonHighPtId(highPtId);
        }
        void SetMuonID(Bool_t looseId, Bool_t mediumId, Bool_t tightId, UChar_t highPtId) {
            bLooseId = looseId; bMediumId = mediumId; bTightId = tightId;
            SetMuonHighPtId(highPtId);
        }
        void SetObjSel(Bool_t tightObjSel, Bool_t looseObjSel) {
            bTightObjSel = tightObjSel; bLooseObjSel = looseObjSel;
        }
        void SetObjSel(Bool_t tightObjSel, Bool_t looseFakeRateSel, Bool_t looseObjSel) {
            bTightObjSel = tightObjSel; bLooseFakeRateSel = looseFakeRateSel; bLooseObjSel = looseObjSel;
        }
        void SetMuonFakeRate(Bool_t looseMuon_fakeRate, Bool_t lnTMuon_fakeRate, Bool_t tightMuon_fakeRate) {
            bIsLooseMuon_fakeRate = looseMuon_fakeRate; bIsLnTMuon_fakeRate = lnTMuon_fakeRate; bIsTightMuon_fakeRate = tightMuon_fakeRate;
        }
        // FIXME: replace this later
        void SetGenPartFlav(UChar_t genPartFlav) { iGenPartFlav = genPartFlav; }
        UChar_t GetGenPartFlav() { return iGenPartFlav; }
        void SetGenPartIdx(Int_t idx) { iGenPartIdx = idx; }
        Int_t GetGenPartIdx() { return iGenPartIdx; }
        // Object selection
        Bool_t DoTightObjSel(const YAML::Node& selNode);
        Bool_t DoLooseObjSel(const YAML::Node& selNode);

        // Muon fourvector
        const TLorentzVector& GetMuonOrgVec() { return MuonOrgVec; }
        const TLorentzVector& GetMuonOrgVec() const { return MuonOrgVec; }
        TLorentzVector GetSmearedMuonVec() { return MuonSmearedVec; }
        TLorentzVector GetSmearedMuonVec() const { return MuonSmearedVec; }
        TLorentzVector GetMuonRoccoVec() { return MuonRoccoVec; }
        TLorentzVector GetMuonRoccoVec() const { return MuonRoccoVec; }

        // Muon index
        Int_t GetIndex() { return iMuonIdx; }
        // Muon kinematics
        Double_t TunePPt() { return fTunePRelPt * MuonOrgVec.Pt(); } // This should not be used -> for high pT, org vec is already using TuneP pT, so calling this will cause double multiplication of tuneP factor
        Double_t P() { return MuonOrgVec.P(); } // Get momentum
        Double_t Pt() { return MuonOrgVec.Pt(); } // Get transverse momentum
        Double_t Eta() { return MuonOrgVec.Eta(); }
        Double_t Phi() { return MuonOrgVec.Phi(); }
        Double_t M() { return MuonOrgVec.M(); }
        Double_t E() { return MuonOrgVec.E(); }
        Int_t Charge() { return iMuonCharge; }
        // Muon HW infos
        Int_t GetNStations() { return iNStations; }
        Int_t GetTrackerLayers() { return iTrackerLayers; }
        Float_t GetDxy() { return fDxy; }
        Float_t GetIp3d() { return fIp3d; }
        Float_t GetSip3d() { return fSip3d; }
        Float_t GetDz() { return fDz; }
        Float_t GetPtErr() { return fPtErr; }
        // Isolation
        Float_t GetPfRelIso03_all() { return fPfRelIso03_all; }
        Float_t GetPfRelIso03_chg() { return fPfRelIso03_chg; }
        Float_t GetPfRelIso04_all() { return fPfRelIso04_all; }
        Float_t GetTkRelIso() { return fTkRelIso; }
        // Absolute isolation
        Float_t GetPFAbsIso03_all() { return fPFAbsIso03_all; }
        Float_t GetPFAbsIso03_chg() { return fPFAbsIso03_chg; }
        Float_t GetPFAbsIso04_all() { return fPFAbsIso04_all; }
        Float_t GetTkAbsIso() { return fTkAbsIso; }
        // Rochester correction
        Float_t GetRoccoSF() { return dMuonRoccoSF; }
        // Efficiency SFs
        Float_t GetRecoSF() { return fMuonRecoSF; }
        Float_t GetIDSF() { return fMuonIDSF; }
        Float_t GetIsoSF() { return fMuonIsoSF; }
        Float_t GetTrigSF() { return fMuonTrigSF; }
        // Muon type
        Bool_t IsGlobal() { return bIsGlobal; }
        Bool_t IsPFcand() { return bIsPFcand; }
        Bool_t IsStandalone() { return bIsStandalone; }
        Bool_t IsTracker() { return bIsTracker; }
        // High-purity flag
        Bool_t IsHighPurity() { return bIsHighPurity; }
        // Muon IDs
        Bool_t IsLooseId() { return bLooseId; }
        Bool_t IsMediumId() { return bMediumId; }
        Bool_t IsMediumPromptId() { return bMediumPromptId; }
        Bool_t IsSoftId() { return bSoftId; }
        Bool_t IsTightId() { return bTightId; }
        Bool_t IsTrkHighPtId() { return bTrkHighPtId; }
        Bool_t IsGlbHighPtId() { return bGlbHighPtId; }
        // Object selection
        Bool_t PassTightObjSel() { return bTightObjSel; }
        Bool_t PassLooseObjSel() { return bLooseObjSel; }
        Bool_t PassLooseFakeRateSel() { return bLooseFakeRateSel; }
        // Matrix method
        Bool_t IsFakeRateLooseMuon() { return bIsLooseMuon_fakeRate; }
        Bool_t IsFakeRateLnTMuon() { return bIsLnTMuon_fakeRate; }
        Bool_t IsFakeRateTightMuon() { return bIsTightMuon_fakeRate; }
};
// TODO: For safety, add a function to sort the muons by pT -> also, need to check if the order changes after applying any corrections
// Class of all muons in an event
// Muons will be stored in a vector of MuonHolder
class Muons {
    private :
        std::vector<MuonHolder> vMuonVec;
        Data* cData;
        // Flags for the class
        Bool_t bIsInit = false;
        Bool_t bDidObjSel = false;
        // Config: held at Muons level (applied during Init/DoObjSel)
        const Config* cCfg = nullptr;
        Bool_t bDidConfigInit = false;
        YAML::Node nTightSel;
        YAML::Node nLooseSel;

    public :
        Muons(Data* data, const Config* cfg = nullptr)
            : cData(data), cCfg(cfg)
        {};
        ~Muons() {};

        void Init();
        void Reset() {
            vMuonVec.clear();
            bIsInit = false;
            bDidObjSel = false;
        };
        void DoObjSel();

        std::vector<MuonHolder>& GetMuons();
        std::vector<MuonHolder> GetTightMuons();
        std::vector<MuonHolder> GetLooseMuons();
        std::vector<MuonHolder> GetFakeRateMuons();

        UInt_t GetNMuons() { return **(cData->nMuon); }
};

// This is for muon momentum smearing
class MuonSmearing {
    private :
        // is init?
        Bool_t bIsInit = false;

        // Smearing functions
        TF1* fMuonBarrelSmearingFunction = nullptr;
        TF1* fMuonEndcapSmearingFunction = nullptr;

        // Sigma values for smearing functions, used in Gaus function
        std::string sBarrel_sigma_2016APV = "0.0112 + 6.87e-5 * x -3.88e-8 * x^2 + 9.03e-12 * x^3";
        std::string sEndcap_sigma_2016APV = "0.013  + 6.93e-5 * x -3.46e-8 * x^2 + 7.72e-12 * x^3";
        std::string sBarrel_sigma_2016    = "0.0102 + 6.77e-5 * x -3.72e-8 * x^2 + 8.53e-12 * x^3";
        std::string sEndcap_sigma_2016    = "0.0129 + 6.48e-5 * x -3.04e-8 * x^2 + 6.63e-12 * x^3";
        std::string sBarrel_sigma_2017    = "0.0104 + 6.11e-5 * x -3.31e-8 * x^2 + 6.73e-12 * x^3";
        std::string sEndcap_sigma_2017    = "0.0121 + 5.92e-5 * x -2.61e-8 * x^2 + 5.11e-12 * x^3";
        std::string sBarrel_sigma_2018    = "0.0108 + 5.93e-5 * x -3.08e-8 * x^2 + 6.04e-12 * x^3";
        std::string sEndcap_sigma_2018    = "0.0136 + 5.47e-5 * x -2.3e-8 * x^2 + 4.66e-12 * x^3";

        // Era
        std::string sEra;

        // smearing factors
        Double_t dBarrel_factor_2016APV = -1.;
        Double_t dEndcap_factor_2016APV = -1.;
        Double_t dBarrel_factor_2016    = -1.;
        Double_t dEndcap_factor_2016    = -1.;
        Double_t dBarrel_factor_2017    = -1.;
        Double_t dEndcap_factor_2017    = 0.3202;
        Double_t dBarrel_factor_2018    = -1.;
        Double_t dEndcap_factor_2018    = 0.46;

    public :
        MuonSmearing(std::string era)
            : sEra(era)
        {};
        ~MuonSmearing() {
            // Clean up TF1 objects
            if (fMuonBarrelSmearingFunction) {
                delete fMuonBarrelSmearingFunction;
                fMuonBarrelSmearingFunction = nullptr;
            }
            if (fMuonEndcapSmearingFunction) {
                delete fMuonEndcapSmearingFunction;
                fMuonEndcapSmearingFunction = nullptr;
            }
        };

        void Init();
        void Reset() {
            // Properly delete existing TF1 objects before setting pointers to nullptr
            if (fMuonBarrelSmearingFunction) {
                delete fMuonBarrelSmearingFunction;
                fMuonBarrelSmearingFunction = nullptr;
            }
            if (fMuonEndcapSmearingFunction) {
                delete fMuonEndcapSmearingFunction;
                fMuonEndcapSmearingFunction = nullptr;
            }
            bIsInit = false;
        };

        void PrintInitInfo();

        TF1* GetMuonBarrelSmearingFunction() { return fMuonBarrelSmearingFunction; }
        TF1* GetMuonEndcapSmearingFunction() { return fMuonEndcapSmearingFunction; }
        Double_t GetBarrelFactor();
        Double_t GetEndcapFactor();
        Double_t GetBarrelSigma(Double_t muon_momentum);
        Double_t GetEndcapSigma(Double_t muon_momentum);
};

#endif