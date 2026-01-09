#ifndef DYanalyzer_h
#define DYanalyzer_h

// DYanalyzer classes
#include "Data.h"
#include "PU.h"
#include "EfficiencySF.h"
#include "RoccoR.h"
#include "GenPtc.h"
#include "Muon.h"
#include "Electron.h"
#include "MET.h"
#include "Jet.h"

// For correction
#include "correction.h"

// ROOT classes
#include "TRandom.h"
#include "TFile.h"
#include "TH1.h"
#include "TH2.h"

// C++ classes
#include <string>
#include <vector>
#include <iostream>
#include <stdexcept>
#include <regex>
#include <algorithm>
#include <iomanip>


class DYanalyzer {
    private :
        // Classes that will be created only once, at the beginning of the analysis
        Data* cData; // Class for loading Ntuple
        PU* cPU; // Class for loading PU files and calculating PU weights
        EfficiencySF* cEfficiencySF; // Class for loading efficiency SF files and calculating SFs
        RoccoR* cRochesterCorrection; // Class for loading Rochester correction file and applying correction

        // TODO: Update here
        // For correction
        std::shared_ptr<const correction::Correction> cReco_SF; // For Reco Eff SF
        std::shared_ptr<const correction::Correction> cID_SF; // For ID Eff SF
        std::shared_ptr<const correction::Correction> cISO_SF; // For ISO Eff SF
        std::shared_ptr<const correction::Correction> cTrig_SF; // For Trig Eff SF

        // Flags for the class
        std::string sInputFileList;
        std::string sEra;
        std::string sProcessName;
        std::string sRoccoFileName;
        std::string sHistName_ID;
        std::string sHistName_Iso;
        std::string sHistName_Trig;

        // TODO: Update here
        // For correction
        std::string sFileName_Reco;
        std::string sFileName_ID;
        std::string sFileName_Iso;
        std::string sFileName_Trig;
        std::string sTableName_Reco;
        std::string sTableName_ID;
        std::string sTableName_Iso;
        std::string sTableName_Trig;

        Bool_t bIsInit = false;

        Bool_t bIsMC = false;
        Bool_t bDoGenPatching = false;
        Bool_t bDoPUCorrection = false;
        Bool_t bDoL1PreFiringCorrection = false;
        Bool_t bDoRecoSF = false;
        Bool_t bDoIDSF = false;
        Bool_t bDoIsoSF = false;
        Bool_t bDoTrigSF = false;
        Bool_t bDoRocco = false; // TODO: No more used, but still need to be configurable
        // TODO: update this code to get argument to conntrol bDoMuonMCSmearing
        // Let this to be true always for now
        Bool_t bDoMuonMCSmearing = false;

        // Check process name and determine whether to perform Gen-lv patching
        Bool_t bIsInclusiveW = false;
        Bool_t bIsBoostedW = false;
        Bool_t bIsOffshellW = false;
        Bool_t bIsOffshellWToTauNu = false;

        // Default HT cut and W mass cut
        Double_t dHT_cut_high = 1e9; //Default to infinity
        Double_t dW_mass_cut_low = 0.;
        Double_t dW_mass_cut_high = 1e9; //Default to infinity

        Long64_t nTotalEvents = 0;

        Double_t dSumOfGenEvtWeight = 0;
        Double_t dSumOfGenEvtWeight_debug = 0;
        // To check sig/bkg event ratio per each event selection step
        Double_t dSumOfGenEvtWeight_trigger = 0;
        Double_t dSumOfGenEvtWeight_filter = 0;
        Double_t dSumOfGenEvtWeight_tightMuon = 0;
        Double_t dSumOfGenEvtWeight_looseVeto = 0;
        Double_t dSumOfGenEvtWeight_WMT200 = 0;
        Double_t dSumOfGenEvtWeight_WMT200To500 = 0;
        Double_t dSumOfGenEvtWeight_WMT500To1000 = 0;
        Double_t dSumOfGenEvtWeight_WMT1000To2000 = 0;
        Double_t dSumOfGenEvtWeight_WMT2000ToInf = 0;
        Double_t dSumOfGenEvtWeight_WMT200_BVeto = 0;

        // For W MT binning study
        Double_t aOptBinEdges[13] = {200., 250., 300., 350., 425., 500., 600., 750., 900., 1100., 1400., 2000., 5000.};

    public :
        // DYanalyzer( const std::string& inputFileList, const std::string& processName, const std::string& era,
        //             const std::string& HistName_ID, const std::string& HistName_Iso, const std::string& HistName_Trig,
        //             const std::string& RoccoFileName,
        //             Bool_t isMC, Bool_t doPUCorrection, Bool_t doL1PreFiringCorrection, Bool_t doRocco, Bool_t bDoIDSF, Bool_t bDoIsoSF, Bool_t bDoTrigSF)
        //     :   sInputFileList(inputFileList), sProcessName(processName), sEra(era), 
        //         sHistName_ID(HistName_ID), sHistName_Iso(HistName_Iso), sHistName_Trig(HistName_Trig),
        //         sRoccoFileName(RoccoFileName),
        //         bIsMC(isMC), bDoPUCorrection(doPUCorrection), bDoL1PreFiringCorrection(doL1PreFiringCorrection), bDoRocco(doRocco), bDoIDSF(bDoIDSF), bDoIsoSF(bDoIsoSF), bDoTrigSF(bDoTrigSF)
        // {};
        // TODO: Update rocoo, smearing part later, Update correction part
        DYanalyzer( const std::string& inputFileList, const std::string& processName, const std::string& era,
                    const std::string& FileName_Reco, const std::string& FileName_ID, const std::string& FileName_Iso, const std::string& FileName_Trig,
                    const std::string& TableName_Reco, const std::string& TableName_ID, const std::string& TableName_Iso, const std::string& TableName_Trig,
                    const std::string& RoccoFileName,
                    Bool_t isMC, Bool_t doPUCorrection, Bool_t doL1PreFiringCorrection, Bool_t bDoMuonMCSmearing, Bool_t bDoRecoSF, Bool_t bDoIDSF, Bool_t bDoIsoSF, Bool_t bDoTrigSF)
            :   sInputFileList(inputFileList), sProcessName(processName), sEra(era), 
                sFileName_Reco(FileName_Reco), sFileName_ID(FileName_ID), sFileName_Iso(FileName_Iso), sFileName_Trig(FileName_Trig),
                sTableName_Reco(TableName_Reco), sTableName_ID(TableName_ID), sTableName_Iso(TableName_Iso), sTableName_Trig(TableName_Trig),
                sRoccoFileName(RoccoFileName),
                bIsMC(isMC), bDoPUCorrection(doPUCorrection), bDoL1PreFiringCorrection(doL1PreFiringCorrection), bDoMuonMCSmearing(bDoMuonMCSmearing), bDoRecoSF(bDoRecoSF), bDoIDSF(bDoIDSF), bDoIsoSF(bDoIsoSF), bDoTrigSF(bDoTrigSF),
                // Initialize all pointers to nullptr
                cData(nullptr), cPU(nullptr), cEfficiencySF(nullptr), cRochesterCorrection(nullptr)
        {};
        virtual ~DYanalyzer();

        // Initialize classes
        void Init();
        // Clear all pointers
        void Clear();
        // Declare histograms
        void DeclareHistograms();
        // Run event loop
        void Analyze();
        void TestAnalyze();
        // FIXME: Remove this, don't need in this branch
        // TODO: Create new branch for Z peak mass study
        void Analyze_Z() {};
        // Print initialization information
        void PrintInitInfo();
        // Check process name and determine whether to perform Gen-lv patching
        void CheckGenPatching();
        // Simple utility to print progress
        void PrintProgress(const int currentStep);
        // Write histograms to file
        void WriteHistograms(TFile* f_output);

        // Getters
        Bool_t IsMC() {return bIsMC;}
        Bool_t DoPUCorrection() {return bDoPUCorrection;}
        Bool_t DoL1PreFiringCorrection() {return bDoL1PreFiringCorrection;}
        Bool_t DoRecoSF() {return bDoRecoSF;}
        Bool_t DoIDSF() {return bDoIDSF;}
        Bool_t DoIsoSF() {return bDoIsoSF;}
        Bool_t DoTrigSF() {return bDoTrigSF;}
        Bool_t DoRocco() {return bDoRocco;}
        Bool_t DoGenPatching() {return bDoGenPatching;}
        Bool_t DoMuonMCSmearing() {return bDoMuonMCSmearing;}

        Bool_t IsInclusiveW() {return bIsInclusiveW;}
        Bool_t IsBoostedW() {return bIsBoostedW;}
        Bool_t IsOffshellW() {return bIsOffshellW;}
        Bool_t IsOffshellWToTauNu() {return bIsOffshellWToTauNu;}

        Double_t GetHT_cut_high() {return dHT_cut_high;}
        Double_t GetW_mass_cut_high() {return dW_mass_cut_high;}

        Long64_t GetTotalEvents() {return nTotalEvents;}
        Double_t GetSumOfGenEvtWeight() {return dSumOfGenEvtWeight;}
        Double_t GetSumOfGenEvtWeight_trigger() {return dSumOfGenEvtWeight_trigger;}
        Double_t GetSumOfGenEvtWeight_filter() {return dSumOfGenEvtWeight_filter;}
        Double_t GetSumOfGenEvtWeight_tightMuon() {return dSumOfGenEvtWeight_tightMuon;}
        Double_t GetSumOfGenEvtWeight_looseVeto() {return dSumOfGenEvtWeight_looseVeto;}
        Double_t GetSumOfGenEvtWeight_WMT200() {return dSumOfGenEvtWeight_WMT200;}
        Double_t GetSumOfGenEvtWeight_WMT200_BVeto() {return dSumOfGenEvtWeight_WMT200_BVeto;}

        // TODO: Add W pT dependent k-factor here!
        // TODO: Update k factor initialization part later, should be done in Init()
        // Also k factor file path should be configurable
        Double_t GetWpTDependentKFactor(Double_t dW_pT);
        std::string sKFactorFilePath;
        TFile* file_kfactor;
        TH1D* hevj_pTV_K_NNLO;
        void InitKFactor(std::string path) {sKFactorFilePath = path;}

        // Getters for classes
        Data& GetData() {return *cData;}
        PU& GetPU() {return *cPU;}
        EfficiencySF& GetEffSF() {return *cEfficiencySF;}
        RoccoR& GetRocco() {return *cRochesterCorrection;}

        // Setters
        void SetDoPUCorrection(Bool_t doPUCorrection) {bDoPUCorrection = doPUCorrection;}
        void SetDoL1PreFiringCorrection(Bool_t doL1PreFiringCorrection) {bDoL1PreFiringCorrection = doL1PreFiringCorrection;}
        void SetDoIDSF(Bool_t doIDSF) {bDoIDSF = doIDSF;}
        void SetDoRecoSF(Bool_t doRecoSF) {bDoRecoSF = doRecoSF;}
        void SetDoIsoSF(Bool_t doIsoSF) {bDoIsoSF = doIsoSF;}
        void SetDoTrigSF(Bool_t doTrigSF) {bDoTrigSF = doTrigSF;}
        void SetDoRocco(Bool_t doRocco) {bDoRocco = doRocco;}
        void SetDoMuonMCSmearing(Bool_t doMuonMCSmearing) {bDoMuonMCSmearing = doMuonMCSmearing;}
        void SetDoGenPatching(Bool_t doGenPatching) {bDoGenPatching = doGenPatching;}

        ////////////////////////////////////////////////////////////
        //////////////////////// Histograms ////////////////////////
        ////////////////////////////////////////////////////////////

        ////////////////////////////////////////////////////////////
        // GenLevel event weights, before and after each correction
        ////////////////////////////////////////////////////////////
        TH1D* hGenEvtWeight;
        TH1D* hGenEvtWeight_trigger;
        TH1D* hGenEvtWeight_filter;
        TH1D* hGenEvtWeight_tightMuon;
        TH1D* hGenEvtWeight_looseVeto;
        TH1D* hGenEvtWeight_WMT200;

        TH1D* hGenEvtWeight_WMT200To500;
        TH1D* hGenEvtWeight_WMT500To1000;
        TH1D* hGenEvtWeight_WMT1000To2000;
        TH1D* hGenEvtWeight_WMT2000ToInf;
        TH1D* hGenEvtWeight_WMT200_BVeto;
        ////////////////////////////////////////////////////////////
        // Before event selection
        ////////////////////////////////////////////////////////////

        // GenLevel Object histograms
        TH1D* hGen_Muon_pT;
        TH1D* hGen_Muon_phi;
        TH1D* hGen_Muon_eta;

        TH1D* hGen_Nu_pT;
        TH1D* hGen_Nu_phi;
        TH1D* hGen_Nu_eta;

        TH1D* hGen_MET_phi;
        TH1D* hGen_MET_pT;

        // For GenLevel W decaying to muon and neutrino
        TH1D* hGen_WToMuNu_pT;
        TH1D* hGen_WToMuNu_eta;
        TH1D* hGen_WToMuNu_phi;
        TH1D* hGen_WToMuNu_mass;
        TH1D* hGen_WToMuNu_MT;

        // For GenLevel inclusive decaying W
        TH1D* hGen_W_pT;
        TH1D* hGen_W_eta;
        TH1D* hGen_W_phi;
        TH1D* hGen_W_mass;
        TH1D* hGen_W_MT;

        // For LHE HT
        TH1D* hLHE_HT;

        // Object histograms
        TH1D* hMuon_pT;
        TH1D* hMuon_phi;
        TH1D* hMuon_eta;
        TH1D* hMuon_mass;
        TH1D* hMuon_genPartFlav;
        TH1D* hMuon_trkIso;
        TH1D* hMuon_pfIso;

        TH1D* hMET_phi;
        TH1D* hMET_pT;
        TH1D* hMET_sumET;

        TH1D* hPFMET_phi;
        TH1D* hPFMET_pT;
        TH1D* hPFMET_sumET;

        TH1D* hPFMET_corr_phi;
        TH1D* hPFMET_corr_pT;
        TH1D* hPFMET_corr_sumET;

        TH1D* hResoDeepMET_phi;
        TH1D* hResoDeepMET_pT;

        TH1D* hRespDeepMET_phi;
        TH1D* hRespDeepMET_pT;

        // Balance between muon and MET
        TH1D* hPt_Mu_over_MET;

        // Reconstructed W histograms
        TH1D* hDeltaPhi_Mu_MET;
        TH1D* hW_MT;

        TH1D* hDeltaPhi_Mu_PFMET;
        TH1D* hW_MT_PFMET;

        TH1D* hDeltaPhi_Mu_PFMET_corr;
        TH1D* hW_MT_PFMET_corr;

        TH1D* hDeltaPhi_Mu_ResoDeepMET;
        TH1D* hW_MT_ResoDeepMET;

        TH1D* hDeltaPhi_Mu_RespDeepMET;
        TH1D* hW_MT_RespDeepMET;

        // For NPV, NPU, NTrueInt before event selection
        // For NTrueInt -> Only present in MC
        TH1D* hNPV;
        TH1D* hNPU;
        TH1D* hNTrueInt;

        // Jet-related histograms
        TH1D* hNJet;
        TH1D* hNBJet;
        TH1D* hJet_btagDeepFlavB;
        TH1D* hLeadingJet_pT;
        TH1D* hLeadingJet_phi;
        TH1D* hLeadingJet_eta;
        TH1D* hLeadingJet_mass;
        TH1D* hLeadingBJet_pT;
        TH1D* hLeadingBJet_phi;
        TH1D* hLeadingBJet_eta;
        TH1D* hLeadingBJet_mass;

        ////////////////////////////////////////////////////////////
        // After event selection (no W mass cut)
        ////////////////////////////////////////////////////////////

        // GenLevel Object histograms
        TH1D* hGen_Muon_pT_after;
        TH1D* hGen_Muon_phi_after;
        TH1D* hGen_Muon_eta_after;

        TH1D* hGen_Nu_pT_after;
        TH1D* hGen_Nu_phi_after;
        TH1D* hGen_Nu_eta_after;

        TH1D* hGen_MET_phi_after;
        TH1D* hGen_MET_pT_after;

        // For GenLevel W decaying to muon and neutrino
        TH1D* hGen_WToMuNu_pT_after;
        TH1D* hGen_WToMuNu_eta_after;
        TH1D* hGen_WToMuNu_phi_after;
        TH1D* hGen_WToMuNu_mass_after;
        TH1D* hGen_WToMuNu_MT_after;

        // For GenLevel inclusive decaying W
        // This cannot exist because after event selection, muon filtering is already done
        TH1D* hGen_W_pT_after;
        TH1D* hGen_W_eta_after;
        TH1D* hGen_W_phi_after;
        TH1D* hGen_W_mass_after;
        TH1D* hGen_W_MT_after;

        // For LHE HT
        TH1D* hLHE_HT_after;

        // GenLevel Object histograms (W mass > 200 GeV cut)
        TH1D* hGen_Muon_pT_after_Wmass200;
        TH1D* hGen_Muon_phi_after_Wmass200;
        TH1D* hGen_Muon_eta_after_Wmass200;

        TH1D* hGen_Nu_pT_after_Wmass200;
        TH1D* hGen_Nu_phi_after_Wmass200;
        TH1D* hGen_Nu_eta_after_Wmass200;

        TH1D* hGen_MET_phi_after_Wmass200;
        TH1D* hGen_MET_pT_after_Wmass200;

        // For GenLevel W decaying to muon and neutrino
        TH1D* hGen_WToMuNu_pT_after_Wmass200;
        TH1D* hGen_WToMuNu_eta_after_Wmass200;
        TH1D* hGen_WToMuNu_phi_after_Wmass200;
        TH1D* hGen_WToMuNu_mass_after_Wmass200;
        TH1D* hGen_WToMuNu_MT_after_Wmass200;

        // For GenLevel inclusive decaying W
        TH1D* hGen_W_pT_after_Wmass200;
        TH1D* hGen_W_eta_after_Wmass200;
        TH1D* hGen_W_phi_after_Wmass200;
        TH1D* hGen_W_mass_after_Wmass200;
        TH1D* hGen_W_MT_after_Wmass200;

        // For LHE HT
        TH1D* hLHE_HT_after_Wmass200;

        // For W MT resolution study
        TH1D* hW_MT_GenMuon_GenMET_after; // GenMuon + GenMET
        TH1D* hW_MT_Resolution_after; // Inclusive W MT resolution, W_MT - W_MT_GenMuon_GenMET / W_MT_GenMuon_GenMET
        TH1D* hW_MT_Resolution_GenMuon_GenMET_200_after; // MT(GenMuon, GenMET) < 200 GeV
        TH1D* hW_MT_Resolution_GenMuon_GenMET_500_after; // 200 GeV < MT(GenMuon, GenMET) < 500 GeV
        TH1D* hW_MT_Resolution_GenMuon_GenMET_1000_after; // 500 GeV < MT(GenMuon, GenMET) < 1000 GeV
        TH1D* hW_MT_Resolution_GenMuon_GenMET_2000_after; // 1000 GeV < MT(GenMuon, GenMET) < 2000 GeV  
        TH1D* hW_MT_Resolution_GenMuon_GenMET_3000_after; // 2000 GeV < MT(GenMuon, GenMET) < 3000 GeV  
        TH1D* hW_MT_Resolution_GenMuon_GenMET_4000_after; // 3000 GeV < MT(GenMuon, GenMET) < 4000 GeV
        TH1D* hW_MT_Resolution_GenMuon_GenMET_Inf_after; // MT(GenMuon, GenMET) > 4000 GeV
        // For MET resolution study
        TH1D* hMET_resolution_after;
        TH1D* hMET_resolution_200_after;
        TH1D* hMET_resolution_500_after;
        TH1D* hMET_resolution_1000_after;
        TH1D* hMET_resolution_2000_after;
        TH1D* hMET_resolution_3000_after;
        TH1D* hMET_resolution_4000_after;
        TH1D* hMET_resolution_Inf_after;

        // Object histograms
        TH1D* hMuon_pT_after;
        TH1D* hMuon_pT_after_40GeVBin;
        TH1D* hMuon_pT_after_80GeVBin;
        TH1D* hMuon_phi_after;
        TH1D* hMuon_eta_after;
        TH1D* hMuon_mass_after;
        TH1D* hMuon_nStations_after;
        TH1D* hMuon_nTrackerLayers_after;
        TH1D* hMuon_dxy_after;
        TH1D* hMuon_dz_after;
        TH1D* hMuon_ptUncertainty_after;
        TH1D* hMuon_genPartFlav_after;
        TH1D* hMuon_trkIso_after;
        TH1D* hMuon_pfIso_after;

        TH1D* hMET_phi_after;
        TH1D* hMET_pT_after;
        TH1D* hMET_pT_after_40GeVBin;
        TH1D* hMET_pT_after_80GeVBin;
        TH1D* hMET_sumET_after;

        TH1D* hPFMET_phi_after;
        TH1D* hPFMET_pT_after;
        TH1D* hPFMET_pT_after_40GeVBin;
        TH1D* hPFMET_pT_after_80GeVBin;
        TH1D* hPFMET_sumET_after;

        TH1D* hPFMET_corr_phi_after;
        TH1D* hPFMET_corr_pT_after;
        TH1D* hPFMET_corr_pT_after_40GeVBin;
        TH1D* hPFMET_corr_pT_after_80GeVBin;
        TH1D* hPFMET_corr_sumET_after;

        TH1D* hResoDeepMET_phi_after;
        TH1D* hResoDeepMET_pT_after;
        TH1D* hResoDeepMET_pT_after_40GeVBin;
        TH1D* hResoDeepMET_pT_after_80GeVBin;

        TH1D* hRespDeepMET_phi_after;
        TH1D* hRespDeepMET_pT_after;
        TH1D* hRespDeepMET_pT_after_40GeVBin;
        TH1D* hRespDeepMET_pT_after_80GeVBin;

        // Balance between muon and MET
        TH1D* hPt_Mu_over_MET_after;
        TH1D* hPt_Mu_over_PFMET_after;
        TH1D* hPt_Mu_over_PFMET_corr_after;
        TH1D* hPt_Mu_over_ResoDeepMET_after;
        TH1D* hPt_Mu_over_RespDeepMET_after;

        // Reconstructed W histograms
        TH1D* hDeltaPhi_Mu_MET_after;
        TH1D* hW_MT_after;
        TH1D* hW_MT_after_40GeVBin;
        TH1D* hW_MT_after_80GeVBin;

        TH1D* hDeltaPhi_Mu_PFMET_after;
        TH1D* hW_MT_PFMET_after;
        TH1D* hW_MT_PFMET_after_40GeVBin;
        TH1D* hW_MT_PFMET_after_80GeVBin;

        TH1D* hDeltaPhi_Mu_PFMET_corr_after;
        TH1D* hW_MT_PFMET_corr_after;
        TH1D* hW_MT_PFMET_corr_after_40GeVBin;
        TH1D* hW_MT_PFMET_corr_after_80GeVBin;

        TH1D* hDeltaPhi_Mu_ResoDeepMET_after;
        TH1D* hW_MT_ResoDeepMET_after;
        TH1D* hW_MT_ResoDeepMET_after_40GeVBin;
        TH1D* hW_MT_ResoDeepMET_after_80GeVBin;

        TH1D* hDeltaPhi_Mu_RespDeepMET_after;
        TH1D* hW_MT_RespDeepMET_after;
        TH1D* hW_MT_RespDeepMET_after_40GeVBin;
        TH1D* hW_MT_RespDeepMET_after_80GeVBin;

        // For NPV, NPU, NTrueInt before event selection
        // For NTrueInt -> Only present in MC
        TH1D* hNPV_after;
        TH1D* hNPU_after;
        TH1D* hNTrueInt_after;

        // muon pT-binned distributions
        // eta
        TH1D* hMuon_eta_after_pT53To100;
        TH1D* hMuon_eta_after_pT100To200;
        TH1D* hMuon_eta_after_pT200To400;
        TH1D* hMuon_eta_after_pT400ToInf;
        // phi
        TH1D* hMuon_phi_after_pT53To100;
        TH1D* hMuon_phi_after_pT100To200;
        TH1D* hMuon_phi_after_pT200To400;
        TH1D* hMuon_phi_after_pT400ToInf;
        // nStations
        TH1D* hMuon_nStations_after_pT53To100;
        TH1D* hMuon_nStations_after_pT100To200;
        TH1D* hMuon_nStations_after_pT200To400;
        TH1D* hMuon_nStations_after_pT400ToInf;
        // nTrackerLayers
        TH1D* hMuon_nTrackerLayers_after_pT53To100;
        TH1D* hMuon_nTrackerLayers_after_pT100To200;
        TH1D* hMuon_nTrackerLayers_after_pT200To400;
        TH1D* hMuon_nTrackerLayers_after_pT400ToInf;
        // ptUncertainty
        TH1D* hMuon_ptUncertainty_after_pT53To100;
        TH1D* hMuon_ptUncertainty_after_pT100To200;
        TH1D* hMuon_ptUncertainty_after_pT200To400;
        TH1D* hMuon_ptUncertainty_after_pT400ToInf;
        // pT over MET
        TH1D* hPt_Mu_over_MET_after_pT53To100;
        TH1D* hPt_Mu_over_MET_after_pT100To200;
        TH1D* hPt_Mu_over_MET_after_pT200To400;
        TH1D* hPt_Mu_over_MET_after_pT400ToInf;
        // DeltaPhi(Mu, MET)
        TH1D* hDeltaPhi_Mu_MET_after_pT53To100;
        TH1D* hDeltaPhi_Mu_MET_after_pT100To200;
        TH1D* hDeltaPhi_Mu_MET_after_pT200To400;
        TH1D* hDeltaPhi_Mu_MET_after_pT400ToInf;
        // genPartFlav
        TH1D* hMuon_genPartFlav_after_pT53To100;
        TH1D* hMuon_genPartFlav_after_pT100To200;
        TH1D* hMuon_genPartFlav_after_pT200To400;
        TH1D* hMuon_genPartFlav_after_pT400ToInf;
        // trkIso
        TH1D* hMuon_trkIso_after_pT53To100;
        TH1D* hMuon_trkIso_after_pT100To200;
        TH1D* hMuon_trkIso_after_pT200To400;
        TH1D* hMuon_trkIso_after_pT400ToInf;
        // pfIso
        TH1D* hMuon_pfIso_after_pT53To100;
        TH1D* hMuon_pfIso_after_pT100To200;
        TH1D* hMuon_pfIso_after_pT200To400;
        TH1D* hMuon_pfIso_after_pT400ToInf;

        ////////////////////////////////////////////////////////////
        // After event selection (W mass > 200 GeV cut)
        ////////////////////////////////////////////////////////////

        // For W MT resolution study
        TH1D* hW_MT_GenMuon_GenMET_after_Wmass200; // GenMuon + GenMET
        TH1D* hW_MT_Resolution_after_Wmass200; // Inclusive W MT resolution, W_MT - W_MT_GenMuon_GenMET / W_MT_GenMuon_GenMET
        TH1D* hW_MT_Resolution_GenMuon_GenMET_200_after_Wmass200; // MT(GenMuon, GenMET) < 200 GeV
        TH1D* hW_MT_Resolution_GenMuon_GenMET_500_after_Wmass200; // 200 GeV < MT(GenMuon, GenMET) < 500 GeV
        TH1D* hW_MT_Resolution_GenMuon_GenMET_1000_after_Wmass200; // 500 GeV < MT(GenMuon, GenMET) < 1000 GeV
        TH1D* hW_MT_Resolution_GenMuon_GenMET_2000_after_Wmass200; // 1000 GeV < MT(GenMuon, GenMET) < 2000 GeV  
        TH1D* hW_MT_Resolution_GenMuon_GenMET_3000_after_Wmass200; // 2000 GeV < MT(GenMuon, GenMET) < 3000 GeV  
        TH1D* hW_MT_Resolution_GenMuon_GenMET_4000_after_Wmass200; // 3000 GeV < MT(GenMuon, GenMET) < 4000 GeV
        TH1D* hW_MT_Resolution_GenMuon_GenMET_Inf_after_Wmass200; // MT(GenMuon, GenMET) > 4000 GeV
        // For MET resolution study
        TH1D* hMET_resolution_after_Wmass200;
        TH1D* hMET_resolution_200_after_Wmass200;
        TH1D* hMET_resolution_500_after_Wmass200;
        TH1D* hMET_resolution_1000_after_Wmass200;
        TH1D* hMET_resolution_2000_after_Wmass200;
        TH1D* hMET_resolution_3000_after_Wmass200;
        TH1D* hMET_resolution_4000_after_Wmass200;
        TH1D* hMET_resolution_Inf_after_Wmass200;

        // Object histograms
        // Muon study
        // Inclusive eta range (|eta| < 2.4)
        TH1D* hMuon_pT_after_Wmass200;
        TH1D* hMuon_pT_after_Wmass200_40GeVBin;
        TH1D* hMuon_pT_after_Wmass200_80GeVBin;
        TH1D* hMuon_phi_after_Wmass200;
        TH1D* hMuon_eta_after_Wmass200;
        TH1D* hMuon_mass_after_Wmass200;
        TH1D* hMuon_nStations_after_Wmass200;
        TH1D* hMuon_nTrackerLayers_after_Wmass200;
        TH1D* hMuon_dxy_after_Wmass200;
        TH1D* hMuon_dz_after_Wmass200;
        TH1D* hMuon_ptUncertainty_after_Wmass200;
        TH1D* hMuon_genPartFlav_after_Wmass200;
        TH1D* hMuon_trkIso_after_Wmass200;
        TH1D* hMuon_pfIso_after_Wmass200;
        // Muon plots for barrel region (|eta| < 0.9)
        TH1D* hMuon_pT_after_Wmass200_barrel;
        TH1D* hMuon_pT_after_Wmass200_40GeVBin_barrel;
        TH1D* hMuon_pT_after_Wmass200_80GeVBin_barrel;
        TH1D* hMuon_phi_after_Wmass200_barrel;
        TH1D* hMuon_eta_after_Wmass200_barrel;
        TH1D* hMuon_mass_after_Wmass200_barrel;
        TH1D* hMuon_nStations_after_Wmass200_barrel;
        TH1D* hMuon_nTrackerLayers_after_Wmass200_barrel;
        TH1D* hMuon_dxy_after_Wmass200_barrel;
        TH1D* hMuon_dz_after_Wmass200_barrel;
        TH1D* hMuon_ptUncertainty_after_Wmass200_barrel;
        TH1D* hPt_Mu_over_MET_after_Wmass200_barrel;
        TH1D* hDeltaPhi_Mu_MET_after_Wmass200_barrel;
        TH1D* hMuon_genPartFlav_after_Wmass200_barrel;
        TH1D* hMuon_trkIso_after_Wmass200_barrel;
        TH1D* hMuon_pfIso_after_Wmass200_barrel;
        // Muon plots for overlap region (0.9 < |eta| < 1.2)
        TH1D* hMuon_pT_after_Wmass200_overlap;
        TH1D* hMuon_pT_after_Wmass200_40GeVBin_overlap;
        TH1D* hMuon_pT_after_Wmass200_80GeVBin_overlap;
        TH1D* hMuon_phi_after_Wmass200_overlap;
        TH1D* hMuon_eta_after_Wmass200_overlap;
        TH1D* hMuon_mass_after_Wmass200_overlap;
        TH1D* hMuon_nStations_after_Wmass200_overlap;
        TH1D* hMuon_nTrackerLayers_after_Wmass200_overlap;
        TH1D* hMuon_dxy_after_Wmass200_overlap;
        TH1D* hMuon_dz_after_Wmass200_overlap;
        TH1D* hMuon_ptUncertainty_after_Wmass200_overlap;
        TH1D* hPt_Mu_over_MET_after_Wmass200_overlap;
        TH1D* hDeltaPhi_Mu_MET_after_Wmass200_overlap;
        TH1D* hMuon_genPartFlav_after_Wmass200_overlap;
        TH1D* hMuon_trkIso_after_Wmass200_overlap;
        TH1D* hMuon_pfIso_after_Wmass200_overlap;
        // Muon plots for endcap region (1.2 < |eta| < 2.4)
        TH1D* hMuon_pT_after_Wmass200_endcap;
        TH1D* hMuon_pT_after_Wmass200_40GeVBin_endcap;
        TH1D* hMuon_pT_after_Wmass200_80GeVBin_endcap;
        TH1D* hMuon_phi_after_Wmass200_endcap;
        TH1D* hMuon_eta_after_Wmass200_endcap;
        TH1D* hMuon_mass_after_Wmass200_endcap;
        TH1D* hMuon_nStations_after_Wmass200_endcap;
        TH1D* hMuon_nTrackerLayers_after_Wmass200_endcap;
        TH1D* hMuon_dxy_after_Wmass200_endcap;
        TH1D* hMuon_dz_after_Wmass200_endcap;
        TH1D* hMuon_ptUncertainty_after_Wmass200_endcap;
        TH1D* hPt_Mu_over_MET_after_Wmass200_endcap;
        TH1D* hDeltaPhi_Mu_MET_after_Wmass200_endcap;
        TH1D* hMuon_genPartFlav_after_Wmass200_endcap;
        TH1D* hMuon_trkIso_after_Wmass200_endcap;
        TH1D* hMuon_pfIso_after_Wmass200_endcap;
        // Muon plots over forward region (2.0 < |eta| < 2.4)
        TH1D* hMuon_pT_after_Wmass200_forward;
        TH1D* hMuon_pT_after_Wmass200_40GeVBin_forward;
        TH1D* hMuon_pT_after_Wmass200_80GeVBin_forward;
        TH1D* hMuon_phi_after_Wmass200_forward;
        TH1D* hMuon_eta_after_Wmass200_forward;
        TH1D* hMuon_mass_after_Wmass200_forward;
        TH1D* hMuon_nStations_after_Wmass200_forward;
        TH1D* hMuon_nTrackerLayers_after_Wmass200_forward;
        TH1D* hMuon_dxy_after_Wmass200_forward;
        TH1D* hMuon_dz_after_Wmass200_forward;
        TH1D* hMuon_ptUncertainty_after_Wmass200_forward;
        TH1D* hPt_Mu_over_MET_after_Wmass200_forward;
        TH1D* hDeltaPhi_Mu_MET_after_Wmass200_forward;
        TH1D* hMuon_genPartFlav_after_Wmass200_forward;
        TH1D* hMuon_trkIso_after_Wmass200_forward;
        TH1D* hMuon_pfIso_after_Wmass200_forward;
        // 2D hist, inclusive eta range (|eta| < 2.4)
        TH2D* hMET_pT_Muon_eta_after_Wmass200;
        TH2D* hMuon_pT_phi_after_Wmass200;
        TH2D* hMuon_pT_eta_after_Wmass200;
        TH2D* hMuon_pT_nStations_after_Wmass200;
        TH2D* hMuon_pT_nTrackerLayers_after_Wmass200;
        TH2D* hMuon_pT_dxy_after_Wmass200;
        TH2D* hMuon_pT_dz_after_Wmass200;
        TH2D* hMuon_pT_ptUncertainty_after_Wmass200;

        // Isolation study - overall eta range (|eta| < 2.4)
        TH2D* hMuon_pT_PFRelIso04_all_after_Wmass200;
        TH2D* hMuon_pT_TkRelIso_after_Wmass200;
        TH2D* hMuon_pT_PFAbsIso04_all_after_Wmass200;
        TH2D* hMuon_pT_TkAbsIso_after_Wmass200;
        // Isolation study - barrel region (|eta| < 0.9)
        TH2D* hMuon_pT_PFRelIso04_all_after_Wmass200_barrel;
        TH2D* hMuon_pT_TkRelIso_after_Wmass200_barrel;
        TH2D* hMuon_pT_PFAbsIso04_all_after_Wmass200_barrel;
        TH2D* hMuon_pT_TkAbsIso_after_Wmass200_barrel;
        // Isolation study - overlap region (0.9 < |eta| < 1.2)
        TH2D* hMuon_pT_PFRelIso04_all_after_Wmass200_overlap;
        TH2D* hMuon_pT_TkRelIso_after_Wmass200_overlap;
        TH2D* hMuon_pT_PFAbsIso04_all_after_Wmass200_overlap;
        TH2D* hMuon_pT_TkAbsIso_after_Wmass200_overlap;
        // Isolation study - endcap region (1.2 < |eta| < 2.4)
        TH2D* hMuon_pT_PFRelIso04_all_after_Wmass200_endcap;
        TH2D* hMuon_pT_TkRelIso_after_Wmass200_endcap;
        TH2D* hMuon_pT_PFAbsIso04_all_after_Wmass200_endcap;
        TH2D* hMuon_pT_TkAbsIso_after_Wmass200_endcap;
        // Isolation study - forward region (2.0 < |eta| < 2.4)
        TH2D* hMuon_pT_PFRelIso04_all_after_Wmass200_forward;
        TH2D* hMuon_pT_TkRelIso_after_Wmass200_forward;
        TH2D* hMuon_pT_PFAbsIso04_all_after_Wmass200_forward;
        TH2D* hMuon_pT_TkAbsIso_after_Wmass200_forward;

        // muon pT-binned distributions
        // eta
        TH1D* hMuon_eta_after_Wmass200_pT53To100;
        TH1D* hMuon_eta_after_Wmass200_pT100To200;
        TH1D* hMuon_eta_after_Wmass200_pT200To400;
        TH1D* hMuon_eta_after_Wmass200_pT400ToInf;
        // phi
        TH1D* hMuon_phi_after_Wmass200_pT53To100;
        TH1D* hMuon_phi_after_Wmass200_pT100To200;
        TH1D* hMuon_phi_after_Wmass200_pT200To400;
        TH1D* hMuon_phi_after_Wmass200_pT400ToInf;
        // nStations
        TH1D* hMuon_nStations_after_Wmass200_pT53To100;
        TH1D* hMuon_nStations_after_Wmass200_pT100To200;
        TH1D* hMuon_nStations_after_Wmass200_pT200To400;
        TH1D* hMuon_nStations_after_Wmass200_pT400ToInf;
        // nTrackerLayers
        TH1D* hMuon_nTrackerLayers_after_Wmass200_pT53To100;
        TH1D* hMuon_nTrackerLayers_after_Wmass200_pT100To200;
        TH1D* hMuon_nTrackerLayers_after_Wmass200_pT200To400;
        TH1D* hMuon_nTrackerLayers_after_Wmass200_pT400ToInf;
        // ptUncertainty
        TH1D* hMuon_ptUncertainty_after_Wmass200_pT53To100;
        TH1D* hMuon_ptUncertainty_after_Wmass200_pT100To200;
        TH1D* hMuon_ptUncertainty_after_Wmass200_pT200To400;
        TH1D* hMuon_ptUncertainty_after_Wmass200_pT400ToInf;
        // pT over MET
        TH1D* hPt_Mu_over_MET_after_Wmass200_pT53To100;
        TH1D* hPt_Mu_over_MET_after_Wmass200_pT100To200;
        TH1D* hPt_Mu_over_MET_after_Wmass200_pT200To400;
        TH1D* hPt_Mu_over_MET_after_Wmass200_pT400ToInf;
        // DeltaPhi(Mu, MET)
        TH1D* hDeltaPhi_Mu_MET_after_Wmass200_pT53To100;
        TH1D* hDeltaPhi_Mu_MET_after_Wmass200_pT100To200;
        TH1D* hDeltaPhi_Mu_MET_after_Wmass200_pT200To400;
        TH1D* hDeltaPhi_Mu_MET_after_Wmass200_pT400ToInf;
        // genPartFlav
        TH1D* hMuon_genPartFlav_after_Wmass200_pT53To100;
        TH1D* hMuon_genPartFlav_after_Wmass200_pT100To200;
        TH1D* hMuon_genPartFlav_after_Wmass200_pT200To400;
        TH1D* hMuon_genPartFlav_after_Wmass200_pT400ToInf;
        // trkIso
        TH1D* hMuon_trkIso_after_Wmass200_pT53To100;
        TH1D* hMuon_trkIso_after_Wmass200_pT100To200;
        TH1D* hMuon_trkIso_after_Wmass200_pT200To400;
        TH1D* hMuon_trkIso_after_Wmass200_pT400ToInf;
        // pfIso
        TH1D* hMuon_pfIso_after_Wmass200_pT53To100;
        TH1D* hMuon_pfIso_after_Wmass200_pT100To200;
        TH1D* hMuon_pfIso_after_Wmass200_pT200To400;
        TH1D* hMuon_pfIso_after_Wmass200_pT400ToInf;

        // MET study
        TH1D* hMET_phi_after_Wmass200;
        TH1D* hMET_pT_after_Wmass200;
        TH1D* hMET_pT_after_Wmass200_40GeVBin;
        TH1D* hMET_pT_after_Wmass200_80GeVBin;
        TH1D* hMET_sumET_after_Wmass200;

        TH1D* hPFMET_phi_after_Wmass200;
        TH1D* hPFMET_pT_after_Wmass200;
        TH1D* hPFMET_pT_after_Wmass200_40GeVBin;
        TH1D* hPFMET_pT_after_Wmass200_80GeVBin;
        TH1D* hPFMET_sumET_after_Wmass200;

        TH1D* hPFMET_corr_phi_after_Wmass200;
        TH1D* hPFMET_corr_pT_after_Wmass200;
        TH1D* hPFMET_corr_pT_after_Wmass200_40GeVBin;
        TH1D* hPFMET_corr_pT_after_Wmass200_80GeVBin;
        TH1D* hPFMET_corr_sumET_after_Wmass200;

        TH1D* hResoDeepMET_phi_after_Wmass200;
        TH1D* hResoDeepMET_pT_after_Wmass200;
        TH1D* hResoDeepMET_pT_after_Wmass200_40GeVBin;
        TH1D* hResoDeepMET_pT_after_Wmass200_80GeVBin;

        TH1D* hRespDeepMET_phi_after_Wmass200;  
        TH1D* hRespDeepMET_pT_after_Wmass200;
        TH1D* hRespDeepMET_pT_after_Wmass200_40GeVBin;
        TH1D* hRespDeepMET_pT_after_Wmass200_80GeVBin;

        // Balance between muon and MET
        TH1D* hPt_Mu_over_MET_after_Wmass200;
        TH1D* hPt_Mu_over_PFMET_after_Wmass200;
        TH1D* hPt_Mu_over_PFMET_corr_after_Wmass200;
        TH1D* hPt_Mu_over_ResoDeepMET_after_Wmass200;
        TH1D* hPt_Mu_over_RespDeepMET_after_Wmass200;

        // Reconstructed W histograms
        TH1D* hDeltaPhi_Mu_MET_after_Wmass200;
        TH1D* hW_MT_after_Wmass200;
        TH1D* hW_MT_after_Wmass200_40GeVBin;
        TH1D* hW_MT_after_Wmass200_80GeVBin;
        // For W MT binning study
        TH1D* hW_MT_after_Wmass200_OptBin;

        TH1D* hDeltaPhi_Mu_PFMET_after_Wmass200;
        TH1D* hW_MT_PFMET_after_Wmass200;
        TH1D* hW_MT_PFMET_after_Wmass200_40GeVBin;
        TH1D* hW_MT_PFMET_after_Wmass200_80GeVBin;

        TH1D* hDeltaPhi_Mu_PFMET_corr_after_Wmass200;
        TH1D* hW_MT_PFMET_corr_after_Wmass200;
        TH1D* hW_MT_PFMET_corr_after_Wmass200_40GeVBin;
        TH1D* hW_MT_PFMET_corr_after_Wmass200_80GeVBin;

        TH1D* hDeltaPhi_Mu_ResoDeepMET_after_Wmass200;
        TH1D* hW_MT_ResoDeepMET_after_Wmass200;
        TH1D* hW_MT_ResoDeepMET_after_Wmass200_40GeVBin;
        TH1D* hW_MT_ResoDeepMET_after_Wmass200_80GeVBin;
        
        TH1D* hDeltaPhi_Mu_RespDeepMET_after_Wmass200;
        TH1D* hW_MT_RespDeepMET_after_Wmass200;
        TH1D* hW_MT_RespDeepMET_after_Wmass200_40GeVBin;
        TH1D* hW_MT_RespDeepMET_after_Wmass200_80GeVBin;

        // For NPV, NPU, NTrueInt before event selection
        // For NTrueInt -> Only present in MC
        TH1D* hNPV_after_Wmass200;
        TH1D* hNPU_after_Wmass200;
        TH1D* hNTrueInt_after_Wmass200;

        // Jet related histograms
        TH1D* hNJet_after_Wmass200;
        TH1D* hNBJet_after_Wmass200;
        TH1D* hJet_btagDeepFlavB_after_Wmass200;
        TH1D* hLeadingJet_pT_after_Wmass200;
        TH1D* hLeadingJet_phi_after_Wmass200;
        TH1D* hLeadingJet_eta_after_Wmass200;
        TH1D* hLeadingJet_mass_after_Wmass200;
        TH1D* hLeadingBJet_pT_after_Wmass200;
        TH1D* hLeadingBJet_phi_after_Wmass200;
        TH1D* hLeadingBJet_eta_after_Wmass200;
        TH1D* hLeadingBJet_mass_after_Wmass200;
        ////////////////////////////////////////////////////////////
        // For Z peak mass study
        ////////////////////////////////////////////////////////////

        TH1D* hDilepton_org_mass;
        TH1D* hDilepton_rocco_mass;

        TH1D* hDilepton_org_mass_after;
        TH1D* hDilepton_rocco_mass_after;
};

#endif