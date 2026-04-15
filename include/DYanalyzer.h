#ifndef DYanalyzer_h
#define DYanalyzer_h

// DYanalyzer classes
#include "Data.h"
#include "PU.h"
#include "EfficiencySF.h"
#include "RoccoR.h"
#include "GenPtc.h"
#include "Muon.h"
#include "Config.h"
#include "Electron.h"
#include "MET.h"
#include "Jet.h"
#include "HistTriplet.h"
#include "MatrixMethod.h"

// For correction
#include "correction.h"

// ROOT classes
#include "TRandom.h"
#include "TFile.h"
#include "TH1.h"
#include "TH2.h"

// C++ classes
#include <algorithm>
#include <string>
#include <vector>
#include <iostream>
#include <stdexcept>
#include <regex>
#include <algorithm>
#include <iomanip>
#include <fstream>


class DYanalyzer {
    private :
        // Classes that will be created only once, at the beginning of the analysis
        Data* cData; // Class for loading Ntuple
        PU* cPU; // Class for loading PU files and calculating PU weights

        // TODO: Update here
        // For muon correction
        std::shared_ptr<const correction::Correction> cReco_SF; // For Reco Eff SF
        std::shared_ptr<const correction::Correction> cID_SF; // For ID Eff SF
        std::shared_ptr<const correction::Correction> cISO_SF; // For ISO Eff SF
        std::shared_ptr<const correction::Correction> cTrig_SF; // For Trig Eff SF

        // For Jet PU ID
        // Ref: https://twiki.cern.ch/twiki/bin/view/CMS/PileupJetIDUL
        // For default, we use loose Jet PU ID
        std::shared_ptr<const correction::Correction> cJetPUID_SF; // For Jet PU ID Eff SF
        
        // JET ID: No correction required
        // Ref: https://twiki.cern.ch/twiki/bin/view/CMS/JetID
        // For default, we use the tight + tight-lepton-veto JetID

        // B-tagging efficiency SF
        std::shared_ptr<const correction::Correction> cBtaggingEff_SF;       // For b/c jets (deepJet_comb)
        std::shared_ptr<const correction::Correction> cBtaggingEff_SF_light; // For light jets (deepJet_incl)
        // B-tagging efficiency for b, c and light jets // text files for efficiency required for calculating b-tagging eff SF
        std::string sFileName_BtaggingEff_b;
        std::string sFileName_BtaggingEff_c;
        std::string sFileName_BtaggingEff_light;

        // Struct to hold a single bin entry from BTagEff text files
        struct BTagEffBin {
            Double_t ptLow, ptHigh, etaLow, etaHigh, efficiency;
        };
        // Vectors to hold all bin entries loaded from text files
        std::vector<BTagEffBin> vBTagEffBins_b;
        std::vector<BTagEffBin> vBTagEffBins_c;
        std::vector<BTagEffBin> vBTagEffBins_light;

        // Helper: load a BTagEff text file into a vector of BTagEffBin
        void loadBTagEffFile(const std::string& fileName, std::vector<BTagEffBin>& bins);
        // Helper: look up efficiency from a loaded BTagEffBin table given jet pT and eta
        Double_t lookupBTagEff(const std::vector<BTagEffBin>& bins, Double_t jetPt, Double_t jetEta) const;
        
        // Flags for the class
        std::string sInputFileList;
        std::string sEra;
        std::string sProcessName;
        std::string sRoccoFileName;
        std::string sHistName_ID;
        std::string sHistName_Iso;
        std::string sHistName_Trig;

        // For muon correction
        std::string sFileName_Reco;
        std::string sFileName_ID;
        std::string sFileName_Iso;
        std::string sFileName_Trig;
        std::string sTableName_Reco;
        std::string sTableName_ID;
        std::string sTableName_Iso;
        std::string sTableName_Trig;

        // For Jet PU ID
        std::string sFileName_JetPUID;
        std::string sTableName_JetPUID;
        
        std::string sFileName_BtaggingEffSF;
        std::string sTableName_BtaggingEffSF;
        std::string sTableName_BtaggingEffSF_light;


        Bool_t bIsInit = false;

        Bool_t bIsMC = false;
        Bool_t bDoGenPatching = false;
        // Correction related flags
        Bool_t bDoPUCorrection = false;
        Bool_t bDoL1PreFiringCorrection = false;
        Bool_t bDoRecoSF = false;
        Bool_t bDoIDSF = false;
        Bool_t bDoIsoSF = false;
        Bool_t bDoTrigSF = false;
        Bool_t bDoRocco = false; // TODO: No more used, but still need to be configurable
        Bool_t bDoMuonMCSmearing = false;
        // For Jet PU ID
        Bool_t bDoJetPUID = false;
        // For B-tagging Eff SF
        Bool_t bDoBTaggingSF = false;
        // For real/fake rate estimation
        Bool_t bDoRealRate = false;
        Bool_t bDoFakeRate = false;
        Bool_t bRequireTightMuonForMM = false;

        // For matrix method
        std::string sFakeRateFile;
        std::string sRealRateFile;
        std::string sFakeRateHistName;
        std::string sRealRateHistName;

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
        // To check sig/bkg event ratio per each event selection step
        Double_t dSumOfGenEvtWeight_trigger = 0;
        Double_t dSumOfGenEvtWeight_filter = 0;
        Double_t dSumOfGenEvtWeight_tightMuon = 0;
        Double_t dSumOfGenEvtWeight_looseVeto = 0;
        Double_t dSumOfGenEvtWeight_MET = 0;
        Double_t dSumOfGenEvtWeight_BVeto = 0;
        Double_t dSumOfGenEvtWeight_WMT200 = 0;
        Double_t dSumOfGenEvtWeight_WMT200_plus = 0;
        Double_t dSumOfGenEvtWeight_WMT200_minus = 0;
        Double_t dSumOfGenEvtWeight_WMT200To500 = 0;
        Double_t dSumOfGenEvtWeight_WMT500To1000 = 0;
        Double_t dSumOfGenEvtWeight_WMT1000To2000 = 0;
        Double_t dSumOfGenEvtWeight_WMT2000ToInf = 0;

        // For W MT binning study
        Double_t aOptBinEdges[13] = {200., 250., 300., 350., 425., 500., 600., 750., 900., 1100., 1400., 2000., 5000.};

        // Lepton pT and |eta| variable binning (for pT-eta 2D studies)
        Double_t aLepPtBinEdges[7]     = {0., 50., 60., 120., 200., 3000., 6000.};
        Double_t aLepAbsEtaBinEdges[5] = {0., 0.9, 1.2, 2.1, 2.4};

        // Era-wide configuration (from YAML). Optional in legacy argv mode.
        const Config* cCfg = nullptr;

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
        // YAML-config mode: pass Config and let analyzer pull all era-wide values from it.
        DYanalyzer(const std::string& inputFileList,
                  const std::string& processName,
                  const Config* cfg,
                  Bool_t isMC)
            : sInputFileList(inputFileList),
              sProcessName(processName),
              bIsMC(isMC),
              cCfg(cfg),
              // Initialize all pointers to nullptr
              cData(nullptr),
              cPU(nullptr) {
            if (!cCfg) {
                throw std::runtime_error("[Runtime Error] DYanalyzer::DYanalyzer() - cfg is null");
            }
            // Era-wide values from config
            sEra = cCfg->Era();
            sFileName_Reco = cCfg->MuonSFRecoFile();
            sFileName_ID = cCfg->MuonSFIDFile();
            sFileName_Iso = cCfg->MuonSFIsoFile();
            sFileName_Trig = cCfg->MuonSFTrigFile();
            sTableName_Reco = cCfg->MuonSFRecoTable();
            sTableName_ID = cCfg->MuonSFIDTable();
            sTableName_Iso = cCfg->MuonSFIsoTable();
            sTableName_Trig = cCfg->MuonSFTrigTable();
            sRoccoFileName = cCfg->RoccoFileName();
            sKFactorFilePath = cCfg->KFactorFilePath();

            sFileName_JetPUID = cCfg->JetPUIDSFFile();
            sTableName_JetPUID = cCfg->JetPUIDTable();
            sFileName_BtaggingEffSF = cCfg->BtaggingEffSFFile();
            sTableName_BtaggingEffSF = cCfg->BtaggingEffTable();
            sTableName_BtaggingEffSF_light = cCfg->BtaggingEffTableLight();
            sFileName_BtaggingEff_b = cCfg->BtaggingEff_b_File();
            sFileName_BtaggingEff_c = cCfg->BtaggingEff_c_File();
            sFileName_BtaggingEff_light = cCfg->BtaggingEff_light_File();

            // Switches
            bDoPUCorrection = cCfg->DoPU();
            bDoL1PreFiringCorrection = cCfg->DoL1Prefire();
            bDoMuonMCSmearing = cCfg->DoMuonMCSmearing();
            bDoRecoSF = cCfg->DoRecoSF();
            bDoIDSF = cCfg->DoIDSF();
            bDoIsoSF = cCfg->DoIsoSF();
            bDoTrigSF = cCfg->DoTrigSF();
            bDoJetPUID = cCfg->DoJetPUIDSF();
            bDoBTaggingSF = cCfg->DoBtaggingEffSF();
            bDoRealRate = cCfg->DoRealRate();
            bDoFakeRate = cCfg->DoFakeRate();
            bRequireTightMuonForMM = cCfg->IsFakeOrRealRateTight();

            sFakeRateFile = cCfg->FakeRateFile();
            sRealRateFile = cCfg->RealRateFile();
            sFakeRateHistName = cCfg->FakeRateHistName();
            sRealRateHistName = cCfg->RealRateHistName();
        }
        virtual ~DYanalyzer();

        // Initialize classes
        void Init();
        // Clear all pointers
        void Clear();
        // Declare histograms
        void DeclareHistograms();
        // Run event loop
        void Analyze();
        // Estimate QCD background using matrix method
        void MatrixMethod();
        // Matrix method closure test
        void MatrixMethod_ClosureTest();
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
        Bool_t DoRealRate() {return bDoRealRate;}
        Bool_t DoFakeRate() {return bDoFakeRate;}

        Bool_t IsInclusiveW() {return bIsInclusiveW;}
        Bool_t IsBoostedW() {return bIsBoostedW;}
        Bool_t IsOffshellW() {return bIsOffshellW;}
        Bool_t IsOffshellWToTauNu() {return bIsOffshellWToTauNu;}

        Double_t GetHT_cut_high() {return dHT_cut_high;}
        Double_t GetW_mass_cut_high() {return dW_mass_cut_high;}

        Long64_t GetTotalEvents() {return nTotalEvents;}
        Double_t GetSumOfGenEvtWeight() {return dSumOfGenEvtWeight;}
        Double_t GetSumOfGenEvtWeight_WMT200_plus() {return dSumOfGenEvtWeight_WMT200_plus;}
        Double_t GetSumOfGenEvtWeight_WMT200_minus() {return dSumOfGenEvtWeight_WMT200_minus;}
        Double_t GetSumOfGenEvtWeight_trigger() {return dSumOfGenEvtWeight_trigger;}
        Double_t GetSumOfGenEvtWeight_filter() {return dSumOfGenEvtWeight_filter;}
        Double_t GetSumOfGenEvtWeight_tightMuon() {return dSumOfGenEvtWeight_tightMuon;}
        Double_t GetSumOfGenEvtWeight_looseVeto() {return dSumOfGenEvtWeight_looseVeto;}
        Double_t GetSumOfGenEvtWeight_WMT200() {return dSumOfGenEvtWeight_WMT200;}
        Double_t GetSumOfGenEvtWeight_BVeto() {return dSumOfGenEvtWeight_BVeto;}

        // FIXME: Prompt helper for getting B tagging efficiency from CSV files
        // This should be moved to EfficiencySF class later
        Double_t getBtagEff_b(Double_t jetPt, Double_t jetEta);
        Double_t getBtagEff_c(Double_t jetPt, Double_t jetEta);
        Double_t getBtagEff_light(Double_t jetPt, Double_t jetEta);

        // Config setters/getters
        void SetConfig(const Config* cfg) { cCfg = cfg; }
        const Config* GetConfig() const { return cCfg; }

        // W pT dependent k-factor
        Double_t GetWpTDependentKFactor(Double_t dW_pT);
        std::string sKFactorFilePath;
        TFile* file_kfactor;
        TH1D* hevj_pTV_K_NNLO;

        // Getters for classes
        Data& GetData() {return *cData;}
        PU& GetPU() {return *cPU;}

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
        void SetDoRealRate(Bool_t doRealRate) {bDoRealRate = doRealRate;}
        void SetDoFakeRate(Bool_t doFakeRate) {bDoFakeRate = doFakeRate;}

        ////////////////////////////////////////////////////////////
        //////////////////////// Histograms ////////////////////////
        ////////////////////////////////////////////////////////////

        // Histogram triplets (inclusive / W+ / W-), generated from HistList.def
#define H1(name, ...) H1Triplet name;
#define H1V(name, ...) H1Triplet name;
#define H2(name, ...) H2Triplet name;
#define H2V(name, ...) H2Triplet name;
#include "HistList.def"
#undef H1
#undef H1V
#undef H2
#undef H2V
};

#endif