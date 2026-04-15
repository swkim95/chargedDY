#include "DYanalyzer.h"

// https://root.cern.ch/doc/master/TVector2_8cxx_source.html#l00103
/// Returns phi angle in the interval [-PI,PI)
// Double_t TVector2::Phi_mpi_pi(Double_t x) {
//     if(TMath::IsNaN(x)){
//        gROOT->Error("TVector2::Phi_mpi_pi","function called with NaN");
//        return x;
//     }
//     while (x >= kPI) x -= kTWOPI;
//     while (x < -kPI) x += kTWOPI;
//     return x;
//  }
// https://root.cern.ch/doc/master/TLorentzVector_8h_source.html#l00460
// inline Double_t TLorentzVector::DeltaPhi(const TLorentzVector & v) const {
//     return TVector2::Phi_mpi_pi(Phi()-v.Phi());
//  }
// -> This is the same as the DeltaPhi below
namespace {
    // This returns value in the interval [-pi, pi)
    inline Double_t DeltaPhi(Double_t phi_1, Double_t phi_2, const Double_t pi = M_PI) {
        double dphi = std::fmod(phi_1 - phi_2, 2 * pi);
        if (dphi > pi) dphi -= 2 * pi;
        if (dphi < -pi) dphi += 2 * pi;
        return dphi;
    }

    inline Double_t CalcMT(Double_t mu_pt, Double_t met_pt, Double_t dphi) {
        return std::sqrt(2 * mu_pt * met_pt * (1 - std::cos(dphi)));
    }

    // Recoil convention: u_T = -(pT_mu + pT_MET) = -qT,  where qT ≡ pT(W)
    // Components are defined wrt the muon axis (muon pT direction).
    inline void computeRecoil_muonAxis(const TLorentzVector& mu,
                                    Double_t MET_pt, Double_t MET_phi,
                                    Double_t& ux, Double_t& uy,
                                    Double_t& u, Double_t& u_par, Double_t& u_perp) {
        // --- Muon transverse components
        const double mux = mu.Px();
        const double muy = mu.Py();
        const double muT = mu.Pt();

        // --- MET transverse components
        const double metx = MET_pt * std::cos(MET_phi);
        const double mety = MET_pt * std::sin(MET_phi);

        // --- W transverse momentum qT = mu + MET
        const double qx = mux + metx;
        const double qy = muy + mety;
        const double qT = std::hypot(qx, qy);

        // --- Recoil vector uT = -qT
        ux = -qx;
        uy = -qy;
        u  = qT;   // |uT| = |qT|

        // --- Guard against undefined W axis
        if (qT < 1e-6) {
            u_par  = -999.0;
            u_perp = -999.0;
            std::cout << "[Warning] computeRecoil_Waxis() - qT is too small, qT: " << qT << std::endl;
            return;
        }

        // --- Unit vector along muon pT direction
        const double ex = mux / muT;
        const double ey = muy / muT;

        // --- Decompose recoil
        // u_par  = u · e_mu
        // u_perp = u · e_mu_perp  (e_mu_perp = (-ey, ex))
        u_par  = ux * ex + uy * ey;
        u_perp = ux * (-ey) + uy * ex;
    }

    inline Double_t computeDeltaPhi_uT_jet(Double_t ux, Double_t uy, Double_t u, const TLorentzVector& jet) {
        // Guard against ill-defined transverse directions
        if (u < 1e-12 || jet.Pt() < 1e-12) return 0.0;

        // Build a purely-transverse recoil 4-vector
        TLorentzVector uTvec;
        uTvec.SetPxPyPzE(ux, uy, 0.0, u);

        // ROOT TLorentzVector::DeltaPhi returns value in [-pi, pi]
        return uTvec.DeltaPhi(jet);
    }

    // pTrel = |p_mu x p_jet| / |p_jet| for closest jet (to muon)
    inline Double_t computePtRel(const TLorentzVector& mu, const TLorentzVector& jet) {
        const TVector3 mu3  = mu.Vect();
        const TVector3 jet3 = jet.Vect();

        const double jetP = jet3.Mag();
        if (jetP < 1e-12) return -999.0;  // undefined

        // pTrel = |p_mu x p_jet| / |p_jet|
        return mu3.Cross(jet3).Mag() / jetP;
    }
}  // namespace

////////////////////////////////////////////////////////////
//////////////// Actual event loop is here! ////////////////
////////////////////////////////////////////////////////////
void DYanalyzer::Analyze() {
    // Check if DYanalyzer is initialized
    if (!bIsInit) {
        throw std::runtime_error("[Runtime Error] DYanalyzer::Analyze() - DYanalyzer is not initialized");
    }

    // Declare object classes
    Muons* muons = new Muons(cData, GetConfig());
    MuonSmearing* muonSmearing = new MuonSmearing(sEra);
    muonSmearing->Reset();
    muonSmearing->Init();
    Electrons* electrons = new Electrons(cData, GetConfig());
    MET* met = new MET(cData);
    GenPtcs* genPtcs = nullptr;
    if (bIsMC) {
        genPtcs = new GenPtcs(cData, bIsInclusiveW, bIsBoostedW, bIsOffshellW, bIsOffshellWToTauNu);
    }
    Jets* jets = new Jets(cData, GetConfig());

    ////////////////////////////////////////////////////////////
    ////////////////////// Event loop //////////////////////////
    ////////////////////////////////////////////////////////////
    std::cout << "[Info] DYanalyzer::Analyze() - Start event loop" << std::endl;

    // Event selection config (YAML mode if cCfg is set; otherwise fallback to current defaults)
    const double met_pt_min = (GetConfig() ? GetConfig()->METPtMin() : 0.0);
    const double met_pt_max = (GetConfig() ? GetConfig()->METPtMax() : 9999.0);
    const double met_significance_min = (GetConfig() ? GetConfig()->METSignificanceMin() : -9999.0);
    const double met_significance_max = (GetConfig() ? GetConfig()->METSignificanceMax() : 9999.0);
    const double delta_phi_min = (GetConfig() ? GetConfig()->DeltaPhiMin() : -9999.0);
    const double delta_phi_max = (GetConfig() ? GetConfig()->DeltaPhiMax() : 9999.0);
    const double pTOverMET_min = (GetConfig() ? GetConfig()->PTOverMETMin() : -99999.0);
    const double pTOverMET_max = (GetConfig() ? GetConfig()->PTOverMETMax() : 99999.0);
    const double w_mt_min = (GetConfig() ? GetConfig()->WMTMin() : 200.0);
    const double w_mt_max = (GetConfig() ? GetConfig()->WMTMax() : 9999.0);
    const std::string w_mt_type = (GetConfig() ? GetConfig()->WMTType() : "PUPPI");
    const bool do_bveto = (GetConfig() ? GetConfig()->DoBVeto() : true);
    const int bveto_ver = (GetConfig() ? GetConfig()->BVetoVersion() : 2);

    // ABCD method X-axis variable
    const std::string abcd_variable = (GetConfig() ? GetConfig()->ABCDVariable() : "none");
    const double abcd_variable_cut = (GetConfig() ? GetConfig()->ABCDVariableCut() : 0.0);

    int iEvt = 0;
    int iEvtAfterEvtSel = 0;
    while (cData->ReadNextEntry()) {
        // Print progress and set current event number
        if (iEvt % 10000 == 0) PrintProgress(iEvt);
        iEvt++;

        // In test mode, stop after a small number of events.
        if (GetConfig() && GetConfig()->TestRun() && iEvt > 100000) break;

        // Default: before we identify a muon charge, fill inclusive only.
        HistQCat::SetCurrentCharge(0);

        // Reset object classes
        muons->Reset();
        electrons->Reset();
        met->Reset();
        jets->Reset();
        // Initialize object classes
        muons->Init();
        electrons->Init();
        met->Init();
        // FIXME: Update this part later
        jets->Init();

        // Initialize genPtcs if MC
        if (bIsMC) {
            genPtcs->Reset();
            genPtcs->Init();
        }
        // Get corrected PFMET
        std::pair<Double_t, Double_t> correctedPFMET = met->GetPFMETXYCorr(sProcessName, sEra, bIsMC, **(cData->NPV));
        Double_t dPFMET_corr = correctedPFMET.first;
        Double_t dPFMET_corr_phi = correctedPFMET.second;
        
        // Set event weight
        // For data, event weight is 1.0
        // For MC, event weight is GenWeight and for NNLO, event weight is 1.0 or -1.0
        Double_t eventWeight = 1.0;
        if (bIsMC && (sProcessName.find("DYJetsTo") != std::string::npos) ) {
            eventWeight = **(cData->GenWeight) < 0 ? -1.0 : 1.0;
        }
        ///////////////////////////////////////////////////////////////////////////////////////////////////////////
        //// Sum up event weight here (before all corrections regarding reco-lv and Data-MC difference effect) ////
        ///////////////////////////////////////////////////////////////////////////////////////////////////////////
        dSumOfGenEvtWeight += eventWeight;

        ////////////////////////////////////////////////////////////
        ////////////////////// Corrections /////////////////////////
        ////////////////////////////////////////////////////////////
        // Do PU correction
        if (bIsMC && bDoPUCorrection) {
            // Get PU weight
            Float_t nTrueInt = **(cData->Pileup_nTrueInt);
            eventWeight *= cPU->GetPUWeight(nTrueInt);
        }
        // Do L1 pre-firing correction
        if (bIsMC && bDoL1PreFiringCorrection) {
            eventWeight *= **(cData->L1PreFiringWeight_Nom);
        }
        // For high pT muons, the recommendation is to apply smearing correction (not Rocco!)
        // high pT muons = the muons I use (those triggered by high pT trigger)
        // Do muon MC smearing, this is only for MC
        if (bDoMuonMCSmearing && bIsMC) {
            // Loop over muons
            std::vector<MuonHolder>& muonCollection = muons->GetMuons();
            for (MuonHolder& singleMuon : muonCollection) {
                Double_t smearingFactor = 1.0;
                // TODO: All the variables here should be configurable, need to be updated later
                // 1. Check if this is barrel or endcap
                bool isBarrel = (std::abs(singleMuon.Eta()) <= 1.2); // |eta| <= 1.2 is barrel
                // 2. Check era to get smearing factor and decide which region to apply
                // 2016APV: do not apply to both barrel and endcap
                // 2016: do not apply to both barrel and endcap
                // 2017: apply only on endcap
                // 2018: apply only on endcap
                if (sEra == "2016APV" || sEra == "2016") {
                    singleMuon.SetMuonSmearedVec(singleMuon.GetMuonOrgVec());
                    singleMuon.SetMuonSmearingFactor(smearingFactor);
                }
                else if (sEra == "2017") {
                    if (isBarrel) {
                        singleMuon.SetMuonSmearedVec(singleMuon.GetMuonOrgVec());
                        singleMuon.SetMuonSmearingFactor(smearingFactor);
                    }
                    else { // this is endcap
                        smearingFactor = ( 1. + gRandom->Gaus(0., muonSmearing->GetEndcapFactor() * muonSmearing->GetEndcapSigma(singleMuon.P())) );
                        singleMuon.SetMuonSmearingFactor(smearingFactor);
                        TLorentzVector orgVec = singleMuon.GetMuonOrgVec();
                        // HERE: Check if this is correct, muon smearing factor should be applied only to muon momentum
                        singleMuon.SetMuonSmearedVec(TLorentzVector(orgVec.Px() * smearingFactor, orgVec.Py() * smearingFactor, orgVec.Pz() * smearingFactor, orgVec.E()));
                    }
                }
                else if (sEra == "2018") {
                    if (isBarrel) {
                        singleMuon.SetMuonSmearedVec(singleMuon.GetMuonOrgVec());
                        singleMuon.SetMuonSmearingFactor(smearingFactor);
                    }
                    else { // this is endcap
                        smearingFactor = ( 1. + gRandom->Gaus(0., muonSmearing->GetEndcapFactor() * muonSmearing->GetEndcapSigma(singleMuon.P())) );
                        singleMuon.SetMuonSmearingFactor(smearingFactor);
                        TLorentzVector orgVec = singleMuon.GetMuonOrgVec();
                        // HERE: Check if this is correct, muon smearing factor should be applied only to muon momentum
                        singleMuon.SetMuonSmearedVec(TLorentzVector(orgVec.Px() * smearingFactor, orgVec.Py() * smearingFactor, orgVec.Pz() * smearingFactor, orgVec.E()));
                    }
                }
            }
        }
        else if (bDoMuonMCSmearing && !bIsMC) { // For data, do not apply smearing
            // Loop over muons
            std::vector<MuonHolder>& muonCollection = muons->GetMuons();
            for (MuonHolder& singleMuon : muonCollection) {
                singleMuon.SetMuonSmearedVec(singleMuon.GetMuonOrgVec());
                singleMuon.SetMuonSmearingFactor(1.0);
            }
        }
        // FIXME: ADHOC solution for no smearing case, need to be updated later
        // If this case is not handled, then all event weight will be -1
        else if (!bDoMuonMCSmearing) {
            // Loop over muons
            std::vector<MuonHolder>& muonCollection = muons->GetMuons();
            for (MuonHolder& singleMuon : muonCollection) {
                singleMuon.SetMuonSmearedVec(singleMuon.GetMuonOrgVec());
                singleMuon.SetMuonSmearingFactor(1.0);
            }
        }

        // Do object selection here
        muons->DoObjSel();
        electrons->DoObjSel();
        jets->DoObjSel(); // Start Jet object selection
        // This should be done after jet object selection
        jets->DoBJetTagging(); // Start BJet tagging
        jets->CollectBJet(); // Collect BJets
        UInt_t iNBJet = jets->GetNBJet(); // For b-veto
        // Derive leading jet index from *selected* jets (post object-selection)
        Int_t iLeadingJetIdx = -1;
        {
            std::vector<JetHolder> selJets = jets->GetJets();
            Double_t maxPt = -1.;
            for (auto& j : selJets) {
                if (j.GetJetVec().Pt() > maxPt) {
                    maxPt = j.GetJetVec().Pt();
                    iLeadingJetIdx = j.GetIndex();
                }
            }
        }
        Int_t iLeadingBJetIdx = jets->GetLeadingBJetIdx();
        Bool_t bIsLeadingJetBJet = (iLeadingJetIdx != -1) && (iLeadingJetIdx == iLeadingBJetIdx);

        // Only calculate eff SF for tight muons
        // Do efficiency SF correction
        if (bIsMC && (bDoRecoSF || bDoIDSF || bDoIsoSF || bDoTrigSF)) {
            Double_t recoSF = 1.;
            Double_t idSF = 1.;
            Double_t isoSF = 1.;
            Double_t trigSF = 1.;

            // Set efficiency SF over all muons
            std::vector<MuonHolder> tightMuonCollection = muons->GetTightMuons();
            if (tightMuonCollection.size() > 0) {
                auto maxElemIt = std::max_element(
                    tightMuonCollection.begin(),
                    tightMuonCollection.end(),
                    [](const MuonHolder& a, const MuonHolder& b) {
                        return a.GetSmearedMuonVec().Pt() < b.GetSmearedMuonVec().Pt();
                    }
                );
                MuonHolder& leadingMuon = *maxElemIt;
                // Get efficiency SF
                // Reco uses P, not pT, all the other SFs use pT
                if (leadingMuon.P() > 15.) { // Only take muon with P > 15 GeV
                    recoSF = cReco_SF->evaluate({std::abs(leadingMuon.Eta()),leadingMuon.P(), "nominal"}); // Muon Holder .P(), .Eta(), .Pt() uses original fourvector (non-smeared, tuneP pT)
                }
                if (leadingMuon.Pt() > 15.) { // Only take muon with pT > 15 GeV
                    idSF = cID_SF->evaluate({std::abs(leadingMuon.Eta()),leadingMuon.Pt(), "nominal"});
                    isoSF = cISO_SF->evaluate({std::abs(leadingMuon.Eta()),leadingMuon.Pt(), "nominal"});
                    trigSF = cTrig_SF->evaluate({std::abs(leadingMuon.Eta()),leadingMuon.Pt(), "nominal"});
                } 

                // // For debug
                // std::cout << "================================================" << std::endl;
                // std::cout << "============= Using HighPt Muon SF =============" << std::endl;
                // std::cout << "================================================" << std::endl;
                // std::cout << "[DEBUG] Leading muon pT: " << leadingMuon.Pt() << std::endl;
                // std::cout << "[DEBUG] Leading muon eta: " << leadingMuon.Eta() << std::endl;
                // std::cout << "[DEBUG] Leading muon P: " << leadingMuon.P() << std::endl;
                // std::cout << "[DEBUG] Reco SF: " << recoSF << std::endl;
                // std::cout << "[DEBUG] ID SF: " << idSF << std::endl;
                // std::cout << "[DEBUG] Iso SF: " << isoSF << std::endl;
                // std::cout << "[DEBUG] Trig SF: " << trigSF << std::endl;
                // std::cout << "[DEBUG] evt weight * Reco SF: " << eventWeight * recoSF << std::endl;
                // std::cout << "[DEBUG] evt weight * ID SF: " << eventWeight * idSF << std::endl;
                // std::cout << "[DEBUG] evt weight * Iso SF: " << eventWeight * isoSF << std::endl;
                // std::cout << "[DEBUG] evt weight * Trig SF: " << eventWeight * trigSF << std::endl;
                // std::cout << "================================================" << std::endl;

                // Apply efficiency SF
                leadingMuon.SetRecoSF(recoSF);
                leadingMuon.SetIDSF(idSF);
                leadingMuon.SetIsoSF(isoSF);
                leadingMuon.SetTrigSF(trigSF);
            }

            if (bDoRecoSF) eventWeight *= recoSF; // Reco SF
            if (bDoIDSF)   eventWeight *= idSF; // ID SF
            if (bDoIsoSF)  eventWeight *= isoSF; // Iso SF
            if (bDoTrigSF) eventWeight *= trigSF; // Trig SF
        }

        // FIXME: Check if it is correct to apply k-factor based on gen-lv W pT, or should I use LHE level W pT?
        ///////////////////////////////////////////////////////
        //// pT-dependent k-factor for HT binned W samples ////
        ///////////////////////////////////////////////////////
        // The mass-dependent k-factor is applied when drawing histogram (using k-factor applied xsec) as the mass binned sample is available
        // However for pT binned k-factor, only HT-binned sample is available
        // Therefore, we should multiply k-factor to event weight for HT-binned W samples
        // What we actually want: SF = (xsec * kfactor * Lumi) / (sum of gen evt weight)
        // But the xsec for HT-binned sample is different from pT-binned case
        // So instead of updating SF = (xsec * Lumi) / (sum of gen evt weight), we update the integral of histogram to Σ(ω * k-factor)
        if (bIsMC) {
            if (genPtcs->IsBoostedW()) {
                Double_t WpT_dependent_kFactor = GetWpTDependentKFactor(genPtcs->GetGenW().Pt());

                // For debug
                // std::cout << "[Debug] DYanalyzer::Analyze() - W pT: " << genPtcs->GetGenW().Pt() << " W pT-dependent k-factor: " << WpT_dependent_kFactor << std::endl;
                // std::cout << "[Debug] DYanalyzer::Analyze() - eventWeight before k-factor: " << eventWeight << std::endl;

                eventWeight *= WpT_dependent_kFactor;

                // std::cout << "[Debug] DYanalyzer::Analyze() - eventWeight after k-factor: " << eventWeight << std::endl;
            }
        }
        
        // Jet PU ID SF correction
        // This should be multiplied for all jets
        if (bIsMC && bDoJetPUID) {
            // PU ID SF is applied with same method as Btag eff SF
            // Ref: https://twiki.cern.ch/twiki/bin/view/CMS/PileupJetIDUL
            Double_t prob_MC = 1.;
            Double_t prob_Data = 1.;

            Int_t iTmpIdx = 0;

            // Jet candidates for PU ID SF calculation
            // pT < 50 GeV and hard scattered jets (== has Gen-matched jet within dR 0.4)
            // Also should pass basic jet object selection on pT, eta, Jet ID (not applying PU ID cut yet)
            std::vector<JetHolder> jetCollection = jets->GetPUIDCandidateJets();

            // std::cout << "---------------------------------------------------------------------" << std::endl;
            // std::cout << "---------------- Jet PU ID SF correction validation -----------------" << std::endl;
            // std::cout << "---------------------------------------------------------------------" << std::endl;
            // std::cout << "[Debug] iEvt: " << iEvt << std::endl;
            // std::cout << "[Debug] Number of jet candidates for PU ID SF calculation: " << jetCollection.size() << std::endl;
            for (JetHolder& jet : jetCollection) {
                iTmpIdx++;
                Double_t jetPUIDSF = 1.;
                Double_t jetPUIDEff = 1.;
                // For Jet with pT < 50 GeV and hard scattered jets (== has Gen-matched jet within dR 0.4)
                // The cuts in if statement are already applied in Jets::GetPUIDCandidateJets(), but leave this for clarity
                if (jet.GetJetVec().Pt() < 50. && (jet.GetGenJetIdx() != -1)) {
                    // FIXME: "MCEff", "nom" and "L" should be configurable
                    jetPUIDSF  = cJetPUID_SF->evaluate({jet.GetJetVec().Eta(),jet.GetJetVec().Pt(), "nom", "L"});
                    jetPUIDEff = cJetPUID_SF->evaluate({jet.GetJetVec().Eta(),jet.GetJetVec().Pt(), "MCEff", "L"});

                    // Passing PU ID
                    if (jet.GetJetPUID() >= jet.GetJetPUID_cut() ) {
                        prob_MC *= jetPUIDEff;
                        prob_Data *= jetPUIDSF * jetPUIDEff;

                        // std::cout << "-----------------------------------------------------------" << std::endl;
                        // std::cout << "[Debug] Jet idx: " << iTmpIdx << std::endl;
                        // std::cout << "[Debug] Passing PU ID" << std::endl;
                        // std::cout << "[Debug] Jet pT: " << jet.GetJetVec().Pt() << " Jet eta: " << jet.GetJetVec().Eta() << std::endl;
                        // std::cout << "[Debug] Jet PU ID: " << jet.GetJetPUID() << " Jet PU ID cut: " << jet.GetJetPUID_cut() << std::endl;
                        // std::cout << "[Debug] Jet PU ID Eff: " << jetPUIDEff << " Jet PU ID SF: " << jetPUIDSF << std::endl;
                        // std::cout << "[Debug] Pass PU ID (bool): " << (jet.GetJetPUID() >= jet.GetJetPUID_cut()) << std::endl;
                        // std::cout << "[Debug] Prob MC: " << prob_MC << " Prob Data: " << prob_Data << std::endl;
                    }
                    else { // Failing PU ID
                        prob_MC *= (1. - jetPUIDEff);
                        prob_Data *= (1. - jetPUIDSF * jetPUIDEff);

                        // std::cout << "-----------------------------------------------------------" << std::endl;
                        // std::cout << "[Debug] Jet idx: " << iTmpIdx << std::endl;
                        // std::cout << "[Debug] Failing PU ID" << std::endl;
                        // std::cout << "[Debug] Jet pT: " << jet.GetJetVec().Pt() << " Jet eta: " << jet.GetJetVec().Eta() << " Jet PU ID SF: " << jetPUIDSF << std::endl;
                        // std::cout << "[Debug] Jet PU ID: " << jet.GetJetPUID() << " Jet PU ID cut: " << jet.GetJetPUID_cut() << std::endl;
                        // std::cout << "[Debug] Jet PU ID Eff: " << jetPUIDEff << " Jet PU ID SF: " << jetPUIDSF << std::endl;
                        // std::cout << "[Debug] Pass PU ID (bool): " << (jet.GetJetPUID() >= jet.GetJetPUID_cut()) << std::endl;
                        // std::cout << "[Debug] Prob MC: " << prob_MC << " Prob Data: " << prob_Data << std::endl;
                    }
                }
            }

            Double_t totalJetPUIDSF = (prob_Data / prob_MC);
            eventWeight *= totalJetPUIDSF;

            // std::cout << "----------------------------------------------------------------------------" << std::endl;
            // std::cout << "[Debug] Final prob MC: " << prob_MC << std::endl;
            // std::cout << "[Debug] Final prob Data: " << prob_Data << std::endl;
            // std::cout << "[Debug] Final total Jet PU ID SF: " << totalJetPUIDSF << std::endl;
            // std::cout << "----------------------------------------------------------------------------" << std::endl;
            // std::cout << "---------------- END OF Jet PU ID SF correction validation -----------------" << std::endl;
            // std::cout << "---------------------------------------------------------------------------" << std::endl;
        }

        // B-tagging efficiency SF correction
        if (bIsMC && bDoBTaggingSF) {
            // Ref: https://twiki.cern.ch/twiki/bin/view/CMS/BTaggingEfficiencyUL
            Double_t prob_MC = 1.;
            Double_t prob_Data = 1.;

            Int_t iTmpIdx = 0;

            std::vector<JetHolder> jetCollection = jets->GetJets();
            // std::cout << "---------------------------------------------------------------------" << std::endl;
            // std::cout << "---------------- B tagging SF correction validation -----------------" << std::endl;
            // std::cout << "---------------------------------------------------------------------" << std::endl;
            // std::cout << "[Debug] iEvt: " << iEvt << std::endl;
            // std::cout << "[Debug] Number of jet candidates for b tag SF calculation: " << jetCollection.size() << std::endl;
            for (JetHolder& jet : jetCollection) {
                Int_t hadronFlavour = jet.GetHadronFlavour();
                if (hadronFlavour != 5 && hadronFlavour != 4)
                    hadronFlavour = 0; // For light jets

                Double_t jetEta = jet.GetJetVec().Eta();
                Double_t jetPt = jet.GetJetVec().Pt();

                Double_t bTagEff = 1.;
                Double_t bTagEffSF = 1.;

                // FIXME: "central" and "M" should be configurable

                // For b-jets
                if (hadronFlavour == 5) {
                    bTagEff = getBtagEff_b(jetPt, jetEta);
                    bTagEffSF = cBtaggingEff_SF->evaluate({"central", "M", (int)hadronFlavour, std::abs(jetEta), jetPt});
                }
                // For c-jets
                else if (hadronFlavour == 4) {
                    bTagEff = getBtagEff_c(jetPt, jetEta);
                    bTagEffSF = cBtaggingEff_SF->evaluate({"central", "M", (int)hadronFlavour, std::abs(jetEta), jetPt});
                }
                // For light jets (use deepJet_incl)
                else {
                    bTagEff = getBtagEff_light(jetPt, jetEta);
                    bTagEffSF = cBtaggingEff_SF_light->evaluate({"central", "M", (int)hadronFlavour, std::abs(jetEta), jetPt});
                }
                if (jet.IsBJet()) {
                    prob_MC *= bTagEff;
                    prob_Data *= bTagEff * bTagEffSF;
                }
                else {
                    prob_MC *= (1. - bTagEff);
                    prob_Data *= (1. - bTagEff * bTagEffSF);
                }

                // For B-tagging efficiency SF correction validation
                // std::cout << "-----------------------------------------------------------" << std::endl;
                // std::cout << "[Debug] Jet idx: " << iTmpIdx << std::endl;
                // std::cout << "[Debug] Jet b tag score: " << jet.GetJet_btagDeepFlavB() << " Is B-jet: " << jet.IsBJet() << std::endl;
                // std::cout << "[Debug] Jet hadron flavour: " << jet.GetHadronFlavour() << std::endl;
                // std::cout << "[Debug] Jet pT: " << jet.GetJetVec().Pt() << " Jet eta: " << jet.GetJetVec().Eta() << std::endl;
                // std::cout << "[Debug] Jet B-tagging efficiency: " << bTagEff << " Jet B-tagging efficiency SF: " << bTagEffSF << std::endl;
                // std::cout << "[Debug] prob MC: " << prob_MC << " prob Data: " << prob_Data << std::endl;
            }
            Double_t totalBtagEffSF = (prob_Data / prob_MC);
            eventWeight *= totalBtagEffSF;
            // std::cout << "----------------------------------------------------------------------------" << std::endl;
            // std::cout << "[Debug] Final prob MC: " << prob_MC << std::endl;
            // std::cout << "[Debug] Final prob Data: " << prob_Data << std::endl;
            // std::cout << "[Debug] Final total Jet PU ID SF: " << totalBtagEffSF << std::endl;
            // std::cout << "------------------------------------------------------------------------" << std::endl;
            // std::cout << "---------------- END OF B tag SF correction validation -----------------" << std::endl;
            // std::cout << "------------------------------------------------------------------------" << std::endl;
        }
        
        // Fill PU related histograms (NPU, NTrueInt only available for MC)
        // This should be done before gen-lv patching and muon filtering
        // (since PU has nothing to do with gen-lv patching and muon filtering)
        hNPV->Fill(**(cData->NPV), eventWeight);
        if (bIsMC) {
            hNPU->Fill(**(cData->Pileup_nPU), eventWeight);
            hNTrueInt->Fill(**(cData->Pileup_nTrueInt), eventWeight);
        }

        ////////////////////////////////////////////////////////////
        ////// Apply Gen-lv patching and Gen-lv muon filtering /////
        ////////////////////////////////////////////////////////////
        if (bIsMC && bDoGenPatching) {
            Bool_t passedGenPatching = genPtcs->PassGenPatching(dHT_cut_high, dW_mass_cut_high);
            Bool_t passedMuonFiltering = genPtcs->PassMuonFiltering();

            // Skip event if Gen-lv patching failed
            if (!passedGenPatching) continue;

            // Fill Gen-lv inclusive W histograms before muon filtering
            if (genPtcs->IsInclusiveW()) {
                hGen_W_pT->Fill(genPtcs->GetGenW().Pt(), eventWeight);
                hGen_W_eta->Fill(genPtcs->GetGenW().Eta(), eventWeight);
                hGen_W_phi->Fill(genPtcs->GetGenW().Phi(), eventWeight);
                hGen_W_mass->Fill(genPtcs->GetGenW().M(), eventWeight);
            }

            // Skip event if muon filtering failed
            if (!passedMuonFiltering) continue;
        }
        // Also for inclusive DY (M-50), we need to use events with M(ll) < 100 (it has mass lower bound 50 GeV)
        if (bIsMC && sProcessName.find("DYJetsToMuMu") != std::string::npos) {
            Bool_t needMassUpperCut = (sProcessName == "DYJetsToMuMu_M-50" || sProcessName == "DYJetsToMuMu_H2ErratumFix_PDFExt");
            std::vector<TLorentzVector> LHE_Muon_DY_vectors;
            for (Int_t i = 0; i < **(cData->nLHEPart); i++) {
                Int_t pdgId = cData->LHEPart_pdgId->At(i);
                if (pdgId == 13 || pdgId == -13) {
                    Double_t eta = cData->LHEPart_eta->At(i);
                    Double_t mass = cData->LHEPart_mass->At(i);
                    Double_t phi = cData->LHEPart_phi->At(i);
                    Double_t pt = cData->LHEPart_pt->At(i);

                    TLorentzVector LHE_Muon_DY_vector;
                    LHE_Muon_DY_vector.SetPtEtaPhiM(pt, eta, phi, mass);
                    LHE_Muon_DY_vectors.push_back(LHE_Muon_DY_vector);
                }
            }
            Double_t LHE_Dilepton_mass = -999.;
            if (LHE_Muon_DY_vectors.size() == 2) {
                LHE_Dilepton_mass = (LHE_Muon_DY_vectors.at(0) + LHE_Muon_DY_vectors.at(1)).M();
            }
            if (needMassUpperCut) {
                if (LHE_Dilepton_mass > 100.) continue;
            }
            hLHE_Dilepton_mass->Fill(LHE_Dilepton_mass, eventWeight);
        }

        ////////////////////////////////////////////////////////////
        ///////// Fill histograms before event selection ///////////
        ////////////////////////////////////////////////////////////
        // Fill Gen-lv histograms for MC
        if (bIsMC) {
            // Fill Gen W for W->mu+nu channel
            // or fill Gen W for W->tau+nu->mu+nu channel
            if ( genPtcs->IsWToMuNu() || genPtcs->IsWToTauNuToMuNu() ) {
                hGen_WToMuNu_pT->Fill(genPtcs->GetGenW().Pt(), eventWeight);
                hGen_WToMuNu_eta->Fill(genPtcs->GetGenW().Eta(), eventWeight);
                hGen_WToMuNu_phi->Fill(genPtcs->GetGenW().Phi(), eventWeight);
                hGen_WToMuNu_mass->Fill(genPtcs->GetGenW().M(), eventWeight);
            }

            // Fill Gen Muon
            std::vector<GenPtcHolder> genMuonCollection = genPtcs->GetGenFinalStateMuons();
            // Sort genMuonCollection in descending order by Pt
            if (genMuonCollection.size() > 0) {
                // std::vector<GenPtcHolder>::iterator type
                auto maxElemIt = std::max_element(genMuonCollection.begin(), genMuonCollection.end(),
                    [](const GenPtcHolder &a, const GenPtcHolder &b) {
                        return a.GetGenPtcVec().Pt() < b.GetGenPtcVec().Pt();
                    }
                );
                GenPtcHolder &leadingGenMuon = *maxElemIt;

                hGen_Muon_pT->Fill(leadingGenMuon.GetGenPtcVec().Pt(), eventWeight);
                hGen_Muon_phi->Fill(leadingGenMuon.GetGenPtcVec().Phi(), eventWeight);
                hGen_Muon_eta->Fill(leadingGenMuon.GetGenPtcVec().Eta(), eventWeight);
            }
            // Fill Gen Neutrino
            std::vector<GenPtcHolder> genNeutrinoCollection = genPtcs->GetGenFinalStateNeutrinos();
            // Sort genNeutrinoCollection in descending order by Pt
            if (genNeutrinoCollection.size() > 0) {
                auto maxElemIt = std::max_element(genNeutrinoCollection.begin(), genNeutrinoCollection.end(),
                    [](const GenPtcHolder &a, const GenPtcHolder &b) {
                        return a.GetGenPtcVec().Pt() < b.GetGenPtcVec().Pt();
                    }
                );
                GenPtcHolder &leadingGenNeutrino = *maxElemIt;
                hGen_Nu_pT->Fill(leadingGenNeutrino.GetGenPtcVec().Pt(), eventWeight);
                hGen_Nu_phi->Fill(leadingGenNeutrino.GetGenPtcVec().Phi(), eventWeight);
                hGen_Nu_eta->Fill(leadingGenNeutrino.GetGenPtcVec().Eta(), eventWeight);
            }

            // Fill Gen MET
            hGen_MET_phi->Fill(cData->GenMET_phi->At(0), eventWeight);
            hGen_MET_pT->Fill(cData->GenMET_pt->At(0), eventWeight);

            // Fill LHE HT
            if (genPtcs->IsInclusiveW() || genPtcs->IsBoostedW()) {
                hLHE_HT->Fill(**(cData->LHE_HT), eventWeight);
            }
        }

        // Fill Object level histograms
        // Fill muon (tight muon only)
        if (muons->GetTightMuons().size() > 0) {
            std::vector<MuonHolder> tightMuons = muons->GetTightMuons();
            std::vector<MuonHolder>::iterator maxElemIt = std::max_element(
                tightMuons.begin(),
                tightMuons.end(),
                [](const MuonHolder& a, const MuonHolder& b) {
                    return a.GetSmearedMuonVec().Pt() < b.GetSmearedMuonVec().Pt();
                }
            );
            MuonHolder& leadingMuon = *maxElemIt;
            // TLorentzVector leadingMuonVec = leadingMuon.GetRoccoSF() == -1. ? leadingMuon.GetMuonOrgVec() : leadingMuon.GetMuonRoccoVec();
            TLorentzVector leadingMuonVec = leadingMuon.GetSmearedMuonVec();
            
            hMuon_pT->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_phi->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_eta->Fill(leadingMuonVec.Eta(), eventWeight);
            hMuon_mass->Fill(leadingMuonVec.M(), eventWeight);
            if (bIsMC) hMuon_genPartFlav->Fill(leadingMuon.GetGenPartFlav(), eventWeight);
            hMuon_trkIso->Fill(leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pfIso->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
        }

        // Fill MET
        hMET_phi->Fill(met->GetPuppiMET_phi(), eventWeight);
        hMET_pT->Fill(met->GetPuppiMET_pt(), eventWeight);

        hPFMET_phi->Fill(met->GetMET_phi(), eventWeight);
        hPFMET_pT->Fill(met->GetMET_pt(), eventWeight);

        hPFMET_corr_phi->Fill(dPFMET_corr_phi, eventWeight);
        hPFMET_corr_pT->Fill(dPFMET_corr, eventWeight);
        hPFMET_corr_Sig->Fill(met->GetMET_significance(), eventWeight);

        hResoDeepMET_phi->Fill(met->GetResoDeepMET_phi(), eventWeight);
        hResoDeepMET_pT->Fill(met->GetResoDeepMET_pt(), eventWeight);

        hRespDeepMET_phi->Fill(met->GetRespDeepMET_phi(), eventWeight);
        hRespDeepMET_pT->Fill(met->GetRespDeepMET_pt(), eventWeight);

        // Reco and fill W MT (tight muon only)
        if (muons->GetTightMuons().size() > 0) {
            std::vector<MuonHolder> tightMuons = muons->GetTightMuons();
            std::vector<MuonHolder>::iterator maxElemIt = std::max_element(
                tightMuons.begin(),
                tightMuons.end(),
                [](const MuonHolder& a, const MuonHolder& b) {
                    return a.GetSmearedMuonVec().Pt() < b.GetSmearedMuonVec().Pt();
                }
            );
            MuonHolder& leadingMuon = *maxElemIt;
            // TLorentzVector leadingMuonVec = leadingMuon.GetRoccoSF() == -1. ? leadingMuon.GetMuonOrgVec() : leadingMuon.GetMuonRoccoVec();
            TLorentzVector leadingMuonVec = leadingMuon.GetSmearedMuonVec();

            // Balance between muon and MET
            hPt_Mu_over_MET->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);

            Double_t deltaPhi = DeltaPhi(met->GetPuppiMET_phi(), leadingMuonVec.Phi());
            Double_t W_MT = CalcMT(leadingMuonVec.Pt(), met->GetPuppiMET_pt(), deltaPhi);
            
            hDeltaPhi_Mu_MET->Fill(deltaPhi, eventWeight);
            hW_MT->Fill(W_MT, eventWeight);

            // Using PFMET
            Double_t deltaPhi_PFMET = DeltaPhi(met->GetMET_phi(), leadingMuonVec.Phi());
            Double_t W_MT_PFMET = CalcMT(leadingMuonVec.Pt(), met->GetMET_pt(), deltaPhi_PFMET);
            
            hDeltaPhi_Mu_PFMET->Fill(deltaPhi_PFMET, eventWeight);
            hW_MT_PFMET->Fill(W_MT_PFMET, eventWeight);

            // Using corrected PFMET
            Double_t deltaPhi_PFMET_corr = DeltaPhi(dPFMET_corr_phi, leadingMuonVec.Phi());
            Double_t W_MT_PFMET_corr = CalcMT(leadingMuonVec.Pt(), dPFMET_corr, deltaPhi_PFMET_corr);
            
            hDeltaPhi_Mu_PFMET_corr->Fill(deltaPhi_PFMET_corr, eventWeight);
            hW_MT_PFMET_corr->Fill(W_MT_PFMET_corr, eventWeight);

            // Using ResoDeepMET
            Double_t deltaPhi_ResoDeepMET = DeltaPhi(met->GetResoDeepMET_phi(), leadingMuonVec.Phi());
            Double_t W_MT_ResoDeepMET = CalcMT(leadingMuonVec.Pt(), met->GetResoDeepMET_pt(), deltaPhi_ResoDeepMET);
            
            hDeltaPhi_Mu_ResoDeepMET->Fill(deltaPhi_ResoDeepMET, eventWeight);
            hW_MT_ResoDeepMET->Fill(W_MT_ResoDeepMET, eventWeight);

            // Using RespDeepMET
            Double_t deltaPhi_RespDeepMET = DeltaPhi(met->GetRespDeepMET_phi(), leadingMuonVec.Phi());
            Double_t W_MT_RespDeepMET = CalcMT(leadingMuonVec.Pt(), met->GetRespDeepMET_pt(), deltaPhi_RespDeepMET);

            hDeltaPhi_Mu_RespDeepMET->Fill(deltaPhi_RespDeepMET, eventWeight);
            hW_MT_RespDeepMET->Fill(W_MT_RespDeepMET, eventWeight);
        }
        // Fill Jet related histograms
        // TODO: Draw b jet pT: b jet pT if b jet is the leading jet, and b jet pT if b jet is not the leading jet
        std::vector<JetHolder> selectedJets = jets->GetJets();
        std::vector<JetHolder> selectedBJets = jets->GetBJets();
        if (!selectedJets.empty()) {
            JetHolder& leadingJet = selectedJets.at(0);
            hLeadingJet_pT->Fill(leadingJet.GetJetVec().Pt(), eventWeight);
            hLeadingJet_phi->Fill(leadingJet.GetJetVec().Phi(), eventWeight);
            hLeadingJet_eta->Fill(leadingJet.GetJetVec().Eta(), eventWeight);
            hLeadingJet_mass->Fill(leadingJet.GetJetVec().M(), eventWeight);

            for (auto& jet : selectedJets) {
                hJet_pT->Fill(jet.GetJetVec().Pt(), eventWeight);
                hJet_phi->Fill(jet.GetJetVec().Phi(), eventWeight);
                hJet_eta->Fill(jet.GetJetVec().Eta(), eventWeight);
                hJet_mass->Fill(jet.GetJetVec().M(), eventWeight);
            }
        }
        if (!selectedBJets.empty()) {
            JetHolder& leadingBJet = selectedBJets.at(0);
            hLeadingBJet_pT->Fill(leadingBJet.GetJetVec().Pt(), eventWeight);
            hLeadingBJet_phi->Fill(leadingBJet.GetJetVec().Phi(), eventWeight);
            hLeadingBJet_eta->Fill(leadingBJet.GetJetVec().Eta(), eventWeight);
            hLeadingBJet_mass->Fill(leadingBJet.GetJetVec().M(), eventWeight);

            for (auto& bjet : selectedBJets) {
                hBJet_pT->Fill(bjet.GetJetVec().Pt(), eventWeight);
                hBJet_phi->Fill(bjet.GetJetVec().Phi(), eventWeight);
                hBJet_eta->Fill(bjet.GetJetVec().Eta(), eventWeight);
                hBJet_mass->Fill(bjet.GetJetVec().M(), eventWeight);
            }
        }
        hNJet->Fill(selectedJets.size(), eventWeight);
        hNBJet->Fill(selectedBJets.size(), eventWeight);
        for (auto& jet : selectedJets) {
            hJet_btagDeepFlavB->Fill(jet.GetJet_btagDeepFlavB(), eventWeight);
        }

        // // For ABCD correlation check, fill 2D histo
        // if (bIsMC) {
        //     if (muons->GetTightMuons().size() > 0) {
        //         MuonHolder& leadingMuon = muons->GetTightMuons()[0];
        //         // Use only Gen-lv matched muons
        //         if (leadingMuon.GetGenPartIdx() != -1) {
        //             hMuon_dxy_vs_TrkRelIso_full->Fill(leadingMuon.GetDxy(), leadingMuon.GetTkRelIso(), eventWeight);
        //             hMuon_dz_vs_TrkRelIso_full->Fill(leadingMuon.GetDz(), leadingMuon.GetTkRelIso(), eventWeight);
        //             hMuon_Ip3d_vs_TrkRelIso_full->Fill(leadingMuon.GetIp3d(), leadingMuon.GetTkRelIso(), eventWeight);
        //             hMuon_SIp3d_vs_TrkRelIso_full->Fill(leadingMuon.GetSip3d(), leadingMuon.GetTkRelIso(), eventWeight);
        //             bool passX = false;
        //             if (abcd_variable == "dxy") {
        //                 passX = (std::abs(leadingMuon.GetDxy()) < abcd_variable_cut); // For dxy, pass if -cut < dxy < cut
        //             } else if (abcd_variable == "dz") {
        //                 passX = (std::abs(leadingMuon.GetDz()) < abcd_variable_cut); // For dz, pass if -cut < dxy < cut
        //             } else if (abcd_variable == "ip3d") {
        //                 passX = (leadingMuon.GetIp3d() < abcd_variable_cut); // For ip3d, pass if ip3d < cut
        //             } else if (abcd_variable == "sip3d") {
        //                 passX = (leadingMuon.GetSip3d() < abcd_variable_cut); // For sip3d, pass if sip3d < cut
        //             } else {
        //                 // abcd_variable == "none" or unrecognized: default to pass (no X-axis cut)
        //                 passX = true;
        //             }
        //             if (passX) {
        //                 hMuon_dxy_vs_TrkRelIso_pass_X->Fill(leadingMuon.GetDxy(), leadingMuon.GetTkRelIso(), eventWeight);
        //                 hMuon_dz_vs_TrkRelIso_pass_X->Fill(leadingMuon.GetDz(), leadingMuon.GetTkRelIso(), eventWeight);
        //                 hMuon_Ip3d_vs_TrkRelIso_pass_X->Fill(leadingMuon.GetIp3d(), leadingMuon.GetTkRelIso(), eventWeight);
        //                 hMuon_SIp3d_vs_TrkRelIso_pass_X->Fill(leadingMuon.GetSip3d(), leadingMuon.GetTkRelIso(), eventWeight);
        //             } else {
        //                 hMuon_dxy_vs_TrkRelIso_fail_X->Fill(leadingMuon.GetDxy(), leadingMuon.GetTkRelIso(), eventWeight);
        //                 hMuon_dz_vs_TrkRelIso_fail_X->Fill(leadingMuon.GetDz(), leadingMuon.GetTkRelIso(), eventWeight);
        //                 hMuon_Ip3d_vs_TrkRelIso_fail_X->Fill(leadingMuon.GetIp3d(), leadingMuon.GetTkRelIso(), eventWeight);
        //                 hMuon_SIp3d_vs_TrkRelIso_fail_X->Fill(leadingMuon.GetSip3d(), leadingMuon.GetTkRelIso(), eventWeight);
        //             }
        //         }    
        //     }
        // }
        
        ////////////////////////////////////////////////////////////
        //////////////// Event selection here //////////////////////
        ////////////////////////////////////////////////////////////
        // 1. HighPt Trigger
        // 2016APV: Mu50 || TkMu50 (except for 3 files in 2016B_APV_ver2)
        // For 3 files in 2016B_APV_ver2: Mu50
        // 2016: Mu50 || TkMu50
        // 2017: Mu50 || TkMu100 || OldMu100 (except for 2017B)
        // 2017B: Mu50
        // 2018: Mu50 || TkMu100 || OldMu100
        Bool_t passedTrigger = false;
        if (sEra == "2016APV" && !(cData->NoTkMu50())) {
            passedTrigger = (**(cData->HLT_Mu50) || **(cData->HLT_TkMu50));
        }
        if (sEra == "2016APV" && (cData->NoTkMu50())) {
            passedTrigger = **(cData->HLT_Mu50);
        }
        if (sEra == "2016") {
            passedTrigger = (**(cData->HLT_Mu50) || **(cData->HLT_TkMu50));
        }
        if (sEra == "2017" && !(sProcessName == "SingleMuon_Run2017B")) {
            passedTrigger = (**(cData->HLT_Mu50) || **(cData->HLT_TkMu100) || **(cData->HLT_OldMu100));
        }
        if (sEra == "2017" && sProcessName == "SingleMuon_Run2017B") {
            passedTrigger = **(cData->HLT_Mu50);
        }
        if (sEra == "2018") {
            passedTrigger = (**(cData->HLT_Mu50) || **(cData->HLT_TkMu100) || **(cData->HLT_OldMu100));
        }
        if (!passedTrigger) continue;
        dSumOfGenEvtWeight_trigger += eventWeight;

        // 2. Noise filter
        // For 2016: Do not use Flag_ecalBadCalibFilter, Flag_BadChargedCandidateFilter
        // For 2017, 2018: Do not use Flag_BadChargedCandidateFilter
        Bool_t flag_goodVertices                       =  **(cData->Flag_goodVertices);
        Bool_t flag_globalSuperTightHalo2016Filter     =  **(cData->Flag_globalSuperTightHalo2016Filter);
        Bool_t flag_HBHENoiseFilter                    =  **(cData->Flag_HBHENoiseFilter);
        Bool_t flag_HBHENoiseIsoFilter                 =  **(cData->Flag_HBHENoiseIsoFilter);
        Bool_t flag_EcalDeadCellTriggerPrimitiveFilter =  **(cData->Flag_EcalDeadCellTriggerPrimitiveFilter);
        Bool_t flag_BadPFMuonFilter                    =  **(cData->Flag_BadPFMuonFilter);
        Bool_t flag_BadPFMuonDzFilter                  =  **(cData->Flag_BadPFMuonDzFilter);
        Bool_t flag_hfNoisyHitsFilter                  =  **(cData->Flag_hfNoisyHitsFilter);
        Bool_t flag_eeBadScFilter                      =  **(cData->Flag_eeBadScFilter);
        bool passed_filter = (  flag_goodVertices                      &&
                                flag_globalSuperTightHalo2016Filter    &&
                                flag_HBHENoiseFilter                   &&
                                flag_HBHENoiseIsoFilter                &&
                                flag_EcalDeadCellTriggerPrimitiveFilter&&
                                flag_BadPFMuonFilter                   &&
                                flag_BadPFMuonDzFilter                 &&
                                flag_hfNoisyHitsFilter                 &&
                                flag_eeBadScFilter);
        if (sEra.find("2016") != std::string::npos) {
            passed_filter = passed_filter && **(cData->Flag_ecalBadCalibFilter);
        }
        if (!passed_filter) continue; // Skip event if noise filter failed
        dSumOfGenEvtWeight_filter += eventWeight;

        // 3. Require only single tight muon
        Bool_t passTightMuonRequirement = false;
        if (bDoFakeRate || bDoRealRate) {
            // If measuring fake rate, require single T or LnT muon per event
            // -> Need to update
            // For fake rate tight or real rate tight measurement, require single T muon
            // For fake rate loose or real rate loose measurement, require single T or LnT muon
            // bRequireTightMuonForMM -> true if is_fake_or_real_rate_tight is true
            if (bRequireTightMuonForMM) {
                // Require single (1, 1, 0) muon
                // No additional (1, 1, 0) or (0, 1, 0) muon
                // Check if fake rate muon's number (which should be 1) and if it passes tight obj sel
                // Below is identical with "if ( muons->GetTightMuons().size() == 1 && muons->GetFakeRateMuons().size() == 1)"
                if (muons->GetFakeRateMuons().size() == 1 && muons->GetFakeRateMuons()[0].PassTightObjSel())
                    passTightMuonRequirement = true;
            }
            else {
                if (muons->GetFakeRateMuons().size() == 1)
                    passTightMuonRequirement = true;
            }
        }
        else {
            // For nominal evt selection, require single T muon per event
            // Check fake rate muon's number (which should be 1) and if it passes tight obj sel
            if (muons->GetFakeRateMuons().size() == 1 && muons->GetFakeRateMuons()[0].PassTightObjSel())
                passTightMuonRequirement = true;
        }
        if (!passTightMuonRequirement) continue;
        dSumOfGenEvtWeight_tightMuon += eventWeight;

        // 4. Additional loose lepton veto
        // 4-1. Additional loose muon veto
        // Should be careful when vetoing due to fake rate method
        if ( muons->GetLooseMuons().size() > 0 ) continue;
        // -> This means there exists one loose muon which is not a fake-rate loose muon but a true loose muon (only passing loose ID and pT > 10, eta < 2.4 cuts)
        // 4-2. Additional electron veto
        if (electrons->GetLooseElectrons().size() > 0) continue;
        dSumOfGenEvtWeight_looseVeto += eventWeight;

        // // FOR DEBUGGING, check muon selection
        // {
        //     for (int i = 0; i < muons->GetMuons().size(); i++) {
        //         std::cout << "--------------------------------------------------------" << std::endl;
        //         std::cout << "[DEBUG] Evt num: " << iEvt << std::endl;
        //         std::cout << "[DEBUG] Muon idx: " << i << std::endl;
        //         std::cout << "[DEBUG] bDoFakeRate: " << bDoFakeRate << ", bDoRealRate: " << bDoRealRate << ", bRequireTightMuonForMM: " << bRequireTightMuonForMM << std::endl;
        //         std::cout << "[DEBUG] Muon (T, L_fake, L_obj): " << muons->GetMuons()[i].PassTightObjSel() << ", " << muons->GetMuons()[i].IsFakeRateLooseMuon() << ", " << muons->GetMuons()[i].PassLooseObjSel() << std::endl;
        //         std::cout << "[DEBUG] Muon (LnT, T): " << muons->GetMuons()[i].IsFakeRateLnTMuon() << ", " << muons->GetMuons()[i].IsFakeRateTightMuon() << std::endl;
        //         std::cout << "[DEBUG] Muon muons->GetTightMuons().size(): " << muons->GetTightMuons().size() << std::endl;
        //         std::cout << "[DEBUG] Muon muons->GetLooseMuons().size(): " << muons->GetLooseMuons().size() << std::endl;
        //         std::cout << "[DEBUG] Muon muons->GetFakeRateMuons().size(): " << muons->GetFakeRateMuons().size() << std::endl;
        //         std::cout << "--------------------------------------------------------" << std::endl;
        //     }
        // }

        // 5. MET cut (default is 0GeV, no cut on MET) -> Remove as MET seems to have error
        // MET cut (testing for Fake rate method)
        if (met->GetPuppiMET_pt() < met_pt_min) 
        {
            // std::cout << "MET cut failed: PuppiMET_pt: " << met->GetPuppiMET_pt() << std::endl;
            continue;
        }
        if (met->GetPuppiMET_pt() > met_pt_max) {
            // std::cout << "MET cut failed: PuppiMET_pt: " << met->GetPuppiMET_pt() << std::endl;
            continue;
        }
        // if (met->GetMET_significance() < met_significance_min) {
        //     std::cout << "MET cut failed: MET_significance: " << met->GetMET_significance() << std::endl;
        //     continue;
        // }
        // if (met->GetMET_significance() > met_significance_max) {
        //     std::cout << "MET cut failed: MET_significance: " << met->GetMET_significance() << std::endl;
        //     continue;
        // }
        dSumOfGenEvtWeight_MET += eventWeight;

        // 6. b-veto, if leading jet is a b-jet then veto the event
        if (do_bveto) {
            if (bveto_ver == 1) {
                if ( (iNBJet > 0) && bIsLeadingJetBJet ) continue; // B veto version 1: veto if leading jet is a b-jet
            } else if (bveto_ver == 2) {
                if ( iNBJet > 0 ) continue; // B veto version 2: veto if any b-jet is present
            } else {
                // Fail-closed for unexpected values (should be validated by Config)
                continue;
            }
        }
        dSumOfGenEvtWeight_BVeto += eventWeight;

        // 7. Calculate W MT: Fill 2 different histograms (no W transverse mass cut, W transverse mass > 200 GeV)
        // Using PUPPI MET for this cut
        // Leading muon = Tight muon if 1. Nominal event selection (not fake rate or real rate), 2. Is fake or real rate measurement, with tight muon requirement
        // Else, leading muon = matrix method Loose muon
        // DEBUG

        MuonHolder& leadingMuon = ((bDoFakeRate || bDoRealRate) && !bRequireTightMuonForMM) ? muons->GetFakeRateMuons()[0] : muons->GetTightMuons()[0];
        // TLorentzVector leadingMuonVec = leadingMuon.GetRoccoSF() == -1. ? leadingMuon.GetMuonOrgVec() : leadingMuon.GetMuonRoccoVec();
        TLorentzVector leadingMuonVec = leadingMuon.GetSmearedMuonVec();
        Int_t leadingMuonGenMatchIdx = leadingMuon.GetGenPartIdx();
        Double_t deltaPhi = DeltaPhi(met->GetPuppiMET_phi(), leadingMuonVec.Phi());
        Double_t W_MT = CalcMT(leadingMuonVec.Pt(), met->GetPuppiMET_pt(), deltaPhi);

        // Using PFMET
        Double_t deltaPhi_PFMET = DeltaPhi(met->GetMET_phi(), leadingMuonVec.Phi());
        Double_t W_MT_PFMET = CalcMT(leadingMuonVec.Pt(), met->GetMET_pt(), deltaPhi_PFMET);

        // Using corrected PFMET
        Double_t deltaPhi_PFMET_corr = DeltaPhi(dPFMET_corr_phi, leadingMuonVec.Phi());
        Double_t W_MT_PFMET_corr = CalcMT(leadingMuonVec.Pt(), dPFMET_corr, deltaPhi_PFMET_corr);

        // Using ResoDeepMET
        Double_t deltaPhi_ResoDeepMET = DeltaPhi(met->GetResoDeepMET_phi(), leadingMuonVec.Phi());
        Double_t W_MT_ResoDeepMET = CalcMT(leadingMuonVec.Pt(), met->GetResoDeepMET_pt(), deltaPhi_ResoDeepMET);

        // Using RespDeepMET
        Double_t deltaPhi_RespDeepMET = DeltaPhi(met->GetRespDeepMET_phi(), leadingMuonVec.Phi());
        Double_t W_MT_RespDeepMET = CalcMT(leadingMuonVec.Pt(), met->GetRespDeepMET_pt(), deltaPhi_RespDeepMET);


        // Delta phi cut -> Not used for event selection
        // This is only for background estimation using ABCD method
        if (deltaPhi < delta_phi_min) continue;
        if (deltaPhi > delta_phi_max) continue;
        // pT/MET cut -> Not used for event selection
        // This is only for background estimation using ABCD method
        Double_t pTOverMET = (leadingMuonVec.Pt() / met->GetPuppiMET_pt());
        if (pTOverMET < pTOverMET_min) continue;
        if (pTOverMET > pTOverMET_max) continue;

        // Hadronic recoil vector components, for later use in ABCD method
        Double_t ux = 0., uy = 0., u = 0., u_par = 0., u_perp = 0.;
        computeRecoil_muonAxis(leadingMuonVec, met->GetPuppiMET_pt(), met->GetPuppiMET_phi(), ux, uy, u, u_par, u_perp);
        // Calculate min( DeltaPhi(MET, Jet) ), for later use in ABCD method
        Double_t min_deltaPhi_MET_Jet = 1000.;
        Double_t min_deltaR_mu_Jet = 1000.;
        Double_t relative_pT_mu_Jet = 9999.;
        Double_t mupT_over_jetpT = 9999.;
        Double_t uT_over_muonpT = u / leadingMuonVec.Pt();
        Double_t uT_over_MET = u / met->GetPuppiMET_pt();
        Int_t closestJetIndex = -1;
        for (Int_t i = 0; i < selectedJets.size(); i++) {
            JetHolder& jet = selectedJets.at(i);
            Double_t deltaPhi_Jet = DeltaPhi(jet.GetJetVec().Phi(), met->GetPuppiMET_phi());
            if (deltaPhi_Jet < min_deltaPhi_MET_Jet) {
                min_deltaPhi_MET_Jet = deltaPhi_Jet;
            }

            Double_t dR = leadingMuonVec.DeltaR(jet.GetJetVec());
            if (dR < min_deltaR_mu_Jet) {
                min_deltaR_mu_Jet = dR;
                closestJetIndex = i;
            }
        }
        if (closestJetIndex != -1) {
            mupT_over_jetpT = leadingMuonVec.Pt() / selectedJets.at(closestJetIndex).GetJetVec().Pt();
            relative_pT_mu_Jet = computePtRel(leadingMuonVec, selectedJets.at(closestJetIndex).GetJetVec());
        }
        Double_t deltaPhi_MET_Jet = 1000.;
        Double_t deltaPhi_uT_Jet = 1000.;
        if (!selectedJets.empty()) {
            JetHolder& leadingJet = selectedJets.at(0);
            deltaPhi_MET_Jet = DeltaPhi(leadingJet.GetJetVec().Phi(), met->GetPuppiMET_phi());
            deltaPhi_uT_Jet = computeDeltaPhi_uT_jet(ux, uy, u, leadingJet.GetJetVec());
        }
        // Set charge category for histograms
        HistQCat::SetCurrentCharge(static_cast<int>(leadingMuon.Charge()));

        // Additional event selection for fake rate estimation
        // FIXME: The cuts should be configurable using config file
        if (bDoFakeRate) {
            Int_t nJets = selectedJets.size();
            hNJet_for_fakeRate->Fill(nJets, eventWeight);

            // 1. Require dPhi(mu, MET) < pi/6 -> skip for now
            if (std::abs(deltaPhi) > (M_PI / 6.)) continue;

            hMuon_pT_fakeRate_BeforeDxy->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_absEta_fakeRate_BeforeDxy->Fill(std::abs(leadingMuonVec.Eta()), eventWeight);
            hMuon_absEta_vs_pT_fakeRate_BeforeDxy->Fill(std::abs(leadingMuonVec.Eta()), leadingMuonVec.Pt(), eventWeight);
            // 2. For d0 significance cut in ATLAS -> For now, use dxy or ip3d or sip3d cut
            // For dxy -> require |dxy| > 0.01 cm to make QCD enriched region
            // For ip3d -> require ip3d > 0.02
            // For sip3d -> require sip3d > 3
            if (std::abs(leadingMuon.GetDxy()) < 0.01) continue;
            // (leadingMuon.GetIp3d() > 0.02) continue;
            // (leadingMuon.GetSip3d() > 3) continue;

            hMuon_pT_fakeRate_BeforeMET->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_absEta_fakeRate_BeforeMET->Fill(std::abs(leadingMuonVec.Eta()), eventWeight);
            hMuon_absEta_vs_pT_fakeRate_BeforeMET->Fill(std::abs(leadingMuonVec.Eta()), leadingMuonVec.Pt(), eventWeight);
            // 3. Require MET < 65 GeV
            if (met->GetPuppiMET_pt() > 65.) continue;

            hMuon_pT_fakeRate_BeforeNJet->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_absEta_fakeRate_BeforeNJet->Fill(std::abs(leadingMuonVec.Eta()), eventWeight);
            hMuon_absEta_vs_pT_fakeRate_BeforeNJet->Fill(std::abs(leadingMuonVec.Eta()), leadingMuonVec.Pt(), eventWeight);
            // 4. Require at least 1 jet
            if (nJets < 1) continue; // For fake rate, use events with NJet >= 1

            hMuon_pT_fakeRate_BeforeJetPt->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_absEta_fakeRate_BeforeJetPt->Fill(std::abs(leadingMuonVec.Eta()), eventWeight);
            hMuon_absEta_vs_pT_fakeRate_BeforeJetPt->Fill(std::abs(leadingMuonVec.Eta()), leadingMuonVec.Pt(), eventWeight);
            // 5. Require di-jet topology -> Require dPhi(jet, mu) > 5pi/6, with jet pT > 40 GeV
            Double_t dPhi_Jet_Mu = 0.;
            Bool_t bIsDiJetTopology = false;
            Bool_t bPassDiJetPtCut = false;
            Bool_t bPassDiJetDPhiCut = false;
            for (Int_t i = 0; i < selectedJets.size(); i++) {
                JetHolder& jet = selectedJets.at(i);
                dPhi_Jet_Mu = DeltaPhi(jet.GetJetVec().Phi(), leadingMuonVec.Phi());
                // Fill for all jet candidates
                hJet_pT_for_fakeRate_overall->Fill(jet.GetJetVec().Pt(), eventWeight);
                hJet_phi_for_fakeRate_overall->Fill(jet.GetJetVec().Phi(), eventWeight);
                hJet_eta_for_fakeRate_overall->Fill(jet.GetJetVec().Eta(), eventWeight);
                hJet_mass_for_fakeRate_overall->Fill(jet.GetJetVec().M(), eventWeight);
                hDeltaPhi_Jet_Mu_for_fakeRate_overall->Fill(std::abs(dPhi_Jet_Mu), eventWeight);

                if (jet.GetJetVec().Pt() > 40.) bPassDiJetPtCut = true;
                if (bPassDiJetPtCut && std::abs(dPhi_Jet_Mu) > (5.*M_PI/6.)) bPassDiJetDPhiCut = true;

                if (bPassDiJetPtCut && bPassDiJetDPhiCut) {
                    bIsDiJetTopology = true;
                    hHas_DiJetTopology->Fill(1, eventWeight);
                    hJet_pT_for_fakeRate->Fill(jet.GetJetVec().Pt(), eventWeight);
                    hJet_phi_for_fakeRate->Fill(jet.GetJetVec().Phi(), eventWeight);
                    hJet_eta_for_fakeRate->Fill(jet.GetJetVec().Eta(), eventWeight);
                    hJet_mass_for_fakeRate->Fill(jet.GetJetVec().M(), eventWeight);
                    hDeltaPhi_Jet_Mu_for_fakeRate->Fill(std::abs(dPhi_Jet_Mu), eventWeight);
                    break;
                }
            }

            if (bPassDiJetPtCut) {
                hMuon_pT_fakeRate_BeforeJetDPhi->Fill(leadingMuonVec.Pt(), eventWeight);
                hMuon_absEta_fakeRate_BeforeJetDPhi->Fill(std::abs(leadingMuonVec.Eta()), eventWeight);
                hMuon_absEta_vs_pT_fakeRate_BeforeJetDPhi->Fill(std::abs(leadingMuonVec.Eta()), leadingMuonVec.Pt(), eventWeight);
            }

            if (!bIsDiJetTopology) {
                hHas_DiJetTopology->Fill(0, eventWeight);
                continue;
            }
        }

        // {
        //     for (int i = 0; i < muons->GetMuons().size(); i++) {
        //         std::cout << "--------------------------------------------------------" << std::endl;
        //         std::cout << "[DEBUG] Evt num: " << iEvt << std::endl;
        //         std::cout << "[DEBUG] Muon idx: " << i << std::endl;
        //         std::cout << "[DEBUG] bDoFakeRate: " << bDoFakeRate << ", bDoRealRate: " << bDoRealRate << ", bRequireTightMuonForMM: " << bRequireTightMuonForMM << std::endl;
        //         std::cout << "[DEBUG] Muon (T, L_fake, L_obj): " << muons->GetMuons()[i].PassTightObjSel() << ", " << muons->GetMuons()[i].IsFakeRateLooseMuon() << ", " << muons->GetMuons()[i].PassLooseObjSel() << std::endl;
        //         std::cout << "[DEBUG] Muon (LnT, T): " << muons->GetMuons()[i].IsFakeRateLnTMuon() << ", " << muons->GetMuons()[i].IsFakeRateTightMuon() << std::endl;
        //         std::cout << "--------------------------------------------------------" << std::endl;
        //     }
        // }
        ////////////////////////////////////////////////////////////
        //////// Fill histograms after event selection /////////////
        ////////////////////////////////////////////////////////////

        // 8. W mass > 200 GeV (final event selection part)
        // W MT type is configurable via YAML key: event_selection.w_mt_type
        Double_t W_MT_for_cut = W_MT; // default: PUPPI
        if (w_mt_type == "PFMET") W_MT_for_cut = W_MT_PFMET_corr;
        else if (w_mt_type == "ResoDeepMET") W_MT_for_cut = W_MT_ResoDeepMET;
        else if (w_mt_type == "RespDeepMET") W_MT_for_cut = W_MT_RespDeepMET;
        if (W_MT_for_cut < w_mt_min) continue;
        if (W_MT_for_cut > w_mt_max) continue;
        iEvtAfterEvtSel++;

        dSumOfGenEvtWeight_WMT200 += eventWeight;
        if (leadingMuon.Charge() > 0) dSumOfGenEvtWeight_WMT200_plus += eventWeight;
        else if (leadingMuon.Charge() < 0) dSumOfGenEvtWeight_WMT200_minus += eventWeight;
        if (W_MT < 500.) dSumOfGenEvtWeight_WMT200To500 += eventWeight;
        else if (W_MT < 1000.) dSumOfGenEvtWeight_WMT500To1000 += eventWeight;
        else if (W_MT < 2000.) dSumOfGenEvtWeight_WMT1000To2000 += eventWeight;
        else dSumOfGenEvtWeight_WMT2000ToInf += eventWeight;

        // // 2D histo for ABCD
        // hMuon_dxy_vs_TrkRelIso_full_after_Wmass200->Fill(leadingMuon.GetDxy(), leadingMuon.GetTkRelIso(), eventWeight);
        // hMuon_dz_vs_TrkRelIso_full_after_Wmass200->Fill(leadingMuon.GetDz(), leadingMuon.GetTkRelIso(), eventWeight);
        // hMuon_Ip3d_vs_TrkRelIso_full_after_Wmass200->Fill(leadingMuon.GetIp3d(), leadingMuon.GetTkRelIso(), eventWeight);
        // hMuon_SIp3d_vs_TrkRelIso_full_after_Wmass200->Fill(leadingMuon.GetSip3d(), leadingMuon.GetTkRelIso(), eventWeight);

        // 1D histo for ABCD
        hHadronicRecoil_uX_after_Wmass200->Fill(ux, eventWeight);
        hHadronicRecoil_uY_after_Wmass200->Fill(uy, eventWeight);
        hHadronicRecoil_uT_after_Wmass200->Fill(u, eventWeight);
        hHadronicRecoil_uParallel_after_Wmass200->Fill(u_par, eventWeight);
        hHadronicRecoil_uPerpend_after_Wmass200->Fill(u_perp, eventWeight);
        hHadronicRecoil_uToverMuonpT_after_Wmass200->Fill(uT_over_muonpT, eventWeight);
        hHadronicRecoil_uToverMET_after_Wmass200->Fill(uT_over_MET, eventWeight);
        hMinDeltaPhi_MET_Jet_after_Wmass200->Fill(min_deltaPhi_MET_Jet, eventWeight);
        hDeltaPhi_MET_LeadingJet_after_Wmass200->Fill(deltaPhi_MET_Jet, eventWeight);
        hDeltaPhi_uT_LeadingJet_after_Wmass200->Fill(deltaPhi_uT_Jet, eventWeight);
        hMuonIp3D_after_Wmass200->Fill(leadingMuon.GetIp3d(), eventWeight);
        hMuonSIp3D_after_Wmass200->Fill(leadingMuon.GetSip3d(), eventWeight);
        hMupTOverJetpT_after_Wmass200->Fill(mupT_over_jetpT, eventWeight);
        hRelpTMuJet_after_Wmass200->Fill(relative_pT_mu_Jet, eventWeight);

        // W MT resolution study with MET types
        if (bIsMC) {
            // Fill Gen Muon
            std::vector<GenPtcHolder> genMuonCollection = genPtcs->GetGenFinalStateMuons();
            // Sort genMuonCollection in descending order by Pt
            if (genMuonCollection.size() > 0) {
                auto maxElemIt = std::max_element(genMuonCollection.begin(), genMuonCollection.end(),
                    [](const GenPtcHolder &a, const GenPtcHolder &b) {
                        return a.GetGenPtcVec().Pt() < b.GetGenPtcVec().Pt();
                    }
                );
                GenPtcHolder &leadingGenMuon = *maxElemIt;
                hGen_Muon_pT_after_Wmass200->Fill(leadingGenMuon.GetGenPtcVec().Pt(), eventWeight);
                hGen_Muon_phi_after_Wmass200->Fill(leadingGenMuon.GetGenPtcVec().Phi(), eventWeight);
                hGen_Muon_eta_after_Wmass200->Fill(leadingGenMuon.GetGenPtcVec().Eta(), eventWeight);
                // W MT resolution study with MET types
                // Gen-lv W MT uses GenMET + GenMuon, not GenNeutrino + GenMuon
                Double_t deltaPhi_GenMuon_GenMET = DeltaPhi(cData->GenMET_phi->At(0), leadingGenMuon.GetGenPtcVec().Phi());
                Double_t W_MT_GenMuon_GenMET = CalcMT(leadingGenMuon.GetGenPtcVec().Pt(), cData->GenMET_pt->At(0), deltaPhi_GenMuon_GenMET);
                // Fill Gen-lv W MT resolution study histograms
                hW_MT_GenMuon_GenMET_after_Wmass200->Fill(W_MT_GenMuon_GenMET, eventWeight);
            }

            // Fill Gen Neutrino
            std::vector<GenPtcHolder> genNeutrinoCollection = genPtcs->GetGenFinalStateNeutrinos();
            if (genNeutrinoCollection.size() > 0) {
                auto maxElemIt = std::max_element(genNeutrinoCollection.begin(), genNeutrinoCollection.end(),
                    [](const GenPtcHolder &a, const GenPtcHolder &b) {
                        return a.GetGenPtcVec().Pt() < b.GetGenPtcVec().Pt();
                    }
                );
                GenPtcHolder &leadingGenNeutrino = *maxElemIt;
                hGen_Nu_pT_after_Wmass200->Fill(leadingGenNeutrino.GetGenPtcVec().Pt(), eventWeight);
                hGen_Nu_phi_after_Wmass200->Fill(leadingGenNeutrino.GetGenPtcVec().Phi(), eventWeight);
                hGen_Nu_eta_after_Wmass200->Fill(leadingGenNeutrino.GetGenPtcVec().Eta(), eventWeight);
            }

            // Fill Gen MET
            hGen_MET_phi_after_Wmass200->Fill(cData->GenMET_phi->At(0), eventWeight);
            hGen_MET_pT_after_Wmass200->Fill(cData->GenMET_pt->At(0), eventWeight);

            // Fill LHE HT
            if (genPtcs->IsInclusiveW() || genPtcs->IsBoostedW()) {
                hLHE_HT_after_Wmass200->Fill(**(cData->LHE_HT), eventWeight);
            }

            // Fill inclusive Gen W
            if (genPtcs->FoundW()) {
                const TLorentzVector genW = genPtcs->GetGenW();
                hGen_W_pT_after_Wmass200->Fill(genW.Pt(), eventWeight);
                hGen_W_eta_after_Wmass200->Fill(genW.Eta(), eventWeight);
                hGen_W_phi_after_Wmass200->Fill(genW.Phi(), eventWeight);
                hGen_W_mass_after_Wmass200->Fill(genW.M(), eventWeight);
                hGen_W_MT_after_Wmass200->Fill(genW.Mt(), eventWeight);

                if ( genPtcs->IsWToMuNu() || genPtcs->IsWToTauNuToMuNu() ) {
                    hGen_WToMuNu_pT_after_Wmass200->Fill(genW.Pt(), eventWeight);
                    hGen_WToMuNu_eta_after_Wmass200->Fill(genW.Eta(), eventWeight);
                    hGen_WToMuNu_phi_after_Wmass200->Fill(genW.Phi(), eventWeight);
                    hGen_WToMuNu_mass_after_Wmass200->Fill(genW.M(), eventWeight);
                    hGen_WToMuNu_MT_after_Wmass200->Fill(genW.Mt(), eventWeight);
                }
            }
        }

        // Fill Object level histograms
        // Since this is after event selection, there's only one tight muon

        // For real rate estimation, use only gen-matched muon
        // For now, consider the leadingMuonGenMatchIdx != -1 muons to be matched
        if (bDoRealRate && leadingMuonGenMatchIdx != -1) {
            hMuon_pT_after_Wmass200_VarBin->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_absEta_after_Wmass200_VarBin->Fill(std::abs(leadingMuonVec.Eta()), eventWeight);
            hMuon_absEta_vs_pT_after_Wmass200_VarBin->Fill(std::abs(leadingMuonVec.Eta()), leadingMuonVec.Pt(), eventWeight);
        }
        // For fake rate estimation, no need to use gen matched muon
        if (bDoFakeRate) {
            hMuon_pT_after_Wmass200_VarBin->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_absEta_after_Wmass200_VarBin->Fill(std::abs(leadingMuonVec.Eta()), eventWeight);
            hMuon_absEta_vs_pT_after_Wmass200_VarBin->Fill(std::abs(leadingMuonVec.Eta()), leadingMuonVec.Pt(), eventWeight);
        }
        // Fill muon (tight muon only)
        hMuon_pT_after_Wmass200->Fill(leadingMuonVec.Pt(), eventWeight);
        hMuon_pT_after_Wmass200_40GeVBin->Fill(leadingMuonVec.Pt(), eventWeight);
        hMuon_pT_after_Wmass200_80GeVBin->Fill(leadingMuonVec.Pt(), eventWeight);
        hMuon_phi_after_Wmass200->Fill(leadingMuonVec.Phi(), eventWeight);
        hMuon_eta_after_Wmass200->Fill(leadingMuonVec.Eta(), eventWeight);
        hMuon_mass_after_Wmass200->Fill(leadingMuonVec.M(), eventWeight);
        hMuon_nStations_after_Wmass200->Fill(leadingMuon.GetNStations(), eventWeight);
        hMuon_nTrackerLayers_after_Wmass200->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
        hMuon_dxy_after_Wmass200->Fill(leadingMuon.GetDxy(), eventWeight);
        hMuon_dz_after_Wmass200->Fill(leadingMuon.GetDz(), eventWeight);
        hMuon_ptUncertainty_after_Wmass200->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
        hMuon_trkIso_after_Wmass200->Fill(leadingMuon.GetTkRelIso(), eventWeight);
        hMuon_pfIso_after_Wmass200->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
        hMuon_TkAbsIso_after_Wmass200->Fill(leadingMuon.GetTkAbsIso(), eventWeight);
        hMuon_PFAbsIso04_after_Wmass200->Fill(leadingMuon.GetPFAbsIso04_all(), eventWeight);
        if (bIsMC) hMuon_genPartFlav_after_Wmass200->Fill(leadingMuon.GetGenPartFlav(), eventWeight);

        // Fill MET
        hMET_phi_after_Wmass200->Fill(met->GetPuppiMET_phi(), eventWeight);
        hMET_pT_after_Wmass200->Fill(met->GetPuppiMET_pt(), eventWeight);
        hMET_pT_after_Wmass200_40GeVBin->Fill(met->GetPuppiMET_pt(), eventWeight);
        hMET_pT_after_Wmass200_80GeVBin->Fill(met->GetPuppiMET_pt(), eventWeight);

        hPFMET_phi_after_Wmass200->Fill(met->GetMET_phi(), eventWeight);
        hPFMET_pT_after_Wmass200->Fill(met->GetMET_pt(), eventWeight);
        hPFMET_pT_after_Wmass200_40GeVBin->Fill(met->GetMET_pt(), eventWeight);
        hPFMET_pT_after_Wmass200_80GeVBin->Fill(met->GetMET_pt(), eventWeight);

        hPFMET_corr_phi_after_Wmass200->Fill(dPFMET_corr_phi, eventWeight);
        hPFMET_corr_pT_after_Wmass200->Fill(dPFMET_corr, eventWeight);
        hPFMET_corr_pT_after_Wmass200_40GeVBin->Fill(dPFMET_corr, eventWeight);
        hPFMET_corr_pT_after_Wmass200_80GeVBin->Fill(dPFMET_corr, eventWeight);
        hPFMET_corr_Sig_after_Wmass200->Fill(met->GetMET_significance(), eventWeight);

        hResoDeepMET_phi_after_Wmass200->Fill(met->GetResoDeepMET_phi(), eventWeight);
        hResoDeepMET_pT_after_Wmass200->Fill(met->GetResoDeepMET_pt(), eventWeight);
        hResoDeepMET_pT_after_Wmass200_40GeVBin->Fill(met->GetResoDeepMET_pt(), eventWeight);
        hResoDeepMET_pT_after_Wmass200_80GeVBin->Fill(met->GetResoDeepMET_pt(), eventWeight);

        hRespDeepMET_phi_after_Wmass200->Fill(met->GetRespDeepMET_phi(), eventWeight);
        hRespDeepMET_pT_after_Wmass200->Fill(met->GetRespDeepMET_pt(), eventWeight);
        hRespDeepMET_pT_after_Wmass200_40GeVBin->Fill(met->GetRespDeepMET_pt(), eventWeight);
        hRespDeepMET_pT_after_Wmass200_80GeVBin->Fill(met->GetRespDeepMET_pt(), eventWeight);
        
        // Balance between muon and MET
        hPt_Mu_over_MET_after_Wmass200->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
        hPt_Mu_over_PFMET_after_Wmass200->Fill(leadingMuonVec.Pt() / met->GetMET_pt(), eventWeight);
        hPt_Mu_over_PFMET_corr_after_Wmass200->Fill(leadingMuonVec.Pt() / dPFMET_corr, eventWeight);
        hPt_Mu_over_ResoDeepMET_after_Wmass200->Fill(leadingMuonVec.Pt() / met->GetResoDeepMET_pt(), eventWeight);
        hPt_Mu_over_RespDeepMET_after_Wmass200->Fill(leadingMuonVec.Pt() / met->GetRespDeepMET_pt(), eventWeight);

        // Jet histograms
        hNJet_after_Wmass200->Fill(selectedJets.size(), eventWeight);
        hNBJet_after_Wmass200->Fill(selectedBJets.size(), eventWeight);
        if (!selectedJets.empty()) {
            for( auto& jet : selectedJets) {
                hJet_pT_after_Wmass200->Fill(jet.GetJetVec().Pt(), eventWeight);
                hJet_phi_after_Wmass200->Fill(jet.GetJetVec().Phi(), eventWeight);
                hJet_eta_after_Wmass200->Fill(jet.GetJetVec().Eta(), eventWeight);
                hJet_mass_after_Wmass200->Fill(jet.GetJetVec().M(), eventWeight);
            }
        }
        if (!selectedBJets.empty()) {
            for( auto& bjet : selectedBJets) {
                hBJet_pT_after_Wmass200->Fill(bjet.GetJetVec().Pt(), eventWeight);
                hBJet_phi_after_Wmass200->Fill(bjet.GetJetVec().Phi(), eventWeight);
                hBJet_eta_after_Wmass200->Fill(bjet.GetJetVec().Eta(), eventWeight);
                hBJet_mass_after_Wmass200->Fill(bjet.GetJetVec().M(), eventWeight);
            }
        }

        // Fill reconstructed W MT
        // Using PUPPI MET
        hDeltaPhi_Mu_MET_after_Wmass200->Fill(deltaPhi, eventWeight);
        hW_MT_after_Wmass200->Fill(W_MT, eventWeight);
        hW_MT_after_Wmass200_40GeVBin->Fill(W_MT, eventWeight);
        hW_MT_after_Wmass200_80GeVBin->Fill(W_MT, eventWeight);
        hW_MT_after_Wmass200_OptBin->Fill(W_MT, eventWeight);
        // Using PFMET
        hDeltaPhi_Mu_PFMET_after_Wmass200->Fill(deltaPhi_PFMET, eventWeight);
        hW_MT_PFMET_after_Wmass200->Fill(W_MT_PFMET, eventWeight);
        hW_MT_PFMET_after_Wmass200_40GeVBin->Fill(W_MT_PFMET, eventWeight);
        hW_MT_PFMET_after_Wmass200_80GeVBin->Fill(W_MT_PFMET, eventWeight);
        // Using corrected PFMET
        hDeltaPhi_Mu_PFMET_corr_after_Wmass200->Fill(deltaPhi_PFMET_corr, eventWeight);
        hW_MT_PFMET_corr_after_Wmass200->Fill(W_MT_PFMET_corr, eventWeight);
        hW_MT_PFMET_corr_after_Wmass200_40GeVBin->Fill(W_MT_PFMET_corr, eventWeight);
        hW_MT_PFMET_corr_after_Wmass200_80GeVBin->Fill(W_MT_PFMET_corr, eventWeight);
        hW_MT_PFMET_corr_after_Wmass200_OptBin->Fill(W_MT_PFMET_corr, eventWeight);
        // Using ResoDeepMET
        hDeltaPhi_Mu_ResoDeepMET_after_Wmass200->Fill(deltaPhi_ResoDeepMET, eventWeight);
        hW_MT_ResoDeepMET_after_Wmass200->Fill(W_MT_ResoDeepMET, eventWeight);
        hW_MT_ResoDeepMET_after_Wmass200_40GeVBin->Fill(W_MT_ResoDeepMET, eventWeight);
        hW_MT_ResoDeepMET_after_Wmass200_80GeVBin->Fill(W_MT_ResoDeepMET, eventWeight);
        // Using RespDeepMET
        hDeltaPhi_Mu_RespDeepMET_after_Wmass200->Fill(deltaPhi_RespDeepMET, eventWeight);
        hW_MT_RespDeepMET_after_Wmass200->Fill(W_MT_RespDeepMET, eventWeight);
        hW_MT_RespDeepMET_after_Wmass200_40GeVBin->Fill(W_MT_RespDeepMET, eventWeight);
        hW_MT_RespDeepMET_after_Wmass200_80GeVBin->Fill(W_MT_RespDeepMET, eventWeight);
        
        // Fill muon plots for forward region (2.0 < |eta| < 2.4)
        if (std::abs(leadingMuonVec.Eta()) > 2.0) {
            hMuon_pT_after_Wmass200_forward->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_pT_after_Wmass200_40GeVBin_forward->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_pT_after_Wmass200_80GeVBin_forward->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_phi_after_Wmass200_forward->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_eta_after_Wmass200_forward->Fill(leadingMuonVec.Eta(), eventWeight);
            hMuon_mass_after_Wmass200_forward->Fill(leadingMuonVec.M(), eventWeight);
            hMuon_nStations_after_Wmass200_forward->Fill(leadingMuon.GetNStations(), eventWeight);
            hMuon_nTrackerLayers_after_Wmass200_forward->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
            hMuon_dxy_after_Wmass200_forward->Fill(leadingMuon.GetDxy(), eventWeight);
            hMuon_dz_after_Wmass200_forward->Fill(leadingMuon.GetDz(), eventWeight);
            hMuon_ptUncertainty_after_Wmass200_forward->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
            hMuon_trkIso_after_Wmass200_forward->Fill(leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pfIso_after_Wmass200_forward->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
            hMuon_TkAbsIso_after_Wmass200_forward->Fill(leadingMuon.GetTkAbsIso(), eventWeight);
            hMuon_PFAbsIso04_after_Wmass200_forward->Fill(leadingMuon.GetPFAbsIso04_all(), eventWeight);
            if (bIsMC) hMuon_genPartFlav_after_Wmass200_forward->Fill(leadingMuon.GetGenPartFlav(), eventWeight);

            hMET_after_Wmass200_forward->Fill(met->GetPuppiMET_pt(), eventWeight);
            hMET_phi_after_Wmass200_forward->Fill(met->GetPuppiMET_phi(), eventWeight);
            hPFMET_corr_Sig_after_Wmass200_forward->Fill(met->GetMET_significance(), eventWeight);
            hW_MT_func_after_Wmass200_OptBin_forward->Fill(W_MT, eventWeight);

            hPt_Mu_over_MET_after_Wmass200_forward->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
            hDeltaPhi_Mu_MET_func_after_Wmass200_forward->Fill(deltaPhi, eventWeight);

            hNJet_after_Wmass200_forward->Fill(selectedJets.size(), eventWeight);
            hNBJet_after_Wmass200_forward->Fill(selectedBJets.size(), eventWeight);
            if (!selectedJets.empty()) {
                for( auto& jet : selectedJets) {
                    hJet_pT_after_Wmass200_forward->Fill(jet.GetJetVec().Pt(), eventWeight);
                    hJet_phi_after_Wmass200_forward->Fill(jet.GetJetVec().Phi(), eventWeight);
                    hJet_eta_after_Wmass200_forward->Fill(jet.GetJetVec().Eta(), eventWeight);
                    hJet_mass_after_Wmass200_forward->Fill(jet.GetJetVec().M(), eventWeight);
                }
            }
            if (!selectedBJets.empty()) {
                for( auto& bjet : selectedBJets) {
                    hBJet_pT_after_Wmass200_forward->Fill(bjet.GetJetVec().Pt(), eventWeight);
                    hBJet_phi_after_Wmass200_forward->Fill(bjet.GetJetVec().Phi(), eventWeight);
                    hBJet_eta_after_Wmass200_forward->Fill(bjet.GetJetVec().Eta(), eventWeight);
                    hBJet_mass_after_Wmass200_forward->Fill(bjet.GetJetVec().M(), eventWeight);
                }
            }
        }

        // Determine ABCD X-axis pass/fail
        // For dxy, dz: pass if |variable| < cut  (symmetric window around 0)
        // For ip3d, sip3d: pass if variable < cut (one-sided)
        bool passX = false;
        if (abcd_variable == "dxy") {
            passX = (std::abs(leadingMuon.GetDxy()) < abcd_variable_cut); // For dxy, pass if -cut < dxy < cut
        } else if (abcd_variable == "dz") {
            passX = (std::abs(leadingMuon.GetDz()) < abcd_variable_cut); // For dz, pass if -cut < dxy < cut
        } else if (abcd_variable == "ip3d") {
            passX = (leadingMuon.GetIp3d() < abcd_variable_cut); // For ip3d, pass if ip3d < cut
        } else if (abcd_variable == "sip3d") {
            passX = (leadingMuon.GetSip3d() < abcd_variable_cut); // For sip3d, pass if sip3d < cut
        } else {
            // abcd_variable == "none" or unrecognized: default to pass (no X-axis cut)
            passX = true;
        }

        // Fill ABCD related histograms for passing X
        if (passX) {
            hMuon_pT_pass_X_after_Wmass200->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_phi_pass_X_after_Wmass200->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_eta_pass_X_after_Wmass200->Fill(leadingMuonVec.Eta(), eventWeight);
            hMuon_dxy_pass_X_after_Wmass200->Fill(leadingMuon.GetDxy(), eventWeight);
            hMuon_dz_pass_X_after_Wmass200->Fill(leadingMuon.GetDz(), eventWeight);
            hMuonIp3D_pass_X_after_Wmass200->Fill(leadingMuon.GetIp3d(), eventWeight);
            hMuonSIp3D_pass_X_after_Wmass200->Fill(leadingMuon.GetSip3d(), eventWeight);
            hMuon_ptUncertainty_pass_X_after_Wmass200->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
            hMuon_nStations_pass_X_after_Wmass200->Fill(leadingMuon.GetNStations(), eventWeight);
            hMuon_nTrackerLayers_pass_X_after_Wmass200->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
            hMuon_genPartFlav_pass_X_after_Wmass200->Fill(leadingMuon.GetGenPartFlav(), eventWeight);
            hMuon_trkIso_pass_X_after_Wmass200->Fill(leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pfIso_pass_X_after_Wmass200->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
            hMuon_TkAbsIso_pass_X_after_Wmass200->Fill(leadingMuon.GetTkAbsIso(), eventWeight);
            hMuon_PFAbsIso04_pass_X_after_Wmass200->Fill(leadingMuon.GetPFAbsIso04_all(), eventWeight);
            hMET_phi_pass_X_after_Wmass200->Fill(met->GetPuppiMET_phi(), eventWeight);
            hMET_pT_pass_X_after_Wmass200->Fill(met->GetPuppiMET_pt(), eventWeight);
            hPt_Mu_over_MET_pass_X_after_Wmass200->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
            hDeltaPhi_Mu_MET_pass_X_after_Wmass200->Fill(deltaPhi, eventWeight);
            hW_MT_pass_X_after_Wmass200->Fill(W_MT, eventWeight);
            hW_MT_pass_X_after_Wmass200_OptBin->Fill(W_MT, eventWeight);
            hNJet_pass_X_after_Wmass200->Fill(selectedJets.size(), eventWeight);
            hNBJet_pass_X_after_Wmass200->Fill(selectedBJets.size(), eventWeight);
            if (!selectedJets.empty()) {
                for( auto& jet : selectedJets) {
                    hJet_pT_pass_X_after_Wmass200->Fill(jet.GetJetVec().Pt(), eventWeight);
                    hJet_phi_pass_X_after_Wmass200->Fill(jet.GetJetVec().Phi(), eventWeight);
                    hJet_eta_pass_X_after_Wmass200->Fill(jet.GetJetVec().Eta(), eventWeight);
                    hJet_mass_pass_X_after_Wmass200->Fill(jet.GetJetVec().M(), eventWeight);
                }
            }
            if (!selectedBJets.empty()) {
                for( auto& bjet : selectedBJets) {
                    hBJet_pT_pass_X_after_Wmass200->Fill(bjet.GetJetVec().Pt(), eventWeight);
                    hBJet_phi_pass_X_after_Wmass200->Fill(bjet.GetJetVec().Phi(), eventWeight);
                    hBJet_eta_pass_X_after_Wmass200->Fill(bjet.GetJetVec().Eta(), eventWeight);
                    hBJet_mass_pass_X_after_Wmass200->Fill(bjet.GetJetVec().M(), eventWeight);
                }
            }
            // hMuon_dxy_vs_TrkRelIso_pass_X_after_Wmass200->Fill(leadingMuon.GetDxy(), leadingMuon.GetTkRelIso(), eventWeight);
            // hMuon_dz_vs_TrkRelIso_pass_X_after_Wmass200->Fill(leadingMuon.GetDz(), leadingMuon.GetTkRelIso(), eventWeight);
            // hMuon_Ip3d_vs_TrkRelIso_pass_X_after_Wmass200->Fill(leadingMuon.GetIp3d(), leadingMuon.GetTkRelIso(), eventWeight);
            // hMuon_SIp3d_vs_TrkRelIso_pass_X_after_Wmass200->Fill(leadingMuon.GetSip3d(), leadingMuon.GetTkRelIso(), eventWeight);
        }
        else {
            hMuon_pT_fail_X_after_Wmass200->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_phi_fail_X_after_Wmass200->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_eta_fail_X_after_Wmass200->Fill(leadingMuonVec.Eta(), eventWeight);
            hMuon_dxy_fail_X_after_Wmass200->Fill(leadingMuon.GetDxy(), eventWeight);
            hMuon_dz_fail_X_after_Wmass200->Fill(leadingMuon.GetDz(), eventWeight);
            hMuonIp3D_fail_X_after_Wmass200->Fill(leadingMuon.GetIp3d(), eventWeight);
            hMuonSIp3D_fail_X_after_Wmass200->Fill(leadingMuon.GetSip3d(), eventWeight);
            hMuon_ptUncertainty_fail_X_after_Wmass200->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
            hMuon_nStations_fail_X_after_Wmass200->Fill(leadingMuon.GetNStations(), eventWeight);
            hMuon_nTrackerLayers_fail_X_after_Wmass200->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
            hMuon_genPartFlav_fail_X_after_Wmass200->Fill(leadingMuon.GetGenPartFlav(), eventWeight);
            hMuon_trkIso_fail_X_after_Wmass200->Fill(leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pfIso_fail_X_after_Wmass200->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
            hMuon_TkAbsIso_fail_X_after_Wmass200->Fill(leadingMuon.GetTkAbsIso(), eventWeight);
            hMuon_PFAbsIso04_fail_X_after_Wmass200->Fill(leadingMuon.GetPFAbsIso04_all(), eventWeight);
            hMET_phi_fail_X_after_Wmass200->Fill(met->GetPuppiMET_phi(), eventWeight);
            hMET_pT_fail_X_after_Wmass200->Fill(met->GetPuppiMET_pt(), eventWeight);
            hPt_Mu_over_MET_fail_X_after_Wmass200->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
            hDeltaPhi_Mu_MET_fail_X_after_Wmass200->Fill(deltaPhi, eventWeight);
            hW_MT_fail_X_after_Wmass200->Fill(W_MT, eventWeight);
            hW_MT_fail_X_after_Wmass200_OptBin->Fill(W_MT, eventWeight);
            hNJet_fail_X_after_Wmass200->Fill(selectedJets.size(), eventWeight);
            hNBJet_fail_X_after_Wmass200->Fill(selectedBJets.size(), eventWeight);
            if (!selectedJets.empty()) {
                for( auto& jet : selectedJets) {
                    hJet_pT_fail_X_after_Wmass200->Fill(jet.GetJetVec().Pt(), eventWeight);
                    hJet_phi_fail_X_after_Wmass200->Fill(jet.GetJetVec().Phi(), eventWeight);
                    hJet_eta_fail_X_after_Wmass200->Fill(jet.GetJetVec().Eta(), eventWeight);
                    hJet_mass_fail_X_after_Wmass200->Fill(jet.GetJetVec().M(), eventWeight);
                }
            }
            if (!selectedBJets.empty()) {
                for( auto& bjet : selectedBJets) {
                    hBJet_pT_fail_X_after_Wmass200->Fill(bjet.GetJetVec().Pt(), eventWeight);
                    hBJet_phi_fail_X_after_Wmass200->Fill(bjet.GetJetVec().Phi(), eventWeight);
                    hBJet_eta_fail_X_after_Wmass200->Fill(bjet.GetJetVec().Eta(), eventWeight);
                    hBJet_mass_fail_X_after_Wmass200->Fill(bjet.GetJetVec().M(), eventWeight);
                }
            }
            // hMuon_dxy_vs_TrkRelIso_fail_X_after_Wmass200->Fill(leadingMuon.GetDxy(), leadingMuon.GetTkRelIso(), eventWeight);
            // hMuon_dz_vs_TrkRelIso_fail_X_after_Wmass200->Fill(leadingMuon.GetDz(), leadingMuon.GetTkRelIso(), eventWeight);
            // hMuon_Ip3d_vs_TrkRelIso_fail_X_after_Wmass200->Fill(leadingMuon.GetIp3d(), leadingMuon.GetTkRelIso(), eventWeight);
            // hMuon_SIp3d_vs_TrkRelIso_fail_X_after_Wmass200->Fill(leadingMuon.GetSip3d(), leadingMuon.GetTkRelIso(), eventWeight);
        }
    } // End of event loop

    //////////////////////////////////////////////////////////
    ///////// Fill histograms after event loop ///////////////
    //////////////////////////////////////////////////////////
    hGenEvtWeight->SetBinContent(1, dSumOfGenEvtWeight);
    hGenEvtWeight_trigger->SetBinContent(1, dSumOfGenEvtWeight_trigger);
    hGenEvtWeight_filter->SetBinContent(1, dSumOfGenEvtWeight_filter);
    hGenEvtWeight_tightMuon->SetBinContent(1, dSumOfGenEvtWeight_tightMuon);
    hGenEvtWeight_looseVeto->SetBinContent(1, dSumOfGenEvtWeight_looseVeto);
    hGenEvtWeight_MET->SetBinContent(1, dSumOfGenEvtWeight_MET);
    hGenEvtWeight_BVeto->SetBinContent(1, dSumOfGenEvtWeight_BVeto);
    hGenEvtWeight_WMT200->SetBinContent(1, dSumOfGenEvtWeight_WMT200);
    hGenEvtWeight_WMT200_plus->SetBinContent(1, dSumOfGenEvtWeight_WMT200_plus);
    hGenEvtWeight_WMT200_minus->SetBinContent(1, dSumOfGenEvtWeight_WMT200_minus);
    hGenEvtWeight_WMT200To500->SetBinContent(1, dSumOfGenEvtWeight_WMT200To500);
    hGenEvtWeight_WMT500To1000->SetBinContent(1, dSumOfGenEvtWeight_WMT500To1000);
    hGenEvtWeight_WMT1000To2000->SetBinContent(1, dSumOfGenEvtWeight_WMT1000To2000);
    hGenEvtWeight_WMT2000ToInf->SetBinContent(1, dSumOfGenEvtWeight_WMT2000ToInf);

    std::cout << "[Info] DYanalyzer::Analyze() - End of event loop" << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total number of iEvt: " << iEvt << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total number of events after event selection: " << iEvtAfterEvtSel << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after trigger: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_trigger << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after filter: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_filter << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after tight muon: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_tightMuon << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after loose veto: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_looseVeto << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after MET selection: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_MET << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after b-veto: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_BVeto << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after W MT > 200 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT200 << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after W MT > 200 GeV to 500 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT200To500 << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after W MT > 500 GeV to 1000 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT500To1000 << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after W MT > 1000 GeV to 2000 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT1000To2000 << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after W MT > 2000 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT2000ToInf << std::endl;
}

////////////////////////////////////////////////////////////
//////// QCD bkg estimation using matrix method ////////////
////////////////////////////////////////////////////////////
void DYanalyzer::MatrixMethod() {
    // Check if DYanalyzer is initialized
    if (!bIsInit) {
        throw std::runtime_error("[Runtime Error] DYanalyzer::Analyze() - DYanalyzer is not initialized");
    }

    // THIS RUNS ONLY FOR DATA, no MC here!!

    // Declare object classes
    Muons* muons = new Muons(cData, GetConfig());
    MuonSmearing* muonSmearing = new MuonSmearing(sEra);
    muonSmearing->Reset();
    muonSmearing->Init();
    Electrons* electrons = new Electrons(cData, GetConfig());
    MET* met = new MET(cData);
    Jets* jets = new Jets(cData, GetConfig());
    ::MatrixMethod* matrixMethod = new ::MatrixMethod(sEra, sFakeRateFile, sRealRateFile, sFakeRateHistName, sRealRateHistName);
    matrixMethod->Init();

    ////////////////////////////////////////////////////////////
    ////////////////////// Event loop //////////////////////////
    ////////////////////////////////////////////////////////////
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Start event loop" << std::endl;

    // Event selection config (YAML mode if cCfg is set; otherwise fallback to current defaults)
    const double met_pt_min = (GetConfig() ? GetConfig()->METPtMin() : 0.0);
    const double met_pt_max = (GetConfig() ? GetConfig()->METPtMax() : 9999.0);
    const double met_significance_min = (GetConfig() ? GetConfig()->METSignificanceMin() : -9999.0);
    const double met_significance_max = (GetConfig() ? GetConfig()->METSignificanceMax() : 9999.0);
    const double delta_phi_min = (GetConfig() ? GetConfig()->DeltaPhiMin() : -9999.0);
    const double delta_phi_max = (GetConfig() ? GetConfig()->DeltaPhiMax() : 9999.0);
    const double pTOverMET_min = (GetConfig() ? GetConfig()->PTOverMETMin() : -99999.0);
    const double pTOverMET_max = (GetConfig() ? GetConfig()->PTOverMETMax() : 99999.0);
    const double w_mt_min = (GetConfig() ? GetConfig()->WMTMin() : 200.0);
    const double w_mt_max = (GetConfig() ? GetConfig()->WMTMax() : 9999.0);
    const std::string w_mt_type = (GetConfig() ? GetConfig()->WMTType() : "PUPPI");
    const bool do_bveto = (GetConfig() ? GetConfig()->DoBVeto() : true);
    const int bveto_ver = (GetConfig() ? GetConfig()->BVetoVersion() : 2);

    // ABCD method X-axis variable
    const std::string abcd_variable = (GetConfig() ? GetConfig()->ABCDVariable() : "none");
    const double abcd_variable_cut = (GetConfig() ? GetConfig()->ABCDVariableCut() : 0.0);

    int iEvt = 0;
    int iEvtAfterEvtSel = 0;
    Double_t dSumOfLnTMuonWeight = 0.;
    Double_t dSumOfTightMuonWeight = 0.;
    Double_t dSumOfMatrixMethodWeight = 0.;
    while (cData->ReadNextEntry()) {
        // Print progress and set current event number
        if (iEvt % 10000 == 0) PrintProgress(iEvt);
        iEvt++;

        // In test mode, stop after a small number of events.
        if (GetConfig() && GetConfig()->TestRun() && iEvt > 300000) break;

        // Default: before we identify a muon charge, fill inclusive only.
        HistQCat::SetCurrentCharge(0);

        // Reset and re-initialize per-event object classes
        muons->Reset();
        electrons->Reset();
        met->Reset();
        jets->Reset();
        muons->Init();
        electrons->Init();
        met->Init();
        jets->Init();

        // Get corrected PFMET
        std::pair<Double_t, Double_t> correctedPFMET = met->GetPFMETXYCorr(sProcessName, sEra, bIsMC, **(cData->NPV));
        Double_t dPFMET_corr = correctedPFMET.first;
        Double_t dPFMET_corr_phi = correctedPFMET.second;
        
        // Set event weight
        // For data, event weight is 1.0
        // For MC, event weight is GenWeight and for NNLO, event weight is 1.0 or -1.0
        Double_t eventWeight = 1.0;
        ///////////////////////////////////////////////////////////////////////////////////////////////////////////
        //// Sum up event weight here (before all corrections regarding reco-lv and Data-MC difference effect) ////
        ///////////////////////////////////////////////////////////////////////////////////////////////////////////
        dSumOfGenEvtWeight += eventWeight;

        ////////////////////////////////////////////////////////////
        ////////////////////// Corrections /////////////////////////
        ////////////////////////////////////////////////////////////
        // No PU, L1 pre-firing correction needed
        // For high pT muons, the recommendation is to apply smearing correction (not Rocco!)
        // high pT muons = the muons I use (those triggered by high pT trigger)
        // Do muon MC smearing, this is only for MC
        if (bDoMuonMCSmearing && !bIsMC) { // For data, do not apply smearing
            // Loop over muons
            std::vector<MuonHolder>& muonCollection = muons->GetMuons();
            for (MuonHolder& singleMuon : muonCollection) {
                singleMuon.SetMuonSmearedVec(singleMuon.GetMuonOrgVec());
                singleMuon.SetMuonSmearingFactor(1.0);
            }
        }
        // FIXME: ADHOC solution for no smearing case, need to be updated later
        // If this case is not handled, then all event weight will be -1
        else if (!bDoMuonMCSmearing) {
            // Loop over muons
            std::vector<MuonHolder>& muonCollection = muons->GetMuons();
            for (MuonHolder& singleMuon : muonCollection) {
                singleMuon.SetMuonSmearedVec(singleMuon.GetMuonOrgVec());
                singleMuon.SetMuonSmearingFactor(1.0);
            }
        }

        // Do object selection here
        muons->DoObjSel();
        electrons->DoObjSel();
        jets->DoObjSel(); // Start Jet object selection
        // This should be done after jet object selection
        jets->DoBJetTagging(); // Start BJet tagging
        jets->CollectBJet(); // Collect BJets
        std::vector<JetHolder> selectedJets = jets->GetJets();
        std::vector<JetHolder> selectedBJets = jets->GetBJets();
        UInt_t iNBJet = jets->GetNBJet(); // For b-veto
        // Derive leading jet index from *selected* jets (post object-selection)
        Int_t iLeadingJetIdx = -1;
        {
            Double_t maxPt = -1.;
            for (auto& j : selectedJets) {
                if (j.GetJetVec().Pt() > maxPt) {
                    maxPt = j.GetJetVec().Pt();
                    iLeadingJetIdx = j.GetIndex();
                }
            }
        }
        Int_t iLeadingBJetIdx = jets->GetLeadingBJetIdx();
        Bool_t bIsLeadingJetBJet = (iLeadingJetIdx != -1) && (iLeadingJetIdx == iLeadingBJetIdx);

        // Fill PU related histograms (NPU, NTrueInt only available for MC)
        // This should be done before gen-lv patching and muon filtering
        // (since PU has nothing to do with gen-lv patching and muon filtering)
        hNPV->Fill(**(cData->NPV), eventWeight);

        ////////////////////////////////////////////////////////////
        //////////////// Event selection here //////////////////////
        ////////////////////////////////////////////////////////////
        // 1. HighPt Trigger
        // 2016APV: Mu50 || TkMu50 (except for 3 files in 2016B_APV_ver2)
        // For 3 files in 2016B_APV_ver2: Mu50
        // 2016: Mu50 || TkMu50
        // 2017: Mu50 || TkMu100 || OldMu100 (except for 2017B)
        // 2017B: Mu50
        // 2018: Mu50 || TkMu100 || OldMu100
        Bool_t passedTrigger = false;
        if (sEra == "2016APV" && !(cData->NoTkMu50())) {
            passedTrigger = (**(cData->HLT_Mu50) || **(cData->HLT_TkMu50));
        }
        if (sEra == "2016APV" && (cData->NoTkMu50())) {
            passedTrigger = **(cData->HLT_Mu50);
        }
        if (sEra == "2016") {
            passedTrigger = (**(cData->HLT_Mu50) || **(cData->HLT_TkMu50));
        }
        if (sEra == "2017" && !(sProcessName == "SingleMuon_Run2017B")) {
            passedTrigger = (**(cData->HLT_Mu50) || **(cData->HLT_TkMu100) || **(cData->HLT_OldMu100));
        }
        if (sEra == "2017" && sProcessName == "SingleMuon_Run2017B") {
            passedTrigger = **(cData->HLT_Mu50);
        }
        if (sEra == "2018") {
            passedTrigger = (**(cData->HLT_Mu50) || **(cData->HLT_TkMu100) || **(cData->HLT_OldMu100));
        }
        if (!passedTrigger) continue;
        dSumOfGenEvtWeight_trigger += eventWeight;

        // 2. Noise filter
        // For 2016: Do not use Flag_ecalBadCalibFilter, Flag_BadChargedCandidateFilter
        // For 2017, 2018: Do not use Flag_BadChargedCandidateFilter
        Bool_t flag_goodVertices                       =  **(cData->Flag_goodVertices);
        Bool_t flag_globalSuperTightHalo2016Filter     =  **(cData->Flag_globalSuperTightHalo2016Filter);
        Bool_t flag_HBHENoiseFilter                    =  **(cData->Flag_HBHENoiseFilter);
        Bool_t flag_HBHENoiseIsoFilter                 =  **(cData->Flag_HBHENoiseIsoFilter);
        Bool_t flag_EcalDeadCellTriggerPrimitiveFilter =  **(cData->Flag_EcalDeadCellTriggerPrimitiveFilter);
        Bool_t flag_BadPFMuonFilter                    =  **(cData->Flag_BadPFMuonFilter);
        Bool_t flag_BadPFMuonDzFilter                  =  **(cData->Flag_BadPFMuonDzFilter);
        Bool_t flag_hfNoisyHitsFilter                  =  **(cData->Flag_hfNoisyHitsFilter);
        Bool_t flag_eeBadScFilter                      =  **(cData->Flag_eeBadScFilter);
        bool passed_filter = (  flag_goodVertices                      &&
                                flag_globalSuperTightHalo2016Filter    &&
                                flag_HBHENoiseFilter                   &&
                                flag_HBHENoiseIsoFilter                &&
                                flag_EcalDeadCellTriggerPrimitiveFilter&&
                                flag_BadPFMuonFilter                   &&
                                flag_BadPFMuonDzFilter                 &&
                                flag_hfNoisyHitsFilter                 &&
                                flag_eeBadScFilter);
        if (sEra.find("2016") != std::string::npos) {
            passed_filter = passed_filter && **(cData->Flag_ecalBadCalibFilter);
        }
        if (!passed_filter) continue; // Skip event if noise filter failed
        dSumOfGenEvtWeight_filter += eventWeight;

        // 3. Require only single muon (passing fake rate loose selection)
        // GetFakeRateMuons() -> Return muons with (1, 1, 0) or (0, 1, 0)
        // Require the size of this to be 1 -> Single (1, 1, 0) or (0, 1, 0) muon per event
        // Now we need to veto additional muon with (0, 0, 1)
        if( muons->GetFakeRateMuons().size() != 1 ) continue;
        dSumOfGenEvtWeight_tightMuon += eventWeight;

        // 4. Additional loose lepton veto
        // 4-1. Additional loose muon veto
        // Should be careful when vetoing due to fake rate method
        // Now we need to veto additional muon with (0, 0, 1)
        if ( muons->GetLooseMuons().size() > 0 ) continue;
        // -> This means there exists one loose muon which is not a fake-rate loose muon but a true loose muon (only passing loose ID and pT > 10, eta < 2.4 cuts)
        // This prevents vetoing case 3 (Single LnT muon)
        // 4-2. Additional electron veto
        if (electrons->GetLooseElectrons().size() > 0) continue;
        dSumOfGenEvtWeight_looseVeto += eventWeight;

        // 5. MET cut (default is 0GeV, no cut on MET) -> Remove as MET seems to have error
        // MET cut (testing for Fake rate method)
        if (met->GetPuppiMET_pt() < met_pt_min) 
        {
            // std::cout << "MET cut failed: PuppiMET_pt: " << met->GetPuppiMET_pt() << std::endl;
            continue;
        }
        if (met->GetPuppiMET_pt() > met_pt_max) {
            // std::cout << "MET cut failed: PuppiMET_pt: " << met->GetPuppiMET_pt() << std::endl;
            continue;
        }
        // if (met->GetMET_significance() < met_significance_min) {
        //     std::cout << "MET cut failed: MET_significance: " << met->GetMET_significance() << std::endl;
        //     continue;
        // }
        // if (met->GetMET_significance() > met_significance_max) {
        //     std::cout << "MET cut failed: MET_significance: " << met->GetMET_significance() << std::endl;
        //     continue;
        // }
        dSumOfGenEvtWeight_MET += eventWeight;

        // 6. b-veto, if leading jet is a b-jet then veto the event
        if (do_bveto) {
            if (bveto_ver == 1) {
                if ( (iNBJet > 0) && bIsLeadingJetBJet ) continue; // B veto version 1: veto if leading jet is a b-jet
            } else if (bveto_ver == 2) {
                if ( iNBJet > 0 ) continue; // B veto version 2: veto if any b-jet is present
            } else {
                // Fail-closed for unexpected values (should be validated by Config)
                continue;
            }
        }
        dSumOfGenEvtWeight_BVeto += eventWeight;

        // 7. Calculate W MT: Fill 2 different histograms (no W transverse mass cut, W transverse mass > 200 GeV)
        // Using PUPPI MET for this cut
        MuonHolder& leadingMuon = muons->GetFakeRateMuons()[0];
        // TLorentzVector leadingMuonVec = leadingMuon.GetRoccoSF() == -1. ? leadingMuon.GetMuonOrgVec() : leadingMuon.GetMuonRoccoVec();
        TLorentzVector leadingMuonVec = leadingMuon.GetSmearedMuonVec();
        Int_t leadingMuonGenMatchIdx = leadingMuon.GetGenPartIdx();
        Double_t deltaPhi = DeltaPhi(met->GetPuppiMET_phi(), leadingMuonVec.Phi());
        Double_t W_MT = CalcMT(leadingMuonVec.Pt(), met->GetPuppiMET_pt(), deltaPhi);

        // Using PFMET
        Double_t deltaPhi_PFMET = DeltaPhi(met->GetMET_phi(), leadingMuonVec.Phi());
        Double_t W_MT_PFMET = CalcMT(leadingMuonVec.Pt(), met->GetMET_pt(), deltaPhi_PFMET);

        // Using corrected PFMET
        Double_t deltaPhi_PFMET_corr = DeltaPhi(dPFMET_corr_phi, leadingMuonVec.Phi());
        Double_t W_MT_PFMET_corr = CalcMT(leadingMuonVec.Pt(), dPFMET_corr, deltaPhi_PFMET_corr);

        // Using ResoDeepMET
        Double_t deltaPhi_ResoDeepMET = DeltaPhi(met->GetResoDeepMET_phi(), leadingMuonVec.Phi());
        Double_t W_MT_ResoDeepMET = CalcMT(leadingMuonVec.Pt(), met->GetResoDeepMET_pt(), deltaPhi_ResoDeepMET);

        // Using RespDeepMET
        Double_t deltaPhi_RespDeepMET = DeltaPhi(met->GetRespDeepMET_phi(), leadingMuonVec.Phi());
        Double_t W_MT_RespDeepMET = CalcMT(leadingMuonVec.Pt(), met->GetRespDeepMET_pt(), deltaPhi_RespDeepMET);


        // Delta phi cut -> Not used for event selection
        // This is only for background estimation using ABCD method
        if (deltaPhi < delta_phi_min) continue;
        if (deltaPhi > delta_phi_max) continue;
        // pT/MET cut -> Not used for event selection
        // This is only for background estimation using ABCD method
        Double_t pTOverMET = (leadingMuonVec.Pt() / met->GetPuppiMET_pt());
        if (pTOverMET < pTOverMET_min) continue;
        if (pTOverMET > pTOverMET_max) continue;

        // Hadronic recoil vector components, for later use in ABCD method
        Double_t ux = 0., uy = 0., u = 0., u_par = 0., u_perp = 0.;
        
        computeRecoil_muonAxis(leadingMuonVec, met->GetPuppiMET_pt(), met->GetPuppiMET_phi(), ux, uy, u, u_par, u_perp);
        // Calculate min( DeltaPhi(MET, Jet) ), for later use in ABCD method
        Double_t min_deltaPhi_MET_Jet = 1000.;
        Double_t min_deltaR_mu_Jet = 1000.;
        Double_t relative_pT_mu_Jet = 9999.;
        Double_t mupT_over_jetpT = 9999.;
        Double_t uT_over_muonpT = u / leadingMuonVec.Pt();
        Double_t uT_over_MET = u / met->GetPuppiMET_pt();
        Int_t closestJetIndex = -1;
        for (Int_t i = 0; i < selectedJets.size(); i++) {
            JetHolder& jet = selectedJets.at(i);
            Double_t deltaPhi_Jet = DeltaPhi(jet.GetJetVec().Phi(), met->GetPuppiMET_phi());
            if (deltaPhi_Jet < min_deltaPhi_MET_Jet) {
                min_deltaPhi_MET_Jet = deltaPhi_Jet;
            }

            Double_t dR = leadingMuonVec.DeltaR(jet.GetJetVec());
            if (dR < min_deltaR_mu_Jet) {
                min_deltaR_mu_Jet = dR;
                closestJetIndex = i;
            }
        }
        if (closestJetIndex != -1) {
            mupT_over_jetpT = leadingMuonVec.Pt() / selectedJets.at(closestJetIndex).GetJetVec().Pt();
            relative_pT_mu_Jet = computePtRel(leadingMuonVec, selectedJets.at(closestJetIndex).GetJetVec());
        }
        Double_t deltaPhi_MET_Jet = 1000.;
        Double_t deltaPhi_uT_Jet = 1000.;
        if (!selectedJets.empty()) {
            JetHolder& leadingJet = selectedJets.at(0);
            deltaPhi_MET_Jet = DeltaPhi(leadingJet.GetJetVec().Phi(), met->GetPuppiMET_phi());
            deltaPhi_uT_Jet = computeDeltaPhi_uT_jet(ux, uy, u, leadingJet.GetJetVec());
        }
        // Set charge category for histograms
        HistQCat::SetCurrentCharge(static_cast<int>(leadingMuon.Charge()));

        ////////////////////////////////////////////////////////////
        //////// Fill histograms after event selection /////////////
        ////////////////////////////////////////////////////////////

        // 8. W mass > 200 GeV (final event selection part)
        // W MT type is configurable via YAML key: event_selection.w_mt_type
        Double_t W_MT_for_cut = W_MT; // default: PUPPI
        if (w_mt_type == "PFMET") W_MT_for_cut = W_MT_PFMET_corr;
        else if (w_mt_type == "ResoDeepMET") W_MT_for_cut = W_MT_ResoDeepMET;
        else if (w_mt_type == "RespDeepMET") W_MT_for_cut = W_MT_RespDeepMET;
        if (W_MT_for_cut < w_mt_min) continue;
        if (W_MT_for_cut > w_mt_max) continue;
        iEvtAfterEvtSel++;

        dSumOfGenEvtWeight_WMT200 += eventWeight;
        if (leadingMuon.Charge() > 0) dSumOfGenEvtWeight_WMT200_plus += eventWeight;
        else if (leadingMuon.Charge() < 0) dSumOfGenEvtWeight_WMT200_minus += eventWeight;
        if (W_MT < 500.) dSumOfGenEvtWeight_WMT200To500 += eventWeight;
        else if (W_MT < 1000.) dSumOfGenEvtWeight_WMT500To1000 += eventWeight;
        else if (W_MT < 2000.) dSumOfGenEvtWeight_WMT1000To2000 += eventWeight;
        else dSumOfGenEvtWeight_WMT2000ToInf += eventWeight;

        // HERE! ESSENCE OF MATRIX METHOD!
        // For selected event with single LnT muon, we estimate the QCD bkg with event weight using GetMMWeight_LnT (which is essentially positive)
        // For selected event with single Tight muon, we estimate the QCD bkg with event weight using GetMMWeight_T (which is essentially negative)
        // Calculate event weight for matrix method
        Double_t eventWeight_matrixMethod = 1.0;
        if (leadingMuon.IsFakeRateLnTMuon()) {
            eventWeight_matrixMethod = matrixMethod->GetMMWeight_LnT(leadingMuonVec.Pt(), std::abs(leadingMuonVec.Eta()));
            dSumOfLnTMuonWeight += eventWeight_matrixMethod;
        } else if (leadingMuon.IsFakeRateTightMuon()) {
            eventWeight_matrixMethod = matrixMethod->GetMMWeight_T(leadingMuonVec.Pt(), std::abs(leadingMuonVec.Eta()));
            dSumOfTightMuonWeight += eventWeight_matrixMethod;
        }
        eventWeight = eventWeight_matrixMethod; // Use this event weight to fill the histograms, and this histograms will be the distribution of QCD!
        dSumOfMatrixMethodWeight += eventWeight_matrixMethod;

        // Just for check!
        if (leadingMuon.IsFakeRateLnTMuon()) {
            hNumberOfMuonPerType->Fill(0, 1);
            hMuon_pT_LnT_after_Wmass200->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_phi_LnT_after_Wmass200->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_eta_LnT_after_Wmass200->Fill(leadingMuonVec.Eta(), eventWeight);
            hMET_phi_LnT_after_Wmass200->Fill(met->GetPuppiMET_phi(), eventWeight);
            hMET_pT_LnT_after_Wmass200->Fill(met->GetPuppiMET_pt(), eventWeight);
            hW_MT_LnT_after_Wmass200_OptBin->Fill(W_MT, eventWeight);
        } else if (leadingMuon.IsFakeRateTightMuon()) {
            hNumberOfMuonPerType->Fill(1, 1);
            hMuon_pT_T_after_Wmass200->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_phi_T_after_Wmass200->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_eta_T_after_Wmass200->Fill(leadingMuonVec.Eta(), eventWeight);
            hMET_phi_T_after_Wmass200->Fill(met->GetPuppiMET_phi(), eventWeight);
            hMET_pT_T_after_Wmass200->Fill(met->GetPuppiMET_pt(), eventWeight);
            hW_MT_T_after_Wmass200_OptBin->Fill(W_MT, eventWeight);
        }

        // 1D histo for ABCD
        hHadronicRecoil_uX_after_Wmass200->Fill(ux, eventWeight);
        hHadronicRecoil_uY_after_Wmass200->Fill(uy, eventWeight);
        hHadronicRecoil_uT_after_Wmass200->Fill(u, eventWeight);
        hHadronicRecoil_uParallel_after_Wmass200->Fill(u_par, eventWeight);
        hHadronicRecoil_uPerpend_after_Wmass200->Fill(u_perp, eventWeight);
        hHadronicRecoil_uToverMuonpT_after_Wmass200->Fill(uT_over_muonpT, eventWeight);
        hHadronicRecoil_uToverMET_after_Wmass200->Fill(uT_over_MET, eventWeight);
        hMinDeltaPhi_MET_Jet_after_Wmass200->Fill(min_deltaPhi_MET_Jet, eventWeight);
        hDeltaPhi_MET_LeadingJet_after_Wmass200->Fill(deltaPhi_MET_Jet, eventWeight);
        hDeltaPhi_uT_LeadingJet_after_Wmass200->Fill(deltaPhi_uT_Jet, eventWeight);
        hMuonIp3D_after_Wmass200->Fill(leadingMuon.GetIp3d(), eventWeight);
        hMuonSIp3D_after_Wmass200->Fill(leadingMuon.GetSip3d(), eventWeight);
        hMupTOverJetpT_after_Wmass200->Fill(mupT_over_jetpT, eventWeight);
        hRelpTMuJet_after_Wmass200->Fill(relative_pT_mu_Jet, eventWeight);

        // Fill Object level histograms
        // Since this is after event selection, there's only one tight muon

        // Fill muon (tight muon only)
        hMuon_pT_after_Wmass200->Fill(leadingMuonVec.Pt(), eventWeight);
        hMuon_pT_after_Wmass200_40GeVBin->Fill(leadingMuonVec.Pt(), eventWeight);
        hMuon_pT_after_Wmass200_80GeVBin->Fill(leadingMuonVec.Pt(), eventWeight);
        hMuon_phi_after_Wmass200->Fill(leadingMuonVec.Phi(), eventWeight);
        hMuon_eta_after_Wmass200->Fill(leadingMuonVec.Eta(), eventWeight);
        hMuon_mass_after_Wmass200->Fill(leadingMuonVec.M(), eventWeight);
        hMuon_nStations_after_Wmass200->Fill(leadingMuon.GetNStations(), eventWeight);
        hMuon_nTrackerLayers_after_Wmass200->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
        hMuon_dxy_after_Wmass200->Fill(leadingMuon.GetDxy(), eventWeight);
        hMuon_dz_after_Wmass200->Fill(leadingMuon.GetDz(), eventWeight);
        hMuon_ptUncertainty_after_Wmass200->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
        hMuon_trkIso_after_Wmass200->Fill(leadingMuon.GetTkRelIso(), eventWeight);
        hMuon_pfIso_after_Wmass200->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
        hMuon_TkAbsIso_after_Wmass200->Fill(leadingMuon.GetTkAbsIso(), eventWeight);
        hMuon_PFAbsIso04_after_Wmass200->Fill(leadingMuon.GetPFAbsIso04_all(), eventWeight);

        // Fill MET
        hMET_phi_after_Wmass200->Fill(met->GetPuppiMET_phi(), eventWeight);
        hMET_pT_after_Wmass200->Fill(met->GetPuppiMET_pt(), eventWeight);
        hMET_pT_after_Wmass200_40GeVBin->Fill(met->GetPuppiMET_pt(), eventWeight);
        hMET_pT_after_Wmass200_80GeVBin->Fill(met->GetPuppiMET_pt(), eventWeight);

        hPFMET_phi_after_Wmass200->Fill(met->GetMET_phi(), eventWeight);
        hPFMET_pT_after_Wmass200->Fill(met->GetMET_pt(), eventWeight);
        hPFMET_pT_after_Wmass200_40GeVBin->Fill(met->GetMET_pt(), eventWeight);
        hPFMET_pT_after_Wmass200_80GeVBin->Fill(met->GetMET_pt(), eventWeight);

        hPFMET_corr_phi_after_Wmass200->Fill(dPFMET_corr_phi, eventWeight);
        hPFMET_corr_pT_after_Wmass200->Fill(dPFMET_corr, eventWeight);
        hPFMET_corr_pT_after_Wmass200_40GeVBin->Fill(dPFMET_corr, eventWeight);
        hPFMET_corr_pT_after_Wmass200_80GeVBin->Fill(dPFMET_corr, eventWeight);
        hPFMET_corr_Sig_after_Wmass200->Fill(met->GetMET_significance(), eventWeight);

        hResoDeepMET_phi_after_Wmass200->Fill(met->GetResoDeepMET_phi(), eventWeight);
        hResoDeepMET_pT_after_Wmass200->Fill(met->GetResoDeepMET_pt(), eventWeight);
        hResoDeepMET_pT_after_Wmass200_40GeVBin->Fill(met->GetResoDeepMET_pt(), eventWeight);
        hResoDeepMET_pT_after_Wmass200_80GeVBin->Fill(met->GetResoDeepMET_pt(), eventWeight);

        hRespDeepMET_phi_after_Wmass200->Fill(met->GetRespDeepMET_phi(), eventWeight);
        hRespDeepMET_pT_after_Wmass200->Fill(met->GetRespDeepMET_pt(), eventWeight);
        hRespDeepMET_pT_after_Wmass200_40GeVBin->Fill(met->GetRespDeepMET_pt(), eventWeight);
        hRespDeepMET_pT_after_Wmass200_80GeVBin->Fill(met->GetRespDeepMET_pt(), eventWeight);
        
        // Balance between muon and MET
        hPt_Mu_over_MET_after_Wmass200->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
        hPt_Mu_over_PFMET_after_Wmass200->Fill(leadingMuonVec.Pt() / met->GetMET_pt(), eventWeight);
        hPt_Mu_over_PFMET_corr_after_Wmass200->Fill(leadingMuonVec.Pt() / dPFMET_corr, eventWeight);
        hPt_Mu_over_ResoDeepMET_after_Wmass200->Fill(leadingMuonVec.Pt() / met->GetResoDeepMET_pt(), eventWeight);
        hPt_Mu_over_RespDeepMET_after_Wmass200->Fill(leadingMuonVec.Pt() / met->GetRespDeepMET_pt(), eventWeight);

        // Jet histograms
        hNJet_after_Wmass200->Fill(selectedJets.size(), eventWeight);
        hNBJet_after_Wmass200->Fill(selectedBJets.size(), eventWeight);
        if (!selectedJets.empty()) {
            for( auto& jet : selectedJets) {
                hJet_pT_after_Wmass200->Fill(jet.GetJetVec().Pt(), eventWeight);
                hJet_phi_after_Wmass200->Fill(jet.GetJetVec().Phi(), eventWeight);
                hJet_eta_after_Wmass200->Fill(jet.GetJetVec().Eta(), eventWeight);
                hJet_mass_after_Wmass200->Fill(jet.GetJetVec().M(), eventWeight);
            }
        }
        if (!selectedBJets.empty()) {
            for( auto& bjet : selectedBJets) {
                hBJet_pT_after_Wmass200->Fill(bjet.GetJetVec().Pt(), eventWeight);
                hBJet_phi_after_Wmass200->Fill(bjet.GetJetVec().Phi(), eventWeight);
                hBJet_eta_after_Wmass200->Fill(bjet.GetJetVec().Eta(), eventWeight);
                hBJet_mass_after_Wmass200->Fill(bjet.GetJetVec().M(), eventWeight);
            }
        }

        // Fill reconstructed W MT
        // Using PUPPI MET
        hDeltaPhi_Mu_MET_after_Wmass200->Fill(deltaPhi, eventWeight);
        hW_MT_after_Wmass200->Fill(W_MT, eventWeight);
        hW_MT_after_Wmass200_40GeVBin->Fill(W_MT, eventWeight);
        hW_MT_after_Wmass200_80GeVBin->Fill(W_MT, eventWeight);
        hW_MT_after_Wmass200_OptBin->Fill(W_MT, eventWeight);
        // Using PFMET
        hDeltaPhi_Mu_PFMET_after_Wmass200->Fill(deltaPhi_PFMET, eventWeight);
        hW_MT_PFMET_after_Wmass200->Fill(W_MT_PFMET, eventWeight);
        hW_MT_PFMET_after_Wmass200_40GeVBin->Fill(W_MT_PFMET, eventWeight);
        hW_MT_PFMET_after_Wmass200_80GeVBin->Fill(W_MT_PFMET, eventWeight);
        // Using corrected PFMET
        hDeltaPhi_Mu_PFMET_corr_after_Wmass200->Fill(deltaPhi_PFMET_corr, eventWeight);
        hW_MT_PFMET_corr_after_Wmass200->Fill(W_MT_PFMET_corr, eventWeight);
        hW_MT_PFMET_corr_after_Wmass200_40GeVBin->Fill(W_MT_PFMET_corr, eventWeight);
        hW_MT_PFMET_corr_after_Wmass200_80GeVBin->Fill(W_MT_PFMET_corr, eventWeight);
        hW_MT_PFMET_corr_after_Wmass200_OptBin->Fill(W_MT_PFMET_corr, eventWeight);
        // Using ResoDeepMET
        hDeltaPhi_Mu_ResoDeepMET_after_Wmass200->Fill(deltaPhi_ResoDeepMET, eventWeight);
        hW_MT_ResoDeepMET_after_Wmass200->Fill(W_MT_ResoDeepMET, eventWeight);
        hW_MT_ResoDeepMET_after_Wmass200_40GeVBin->Fill(W_MT_ResoDeepMET, eventWeight);
        hW_MT_ResoDeepMET_after_Wmass200_80GeVBin->Fill(W_MT_ResoDeepMET, eventWeight);
        // Using RespDeepMET
        hDeltaPhi_Mu_RespDeepMET_after_Wmass200->Fill(deltaPhi_RespDeepMET, eventWeight);
        hW_MT_RespDeepMET_after_Wmass200->Fill(W_MT_RespDeepMET, eventWeight);
        hW_MT_RespDeepMET_after_Wmass200_40GeVBin->Fill(W_MT_RespDeepMET, eventWeight);
        hW_MT_RespDeepMET_after_Wmass200_80GeVBin->Fill(W_MT_RespDeepMET, eventWeight);
        
        // Fill muon plots for forward region (2.0 < |eta| < 2.4)
        if (std::abs(leadingMuonVec.Eta()) > 2.0) {
            hMuon_pT_after_Wmass200_forward->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_pT_after_Wmass200_40GeVBin_forward->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_pT_after_Wmass200_80GeVBin_forward->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_phi_after_Wmass200_forward->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_eta_after_Wmass200_forward->Fill(leadingMuonVec.Eta(), eventWeight);
            hMuon_mass_after_Wmass200_forward->Fill(leadingMuonVec.M(), eventWeight);
            hMuon_nStations_after_Wmass200_forward->Fill(leadingMuon.GetNStations(), eventWeight);
            hMuon_nTrackerLayers_after_Wmass200_forward->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
            hMuon_dxy_after_Wmass200_forward->Fill(leadingMuon.GetDxy(), eventWeight);
            hMuon_dz_after_Wmass200_forward->Fill(leadingMuon.GetDz(), eventWeight);
            hMuon_ptUncertainty_after_Wmass200_forward->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
            hMuon_trkIso_after_Wmass200_forward->Fill(leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pfIso_after_Wmass200_forward->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
            hMuon_TkAbsIso_after_Wmass200_forward->Fill(leadingMuon.GetTkAbsIso(), eventWeight);
            hMuon_PFAbsIso04_after_Wmass200_forward->Fill(leadingMuon.GetPFAbsIso04_all(), eventWeight);
            if (bIsMC) hMuon_genPartFlav_after_Wmass200_forward->Fill(leadingMuon.GetGenPartFlav(), eventWeight);

            hMET_after_Wmass200_forward->Fill(met->GetPuppiMET_pt(), eventWeight);
            hMET_phi_after_Wmass200_forward->Fill(met->GetPuppiMET_phi(), eventWeight);
            hPFMET_corr_Sig_after_Wmass200_forward->Fill(met->GetMET_significance(), eventWeight);
            hW_MT_func_after_Wmass200_OptBin_forward->Fill(W_MT, eventWeight);

            hPt_Mu_over_MET_after_Wmass200_forward->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
            hDeltaPhi_Mu_MET_func_after_Wmass200_forward->Fill(deltaPhi, eventWeight);

            hNJet_after_Wmass200_forward->Fill(selectedJets.size(), eventWeight);
            hNBJet_after_Wmass200_forward->Fill(selectedBJets.size(), eventWeight);
            if (!selectedJets.empty()) {
                for( auto& jet : selectedJets) {
                    hJet_pT_after_Wmass200_forward->Fill(jet.GetJetVec().Pt(), eventWeight);
                    hJet_phi_after_Wmass200_forward->Fill(jet.GetJetVec().Phi(), eventWeight);
                    hJet_eta_after_Wmass200_forward->Fill(jet.GetJetVec().Eta(), eventWeight);
                    hJet_mass_after_Wmass200_forward->Fill(jet.GetJetVec().M(), eventWeight);
                }
            }
            if (!selectedBJets.empty()) {
                for( auto& bjet : selectedBJets) {
                    hBJet_pT_after_Wmass200_forward->Fill(bjet.GetJetVec().Pt(), eventWeight);
                    hBJet_phi_after_Wmass200_forward->Fill(bjet.GetJetVec().Phi(), eventWeight);
                    hBJet_eta_after_Wmass200_forward->Fill(bjet.GetJetVec().Eta(), eventWeight);
                    hBJet_mass_after_Wmass200_forward->Fill(bjet.GetJetVec().M(), eventWeight);
                }
            }
        }
    } // End of event loop

    //////////////////////////////////////////////////////////
    ///////// Fill histograms after event loop ///////////////
    //////////////////////////////////////////////////////////
    hGenEvtWeight->SetBinContent(1, dSumOfGenEvtWeight);
    hGenEvtWeight_trigger->SetBinContent(1, dSumOfGenEvtWeight_trigger);
    hGenEvtWeight_filter->SetBinContent(1, dSumOfGenEvtWeight_filter);
    hGenEvtWeight_tightMuon->SetBinContent(1, dSumOfGenEvtWeight_tightMuon);
    hGenEvtWeight_looseVeto->SetBinContent(1, dSumOfGenEvtWeight_looseVeto);
    hGenEvtWeight_MET->SetBinContent(1, dSumOfGenEvtWeight_MET);
    hGenEvtWeight_BVeto->SetBinContent(1, dSumOfGenEvtWeight_BVeto);
    hGenEvtWeight_WMT200->SetBinContent(1, dSumOfGenEvtWeight_WMT200);
    hGenEvtWeight_WMT200_plus->SetBinContent(1, dSumOfGenEvtWeight_WMT200_plus);
    hGenEvtWeight_WMT200_minus->SetBinContent(1, dSumOfGenEvtWeight_WMT200_minus);
    hGenEvtWeight_WMT200To500->SetBinContent(1, dSumOfGenEvtWeight_WMT200To500);
    hGenEvtWeight_WMT500To1000->SetBinContent(1, dSumOfGenEvtWeight_WMT500To1000);
    hGenEvtWeight_WMT1000To2000->SetBinContent(1, dSumOfGenEvtWeight_WMT1000To2000);
    hGenEvtWeight_WMT2000ToInf->SetBinContent(1, dSumOfGenEvtWeight_WMT2000ToInf);

    std::cout << "[Info] DYanalyzer::MatrixMethod() - End of event loop" << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total number of iEvt: " << iEvt << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total number of events after event selection: " << iEvtAfterEvtSel << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after trigger: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_trigger << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after filter: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_filter << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after tight muon: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_tightMuon << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after loose veto: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_looseVeto << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after MET selection: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_MET << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after b-veto: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_BVeto << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after W MT > 200 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT200 << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after W MT > 200 GeV to 500 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT200To500 << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after W MT > 500 GeV to 1000 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT500To1000 << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after W MT > 1000 GeV to 2000 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT1000To2000 << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after W MT > 2000 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT2000ToInf << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total sum of weight for matrix method, LnT muon: " << std::fixed << std::setprecision(2) << dSumOfLnTMuonWeight << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total sum of weight for matrix method, Tight muon: " << std::fixed << std::setprecision(2) << dSumOfTightMuonWeight << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total sum of weight for matrix method: " << std::fixed << std::setprecision(2) << dSumOfMatrixMethodWeight << std::endl;
}

void DYanalyzer::MatrixMethod_ClosureTest() {
    // Check if DYanalyzer is initialized
    if (!bIsInit) {
        throw std::runtime_error("[Runtime Error] DYanalyzer::Analyze() - DYanalyzer is not initialized");
    }

    // THIS RUNS ONLY FOR DATA, no MC here!!

    // Declare object classes
    Muons* muons = new Muons(cData, GetConfig());
    MuonSmearing* muonSmearing = new MuonSmearing(sEra);
    muonSmearing->Reset();
    muonSmearing->Init();
    Electrons* electrons = new Electrons(cData, GetConfig());
    MET* met = new MET(cData);
    Jets* jets = new Jets(cData, GetConfig());
    ::MatrixMethod* matrixMethod = new ::MatrixMethod(sEra, sFakeRateFile, sRealRateFile, sFakeRateHistName, sRealRateHistName);
    matrixMethod->Init();

    ////////////////////////////////////////////////////////////
    ////////////////////// Event loop //////////////////////////
    ////////////////////////////////////////////////////////////
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Start event loop" << std::endl;

    // Event selection config (YAML mode if cCfg is set; otherwise fallback to current defaults)
    const double met_pt_min = (GetConfig() ? GetConfig()->METPtMin() : 0.0);
    const double met_pt_max = (GetConfig() ? GetConfig()->METPtMax() : 9999.0);
    const double met_significance_min = (GetConfig() ? GetConfig()->METSignificanceMin() : -9999.0);
    const double met_significance_max = (GetConfig() ? GetConfig()->METSignificanceMax() : 9999.0);
    const double delta_phi_min = (GetConfig() ? GetConfig()->DeltaPhiMin() : -9999.0);
    const double delta_phi_max = (GetConfig() ? GetConfig()->DeltaPhiMax() : 9999.0);
    const double pTOverMET_min = (GetConfig() ? GetConfig()->PTOverMETMin() : -99999.0);
    const double pTOverMET_max = (GetConfig() ? GetConfig()->PTOverMETMax() : 99999.0);
    const double w_mt_min = (GetConfig() ? GetConfig()->WMTMin() : 200.0);
    const double w_mt_max = (GetConfig() ? GetConfig()->WMTMax() : 9999.0);
    const std::string w_mt_type = (GetConfig() ? GetConfig()->WMTType() : "PUPPI");
    const bool do_bveto = (GetConfig() ? GetConfig()->DoBVeto() : true);
    const int bveto_ver = (GetConfig() ? GetConfig()->BVetoVersion() : 2);

    // ABCD method X-axis variable
    const std::string abcd_variable = (GetConfig() ? GetConfig()->ABCDVariable() : "none");
    const double abcd_variable_cut = (GetConfig() ? GetConfig()->ABCDVariableCut() : 0.0);

    int iEvt = 0;
    int iEvtAfterEvtSel = 0;
    Double_t dSumOfLnTMuonWeight = 0.;
    Double_t dSumOfTightMuonWeight = 0.;
    Double_t dSumOfMatrixMethodWeight = 0.;
    while (cData->ReadNextEntry()) {
        // Print progress and set current event number
        if (iEvt % 10000 == 0) PrintProgress(iEvt);
        iEvt++;

        // In test mode, stop after a small number of events.
        if (GetConfig() && GetConfig()->TestRun() && iEvt > 300000) break;

        // Default: before we identify a muon charge, fill inclusive only.
        HistQCat::SetCurrentCharge(0);

        // Reset and re-initialize per-event object classes
        muons->Reset();
        electrons->Reset();
        met->Reset();
        jets->Reset();
        muons->Init();
        electrons->Init();
        met->Init();
        jets->Init();

        // Get corrected PFMET
        std::pair<Double_t, Double_t> correctedPFMET = met->GetPFMETXYCorr(sProcessName, sEra, bIsMC, **(cData->NPV));
        Double_t dPFMET_corr = correctedPFMET.first;
        Double_t dPFMET_corr_phi = correctedPFMET.second;
        
        // Set event weight
        // For data, event weight is 1.0
        // For MC, event weight is GenWeight and for NNLO, event weight is 1.0 or -1.0
        Double_t eventWeight = 1.0;
        ///////////////////////////////////////////////////////////////////////////////////////////////////////////
        //// Sum up event weight here (before all corrections regarding reco-lv and Data-MC difference effect) ////
        ///////////////////////////////////////////////////////////////////////////////////////////////////////////
        dSumOfGenEvtWeight += eventWeight;

        ////////////////////////////////////////////////////////////
        ////////////////////// Corrections /////////////////////////
        ////////////////////////////////////////////////////////////
        // No PU, L1 pre-firing correction needed
        // For high pT muons, the recommendation is to apply smearing correction (not Rocco!)
        // high pT muons = the muons I use (those triggered by high pT trigger)
        // Do muon MC smearing, this is only for MC
        if (bDoMuonMCSmearing && !bIsMC) { // For data, do not apply smearing
            // Loop over muons
            std::vector<MuonHolder>& muonCollection = muons->GetMuons();
            for (MuonHolder& singleMuon : muonCollection) {
                singleMuon.SetMuonSmearedVec(singleMuon.GetMuonOrgVec());
                singleMuon.SetMuonSmearingFactor(1.0);
            }
        }
        // FIXME: ADHOC solution for no smearing case, need to be updated later
        // If this case is not handled, then all event weight will be -1
        else if (!bDoMuonMCSmearing) {
            // Loop over muons
            std::vector<MuonHolder>& muonCollection = muons->GetMuons();
            for (MuonHolder& singleMuon : muonCollection) {
                singleMuon.SetMuonSmearedVec(singleMuon.GetMuonOrgVec());
                singleMuon.SetMuonSmearingFactor(1.0);
            }
        }

        // Do object selection here
        muons->DoObjSel();
        electrons->DoObjSel();
        jets->DoObjSel(); // Start Jet object selection
        // This should be done after jet object selection
        jets->DoBJetTagging(); // Start BJet tagging
        jets->CollectBJet(); // Collect BJets
        std::vector<JetHolder> selectedJets = jets->GetJets();
        std::vector<JetHolder> selectedBJets = jets->GetBJets();
        UInt_t iNBJet = jets->GetNBJet(); // For b-veto
        // Derive leading jet index from *selected* jets (post object-selection)
        Int_t iLeadingJetIdx = -1;
        {
            Double_t maxPt = -1.;
            for (auto& j : selectedJets) {
                if (j.GetJetVec().Pt() > maxPt) {
                    maxPt = j.GetJetVec().Pt();
                    iLeadingJetIdx = j.GetIndex();
                }
            }
        }
        Int_t iLeadingBJetIdx = jets->GetLeadingBJetIdx();
        Bool_t bIsLeadingJetBJet = (iLeadingJetIdx != -1) && (iLeadingJetIdx == iLeadingBJetIdx);

        // Fill PU related histograms (NPU, NTrueInt only available for MC)
        // This should be done before gen-lv patching and muon filtering
        // (since PU has nothing to do with gen-lv patching and muon filtering)
        hNPV->Fill(**(cData->NPV), eventWeight);

        ////////////////////////////////////////////////////////////
        //////////////// Event selection here //////////////////////
        ////////////////////////////////////////////////////////////
        // 1. HighPt Trigger
        // 2016APV: Mu50 || TkMu50 (except for 3 files in 2016B_APV_ver2)
        // For 3 files in 2016B_APV_ver2: Mu50
        // 2016: Mu50 || TkMu50
        // 2017: Mu50 || TkMu100 || OldMu100 (except for 2017B)
        // 2017B: Mu50
        // 2018: Mu50 || TkMu100 || OldMu100
        Bool_t passedTrigger = false;
        if (sEra == "2016APV" && !(cData->NoTkMu50())) {
            passedTrigger = (**(cData->HLT_Mu50) || **(cData->HLT_TkMu50));
        }
        if (sEra == "2016APV" && (cData->NoTkMu50())) {
            passedTrigger = **(cData->HLT_Mu50);
        }
        if (sEra == "2016") {
            passedTrigger = (**(cData->HLT_Mu50) || **(cData->HLT_TkMu50));
        }
        if (sEra == "2017" && !(sProcessName == "SingleMuon_Run2017B")) {
            passedTrigger = (**(cData->HLT_Mu50) || **(cData->HLT_TkMu100) || **(cData->HLT_OldMu100));
        }
        if (sEra == "2017" && sProcessName == "SingleMuon_Run2017B") {
            passedTrigger = **(cData->HLT_Mu50);
        }
        if (sEra == "2018") {
            passedTrigger = (**(cData->HLT_Mu50) || **(cData->HLT_TkMu100) || **(cData->HLT_OldMu100));
        }
        if (!passedTrigger) continue;
        dSumOfGenEvtWeight_trigger += eventWeight;

        // 2. Noise filter
        // For 2016: Do not use Flag_ecalBadCalibFilter, Flag_BadChargedCandidateFilter
        // For 2017, 2018: Do not use Flag_BadChargedCandidateFilter
        Bool_t flag_goodVertices                       =  **(cData->Flag_goodVertices);
        Bool_t flag_globalSuperTightHalo2016Filter     =  **(cData->Flag_globalSuperTightHalo2016Filter);
        Bool_t flag_HBHENoiseFilter                    =  **(cData->Flag_HBHENoiseFilter);
        Bool_t flag_HBHENoiseIsoFilter                 =  **(cData->Flag_HBHENoiseIsoFilter);
        Bool_t flag_EcalDeadCellTriggerPrimitiveFilter =  **(cData->Flag_EcalDeadCellTriggerPrimitiveFilter);
        Bool_t flag_BadPFMuonFilter                    =  **(cData->Flag_BadPFMuonFilter);
        Bool_t flag_BadPFMuonDzFilter                  =  **(cData->Flag_BadPFMuonDzFilter);
        Bool_t flag_hfNoisyHitsFilter                  =  **(cData->Flag_hfNoisyHitsFilter);
        Bool_t flag_eeBadScFilter                      =  **(cData->Flag_eeBadScFilter);
        bool passed_filter = (  flag_goodVertices                      &&
                                flag_globalSuperTightHalo2016Filter    &&
                                flag_HBHENoiseFilter                   &&
                                flag_HBHENoiseIsoFilter                &&
                                flag_EcalDeadCellTriggerPrimitiveFilter&&
                                flag_BadPFMuonFilter                   &&
                                flag_BadPFMuonDzFilter                 &&
                                flag_hfNoisyHitsFilter                 &&
                                flag_eeBadScFilter);
        if (sEra.find("2016") != std::string::npos) {
            passed_filter = passed_filter && **(cData->Flag_ecalBadCalibFilter);
        }
        if (!passed_filter) continue; // Skip event if noise filter failed
        dSumOfGenEvtWeight_filter += eventWeight;

        // 3. Require only single muon (passing fake rate loose selection)
        // GetFakeRateMuons() -> Return muons with (1, 1, 0) or (0, 1, 0)
        // Require the size of this to be 1 -> Single (1, 1, 0) or (0, 1, 0) muon per event
        // Now we need to veto additional muon with (0, 0, 1)
        if( muons->GetFakeRateMuons().size() != 1 ) continue;
        dSumOfGenEvtWeight_tightMuon += eventWeight;

        // 4. Additional loose lepton veto
        // 4-1. Additional loose muon veto
        // Should be careful when vetoing due to fake rate method
        // Now we need to veto additional muon with (0, 0, 1)
        if ( muons->GetLooseMuons().size() > 0 ) continue;
        // -> This means there exists one loose muon which is not a fake-rate loose muon but a true loose muon (only passing loose ID and pT > 10, eta < 2.4 cuts)
        // This prevents vetoing case 3 (Single LnT muon)
        // 4-2. Additional electron veto
        if (electrons->GetLooseElectrons().size() > 0) continue;
        dSumOfGenEvtWeight_looseVeto += eventWeight;

        // 5. MET cut (default is 0GeV, no cut on MET) -> Remove as MET seems to have error
        // MET cut (testing for Fake rate method)
        if (met->GetPuppiMET_pt() < met_pt_min) 
        {
            // std::cout << "MET cut failed: PuppiMET_pt: " << met->GetPuppiMET_pt() << std::endl;
            continue;
        }
        if (met->GetPuppiMET_pt() > met_pt_max) {
            // std::cout << "MET cut failed: PuppiMET_pt: " << met->GetPuppiMET_pt() << std::endl;
            continue;
        }
        // if (met->GetMET_significance() < met_significance_min) {
        //     std::cout << "MET cut failed: MET_significance: " << met->GetMET_significance() << std::endl;
        //     continue;
        // }
        // if (met->GetMET_significance() > met_significance_max) {
        //     std::cout << "MET cut failed: MET_significance: " << met->GetMET_significance() << std::endl;
        //     continue;
        // }
        dSumOfGenEvtWeight_MET += eventWeight;

        // 6. b-veto, if leading jet is a b-jet then veto the event
        if (do_bveto) {
            if (bveto_ver == 1) {
                if ( (iNBJet > 0) && bIsLeadingJetBJet ) continue; // B veto version 1: veto if leading jet is a b-jet
            } else if (bveto_ver == 2) {
                if ( iNBJet > 0 ) continue; // B veto version 2: veto if any b-jet is present
            } else {
                // Fail-closed for unexpected values (should be validated by Config)
                continue;
            }
        }
        dSumOfGenEvtWeight_BVeto += eventWeight;

        // 7. Calculate W MT: Fill 2 different histograms (no W transverse mass cut, W transverse mass > 200 GeV)
        // Using PUPPI MET for this cut
        MuonHolder& leadingMuon = muons->GetFakeRateMuons()[0];
        // TLorentzVector leadingMuonVec = leadingMuon.GetRoccoSF() == -1. ? leadingMuon.GetMuonOrgVec() : leadingMuon.GetMuonRoccoVec();
        TLorentzVector leadingMuonVec = leadingMuon.GetSmearedMuonVec();
        Int_t leadingMuonGenMatchIdx = leadingMuon.GetGenPartIdx();
        Double_t deltaPhi = DeltaPhi(met->GetPuppiMET_phi(), leadingMuonVec.Phi());
        Double_t W_MT = CalcMT(leadingMuonVec.Pt(), met->GetPuppiMET_pt(), deltaPhi);

        // Using PFMET
        Double_t deltaPhi_PFMET = DeltaPhi(met->GetMET_phi(), leadingMuonVec.Phi());
        Double_t W_MT_PFMET = CalcMT(leadingMuonVec.Pt(), met->GetMET_pt(), deltaPhi_PFMET);

        // Using corrected PFMET
        Double_t deltaPhi_PFMET_corr = DeltaPhi(dPFMET_corr_phi, leadingMuonVec.Phi());
        Double_t W_MT_PFMET_corr = CalcMT(leadingMuonVec.Pt(), dPFMET_corr, deltaPhi_PFMET_corr);

        // Using ResoDeepMET
        Double_t deltaPhi_ResoDeepMET = DeltaPhi(met->GetResoDeepMET_phi(), leadingMuonVec.Phi());
        Double_t W_MT_ResoDeepMET = CalcMT(leadingMuonVec.Pt(), met->GetResoDeepMET_pt(), deltaPhi_ResoDeepMET);

        // Using RespDeepMET
        Double_t deltaPhi_RespDeepMET = DeltaPhi(met->GetRespDeepMET_phi(), leadingMuonVec.Phi());
        Double_t W_MT_RespDeepMET = CalcMT(leadingMuonVec.Pt(), met->GetRespDeepMET_pt(), deltaPhi_RespDeepMET);


        // Delta phi cut -> Not used for event selection
        // This is only for background estimation using ABCD method
        if (deltaPhi < delta_phi_min) continue;
        if (deltaPhi > delta_phi_max) continue;
        // pT/MET cut -> Not used for event selection
        // This is only for background estimation using ABCD method
        Double_t pTOverMET = (leadingMuonVec.Pt() / met->GetPuppiMET_pt());
        if (pTOverMET < pTOverMET_min) continue;
        if (pTOverMET > pTOverMET_max) continue;

        // Hadronic recoil vector components, for later use in ABCD method
        Double_t ux = 0., uy = 0., u = 0., u_par = 0., u_perp = 0.;
        
        computeRecoil_muonAxis(leadingMuonVec, met->GetPuppiMET_pt(), met->GetPuppiMET_phi(), ux, uy, u, u_par, u_perp);
        // Calculate min( DeltaPhi(MET, Jet) ), for later use in ABCD method
        Double_t min_deltaPhi_MET_Jet = 1000.;
        Double_t min_deltaR_mu_Jet = 1000.;
        Double_t relative_pT_mu_Jet = 9999.;
        Double_t mupT_over_jetpT = 9999.;
        Double_t uT_over_muonpT = u / leadingMuonVec.Pt();
        Double_t uT_over_MET = u / met->GetPuppiMET_pt();
        Int_t closestJetIndex = -1;
        for (Int_t i = 0; i < selectedJets.size(); i++) {
            JetHolder& jet = selectedJets.at(i);
            Double_t deltaPhi_Jet = DeltaPhi(jet.GetJetVec().Phi(), met->GetPuppiMET_phi());
            if (deltaPhi_Jet < min_deltaPhi_MET_Jet) {
                min_deltaPhi_MET_Jet = deltaPhi_Jet;
            }

            Double_t dR = leadingMuonVec.DeltaR(jet.GetJetVec());
            if (dR < min_deltaR_mu_Jet) {
                min_deltaR_mu_Jet = dR;
                closestJetIndex = i;
            }
        }
        if (closestJetIndex != -1) {
            mupT_over_jetpT = leadingMuonVec.Pt() / selectedJets.at(closestJetIndex).GetJetVec().Pt();
            relative_pT_mu_Jet = computePtRel(leadingMuonVec, selectedJets.at(closestJetIndex).GetJetVec());
        }
        Double_t deltaPhi_MET_Jet = 1000.;
        Double_t deltaPhi_uT_Jet = 1000.;
        if (!selectedJets.empty()) {
            JetHolder& leadingJet = selectedJets.at(0);
            deltaPhi_MET_Jet = DeltaPhi(leadingJet.GetJetVec().Phi(), met->GetPuppiMET_phi());
            deltaPhi_uT_Jet = computeDeltaPhi_uT_jet(ux, uy, u, leadingJet.GetJetVec());
        }
        // Set charge category for histograms
        HistQCat::SetCurrentCharge(static_cast<int>(leadingMuon.Charge()));

        hMuon_pT_fakeRate_BeforeDxy->Fill(leadingMuonVec.Pt(), eventWeight);
        hMuon_absEta_fakeRate_BeforeDxy->Fill(std::abs(leadingMuonVec.Eta()), eventWeight);
        hMuon_absEta_vs_pT_fakeRate_BeforeDxy->Fill(std::abs(leadingMuonVec.Eta()), leadingMuonVec.Pt(), eventWeight);
        // Fake region selection
        Int_t nJets = selectedJets.size();
        // 1. Require |dxy| > 0.01 cm
        if (std::abs(leadingMuon.GetDxy()) < 0.01) continue;
        hMuon_pT_fakeRate_BeforeMET->Fill(leadingMuonVec.Pt(), eventWeight);
        hMuon_absEta_fakeRate_BeforeMET->Fill(std::abs(leadingMuonVec.Eta()), eventWeight);
        hMuon_absEta_vs_pT_fakeRate_BeforeMET->Fill(std::abs(leadingMuonVec.Eta()), leadingMuonVec.Pt(), eventWeight);

        // 3. Require MET < 65 GeV
        if (met->GetPuppiMET_pt() > 65.) continue;

        hMuon_pT_fakeRate_BeforeNJet->Fill(leadingMuonVec.Pt(), eventWeight);
        hMuon_absEta_fakeRate_BeforeNJet->Fill(std::abs(leadingMuonVec.Eta()), eventWeight);
        hMuon_absEta_vs_pT_fakeRate_BeforeNJet->Fill(std::abs(leadingMuonVec.Eta()), leadingMuonVec.Pt(), eventWeight);
        // 4. Require at least 1 jet
        if (nJets < 1) continue; // For fake rate, use events with NJet >= 1

        hMuon_pT_fakeRate_BeforeJetPt->Fill(leadingMuonVec.Pt(), eventWeight);
        hMuon_absEta_fakeRate_BeforeJetPt->Fill(std::abs(leadingMuonVec.Eta()), eventWeight);
        hMuon_absEta_vs_pT_fakeRate_BeforeJetPt->Fill(std::abs(leadingMuonVec.Eta()), leadingMuonVec.Pt(), eventWeight);

        // 5. Require di-jet topology -> Require dPhi(jet, mu) > 5pi/6, with jet pT > 40 GeV
        Double_t dPhi_Jet_Mu = 0.;
        Bool_t bIsDiJetTopology = false;
        Bool_t bPassDiJetPtCut = false;
        Bool_t bPassDiJetDPhiCut = false;
        for (Int_t i = 0; i < selectedJets.size(); i++) {
            JetHolder& jet = selectedJets.at(i);
            dPhi_Jet_Mu = DeltaPhi(jet.GetJetVec().Phi(), leadingMuonVec.Phi());
            // Fill for all jet candidates
            hJet_pT_for_fakeRate_overall->Fill(jet.GetJetVec().Pt(), eventWeight);
            hJet_phi_for_fakeRate_overall->Fill(jet.GetJetVec().Phi(), eventWeight);
            hJet_eta_for_fakeRate_overall->Fill(jet.GetJetVec().Eta(), eventWeight);
            hJet_mass_for_fakeRate_overall->Fill(jet.GetJetVec().M(), eventWeight);
            hDeltaPhi_Jet_Mu_for_fakeRate_overall->Fill(std::abs(dPhi_Jet_Mu), eventWeight);

            if (jet.GetJetVec().Pt() > 40.) bPassDiJetPtCut = true;
            if (bPassDiJetPtCut && std::abs(dPhi_Jet_Mu) > (5.*M_PI/6.)) bPassDiJetDPhiCut = true;

            if (bPassDiJetPtCut && bPassDiJetDPhiCut) {
                bIsDiJetTopology = true;
                hHas_DiJetTopology->Fill(1, eventWeight);
                hJet_pT_for_fakeRate->Fill(jet.GetJetVec().Pt(), eventWeight);
                hJet_phi_for_fakeRate->Fill(jet.GetJetVec().Phi(), eventWeight);
                hJet_eta_for_fakeRate->Fill(jet.GetJetVec().Eta(), eventWeight);
                hJet_mass_for_fakeRate->Fill(jet.GetJetVec().M(), eventWeight);
                hDeltaPhi_Jet_Mu_for_fakeRate->Fill(std::abs(dPhi_Jet_Mu), eventWeight);
                break;
            }
        }

        if (bPassDiJetPtCut) {
            hMuon_pT_fakeRate_BeforeJetDPhi->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_absEta_fakeRate_BeforeJetDPhi->Fill(std::abs(leadingMuonVec.Eta()), eventWeight);
            hMuon_absEta_vs_pT_fakeRate_BeforeJetDPhi->Fill(std::abs(leadingMuonVec.Eta()), leadingMuonVec.Pt(), eventWeight);
        }

        if (!bIsDiJetTopology) {
            hHas_DiJetTopology->Fill(0, eventWeight);
            continue;
        }

        ////////////////////////////////////////////////////////////
        //////// Fill histograms after event selection /////////////
        ////////////////////////////////////////////////////////////

        // 8. W mass > 200 GeV (final event selection part)
        // W MT type is configurable via YAML key: event_selection.w_mt_type
        Double_t W_MT_for_cut = W_MT; // default: PUPPI
        if (w_mt_type == "PFMET") W_MT_for_cut = W_MT_PFMET_corr;
        else if (w_mt_type == "ResoDeepMET") W_MT_for_cut = W_MT_ResoDeepMET;
        else if (w_mt_type == "RespDeepMET") W_MT_for_cut = W_MT_RespDeepMET;
        if (W_MT_for_cut < w_mt_min) continue;
        if (W_MT_for_cut > w_mt_max) continue;
        iEvtAfterEvtSel++;

        dSumOfGenEvtWeight_WMT200 += eventWeight;
        if (leadingMuon.Charge() > 0) dSumOfGenEvtWeight_WMT200_plus += eventWeight;
        else if (leadingMuon.Charge() < 0) dSumOfGenEvtWeight_WMT200_minus += eventWeight;
        if (W_MT < 500.) dSumOfGenEvtWeight_WMT200To500 += eventWeight;
        else if (W_MT < 1000.) dSumOfGenEvtWeight_WMT500To1000 += eventWeight;
        else if (W_MT < 2000.) dSumOfGenEvtWeight_WMT1000To2000 += eventWeight;
        else dSumOfGenEvtWeight_WMT2000ToInf += eventWeight;

        // HERE! ESSENCE OF MATRIX METHOD!
        // For selected event with single LnT muon, we estimate the QCD bkg with event weight using GetMMWeight_LnT (which is essentially positive)
        // For selected event with single Tight muon, we estimate the QCD bkg with event weight using GetMMWeight_T (which is essentially negative)
        // Calculate event weight for matrix method
        Double_t eventWeight_matrixMethod = 1.0;
        if (leadingMuon.IsFakeRateLnTMuon()) {
            eventWeight_matrixMethod = matrixMethod->GetMMWeight_LnT(leadingMuonVec.Pt(), std::abs(leadingMuonVec.Eta()));
            dSumOfLnTMuonWeight += eventWeight_matrixMethod;
        } else if (leadingMuon.IsFakeRateTightMuon()) {
            eventWeight_matrixMethod = matrixMethod->GetMMWeight_T(leadingMuonVec.Pt(), std::abs(leadingMuonVec.Eta()));
            dSumOfTightMuonWeight += eventWeight_matrixMethod;
        }
        eventWeight = eventWeight_matrixMethod; // Use this event weight to fill the histograms, and this histograms will be the distribution of QCD!
        dSumOfMatrixMethodWeight += eventWeight_matrixMethod;

        // Just for check!
        if (leadingMuon.IsFakeRateLnTMuon()) {
            hNumberOfMuonPerType->Fill(0, 1);
            hMuon_pT_LnT_after_Wmass200->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_phi_LnT_after_Wmass200->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_eta_LnT_after_Wmass200->Fill(leadingMuonVec.Eta(), eventWeight);
            hMET_phi_LnT_after_Wmass200->Fill(met->GetPuppiMET_phi(), eventWeight);
            hMET_pT_LnT_after_Wmass200->Fill(met->GetPuppiMET_pt(), eventWeight);
            hW_MT_LnT_after_Wmass200_OptBin->Fill(W_MT, eventWeight);
        } else if (leadingMuon.IsFakeRateTightMuon()) {
            hNumberOfMuonPerType->Fill(1, 1);
            hMuon_pT_T_after_Wmass200->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_phi_T_after_Wmass200->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_eta_T_after_Wmass200->Fill(leadingMuonVec.Eta(), eventWeight);
            hMET_phi_T_after_Wmass200->Fill(met->GetPuppiMET_phi(), eventWeight);
            hMET_pT_T_after_Wmass200->Fill(met->GetPuppiMET_pt(), eventWeight);
            hW_MT_T_after_Wmass200_OptBin->Fill(W_MT, eventWeight);
        }

        // 1D histo for ABCD
        hHadronicRecoil_uX_after_Wmass200->Fill(ux, eventWeight);
        hHadronicRecoil_uY_after_Wmass200->Fill(uy, eventWeight);
        hHadronicRecoil_uT_after_Wmass200->Fill(u, eventWeight);
        hHadronicRecoil_uParallel_after_Wmass200->Fill(u_par, eventWeight);
        hHadronicRecoil_uPerpend_after_Wmass200->Fill(u_perp, eventWeight);
        hHadronicRecoil_uToverMuonpT_after_Wmass200->Fill(uT_over_muonpT, eventWeight);
        hHadronicRecoil_uToverMET_after_Wmass200->Fill(uT_over_MET, eventWeight);
        hMinDeltaPhi_MET_Jet_after_Wmass200->Fill(min_deltaPhi_MET_Jet, eventWeight);
        hDeltaPhi_MET_LeadingJet_after_Wmass200->Fill(deltaPhi_MET_Jet, eventWeight);
        hDeltaPhi_uT_LeadingJet_after_Wmass200->Fill(deltaPhi_uT_Jet, eventWeight);
        hMuonIp3D_after_Wmass200->Fill(leadingMuon.GetIp3d(), eventWeight);
        hMuonSIp3D_after_Wmass200->Fill(leadingMuon.GetSip3d(), eventWeight);
        hMupTOverJetpT_after_Wmass200->Fill(mupT_over_jetpT, eventWeight);
        hRelpTMuJet_after_Wmass200->Fill(relative_pT_mu_Jet, eventWeight);

        // Fill Object level histograms
        // Since this is after event selection, there's only one tight muon

        // Fill muon (tight muon only)
        hMuon_pT_after_Wmass200->Fill(leadingMuonVec.Pt(), eventWeight);
        hMuon_pT_after_Wmass200_40GeVBin->Fill(leadingMuonVec.Pt(), eventWeight);
        hMuon_pT_after_Wmass200_80GeVBin->Fill(leadingMuonVec.Pt(), eventWeight);
        hMuon_phi_after_Wmass200->Fill(leadingMuonVec.Phi(), eventWeight);
        hMuon_eta_after_Wmass200->Fill(leadingMuonVec.Eta(), eventWeight);
        hMuon_mass_after_Wmass200->Fill(leadingMuonVec.M(), eventWeight);
        hMuon_nStations_after_Wmass200->Fill(leadingMuon.GetNStations(), eventWeight);
        hMuon_nTrackerLayers_after_Wmass200->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
        hMuon_dxy_after_Wmass200->Fill(leadingMuon.GetDxy(), eventWeight);
        hMuon_dz_after_Wmass200->Fill(leadingMuon.GetDz(), eventWeight);
        hMuon_ptUncertainty_after_Wmass200->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
        hMuon_trkIso_after_Wmass200->Fill(leadingMuon.GetTkRelIso(), eventWeight);
        hMuon_pfIso_after_Wmass200->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
        hMuon_TkAbsIso_after_Wmass200->Fill(leadingMuon.GetTkAbsIso(), eventWeight);
        hMuon_PFAbsIso04_after_Wmass200->Fill(leadingMuon.GetPFAbsIso04_all(), eventWeight);

        // Fill MET
        hMET_phi_after_Wmass200->Fill(met->GetPuppiMET_phi(), eventWeight);
        hMET_pT_after_Wmass200->Fill(met->GetPuppiMET_pt(), eventWeight);
        hMET_pT_after_Wmass200_40GeVBin->Fill(met->GetPuppiMET_pt(), eventWeight);
        hMET_pT_after_Wmass200_80GeVBin->Fill(met->GetPuppiMET_pt(), eventWeight);

        hPFMET_phi_after_Wmass200->Fill(met->GetMET_phi(), eventWeight);
        hPFMET_pT_after_Wmass200->Fill(met->GetMET_pt(), eventWeight);
        hPFMET_pT_after_Wmass200_40GeVBin->Fill(met->GetMET_pt(), eventWeight);
        hPFMET_pT_after_Wmass200_80GeVBin->Fill(met->GetMET_pt(), eventWeight);

        hPFMET_corr_phi_after_Wmass200->Fill(dPFMET_corr_phi, eventWeight);
        hPFMET_corr_pT_after_Wmass200->Fill(dPFMET_corr, eventWeight);
        hPFMET_corr_pT_after_Wmass200_40GeVBin->Fill(dPFMET_corr, eventWeight);
        hPFMET_corr_pT_after_Wmass200_80GeVBin->Fill(dPFMET_corr, eventWeight);
        hPFMET_corr_Sig_after_Wmass200->Fill(met->GetMET_significance(), eventWeight);

        hResoDeepMET_phi_after_Wmass200->Fill(met->GetResoDeepMET_phi(), eventWeight);
        hResoDeepMET_pT_after_Wmass200->Fill(met->GetResoDeepMET_pt(), eventWeight);
        hResoDeepMET_pT_after_Wmass200_40GeVBin->Fill(met->GetResoDeepMET_pt(), eventWeight);
        hResoDeepMET_pT_after_Wmass200_80GeVBin->Fill(met->GetResoDeepMET_pt(), eventWeight);

        hRespDeepMET_phi_after_Wmass200->Fill(met->GetRespDeepMET_phi(), eventWeight);
        hRespDeepMET_pT_after_Wmass200->Fill(met->GetRespDeepMET_pt(), eventWeight);
        hRespDeepMET_pT_after_Wmass200_40GeVBin->Fill(met->GetRespDeepMET_pt(), eventWeight);
        hRespDeepMET_pT_after_Wmass200_80GeVBin->Fill(met->GetRespDeepMET_pt(), eventWeight);
        
        // Balance between muon and MET
        hPt_Mu_over_MET_after_Wmass200->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
        hPt_Mu_over_PFMET_after_Wmass200->Fill(leadingMuonVec.Pt() / met->GetMET_pt(), eventWeight);
        hPt_Mu_over_PFMET_corr_after_Wmass200->Fill(leadingMuonVec.Pt() / dPFMET_corr, eventWeight);
        hPt_Mu_over_ResoDeepMET_after_Wmass200->Fill(leadingMuonVec.Pt() / met->GetResoDeepMET_pt(), eventWeight);
        hPt_Mu_over_RespDeepMET_after_Wmass200->Fill(leadingMuonVec.Pt() / met->GetRespDeepMET_pt(), eventWeight);

        // Jet histograms
        hNJet_after_Wmass200->Fill(selectedJets.size(), eventWeight);
        hNBJet_after_Wmass200->Fill(selectedBJets.size(), eventWeight);
        if (!selectedJets.empty()) {
            for( auto& jet : selectedJets) {
                hJet_pT_after_Wmass200->Fill(jet.GetJetVec().Pt(), eventWeight);
                hJet_phi_after_Wmass200->Fill(jet.GetJetVec().Phi(), eventWeight);
                hJet_eta_after_Wmass200->Fill(jet.GetJetVec().Eta(), eventWeight);
                hJet_mass_after_Wmass200->Fill(jet.GetJetVec().M(), eventWeight);
            }
        }
        if (!selectedBJets.empty()) {
            for( auto& bjet : selectedBJets) {
                hBJet_pT_after_Wmass200->Fill(bjet.GetJetVec().Pt(), eventWeight);
                hBJet_phi_after_Wmass200->Fill(bjet.GetJetVec().Phi(), eventWeight);
                hBJet_eta_after_Wmass200->Fill(bjet.GetJetVec().Eta(), eventWeight);
                hBJet_mass_after_Wmass200->Fill(bjet.GetJetVec().M(), eventWeight);
            }
        }

        // Fill reconstructed W MT
        // Using PUPPI MET
        hDeltaPhi_Mu_MET_after_Wmass200->Fill(deltaPhi, eventWeight);
        hW_MT_after_Wmass200->Fill(W_MT, eventWeight);
        hW_MT_after_Wmass200_40GeVBin->Fill(W_MT, eventWeight);
        hW_MT_after_Wmass200_80GeVBin->Fill(W_MT, eventWeight);
        hW_MT_after_Wmass200_OptBin->Fill(W_MT, eventWeight);
        // Using PFMET
        hDeltaPhi_Mu_PFMET_after_Wmass200->Fill(deltaPhi_PFMET, eventWeight);
        hW_MT_PFMET_after_Wmass200->Fill(W_MT_PFMET, eventWeight);
        hW_MT_PFMET_after_Wmass200_40GeVBin->Fill(W_MT_PFMET, eventWeight);
        hW_MT_PFMET_after_Wmass200_80GeVBin->Fill(W_MT_PFMET, eventWeight);
        // Using corrected PFMET
        hDeltaPhi_Mu_PFMET_corr_after_Wmass200->Fill(deltaPhi_PFMET_corr, eventWeight);
        hW_MT_PFMET_corr_after_Wmass200->Fill(W_MT_PFMET_corr, eventWeight);
        hW_MT_PFMET_corr_after_Wmass200_40GeVBin->Fill(W_MT_PFMET_corr, eventWeight);
        hW_MT_PFMET_corr_after_Wmass200_80GeVBin->Fill(W_MT_PFMET_corr, eventWeight);
        hW_MT_PFMET_corr_after_Wmass200_OptBin->Fill(W_MT_PFMET_corr, eventWeight);
        // Using ResoDeepMET
        hDeltaPhi_Mu_ResoDeepMET_after_Wmass200->Fill(deltaPhi_ResoDeepMET, eventWeight);
        hW_MT_ResoDeepMET_after_Wmass200->Fill(W_MT_ResoDeepMET, eventWeight);
        hW_MT_ResoDeepMET_after_Wmass200_40GeVBin->Fill(W_MT_ResoDeepMET, eventWeight);
        hW_MT_ResoDeepMET_after_Wmass200_80GeVBin->Fill(W_MT_ResoDeepMET, eventWeight);
        // Using RespDeepMET
        hDeltaPhi_Mu_RespDeepMET_after_Wmass200->Fill(deltaPhi_RespDeepMET, eventWeight);
        hW_MT_RespDeepMET_after_Wmass200->Fill(W_MT_RespDeepMET, eventWeight);
        hW_MT_RespDeepMET_after_Wmass200_40GeVBin->Fill(W_MT_RespDeepMET, eventWeight);
        hW_MT_RespDeepMET_after_Wmass200_80GeVBin->Fill(W_MT_RespDeepMET, eventWeight);
        
        // Fill muon plots for forward region (2.0 < |eta| < 2.4)
        if (std::abs(leadingMuonVec.Eta()) > 2.0) {
            hMuon_pT_after_Wmass200_forward->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_pT_after_Wmass200_40GeVBin_forward->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_pT_after_Wmass200_80GeVBin_forward->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_phi_after_Wmass200_forward->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_eta_after_Wmass200_forward->Fill(leadingMuonVec.Eta(), eventWeight);
            hMuon_mass_after_Wmass200_forward->Fill(leadingMuonVec.M(), eventWeight);
            hMuon_nStations_after_Wmass200_forward->Fill(leadingMuon.GetNStations(), eventWeight);
            hMuon_nTrackerLayers_after_Wmass200_forward->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
            hMuon_dxy_after_Wmass200_forward->Fill(leadingMuon.GetDxy(), eventWeight);
            hMuon_dz_after_Wmass200_forward->Fill(leadingMuon.GetDz(), eventWeight);
            hMuon_ptUncertainty_after_Wmass200_forward->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
            hMuon_trkIso_after_Wmass200_forward->Fill(leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pfIso_after_Wmass200_forward->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
            hMuon_TkAbsIso_after_Wmass200_forward->Fill(leadingMuon.GetTkAbsIso(), eventWeight);
            hMuon_PFAbsIso04_after_Wmass200_forward->Fill(leadingMuon.GetPFAbsIso04_all(), eventWeight);
            if (bIsMC) hMuon_genPartFlav_after_Wmass200_forward->Fill(leadingMuon.GetGenPartFlav(), eventWeight);

            hMET_after_Wmass200_forward->Fill(met->GetPuppiMET_pt(), eventWeight);
            hMET_phi_after_Wmass200_forward->Fill(met->GetPuppiMET_phi(), eventWeight);
            hPFMET_corr_Sig_after_Wmass200_forward->Fill(met->GetMET_significance(), eventWeight);
            hW_MT_func_after_Wmass200_OptBin_forward->Fill(W_MT, eventWeight);

            hPt_Mu_over_MET_after_Wmass200_forward->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
            hDeltaPhi_Mu_MET_func_after_Wmass200_forward->Fill(deltaPhi, eventWeight);

            hNJet_after_Wmass200_forward->Fill(selectedJets.size(), eventWeight);
            hNBJet_after_Wmass200_forward->Fill(selectedBJets.size(), eventWeight);
            if (!selectedJets.empty()) {
                for( auto& jet : selectedJets) {
                    hJet_pT_after_Wmass200_forward->Fill(jet.GetJetVec().Pt(), eventWeight);
                    hJet_phi_after_Wmass200_forward->Fill(jet.GetJetVec().Phi(), eventWeight);
                    hJet_eta_after_Wmass200_forward->Fill(jet.GetJetVec().Eta(), eventWeight);
                    hJet_mass_after_Wmass200_forward->Fill(jet.GetJetVec().M(), eventWeight);
                }
            }
            if (!selectedBJets.empty()) {
                for( auto& bjet : selectedBJets) {
                    hBJet_pT_after_Wmass200_forward->Fill(bjet.GetJetVec().Pt(), eventWeight);
                    hBJet_phi_after_Wmass200_forward->Fill(bjet.GetJetVec().Phi(), eventWeight);
                    hBJet_eta_after_Wmass200_forward->Fill(bjet.GetJetVec().Eta(), eventWeight);
                    hBJet_mass_after_Wmass200_forward->Fill(bjet.GetJetVec().M(), eventWeight);
                }
            }
        }
    } // End of event loop

    //////////////////////////////////////////////////////////
    ///////// Fill histograms after event loop ///////////////
    //////////////////////////////////////////////////////////
    hGenEvtWeight->SetBinContent(1, dSumOfGenEvtWeight);
    hGenEvtWeight_trigger->SetBinContent(1, dSumOfGenEvtWeight_trigger);
    hGenEvtWeight_filter->SetBinContent(1, dSumOfGenEvtWeight_filter);
    hGenEvtWeight_tightMuon->SetBinContent(1, dSumOfGenEvtWeight_tightMuon);
    hGenEvtWeight_looseVeto->SetBinContent(1, dSumOfGenEvtWeight_looseVeto);
    hGenEvtWeight_MET->SetBinContent(1, dSumOfGenEvtWeight_MET);
    hGenEvtWeight_BVeto->SetBinContent(1, dSumOfGenEvtWeight_BVeto);
    hGenEvtWeight_WMT200->SetBinContent(1, dSumOfGenEvtWeight_WMT200);
    hGenEvtWeight_WMT200_plus->SetBinContent(1, dSumOfGenEvtWeight_WMT200_plus);
    hGenEvtWeight_WMT200_minus->SetBinContent(1, dSumOfGenEvtWeight_WMT200_minus);
    hGenEvtWeight_WMT200To500->SetBinContent(1, dSumOfGenEvtWeight_WMT200To500);
    hGenEvtWeight_WMT500To1000->SetBinContent(1, dSumOfGenEvtWeight_WMT500To1000);
    hGenEvtWeight_WMT1000To2000->SetBinContent(1, dSumOfGenEvtWeight_WMT1000To2000);
    hGenEvtWeight_WMT2000ToInf->SetBinContent(1, dSumOfGenEvtWeight_WMT2000ToInf);

    std::cout << "[Info] DYanalyzer::MatrixMethod() - End of event loop" << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total number of iEvt: " << iEvt << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total number of events after event selection: " << iEvtAfterEvtSel << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after trigger: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_trigger << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after filter: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_filter << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after tight muon: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_tightMuon << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after loose veto: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_looseVeto << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after MET selection: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_MET << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after b-veto: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_BVeto << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after W MT > 200 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT200 << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after W MT > 200 GeV to 500 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT200To500 << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after W MT > 500 GeV to 1000 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT500To1000 << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after W MT > 1000 GeV to 2000 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT1000To2000 << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total data N_event after W MT > 2000 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT2000ToInf << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total sum of weight for matrix method, LnT muon: " << std::fixed << std::setprecision(2) << dSumOfLnTMuonWeight << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total sum of weight for matrix method, Tight muon: " << std::fixed << std::setprecision(2) << dSumOfTightMuonWeight << std::endl;
    std::cout << "[Info] DYanalyzer::MatrixMethod() - Total sum of weight for matrix method: " << std::fixed << std::setprecision(2) << dSumOfMatrixMethodWeight << std::endl;
}
////////////////////////////////////////////////////////////
//////////////// Class initialization //////////////////////
////////////////////////////////////////////////////////////
void DYanalyzer::Init() {
    // Declare classes
    cData = new Data(sProcessName, sEra, sInputFileList, bIsMC);
    cPU = new PU(sEra, GetConfig());

    // Initialize classes
    cData->Init();
    cPU->Init();
    // For correction
    std::cout << "sFileName_Reco: " << sFileName_Reco << "sTableName_Reco: " << sTableName_Reco << std::endl;
    std::cout << "sFileName_ID: " << sFileName_ID << "sTableName_ID: " << sTableName_ID << std::endl;
    std::cout << "sFileName_Iso: " << sFileName_Iso << "sTableName_Iso: " << sTableName_Iso << std::endl;
    std::cout << "sFileName_Trig: " << sFileName_Trig << "sTableName_Trig: " << sTableName_Trig << std::endl;
    cReco_SF = correction::CorrectionSet::from_file(sFileName_Reco)->at(sTableName_Reco);
    cID_SF = correction::CorrectionSet::from_file(sFileName_ID)->at(sTableName_ID);
    cISO_SF = correction::CorrectionSet::from_file(sFileName_Iso)->at(sTableName_Iso);
    cTrig_SF = correction::CorrectionSet::from_file(sFileName_Trig)->at(sTableName_Trig);

    cJetPUID_SF = correction::CorrectionSet::from_file(sFileName_JetPUID)->at(sTableName_JetPUID);
    {
        auto btagCorrSet = correction::CorrectionSet::from_file(sFileName_BtaggingEffSF);
        cBtaggingEff_SF = btagCorrSet->at(sTableName_BtaggingEffSF);            // b/c jets
        cBtaggingEff_SF_light = btagCorrSet->at(sTableName_BtaggingEffSF_light); // light jets
    }
    // Load BTag efficiency text files
    loadBTagEffFile(sFileName_BtaggingEff_b, vBTagEffBins_b);
    loadBTagEffFile(sFileName_BtaggingEff_c, vBTagEffBins_c);
    loadBTagEffFile(sFileName_BtaggingEff_light, vBTagEffBins_light);
    // Set total events
    nTotalEvents = cData->GetTotalEvents(); 

    // Check process name and determine whether to perform Gen-lv patching
    this->CheckGenPatching();
    // Declare histograms
    this->DeclareHistograms();
    // Print initialization information
    this->PrintInitInfo();

    // TODO: Update this part later
    // Open kfactor file
    file_kfactor = new TFile(sKFactorFilePath.c_str(), "READ");
    if (!file_kfactor->IsOpen()) {
        std::cerr << "[Error] DYanalyzer::Init() - Failed to open kfactor file: " << sKFactorFilePath << std::endl;
        exit(1);
    }
    hevj_pTV_K_NNLO = (TH1D*) file_kfactor->Get("evj_pTV_K_NNLO");

    bIsInit = true;
}

// FIXME: Prompt helper for getting B tagging efficiency from CSV files
// This should be moved to EfficiencySF class later
// Load BTagEff text file into a vector of BTagEffBin
// File format per line: pT_low pT_high eta_low eta_high efficiency data_yield MC_yield
void DYanalyzer::loadBTagEffFile(const std::string& fileName, std::vector<BTagEffBin>& bins) {
    bins.clear();
    std::ifstream infile(fileName);
    if (!infile.is_open()) {
        throw std::runtime_error("[Runtime Error] DYanalyzer::loadBTagEffFile() - Cannot open file: " + fileName);
    }
    Double_t ptLow, ptHigh, etaLow, etaHigh, eff, dataYield, mcYield;
    while (infile >> ptLow >> ptHigh >> etaLow >> etaHigh >> eff >> dataYield >> mcYield) {
        bins.push_back({ptLow, ptHigh, etaLow, etaHigh, eff});
    }
    infile.close();
    if (bins.empty()) {
        throw std::runtime_error("[Runtime Error] DYanalyzer::loadBTagEffFile() - No entries loaded from file: " + fileName);
    }
    std::cout << "[Info] DYanalyzer::loadBTagEffFile() - Loaded " << bins.size() << " bins from " << fileName << std::endl;
}

// Look up BTag efficiency for a given jet pT and eta
// For overflow/underflow: clamp pT and eta to the range covered by the bins
Double_t DYanalyzer::lookupBTagEff(const std::vector<BTagEffBin>& bins, Double_t jetPt, Double_t jetEta) const {
    // Find the global pT and eta range from the bins
    Double_t ptMin = bins[0].ptLow,  ptMax = bins[0].ptHigh;
    Double_t etaMin = bins[0].etaLow, etaMax = bins[0].etaHigh;
    for (const auto& bin : bins) {
        if (bin.ptLow  < ptMin)  ptMin  = bin.ptLow;
        if (bin.ptHigh > ptMax)  ptMax  = bin.ptHigh;
        if (bin.etaLow < etaMin) etaMin = bin.etaLow;
        if (bin.etaHigh > etaMax) etaMax = bin.etaHigh;
    }

    // Clamp pT and eta into the valid range (handles overflow/underflow)
    Double_t clampedPt  = std::clamp(jetPt,  ptMin  + 1e-6, ptMax  - 1e-6);
    Double_t clampedEta = std::clamp(jetEta, etaMin + 1e-6, etaMax - 1e-6);

    // Find the matching bin
    for (const auto& bin : bins) {
        if (clampedPt >= bin.ptLow && clampedPt < bin.ptHigh &&
            clampedEta >= bin.etaLow && clampedEta < bin.etaHigh) {
            return bin.efficiency;
        }
    }

    // Fallback: should not reach here if bins cover the full phase space
    std::cerr << "[Warning] DYanalyzer::lookupBTagEff() - No matching bin found for pT=" << jetPt << ", eta=" << jetEta
              << " (clamped pT=" << clampedPt << ", eta=" << clampedEta << "). Returning 1.0" << std::endl;
    return 1.0;
}

// FIXME: This should be moved to EfficiencySF class later
Double_t DYanalyzer::getBtagEff_b(Double_t jetPt, Double_t jetEta) {
    return lookupBTagEff(vBTagEffBins_b, jetPt, jetEta);
}
Double_t DYanalyzer::getBtagEff_c(Double_t jetPt, Double_t jetEta) {
    return lookupBTagEff(vBTagEffBins_c, jetPt, jetEta);
}
Double_t DYanalyzer::getBtagEff_light(Double_t jetPt, Double_t jetEta) {
    return lookupBTagEff(vBTagEffBins_light, jetPt, jetEta);
}

// TODO: Update this part later
Double_t DYanalyzer::GetWpTDependentKFactor(Double_t dW_pT) {
    // Get kfactor for boosted W
    Double_t kfactor = 1.0;
    if ( (dW_pT < 30.) || (dW_pT > 6500.) ) return kfactor; // kFactor measured only for 30 GeV < pT < 6500 GeV
    else {
        kfactor = hevj_pTV_K_NNLO->GetBinContent(hevj_pTV_K_NNLO->FindBin(dW_pT));
        return kfactor;
    }
}

// Check process name and determine whether to perform Gen-lv patching
void DYanalyzer::CheckGenPatching() {
    // Regex for WToMuNu
    // Captures process names like
    // WToMuNu_M-100, WToMuNu_M-200_v1, WToMuNu_M-500_ext-v1, ...
    std::regex WToMuNuRegex("^WToMuNu_M-(\\d+)(?:_.*)?$");
    std::smatch WToMuNuMatch;
    // Regex for WToTauNu
    // Captures process names like
    // WToTauNu_M-100, WToTauNu_M-200_v1, WToTauNu_M-500_ext-v1, ...
    std::regex WToTauNuRegex("^WToTauNu_M-(\\d+)(?:_.*)?$");
    std::smatch WToTauNuMatch;

    if (sProcessName == "WJetsToLNu") {
        dW_mass_cut_high = 100;
        dHT_cut_high = 100;
        bIsInclusiveW = true;
    } else if (sProcessName.find("WJetsToLNu_HT") != std::string::npos) {
        dW_mass_cut_high = 100;
        // dHT_cut_high = 100; // No need to restrict HT for boosted W
        bIsBoostedW = true;
    } else if (std::regex_match(sProcessName, WToMuNuMatch, WToMuNuRegex)) {
        dW_mass_cut_low = std::stod(WToMuNuMatch[1]);
        if(dW_mass_cut_low == 100) dW_mass_cut_high = 200;
        else if(dW_mass_cut_low == 200) dW_mass_cut_high = 500;
        else if(dW_mass_cut_low == 500) dW_mass_cut_high = 1000;
        else if(dW_mass_cut_low == 1000) dW_mass_cut_high = 2000;
        else dW_mass_cut_high = 1e9;
        bIsOffshellW = true;
    } else if (std::regex_match(sProcessName, WToTauNuMatch, WToTauNuRegex)) {
        dW_mass_cut_low = std::stod(WToTauNuMatch[1]);
        if(dW_mass_cut_low == 100) dW_mass_cut_high = 200;
        else if(dW_mass_cut_low == 200) dW_mass_cut_high = 500;
        else if(dW_mass_cut_low == 500) dW_mass_cut_high = 1000;
        else if(dW_mass_cut_low == 1000) dW_mass_cut_high = 2000;
        else dW_mass_cut_high = 1e9;
        bIsOffshellWToTauNu = true;
    }

    // Do Gen-lv patching if any of the conditions is true
    if (bIsInclusiveW || bIsBoostedW || bIsOffshellW || bIsOffshellWToTauNu)
        bDoGenPatching = true;
    else bDoGenPatching = false;
}

// Print initialization information
void DYanalyzer::PrintInitInfo() {
    std::cout << "-------------------------------------------------------------------------" << std::endl;
    std::cout << "[Info] DYanalyzer::PrintInitInfo() - DYanalyzer is initialized" << std::endl;
    std::cout << "[Info] DYanalyzer::PrintInitInfo() - Process name: " << sProcessName << std::endl;
    std::cout << "[Info] DYanalyzer::PrintInitInfo() - Era: " << sEra << std::endl;
    std::cout << "[Info] DYanalyzer::PrintInitInfo() - Is MC: " << bIsMC << std::endl;
    std::cout << "[Info] DYanalyzer::PrintInitInfo() - Do gen patching: " << bDoGenPatching << std::endl;
    std::cout << "[Info] DYanalyzer::PrintInitInfo() - Do PU correction: " << bDoPUCorrection << std::endl;
    std::cout << "[Info] DYanalyzer::PrintInitInfo() - Do L1 pre-firing correction: " << bDoL1PreFiringCorrection << std::endl;
    std::cout << "[Info] DYanalyzer::PrintInitInfo() - Do ID SF: " << bDoIDSF << std::endl;
    std::cout << "[Info] DYanalyzer::PrintInitInfo() - Do Iso SF: " << bDoIsoSF << std::endl;
    std::cout << "[Info] DYanalyzer::PrintInitInfo() - Do Trig SF: " << bDoTrigSF << std::endl;
    std::cout << "[Info] DYanalyzer::PrintInitInfo() - Do rocco correction: " << bDoRocco << std::endl;
    std::cout << "-------------------------------------------------------------------------" << std::endl;
    // For debug
    if (bIsBoostedW) {
        std::cout << "[Info] DYanalyzer::CheckGenPatching() - Process name: " << sProcessName << std::endl;
        std::cout << "[Info] DYanalyzer::CheckGenPatching() - W mass cut low: " << dW_mass_cut_low << std::endl;
        std::cout << "[Info] DYanalyzer::CheckGenPatching() - W mass cut high: " << dW_mass_cut_high << std::endl;
        std::cout << "[Info] DYanalyzer::CheckGenPatching() - HT cut high: " << dHT_cut_high << std::endl;
        std::cout << "[Info] DYanalyzer::CheckGenPatching() - bIsBoostedW: " << bIsBoostedW << std::endl;
    }
    if (bIsOffshellW) {
        std::cout << "[Info] DYanalyzer::CheckGenPatching() - Process name: " << sProcessName << std::endl;
        std::cout << "[Info] DYanalyzer::CheckGenPatching() - W mass cut low: " << dW_mass_cut_low << std::endl;
        std::cout << "[Info] DYanalyzer::CheckGenPatching() - W mass cut high: " << dW_mass_cut_high << std::endl;
        std::cout << "[Info] DYanalyzer::CheckGenPatching() - bIsOffshellW: " << bIsOffshellW << std::endl;
    }
    if (bIsOffshellWToTauNu) {
        std::cout << "[Info] DYanalyzer::CheckGenPatching() - Process name: " << sProcessName << std::endl;
        std::cout << "[Info] DYanalyzer::CheckGenPatching() - W mass cut low: " << dW_mass_cut_low << std::endl;
        std::cout << "[Info] DYanalyzer::CheckGenPatching() - W mass cut high: " << dW_mass_cut_high << std::endl;
        std::cout << "[Info] DYanalyzer::CheckGenPatching() - bIsOffshellWToTauNu: " << bIsOffshellWToTauNu << std::endl;
    }
}

// Simple utility to print progress
void DYanalyzer::PrintProgress(const int currentStep) {    
    float progress = (float)currentStep / nTotalEvents;
    int barWidth = 70;
    std::cout << "[";
    int pos = barWidth * progress;
    for (int i = 0; i < barWidth; i++) {
        if (i < pos)
            std::cout << "=";
        else if (i == pos)
            std::cout << ">";
        else
            std::cout << " ";
    }
    std::cout << "]  " << currentStep << "/" << nTotalEvents << "  " << int(progress * 100.0) << "%\r";
    std::cout.flush();
}

// Declare histograms
void DYanalyzer::DeclareHistograms() {
#define H1(name, nb, xlow, xup) name.Book(#name, nb, xlow, xup);
#define H1V(name, nb, edges)    name.Book(#name, nb, edges);
#define H2(name, nx, xlow, xup, ny, ylow, yup) name.Book(#name, nx, xlow, xup, ny, ylow, yup);
#define H2V(name, nx, xedges, ny, yedges) name.Book(#name, nx, xedges, ny, yedges);
#include "HistList.def"
#undef H1
#undef H1V
#undef H2
#undef H2V
}

void DYanalyzer::WriteHistograms(TFile* f_output) {
    if (!f_output) return;
    f_output->cd();
#define H1(name, ...) name.Write(f_output);
#define H1V(name, ...) name.Write(f_output);
#define H2(name, ...) name.Write(f_output);
#define H2V(name, ...) name.Write(f_output);
#include "HistList.def"
#undef H1
#undef H1V
#undef H2
#undef H2V
}


DYanalyzer::~DYanalyzer() {
    Clear();
}

void DYanalyzer::Clear() {
    // delete classes
    delete cData;
    delete cPU;

    // TODO: Update here
    // For correction
    cReco_SF.reset();
    cID_SF.reset();
    cISO_SF.reset();
    cTrig_SF.reset();

    cJetPUID_SF.reset();
}