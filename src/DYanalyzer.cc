#include "DYanalyzer.h"

////////////////////////////////////////////////////////////
//////////////// Actual event loop is here! ////////////////
////////////////////////////////////////////////////////////
void DYanalyzer::Analyze() {
    // Check if DYanalyzer is initialized
    if (!bIsInit) {
        throw std::runtime_error("[Runtime Error] DYanalyzer::Analyze() - DYanalyzer is not initialized");
    }

    // Declare object classes
    Muons* muons = new Muons(cData);
    MuonSmearing* muonSmearing = new MuonSmearing(sEra);
    muonSmearing->Reset();
    muonSmearing->Init();
    Electrons* electrons = new Electrons(cData);
    MET* met = new MET(cData);
    GenPtcs* genPtcs = nullptr;
    if (bIsMC) {
        genPtcs = new GenPtcs(cData, bIsInclusiveW, bIsBoostedW, bIsOffshellW, bIsOffshellWToTauNu);
    }
    Jets* jets = new Jets(cData);

    ////////////////////////////////////////////////////////////
    ////////////////////// Event loop //////////////////////////
    ////////////////////////////////////////////////////////////
    std::cout << "[Info] DYanalyzer::Analyze() - Start event loop" << std::endl;
    int iEvt = 0;
    while (cData->ReadNextEntry()) {
        // Print progress and set current event number
        if (iEvt % 10000 == 0) PrintProgress(iEvt);
        iEvt++;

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
        jets->DoBJetTagging(); // Start BJet tagging
        jets->CollectBJet(); // Collect BJets
        UInt_t iNBJet = jets->GetNBJet(); // For b-veto
        Int_t iLeadingJetIdx = jets->GetLeadingJetIdx();
        Int_t iLeadingBJetIdx = jets->GetLeadingBJetIdx();
        Bool_t bIsLeadingJetBJet = (iLeadingJetIdx == iLeadingBJetIdx);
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
        Double_t eventWeight = 1.0;
        Double_t orgEventWeight = 1.0;
        Double_t debugEvtWeight = 1.0;
        if (bIsMC) {
            eventWeight = **(cData->GenWeight) < 0 ? -1.0 : 1.0;
        }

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
        // Do Rocco before EffSF calculation
        // If DoRocco, then Obj selection should be done after Rocco
        if (bDoRocco) {
            // Loop over muons
            std::vector<MuonHolder>& muonCollection = muons->GetMuons();
            for (MuonHolder& singleMuon : muonCollection) {
                // Rocco for MC
                if (bIsMC) {
                    // Gen - Reco muon matching using dR
                    Double_t min_dR = 999.;
                    Bool_t matchedToGenMuon = false;
                    Int_t matchedGenMuonIdx = -1;
                    // Get gen muons
                    std::vector<GenPtcHolder> genMuonCollection = genPtcs->GetGenMuons();
                    for (Int_t idx = 0; idx < genMuonCollection.size(); idx++) {
                        GenPtcHolder& singleGenMuon = genMuonCollection[idx];
                        // Get dR between gen muon and reco muon
                        Double_t dR = (singleGenMuon.GetGenPtcVec()).DeltaR(singleMuon.GetMuonOrgVec());
                        if (dR < min_dR && dR < 0.1) {
                            min_dR = dR;
                            matchedToGenMuon = true;
                            matchedGenMuonIdx = idx;
                        }
                    }
                    // If well matched
                    if (matchedToGenMuon) {
                        Double_t roccoSF = cRochesterCorrection->kSpreadMC(singleMuon.Charge(), singleMuon.Pt(), singleMuon.Eta(), singleMuon.Phi(), genMuonCollection[matchedGenMuonIdx].GetGenPtcVec().Pt(), 5, 0);
                        singleMuon.SetRoccoSF(roccoSF);
                    }
                    // If not matched
                    else {
                        Double_t randomSeed = gRandom->Rndm(); // Random seed btw 0 ~ 1
                        Double_t roccoSF = cRochesterCorrection->kSmearMC(singleMuon.Charge(), singleMuon.Pt(), singleMuon.Eta(), singleMuon.Phi(), singleMuon.GetTrackerLayers(), randomSeed, 5, 0);
                        singleMuon.SetRoccoSF(roccoSF);
                    }
                }
                // Rocco for data
                else {
                    Double_t roccoSF = cRochesterCorrection->kScaleDT(singleMuon.Charge(), singleMuon.Pt(), singleMuon.Eta(), singleMuon.Phi(), 5, 0);
                    singleMuon.SetRoccoSF(roccoSF);
                }
            }
        }

        // TODO: update this code later, to be controlled by bDoMuonMCSmearing
        // Apply muon momentum smearing correction on MC for high pT muons
        // Do not apply Rocco to high pT muons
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
                        // [x]: implement this later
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
                        // [x]: implement this later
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
        else if (!bDoMuonMCSmearing) { // For data, do not apply smearing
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

        // TODO: Update here later, updating the EffSF part
        // // Only calculate eff SF for tight muons
        // // Do efficiency SF correction
        // debugEvtWeight = eventWeight;
        // if (bIsMC && (bDoIDSF || bDoIsoSF || bDoTrigSF)) {
        //     std::vector<double> efficiencySF = {1.0, 1.0, 1.0};

        //     // Set efficiency SF over all muons
        //     std::vector<MuonHolder> tightMuonCollection = muons->GetTightMuons();
        //     if (tightMuonCollection.size() > 0) {
        //         MuonHolder& leadingMuon = tightMuonCollection[0];
        //         // Get efficiency SF
        //         efficiencySF = cEfficiencySF->GetEfficiency(leadingMuon.Pt(), leadingMuon.Eta());
        //         // Apply efficiency SF
        //         leadingMuon.SetEfficiencySF(efficiencySF);

        //         // // For debug
        //         // std::cout << "================================================" << std::endl;
        //         // std::cout << "============= Using MidPt Muon SF ==============" << std::endl;
        //         // std::cout << "================================================" << std::endl;
        //         // std::cout << "[DEBUG] Leading muon pT: " << leadingMuon.Pt() << std::endl;
        //         // std::cout << "[DEBUG] Leading muon eta: " << leadingMuon.Eta() << std::endl;
        //         // std::cout << "[DEBUG] Leading muon P: " << leadingMuon.P() << std::endl;
        //         // std::cout << "[DEBUG] ID SF: " << efficiencySF[0] << std::endl;
        //         // std::cout << "[DEBUG] Iso SF: " << efficiencySF[1] << std::endl;
        //         // std::cout << "[DEBUG] Trig SF: " << efficiencySF[2] << std::endl;
        //         // std::cout << "[DEBUG] evt weight * ID SF: " << eventWeight * efficiencySF[0] << std::endl;
        //         // std::cout << "[DEBUG] evt weight * Iso SF: " << eventWeight * efficiencySF[1] << std::endl;
        //         // std::cout << "[DEBUG] evt weight * Trig SF: " << eventWeight * efficiencySF[2] << std::endl;
        //         // std::cout << "================================================" << std::endl;
        //     }

        //     if (bDoIDSF)   debugEvtWeight *= efficiencySF[0]; // ID SF
        //     if (bDoIsoSF)  debugEvtWeight *= efficiencySF[1]; // Iso SF
        //     if (bDoTrigSF) debugEvtWeight *= efficiencySF[2]; // Trig SF
        // }

        // TODO: Update here later, updating the EffSF part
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
                MuonHolder& leadingMuon = tightMuonCollection[0];
                // Get efficiency SF
                // Reco uses P, not pT, all the other SFs use pT
                if (leadingMuon.P() > 15.) { // Only take muon with P > 15 GeV
                    recoSF = cReco_SF->evaluate({std::abs(leadingMuon.Eta()),leadingMuon.P(), "nominal"});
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

        // HERE: Apply W pT dependent k-factor here!
        // TODO: Check if it is correct to apply k-factor based on gen-lv W pT,
        // or should I use LHE level W pT?
        orgEventWeight = eventWeight;
        if (bIsMC) {
            if (genPtcs->IsBoostedW()) {
                Double_t WpT_dependent_kFactor = GetWpTDependentKFactor(genPtcs->GetGenW().Pt());
                eventWeight *= WpT_dependent_kFactor;
            }
        }

        ////////////////////////////////////////////////////////////
        ////// Sum up event weight here (after all corrections) ////
        ////////////////////////////////////////////////////////////
        // dSumOfGenEvtWeight += eventWeight;
        dSumOfGenEvtWeight += orgEventWeight;
        dSumOfGenEvtWeight_debug += debugEvtWeight;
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
            std::vector<GenPtcHolder> genMuonCollection = genPtcs->GetGenMuons();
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
            std::vector<GenPtcHolder> genNeutrinoCollection = genPtcs->GetGenNeutrinos();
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
            MuonHolder& leadingMuon = muons->GetTightMuons()[0];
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

        hResoDeepMET_phi->Fill(met->GetResoDeepMET_phi(), eventWeight);
        hResoDeepMET_pT->Fill(met->GetResoDeepMET_pt(), eventWeight);

        hRespDeepMET_phi->Fill(met->GetRespDeepMET_phi(), eventWeight);
        hRespDeepMET_pT->Fill(met->GetRespDeepMET_pt(), eventWeight);

        // Reco and fill W MT (tight muon only)
        if (muons->GetTightMuons().size() > 0) {
            MuonHolder& leadingMuon = muons->GetTightMuons()[0];
            // TLorentzVector leadingMuonVec = leadingMuon.GetRoccoSF() == -1. ? leadingMuon.GetMuonOrgVec() : leadingMuon.GetMuonRoccoVec();
            TLorentzVector leadingMuonVec = leadingMuon.GetSmearedMuonVec();

            // Balance between muon and MET
            hPt_Mu_over_MET->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);

            Double_t deltaPhi = met->GetPuppiMET_phi() - leadingMuonVec.Phi();
            if (deltaPhi > M_PI) deltaPhi -= 2 * M_PI;
            if (deltaPhi < -M_PI) deltaPhi += 2 * M_PI;
            Double_t W_MT = std::sqrt( 2 * leadingMuonVec.Pt() * met->GetPuppiMET_pt() * (1 - std::cos(deltaPhi)) );
            
            hDeltaPhi_Mu_MET->Fill(std::abs(deltaPhi), eventWeight);
            hW_MT->Fill(W_MT, eventWeight);

            // Using PFMET
            Double_t deltaPhi_PFMET = met->GetMET_phi() - leadingMuonVec.Phi();
            if (deltaPhi_PFMET > M_PI) deltaPhi_PFMET -= 2 * M_PI;
            if (deltaPhi_PFMET < -M_PI) deltaPhi_PFMET += 2 * M_PI;
            Double_t W_MT_PFMET = std::sqrt( 2 * leadingMuonVec.Pt() * met->GetMET_pt() * (1 - std::cos(deltaPhi_PFMET)) );
            
            hDeltaPhi_Mu_PFMET->Fill(std::abs(deltaPhi_PFMET), eventWeight);
            hW_MT_PFMET->Fill(W_MT_PFMET, eventWeight);

            // Using corrected PFMET
            Double_t deltaPhi_PFMET_corr = dPFMET_corr_phi - leadingMuonVec.Phi();
            if (deltaPhi_PFMET_corr > M_PI) deltaPhi_PFMET_corr -= 2 * M_PI;
            if (deltaPhi_PFMET_corr < -M_PI) deltaPhi_PFMET_corr += 2 * M_PI;
            Double_t W_MT_PFMET_corr = std::sqrt( 2 * leadingMuonVec.Pt() * dPFMET_corr * (1 - std::cos(deltaPhi_PFMET_corr)) );
            
            hDeltaPhi_Mu_PFMET_corr->Fill(std::abs(deltaPhi_PFMET_corr), eventWeight);
            hW_MT_PFMET_corr->Fill(W_MT_PFMET_corr, eventWeight);

            // Using ResoDeepMET
            Double_t deltaPhi_ResoDeepMET = met->GetResoDeepMET_phi() - leadingMuonVec.Phi();
            if (deltaPhi_ResoDeepMET > M_PI) deltaPhi_ResoDeepMET -= 2 * M_PI;
            if (deltaPhi_ResoDeepMET < -M_PI) deltaPhi_ResoDeepMET += 2 * M_PI;
            Double_t W_MT_ResoDeepMET = std::sqrt( 2 * leadingMuonVec.Pt() * met->GetResoDeepMET_pt() * (1 - std::cos(deltaPhi_ResoDeepMET)) );
            
            hDeltaPhi_Mu_ResoDeepMET->Fill(std::abs(deltaPhi_ResoDeepMET), eventWeight);
            hW_MT_ResoDeepMET->Fill(W_MT_ResoDeepMET, eventWeight);

            // Using RespDeepMET
            Double_t deltaPhi_RespDeepMET = met->GetRespDeepMET_phi() - leadingMuonVec.Phi();
            if (deltaPhi_RespDeepMET > M_PI) deltaPhi_RespDeepMET -= 2 * M_PI;
            if (deltaPhi_RespDeepMET < -M_PI) deltaPhi_RespDeepMET += 2 * M_PI;
            Double_t W_MT_RespDeepMET = std::sqrt( 2 * leadingMuonVec.Pt() * met->GetRespDeepMET_pt() * (1 - std::cos(deltaPhi_RespDeepMET)) );

            hDeltaPhi_Mu_RespDeepMET->Fill(std::abs(deltaPhi_RespDeepMET), eventWeight);
            hW_MT_RespDeepMET->Fill(W_MT_RespDeepMET, eventWeight);
        }
        // Fill Jet related histograms
        // TODO: Draw b jet pT: b jet pT if b jet is the leading jet, and b jet pT if b jet is not the leading jet
        if (jets->GetNJet() > 0) {
            JetHolder& leadingJet = jets->GetJetVec().at(0);
            hLeadingJet_pT->Fill(leadingJet.GetJetVec().Pt(), eventWeight);
            hLeadingJet_phi->Fill(leadingJet.GetJetVec().Phi(), eventWeight);
            hLeadingJet_eta->Fill(leadingJet.GetJetVec().Eta(), eventWeight);
            hLeadingJet_mass->Fill(leadingJet.GetJetVec().M(), eventWeight);
        }
        if (jets->GetNBJet() > 0) {
            JetHolder& leadingBJet = jets->GetBJetVec().at(0);
            hLeadingBJet_pT->Fill(leadingBJet.GetJetVec().Pt(), eventWeight);
            hLeadingBJet_phi->Fill(leadingBJet.GetJetVec().Phi(), eventWeight);
            hLeadingBJet_eta->Fill(leadingBJet.GetJetVec().Eta(), eventWeight);
            hLeadingBJet_mass->Fill(leadingBJet.GetJetVec().M(), eventWeight);
        }
        hNJet->Fill(jets->GetNJet(), eventWeight);
        hNBJet->Fill(jets->GetNBJet(), eventWeight);
        for (auto& jet : jets->GetJetVec()) {
            hJet_btagDeepFlavB->Fill(jet.GetJet_btagDeepFlavB(), eventWeight);
        }
        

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
                                flag_eeBadScFilter                     
                                );
        if (sEra.find("2016") != std::string::npos) {
            passed_filter = passed_filter && **(cData->Flag_ecalBadCalibFilter);
        }
        if (!passed_filter) continue; // Skip event if noise filter failed
        dSumOfGenEvtWeight_filter += eventWeight;

        // 3. Require only single tight muon
        if( muons->GetTightMuons().size() != 1 ) continue;
        dSumOfGenEvtWeight_tightMuon += eventWeight;

        // 4. Additional loose lepton veto
        // 4-1. Additional loose muon veto
        if( muons->GetLooseMuons().size() > 0 ) continue;
        // 4-2. Additional electron veto -> TODO: Implement this and see the effect
        if (electrons->GetLooseElectrons().size() > 0) continue;
        dSumOfGenEvtWeight_looseVeto += eventWeight;
        // 5. Calculate W MT: Fill 3 different histograms (no W mass cut, W mass > 50 GeV, W mass > 200 GeV)
        // Using PUPPI MET for this cut
        MuonHolder& leadingMuon = muons->GetTightMuons()[0];
        // TLorentzVector leadingMuonVec = leadingMuon.GetRoccoSF() == -1. ? leadingMuon.GetMuonOrgVec() : leadingMuon.GetMuonRoccoVec();
        TLorentzVector leadingMuonVec = leadingMuon.GetSmearedMuonVec();
        Double_t deltaPhi = met->GetPuppiMET_phi() - leadingMuonVec.Phi();
        if (deltaPhi > M_PI) deltaPhi -= 2 * M_PI;
        if (deltaPhi < -M_PI) deltaPhi += 2 * M_PI;
        Double_t W_MT = std::sqrt( 2 * leadingMuonVec.Pt() * met->GetPuppiMET_pt() * (1 - std::cos(deltaPhi)) );

        // Using PFMET
        Double_t deltaPhi_PFMET = met->GetMET_phi() - leadingMuonVec.Phi();
        if (deltaPhi_PFMET > M_PI) deltaPhi_PFMET -= 2 * M_PI;
        if (deltaPhi_PFMET < -M_PI) deltaPhi_PFMET += 2 * M_PI;
        Double_t W_MT_PFMET = std::sqrt( 2 * leadingMuonVec.Pt() * met->GetMET_pt() * (1 - std::cos(deltaPhi_PFMET)) );

        // Using corrected PFMET
        Double_t deltaPhi_PFMET_corr = dPFMET_corr_phi - leadingMuonVec.Phi();
        if (deltaPhi_PFMET_corr > M_PI) deltaPhi_PFMET_corr -= 2 * M_PI;
        if (deltaPhi_PFMET_corr < -M_PI) deltaPhi_PFMET_corr += 2 * M_PI;
        Double_t W_MT_PFMET_corr = std::sqrt( 2 * leadingMuonVec.Pt() * dPFMET_corr * (1 - std::cos(deltaPhi_PFMET_corr)) );

        // Using ResoDeepMET
        Double_t deltaPhi_ResoDeepMET = met->GetResoDeepMET_phi() - leadingMuonVec.Phi();
        if (deltaPhi_ResoDeepMET > M_PI) deltaPhi_ResoDeepMET -= 2 * M_PI;
        if (deltaPhi_ResoDeepMET < -M_PI) deltaPhi_ResoDeepMET += 2 * M_PI;
        Double_t W_MT_ResoDeepMET = std::sqrt( 2 * leadingMuonVec.Pt() * met->GetResoDeepMET_pt() * (1 - std::cos(deltaPhi_ResoDeepMET)) );

        // Using RespDeepMET
        Double_t deltaPhi_RespDeepMET = met->GetRespDeepMET_phi() - leadingMuonVec.Phi();
        if (deltaPhi_RespDeepMET > M_PI) deltaPhi_RespDeepMET -= 2 * M_PI;
        if (deltaPhi_RespDeepMET < -M_PI) deltaPhi_RespDeepMET += 2 * M_PI;
        Double_t W_MT_RespDeepMET = std::sqrt( 2 * leadingMuonVec.Pt() * met->GetRespDeepMET_pt() * (1 - std::cos(deltaPhi_RespDeepMET)) );

        ////////////////////////////////////////////////////////////
        //////// Fill histograms after event selection /////////////
        ////////////////////////////////////////////////////////////
        // 1. No W mass cut
        // Fill PU related histograms (NPU, NTrueInt only available for MC)
        hNPV_after->Fill(**(cData->NPV), eventWeight);
        
        // Fill Gen-lv histograms after event selection
        if (bIsMC) {
            // Fill PU related histograms (NPU, NTrueInt only available for MC)
            hNPU_after->Fill(**(cData->Pileup_nPU), eventWeight);
            hNTrueInt_after->Fill(**(cData->Pileup_nTrueInt), eventWeight);

            // Fill Gen Muon
            std::vector<GenPtcHolder> genMuonCollection = genPtcs->GetGenMuons();
            // Sort genMuonCollection in descending order by Pt
            if (genMuonCollection.size() > 0) {
                auto maxElemIt = std::max_element(genMuonCollection.begin(), genMuonCollection.end(),
                    [](const GenPtcHolder &a, const GenPtcHolder &b) {
                        return a.GetGenPtcVec().Pt() < b.GetGenPtcVec().Pt();
                    }
                );
                GenPtcHolder &leadingGenMuon = *maxElemIt;
                hGen_Muon_pT_after->Fill(leadingGenMuon.GetGenPtcVec().Pt(), eventWeight);
                hGen_Muon_phi_after->Fill(leadingGenMuon.GetGenPtcVec().Phi(), eventWeight);
                hGen_Muon_eta_after->Fill(leadingGenMuon.GetGenPtcVec().Eta(), eventWeight);

                // W MT resolution study with MET types
                // Gen-lv W MT uses GenMET + GenMuon, not GenNeutrino + GenMuon
                Double_t deltaPhi_GenMuon_GenMET = cData->GenMET_phi->At(0) - leadingGenMuon.GetGenPtcVec().Phi();
                if (deltaPhi_GenMuon_GenMET > M_PI) deltaPhi_GenMuon_GenMET -= 2 * M_PI;
                if (deltaPhi_GenMuon_GenMET < -M_PI) deltaPhi_GenMuon_GenMET += 2 * M_PI;
                Double_t W_MT_GenMuon_GenMET = std::sqrt( 2 * leadingGenMuon.GetGenPtcVec().Pt() * cData->GenMET_pt->At(0) * (1 - std::cos(deltaPhi_GenMuon_GenMET)) );
                Double_t W_MT_Resolution = (W_MT - W_MT_GenMuon_GenMET) / W_MT_GenMuon_GenMET;
                // Fill Gen-lv W MT resolution study histograms
                hW_MT_GenMuon_GenMET_after->Fill(W_MT_GenMuon_GenMET, eventWeight);
                hW_MT_Resolution_after->Fill(W_MT_Resolution, eventWeight); // W_MT inclusive resolition
                // Fill W MT resolution based on W_MT_GenMuon_GenMET mass
                if (W_MT_GenMuon_GenMET < 200.) hW_MT_Resolution_GenMuon_GenMET_200_after->Fill(W_MT_Resolution, eventWeight);
                else if (W_MT_GenMuon_GenMET < 500.) hW_MT_Resolution_GenMuon_GenMET_500_after->Fill(W_MT_Resolution, eventWeight);
                else if (W_MT_GenMuon_GenMET < 1000.) hW_MT_Resolution_GenMuon_GenMET_1000_after->Fill(W_MT_Resolution, eventWeight);
                else if (W_MT_GenMuon_GenMET < 2000.) hW_MT_Resolution_GenMuon_GenMET_2000_after->Fill(W_MT_Resolution, eventWeight);
                else if (W_MT_GenMuon_GenMET < 3000.) hW_MT_Resolution_GenMuon_GenMET_3000_after->Fill(W_MT_Resolution, eventWeight);
                else if (W_MT_GenMuon_GenMET < 4000.) hW_MT_Resolution_GenMuon_GenMET_4000_after->Fill(W_MT_Resolution, eventWeight);
                else hW_MT_Resolution_GenMuon_GenMET_Inf_after->Fill(W_MT_Resolution, eventWeight);
            }

            // Fill Gen Neutrino
            std::vector<GenPtcHolder> genNeutrinoCollection = genPtcs->GetGenNeutrinos();
            // Sort genNeutrinoCollection in descending order by Pt
            if (genNeutrinoCollection.size() > 0) {
                auto maxElemIt = std::max_element(genNeutrinoCollection.begin(), genNeutrinoCollection.end(),
                    [](const GenPtcHolder &a, const GenPtcHolder &b) {
                        return a.GetGenPtcVec().Pt() < b.GetGenPtcVec().Pt();
                    }
                );
                GenPtcHolder &leadingGenNeutrino = *maxElemIt;
                hGen_Nu_pT_after->Fill(leadingGenNeutrino.GetGenPtcVec().Pt(), eventWeight);
                hGen_Nu_phi_after->Fill(leadingGenNeutrino.GetGenPtcVec().Phi(), eventWeight);
                hGen_Nu_eta_after->Fill(leadingGenNeutrino.GetGenPtcVec().Eta(), eventWeight);
            }

            // Fill Gen MET
            hGen_MET_phi_after->Fill(cData->GenMET_phi->At(0), eventWeight);
            hGen_MET_pT_after->Fill(cData->GenMET_pt->At(0), eventWeight);

            // MET resolution study
            Double_t MET_resolution = (met->GetPuppiMET_pt() - cData->GenMET_pt->At(0)) / cData->GenMET_pt->At(0);
            hMET_resolution_after->Fill(MET_resolution, eventWeight);
            if (met->GetPuppiMET_pt() < 200) hMET_resolution_200_after->Fill(MET_resolution, eventWeight);
            else if (met->GetPuppiMET_pt() < 500) hMET_resolution_500_after->Fill(MET_resolution, eventWeight);
            else if (met->GetPuppiMET_pt() < 1000) hMET_resolution_1000_after->Fill(MET_resolution, eventWeight);
            else if (met->GetPuppiMET_pt() < 2000) hMET_resolution_2000_after->Fill(MET_resolution, eventWeight);
            else if (met->GetPuppiMET_pt() < 3000) hMET_resolution_3000_after->Fill(MET_resolution, eventWeight);
            else if (met->GetPuppiMET_pt() < 4000) hMET_resolution_4000_after->Fill(MET_resolution, eventWeight);
            else hMET_resolution_Inf_after->Fill(MET_resolution, eventWeight);

            // Fill LHE HT
            if (genPtcs->IsInclusiveW() || genPtcs->IsBoostedW()) {
                hLHE_HT_after->Fill(**(cData->LHE_HT), eventWeight);
            }
            // Fill inclusive Gen W
            // But since this is after muon filtering, it should be same with WToMuNu histograms
            if (genPtcs->FoundW()){
                hGen_W_pT_after->Fill(genPtcs->GetGenW().Pt(), eventWeight);
                hGen_W_eta_after->Fill(genPtcs->GetGenW().Eta(), eventWeight);
                hGen_W_phi_after->Fill(genPtcs->GetGenW().Phi(), eventWeight);
                hGen_W_mass_after->Fill(genPtcs->GetGenW().M(), eventWeight);
            }
            // Fill Gen W for W->mu+nu channel
            // or fill Gen W for W->tau+nu->mu+nu channel
            if ( genPtcs->IsWToMuNu() || genPtcs->IsWToTauNuToMuNu() ) {
                hGen_WToMuNu_pT_after->Fill(genPtcs->GetGenW().Pt(), eventWeight);
                hGen_WToMuNu_eta_after->Fill(genPtcs->GetGenW().Eta(), eventWeight);
                hGen_WToMuNu_phi_after->Fill(genPtcs->GetGenW().Phi(), eventWeight);
                hGen_WToMuNu_mass_after->Fill(genPtcs->GetGenW().M(), eventWeight);
                hGen_WToMuNu_MT_after->Fill(genPtcs->GetGenW().Mt(), eventWeight);
            }
        }

        // Fill Object level histograms
        // Since this is after event selection, there's only one tight muon
        // Fill muon (tight muon only)
        hMuon_pT_after->Fill(leadingMuonVec.Pt(), eventWeight);
        hMuon_pT_after_40GeVBin->Fill(leadingMuonVec.Pt(), eventWeight);
        hMuon_pT_after_80GeVBin->Fill(leadingMuonVec.Pt(), eventWeight);
        hMuon_phi_after->Fill(leadingMuonVec.Phi(), eventWeight);
        hMuon_eta_after->Fill(leadingMuonVec.Eta(), eventWeight);
        hMuon_mass_after->Fill(leadingMuonVec.M(), eventWeight);
        hMuon_nStations_after->Fill(leadingMuon.GetNStations(), eventWeight);
        hMuon_nTrackerLayers_after->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
        hMuon_dxy_after->Fill(leadingMuon.GetDxy(), eventWeight);
        hMuon_dz_after->Fill(leadingMuon.GetDz(), eventWeight);
        hMuon_ptUncertainty_after->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
        if (bIsMC) hMuon_genPartFlav_after->Fill(leadingMuon.GetGenPartFlav(), eventWeight);
        hMuon_trkIso_after->Fill(leadingMuon.GetTkRelIso(), eventWeight);
        hMuon_pfIso_after->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
        // Fill MET (5 types)
        // PUPPI, PF, corrected PF, ResoDeepMET, RespDeepMET
        hMET_phi_after->Fill(met->GetPuppiMET_phi(), eventWeight);
        hMET_pT_after->Fill(met->GetPuppiMET_pt(), eventWeight);
        hMET_pT_after_40GeVBin->Fill(met->GetPuppiMET_pt(), eventWeight);
        hMET_pT_after_80GeVBin->Fill(met->GetPuppiMET_pt(), eventWeight);

        hPFMET_phi_after->Fill(met->GetMET_phi(), eventWeight);
        hPFMET_pT_after->Fill(met->GetMET_pt(), eventWeight);
        hPFMET_pT_after_40GeVBin->Fill(met->GetMET_pt(), eventWeight);
        hPFMET_pT_after_80GeVBin->Fill(met->GetMET_pt(), eventWeight);

        hPFMET_corr_phi_after->Fill(dPFMET_corr_phi, eventWeight);
        hPFMET_corr_pT_after->Fill(dPFMET_corr, eventWeight);
        hPFMET_corr_pT_after_40GeVBin->Fill(dPFMET_corr, eventWeight);
        hPFMET_corr_pT_after_80GeVBin->Fill(dPFMET_corr, eventWeight);

        hResoDeepMET_phi_after->Fill(met->GetResoDeepMET_phi(), eventWeight);
        hResoDeepMET_pT_after->Fill(met->GetResoDeepMET_pt(), eventWeight);
        hResoDeepMET_pT_after_40GeVBin->Fill(met->GetResoDeepMET_pt(), eventWeight);
        hResoDeepMET_pT_after_80GeVBin->Fill(met->GetResoDeepMET_pt(), eventWeight);

        hRespDeepMET_phi_after->Fill(met->GetRespDeepMET_phi(), eventWeight);
        hRespDeepMET_pT_after->Fill(met->GetRespDeepMET_pt(), eventWeight);
        hRespDeepMET_pT_after_40GeVBin->Fill(met->GetRespDeepMET_pt(), eventWeight);
        hRespDeepMET_pT_after_80GeVBin->Fill(met->GetRespDeepMET_pt(), eventWeight);

        // Balance between muon and MET
        hPt_Mu_over_MET_after->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
        hPt_Mu_over_PFMET_after->Fill(leadingMuonVec.Pt() / met->GetMET_pt(), eventWeight);
        hPt_Mu_over_PFMET_corr_after->Fill(leadingMuonVec.Pt() / dPFMET_corr, eventWeight);
        hPt_Mu_over_ResoDeepMET_after->Fill(leadingMuonVec.Pt() / met->GetResoDeepMET_pt(), eventWeight);
        hPt_Mu_over_RespDeepMET_after->Fill(leadingMuonVec.Pt() / met->GetRespDeepMET_pt(), eventWeight);

        // Fill reconstructed W MT
        // Using PUPPI MET
        hDeltaPhi_Mu_MET_after->Fill(std::abs(deltaPhi), eventWeight);
        hW_MT_after->Fill(W_MT, eventWeight);
        hW_MT_after_40GeVBin->Fill(W_MT, eventWeight);
        hW_MT_after_80GeVBin->Fill(W_MT, eventWeight);
        // Using PFMET
        hDeltaPhi_Mu_PFMET_after->Fill(std::abs(deltaPhi_PFMET), eventWeight);
        hW_MT_PFMET_after->Fill(W_MT_PFMET, eventWeight);
        hW_MT_PFMET_after_40GeVBin->Fill(W_MT_PFMET, eventWeight);
        hW_MT_PFMET_after_80GeVBin->Fill(W_MT_PFMET, eventWeight);
        // Using corrected PFMET
        hDeltaPhi_Mu_PFMET_corr_after->Fill(std::abs(deltaPhi_PFMET_corr), eventWeight);
        hW_MT_PFMET_corr_after->Fill(W_MT_PFMET_corr, eventWeight);
        hW_MT_PFMET_corr_after_40GeVBin->Fill(W_MT_PFMET_corr, eventWeight);
        hW_MT_PFMET_corr_after_80GeVBin->Fill(W_MT_PFMET_corr, eventWeight);
        // Using ResoDeepMET
        hDeltaPhi_Mu_ResoDeepMET_after->Fill(std::abs(deltaPhi_ResoDeepMET), eventWeight);
        hW_MT_ResoDeepMET_after->Fill(W_MT_ResoDeepMET, eventWeight);
        hW_MT_ResoDeepMET_after_40GeVBin->Fill(W_MT_ResoDeepMET, eventWeight);
        hW_MT_ResoDeepMET_after_80GeVBin->Fill(W_MT_ResoDeepMET, eventWeight);
        // Using RespDeepMET
        hDeltaPhi_Mu_RespDeepMET_after->Fill(std::abs(deltaPhi_RespDeepMET), eventWeight);
        hW_MT_RespDeepMET_after->Fill(W_MT_RespDeepMET, eventWeight);
        hW_MT_RespDeepMET_after_40GeVBin->Fill(W_MT_RespDeepMET, eventWeight);
        hW_MT_RespDeepMET_after_80GeVBin->Fill(W_MT_RespDeepMET, eventWeight);

        // Fill muon pT-binned eta distribution
        if (leadingMuonVec.Pt() < 100) {
            hMuon_eta_after_pT53To100->Fill(leadingMuonVec.Eta(), eventWeight);
            hMuon_phi_after_pT53To100->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_nStations_after_pT53To100->Fill(leadingMuon.GetNStations(), eventWeight);
            hMuon_nTrackerLayers_after_pT53To100->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
            hMuon_ptUncertainty_after_pT53To100->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
            hPt_Mu_over_MET_after_pT53To100->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
            hDeltaPhi_Mu_MET_after_pT53To100->Fill(std::abs(deltaPhi), eventWeight);
            if (bIsMC) hMuon_genPartFlav_after_pT53To100->Fill(leadingMuon.GetGenPartFlav(), eventWeight);
            hMuon_trkIso_after_pT53To100->Fill(leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pfIso_after_pT53To100->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
        }
        else if (leadingMuonVec.Pt() < 200) {
            hMuon_eta_after_pT100To200->Fill(leadingMuonVec.Eta(), eventWeight);
            hMuon_phi_after_pT100To200->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_nStations_after_pT100To200->Fill(leadingMuon.GetNStations(), eventWeight);
            hMuon_nTrackerLayers_after_pT100To200->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
            hMuon_ptUncertainty_after_pT100To200->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
            hPt_Mu_over_MET_after_pT100To200->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
            hDeltaPhi_Mu_MET_after_pT100To200->Fill(std::abs(deltaPhi), eventWeight);
            if (bIsMC) hMuon_genPartFlav_after_pT100To200->Fill(leadingMuon.GetGenPartFlav(), eventWeight);
            hMuon_trkIso_after_pT100To200->Fill(leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pfIso_after_pT100To200->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
        }
        else if (leadingMuonVec.Pt() < 400) {
            hMuon_eta_after_pT200To400->Fill(leadingMuonVec.Eta(), eventWeight);
            hMuon_phi_after_pT200To400->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_nStations_after_pT200To400->Fill(leadingMuon.GetNStations(), eventWeight);
            hMuon_nTrackerLayers_after_pT200To400->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
            hMuon_ptUncertainty_after_pT200To400->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
            hPt_Mu_over_MET_after_pT200To400->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
            hDeltaPhi_Mu_MET_after_pT200To400->Fill(std::abs(deltaPhi), eventWeight);
            if (bIsMC) hMuon_genPartFlav_after_pT200To400->Fill(leadingMuon.GetGenPartFlav(), eventWeight);
            hMuon_trkIso_after_pT200To400->Fill(leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pfIso_after_pT200To400->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
        }
        else {
            hMuon_eta_after_pT400ToInf->Fill(leadingMuonVec.Eta(), eventWeight);
            hMuon_phi_after_pT400ToInf->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_nStations_after_pT400ToInf->Fill(leadingMuon.GetNStations(), eventWeight);
            hMuon_nTrackerLayers_after_pT400ToInf->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
            hMuon_ptUncertainty_after_pT400ToInf->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
            hPt_Mu_over_MET_after_pT400ToInf->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
            hDeltaPhi_Mu_MET_after_pT400ToInf->Fill(std::abs(deltaPhi), eventWeight);
            if (bIsMC) hMuon_genPartFlav_after_pT400ToInf->Fill(leadingMuon.GetGenPartFlav(), eventWeight);
            hMuon_trkIso_after_pT400ToInf->Fill(leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pfIso_after_pT400ToInf->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
        }

        // 3. W mass > 200 GeV
        if (W_MT < 200.) continue;
        dSumOfGenEvtWeight_WMT200 += eventWeight;
        if (W_MT < 500.) dSumOfGenEvtWeight_WMT200To500 += eventWeight;
        else if (W_MT < 1000.) dSumOfGenEvtWeight_WMT500To1000 += eventWeight;
        else if (W_MT < 2000.) dSumOfGenEvtWeight_WMT1000To2000 += eventWeight;
        else dSumOfGenEvtWeight_WMT2000ToInf += eventWeight;

        // 4. b-veto, if leading jet is a b-jet then veto the event
        // Ver 1
        // if ( (iNBJet > 0) && bIsLeadingJetBJet) continue;
        // Ver 2
        if ( iNBJet > 0 ) continue; // if there are b-jets, then veto the event -> //HERE: test next time
        dSumOfGenEvtWeight_WMT200_BVeto += eventWeight;

        // W MT resolution study with MET types
        if (bIsMC) {
            // Fill Gen Muon
            std::vector<GenPtcHolder> genMuonCollection = genPtcs->GetGenMuons();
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
                Double_t deltaPhi_GenMuon_GenMET = cData->GenMET_phi->At(0) - leadingGenMuon.GetGenPtcVec().Phi();
                if (deltaPhi_GenMuon_GenMET > M_PI) deltaPhi_GenMuon_GenMET -= 2 * M_PI;
                if (deltaPhi_GenMuon_GenMET < -M_PI) deltaPhi_GenMuon_GenMET += 2 * M_PI;
                Double_t W_MT_GenMuon_GenMET = std::sqrt( 2 * leadingGenMuon.GetGenPtcVec().Pt() * cData->GenMET_pt->At(0) * (1 - std::cos(deltaPhi_GenMuon_GenMET)) );
                Double_t W_MT_Resolution = (W_MT - W_MT_GenMuon_GenMET) / W_MT_GenMuon_GenMET;
                // Fill Gen-lv W MT resolution study histograms
                hW_MT_GenMuon_GenMET_after_Wmass200->Fill(W_MT_GenMuon_GenMET, eventWeight);
                hW_MT_Resolution_after_Wmass200->Fill(W_MT_Resolution, eventWeight); // W_MT inclusive resolition
                // Fill W MT resolution based on W_MT_GenMuon_GenMET mass
                if (W_MT_GenMuon_GenMET < 200.) hW_MT_Resolution_GenMuon_GenMET_200_after_Wmass200->Fill(W_MT_Resolution, eventWeight);
                else if (W_MT_GenMuon_GenMET < 500.) hW_MT_Resolution_GenMuon_GenMET_500_after_Wmass200->Fill(W_MT_Resolution, eventWeight);
                else if (W_MT_GenMuon_GenMET < 1000.) hW_MT_Resolution_GenMuon_GenMET_1000_after_Wmass200->Fill(W_MT_Resolution, eventWeight);
                else if (W_MT_GenMuon_GenMET < 2000.) hW_MT_Resolution_GenMuon_GenMET_2000_after_Wmass200->Fill(W_MT_Resolution, eventWeight);
                else if (W_MT_GenMuon_GenMET < 3000.) hW_MT_Resolution_GenMuon_GenMET_3000_after_Wmass200->Fill(W_MT_Resolution, eventWeight);
                else if (W_MT_GenMuon_GenMET < 4000.) hW_MT_Resolution_GenMuon_GenMET_4000_after_Wmass200->Fill(W_MT_Resolution, eventWeight);
                else hW_MT_Resolution_GenMuon_GenMET_Inf_after_Wmass200->Fill(W_MT_Resolution, eventWeight);
            }

            // Fill Gen Neutrino
            std::vector<GenPtcHolder> genNeutrinoCollection = genPtcs->GetGenNeutrinos();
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

            // MET resolution study
            Double_t MET_resolution = (met->GetPuppiMET_pt() - cData->GenMET_pt->At(0)) / cData->GenMET_pt->At(0);
            hMET_resolution_after_Wmass200->Fill(MET_resolution, eventWeight);
            if (met->GetPuppiMET_pt() < 200) hMET_resolution_200_after_Wmass200->Fill(MET_resolution, eventWeight);
            else if (met->GetPuppiMET_pt() < 500) hMET_resolution_500_after_Wmass200->Fill(MET_resolution, eventWeight);
            else if (met->GetPuppiMET_pt() < 1000) hMET_resolution_1000_after_Wmass200->Fill(MET_resolution, eventWeight);
            else if (met->GetPuppiMET_pt() < 2000) hMET_resolution_2000_after_Wmass200->Fill(MET_resolution, eventWeight);
            else if (met->GetPuppiMET_pt() < 3000) hMET_resolution_3000_after_Wmass200->Fill(MET_resolution, eventWeight);
            else if (met->GetPuppiMET_pt() < 4000) hMET_resolution_4000_after_Wmass200->Fill(MET_resolution, eventWeight);
            else hMET_resolution_Inf_after_Wmass200->Fill(MET_resolution, eventWeight);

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
        if (bIsMC) hMuon_genPartFlav_after_Wmass200->Fill(leadingMuon.GetGenPartFlav(), eventWeight);

        // 2D hist, inclusive eta range (|eta| < 2.4)
        hMET_pT_Muon_eta_after_Wmass200->Fill(met->GetPuppiMET_pt(), leadingMuonVec.Eta(), eventWeight);
        hMuon_pT_phi_after_Wmass200->Fill(leadingMuonVec.Pt(), leadingMuonVec.Phi(), eventWeight);
        hMuon_pT_eta_after_Wmass200->Fill(leadingMuonVec.Pt(), leadingMuonVec.Eta(), eventWeight);
        hMuon_pT_nStations_after_Wmass200->Fill(leadingMuonVec.Pt(), leadingMuon.GetNStations(), eventWeight);
        hMuon_pT_nTrackerLayers_after_Wmass200->Fill(leadingMuonVec.Pt(), leadingMuon.GetTrackerLayers(), eventWeight);
        hMuon_pT_dxy_after_Wmass200->Fill(leadingMuonVec.Pt(), leadingMuon.GetDxy(), eventWeight);
        hMuon_pT_dz_after_Wmass200->Fill(leadingMuonVec.Pt(), leadingMuon.GetDz(), eventWeight);
        hMuon_pT_ptUncertainty_after_Wmass200->Fill(leadingMuonVec.Pt(), (float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
        // Isolation study - overall eta range (|eta| < 2.4)
        hMuon_pT_PFRelIso04_all_after_Wmass200->Fill(leadingMuonVec.Pt(), leadingMuon.GetPfRelIso04_all(), eventWeight);
        hMuon_pT_TkRelIso_after_Wmass200->Fill(leadingMuonVec.Pt(), leadingMuon.GetTkRelIso(), eventWeight);
        hMuon_pT_PFAbsIso04_all_after_Wmass200->Fill(leadingMuonVec.Pt(), leadingMuon.GetPFAbsIso04_all(), eventWeight);
        hMuon_pT_TkAbsIso_after_Wmass200->Fill(leadingMuonVec.Pt(), leadingMuon.GetTkAbsIso(), eventWeight);
        
        // Fill muon plots for barrel region (|eta| < 0.9)
        if (std::abs(leadingMuonVec.Eta()) < 0.9) {
            hMuon_pT_after_Wmass200_barrel->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_pT_after_Wmass200_40GeVBin_barrel->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_pT_after_Wmass200_80GeVBin_barrel->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_phi_after_Wmass200_barrel->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_eta_after_Wmass200_barrel->Fill(leadingMuonVec.Eta(), eventWeight);
            hMuon_mass_after_Wmass200_barrel->Fill(leadingMuonVec.M(), eventWeight);
            hMuon_nStations_after_Wmass200_barrel->Fill(leadingMuon.GetNStations(), eventWeight);
            hMuon_nTrackerLayers_after_Wmass200_barrel->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
            hMuon_dxy_after_Wmass200_barrel->Fill(leadingMuon.GetDxy(), eventWeight);
            hMuon_dz_after_Wmass200_barrel->Fill(leadingMuon.GetDz(), eventWeight);
            hMuon_ptUncertainty_after_Wmass200_barrel->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
            hMuon_trkIso_after_Wmass200_barrel->Fill(leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pfIso_after_Wmass200_barrel->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
            if (bIsMC) hMuon_genPartFlav_after_Wmass200_barrel->Fill(leadingMuon.GetGenPartFlav(), eventWeight);
    
            // Additional check
            hPt_Mu_over_MET_after_Wmass200_barrel->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
            hDeltaPhi_Mu_MET_after_Wmass200_barrel->Fill(std::abs(deltaPhi), eventWeight);
            // Isolation study - barrel region (|eta| < 0.9)
            hMuon_pT_PFRelIso04_all_after_Wmass200_barrel->Fill(leadingMuonVec.Pt(), leadingMuon.GetPfRelIso04_all(), eventWeight);
            hMuon_pT_TkRelIso_after_Wmass200_barrel->Fill(leadingMuonVec.Pt(), leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pT_PFAbsIso04_all_after_Wmass200_barrel->Fill(leadingMuonVec.Pt(), leadingMuon.GetPFAbsIso04_all(), eventWeight);
            hMuon_pT_TkAbsIso_after_Wmass200_barrel->Fill(leadingMuonVec.Pt(), leadingMuon.GetTkAbsIso(), eventWeight);
        }
        // Fill muon plots for overlap region (0.9 < |eta| < 1.2)
        if (std::abs(leadingMuonVec.Eta()) > 0.9 && std::abs(leadingMuonVec.Eta()) < 1.2) {
            hMuon_pT_after_Wmass200_overlap->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_pT_after_Wmass200_40GeVBin_overlap->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_pT_after_Wmass200_80GeVBin_overlap->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_phi_after_Wmass200_overlap->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_eta_after_Wmass200_overlap->Fill(leadingMuonVec.Eta(), eventWeight);
            hMuon_mass_after_Wmass200_overlap->Fill(leadingMuonVec.M(), eventWeight);
            hMuon_nStations_after_Wmass200_overlap->Fill(leadingMuon.GetNStations(), eventWeight);
            hMuon_nTrackerLayers_after_Wmass200_overlap->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
            hMuon_dxy_after_Wmass200_overlap->Fill(leadingMuon.GetDxy(), eventWeight);
            hMuon_dz_after_Wmass200_overlap->Fill(leadingMuon.GetDz(), eventWeight);
            hMuon_ptUncertainty_after_Wmass200_overlap->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
            hMuon_trkIso_after_Wmass200_overlap->Fill(leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pfIso_after_Wmass200_overlap->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
            if (bIsMC) hMuon_genPartFlav_after_Wmass200_overlap->Fill(leadingMuon.GetGenPartFlav(), eventWeight);
    
            hPt_Mu_over_MET_after_Wmass200_overlap->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
            hDeltaPhi_Mu_MET_after_Wmass200_overlap->Fill(std::abs(deltaPhi), eventWeight);
            // Isolation study - overlap region (0.9 < |eta| < 1.2)
            hMuon_pT_PFRelIso04_all_after_Wmass200_overlap->Fill(leadingMuonVec.Pt(), leadingMuon.GetPfRelIso04_all(), eventWeight);
            hMuon_pT_TkRelIso_after_Wmass200_overlap->Fill(leadingMuonVec.Pt(), leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pT_PFAbsIso04_all_after_Wmass200_overlap->Fill(leadingMuonVec.Pt(), leadingMuon.GetPFAbsIso04_all(), eventWeight);
            hMuon_pT_TkAbsIso_after_Wmass200_overlap->Fill(leadingMuonVec.Pt(), leadingMuon.GetTkAbsIso(), eventWeight);
        }
        // Fill muon plots for endcap region (1.2 < |eta| < 2.4)
        if (std::abs(leadingMuonVec.Eta()) > 1.2 && std::abs(leadingMuonVec.Eta()) < 2.4) {
            hMuon_pT_after_Wmass200_endcap->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_pT_after_Wmass200_40GeVBin_endcap->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_pT_after_Wmass200_80GeVBin_endcap->Fill(leadingMuonVec.Pt(), eventWeight);
            hMuon_phi_after_Wmass200_endcap->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_eta_after_Wmass200_endcap->Fill(leadingMuonVec.Eta(), eventWeight);
            hMuon_mass_after_Wmass200_endcap->Fill(leadingMuonVec.M(), eventWeight);
            hMuon_nStations_after_Wmass200_endcap->Fill(leadingMuon.GetNStations(), eventWeight);
            hMuon_nTrackerLayers_after_Wmass200_endcap->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
            hMuon_dxy_after_Wmass200_endcap->Fill(leadingMuon.GetDxy(), eventWeight);
            hMuon_dz_after_Wmass200_endcap->Fill(leadingMuon.GetDz(), eventWeight);
            hMuon_ptUncertainty_after_Wmass200_endcap->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
            hMuon_trkIso_after_Wmass200_endcap->Fill(leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pfIso_after_Wmass200_endcap->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
            if (bIsMC) hMuon_genPartFlav_after_Wmass200_endcap->Fill(leadingMuon.GetGenPartFlav(), eventWeight);

            hPt_Mu_over_MET_after_Wmass200_endcap->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
            hDeltaPhi_Mu_MET_after_Wmass200_endcap->Fill(std::abs(deltaPhi), eventWeight);
            // Isolation study - endcap region (1.2 < |eta| < 2.4)
            hMuon_pT_PFRelIso04_all_after_Wmass200_endcap->Fill(leadingMuonVec.Pt(), leadingMuon.GetPfRelIso04_all(), eventWeight);
            hMuon_pT_TkRelIso_after_Wmass200_endcap->Fill(leadingMuonVec.Pt(), leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pT_PFAbsIso04_all_after_Wmass200_endcap->Fill(leadingMuonVec.Pt(), leadingMuon.GetPFAbsIso04_all(), eventWeight);
            hMuon_pT_TkAbsIso_after_Wmass200_endcap->Fill(leadingMuonVec.Pt(), leadingMuon.GetTkAbsIso(), eventWeight);
        }
        // Fill muon plots for forward region (2.0 < |eta| < 2.4)
        if (std::abs(leadingMuonVec.Eta()) > 2.0 && std::abs(leadingMuonVec.Eta()) < 2.4) {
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
            if (bIsMC) hMuon_genPartFlav_after_Wmass200_forward->Fill(leadingMuon.GetGenPartFlav(), eventWeight);

            hPt_Mu_over_MET_after_Wmass200_forward->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
            hDeltaPhi_Mu_MET_after_Wmass200_forward->Fill(std::abs(deltaPhi), eventWeight);
            // Isolation study - forward region (2.0 < |eta| < 2.4)
            hMuon_pT_PFRelIso04_all_after_Wmass200_forward->Fill(leadingMuonVec.Pt(), leadingMuon.GetPfRelIso04_all(), eventWeight);
            hMuon_pT_TkRelIso_after_Wmass200_forward->Fill(leadingMuonVec.Pt(), leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pT_PFAbsIso04_all_after_Wmass200_forward->Fill(leadingMuonVec.Pt(), leadingMuon.GetPFAbsIso04_all(), eventWeight);
            hMuon_pT_TkAbsIso_after_Wmass200_forward->Fill(leadingMuonVec.Pt(), leadingMuon.GetTkAbsIso(), eventWeight);
        }

        // Fill muon pT-binned eta distribution
        if (leadingMuonVec.Pt() < 100) {
            hMuon_eta_after_Wmass200_pT53To100->Fill(leadingMuonVec.Eta(), eventWeight);
            hMuon_phi_after_Wmass200_pT53To100->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_nStations_after_Wmass200_pT53To100->Fill(leadingMuon.GetNStations(), eventWeight);
            hMuon_nTrackerLayers_after_Wmass200_pT53To100->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
            hMuon_ptUncertainty_after_Wmass200_pT53To100->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
            hPt_Mu_over_MET_after_Wmass200_pT53To100->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
            hDeltaPhi_Mu_MET_after_Wmass200_pT53To100->Fill(std::abs(deltaPhi), eventWeight);
            if (bIsMC) hMuon_genPartFlav_after_Wmass200_pT53To100->Fill(leadingMuon.GetGenPartFlav(), eventWeight);
            hMuon_trkIso_after_Wmass200_pT53To100->Fill(leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pfIso_after_Wmass200_pT53To100->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
        }
        else if (leadingMuonVec.Pt() < 200) {
            hMuon_eta_after_Wmass200_pT100To200->Fill(leadingMuonVec.Eta(), eventWeight);
            hMuon_phi_after_Wmass200_pT100To200->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_nStations_after_Wmass200_pT100To200->Fill(leadingMuon.GetNStations(), eventWeight);
            hMuon_nTrackerLayers_after_Wmass200_pT100To200->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
            hMuon_ptUncertainty_after_Wmass200_pT100To200->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
            hPt_Mu_over_MET_after_Wmass200_pT100To200->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
            hDeltaPhi_Mu_MET_after_Wmass200_pT100To200->Fill(std::abs(deltaPhi), eventWeight);
            if (bIsMC) hMuon_genPartFlav_after_Wmass200_pT100To200->Fill(leadingMuon.GetGenPartFlav(), eventWeight);
            hMuon_trkIso_after_Wmass200_pT100To200->Fill(leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pfIso_after_Wmass200_pT100To200->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
        }
        else if (leadingMuonVec.Pt() < 400) {
            hMuon_eta_after_Wmass200_pT200To400->Fill(leadingMuonVec.Eta(), eventWeight);
            hMuon_phi_after_Wmass200_pT200To400->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_nStations_after_Wmass200_pT200To400->Fill(leadingMuon.GetNStations(), eventWeight);
            hMuon_nTrackerLayers_after_Wmass200_pT200To400->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
            hMuon_ptUncertainty_after_Wmass200_pT200To400->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
            hPt_Mu_over_MET_after_Wmass200_pT200To400->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
            hDeltaPhi_Mu_MET_after_Wmass200_pT200To400->Fill(std::abs(deltaPhi), eventWeight);
            if (bIsMC) hMuon_genPartFlav_after_Wmass200_pT200To400->Fill(leadingMuon.GetGenPartFlav(), eventWeight);
            hMuon_trkIso_after_Wmass200_pT200To400->Fill(leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pfIso_after_Wmass200_pT200To400->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
        }
        else {
            hMuon_eta_after_Wmass200_pT400ToInf->Fill(leadingMuonVec.Eta(), eventWeight);
            hMuon_phi_after_Wmass200_pT400ToInf->Fill(leadingMuonVec.Phi(), eventWeight);
            hMuon_nStations_after_Wmass200_pT400ToInf->Fill(leadingMuon.GetNStations(), eventWeight);
            hMuon_nTrackerLayers_after_Wmass200_pT400ToInf->Fill(leadingMuon.GetTrackerLayers(), eventWeight);
            hMuon_ptUncertainty_after_Wmass200_pT400ToInf->Fill((float)(leadingMuon.GetPtErr()/leadingMuonVec.Pt()), eventWeight);
            hPt_Mu_over_MET_after_Wmass200_pT400ToInf->Fill(leadingMuonVec.Pt() / met->GetPuppiMET_pt(), eventWeight);
            hDeltaPhi_Mu_MET_after_Wmass200_pT400ToInf->Fill(std::abs(deltaPhi), eventWeight);
            if (bIsMC) hMuon_genPartFlav_after_Wmass200_pT400ToInf->Fill(leadingMuon.GetGenPartFlav(), eventWeight);
            hMuon_trkIso_after_Wmass200_pT400ToInf->Fill(leadingMuon.GetTkRelIso(), eventWeight);
            hMuon_pfIso_after_Wmass200_pT400ToInf->Fill(leadingMuon.GetPfRelIso04_all(), eventWeight);
        }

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

        // Fill reconstructed W MT
        // Using PUPPI MET
        hDeltaPhi_Mu_MET_after_Wmass200->Fill(std::abs(deltaPhi), eventWeight);
        hW_MT_after_Wmass200->Fill(W_MT, eventWeight);
        hW_MT_after_Wmass200_40GeVBin->Fill(W_MT, eventWeight);
        hW_MT_after_Wmass200_80GeVBin->Fill(W_MT, eventWeight);
        hW_MT_after_Wmass200_OptBin->Fill(W_MT, eventWeight);
        // Using PFMET
        hDeltaPhi_Mu_PFMET_after_Wmass200->Fill(std::abs(deltaPhi_PFMET), eventWeight);
        hW_MT_PFMET_after_Wmass200->Fill(W_MT_PFMET, eventWeight);
        hW_MT_PFMET_after_Wmass200_40GeVBin->Fill(W_MT_PFMET, eventWeight);
        hW_MT_PFMET_after_Wmass200_80GeVBin->Fill(W_MT_PFMET, eventWeight);
        // Using corrected PFMET
        hDeltaPhi_Mu_PFMET_corr_after_Wmass200->Fill(std::abs(deltaPhi_PFMET_corr), eventWeight);
        hW_MT_PFMET_corr_after_Wmass200->Fill(W_MT_PFMET_corr, eventWeight);
        hW_MT_PFMET_corr_after_Wmass200_40GeVBin->Fill(W_MT_PFMET_corr, eventWeight);
        hW_MT_PFMET_corr_after_Wmass200_80GeVBin->Fill(W_MT_PFMET_corr, eventWeight);
        // Using ResoDeepMET
        hDeltaPhi_Mu_ResoDeepMET_after_Wmass200->Fill(std::abs(deltaPhi_ResoDeepMET), eventWeight);
        hW_MT_ResoDeepMET_after_Wmass200->Fill(W_MT_ResoDeepMET, eventWeight);
        hW_MT_ResoDeepMET_after_Wmass200_40GeVBin->Fill(W_MT_ResoDeepMET, eventWeight);
        hW_MT_ResoDeepMET_after_Wmass200_80GeVBin->Fill(W_MT_ResoDeepMET, eventWeight);
        // Using RespDeepMET
        hDeltaPhi_Mu_RespDeepMET_after_Wmass200->Fill(std::abs(deltaPhi_RespDeepMET), eventWeight);
        hW_MT_RespDeepMET_after_Wmass200->Fill(W_MT_RespDeepMET, eventWeight);
        hW_MT_RespDeepMET_after_Wmass200_40GeVBin->Fill(W_MT_RespDeepMET, eventWeight);
        hW_MT_RespDeepMET_after_Wmass200_80GeVBin->Fill(W_MT_RespDeepMET, eventWeight);

        // Fill Jet related histograms
        if (jets->GetNJet() > 0) {
            JetHolder& leadingJet = jets->GetJetVec().at(0);
            hLeadingJet_pT_after_Wmass200->Fill(leadingJet.GetJetVec().Pt(), eventWeight);
            hLeadingJet_phi_after_Wmass200->Fill(leadingJet.GetJetVec().Phi(), eventWeight);
            hLeadingJet_eta_after_Wmass200->Fill(leadingJet.GetJetVec().Eta(), eventWeight);
            hLeadingJet_mass_after_Wmass200->Fill(leadingJet.GetJetVec().M(), eventWeight);
        }
        if (jets->GetNBJet() > 0) {
            JetHolder& leadingBJet = jets->GetBJetVec().at(0);
            hLeadingBJet_pT_after_Wmass200->Fill(leadingBJet.GetJetVec().Pt(), eventWeight);
            hLeadingBJet_phi_after_Wmass200->Fill(leadingBJet.GetJetVec().Phi(), eventWeight);
            hLeadingBJet_eta_after_Wmass200->Fill(leadingBJet.GetJetVec().Eta(), eventWeight);
            hLeadingBJet_mass_after_Wmass200->Fill(leadingBJet.GetJetVec().M(), eventWeight);
        }
        hNJet_after_Wmass200->Fill(jets->GetNJet(), eventWeight);
        hNBJet_after_Wmass200->Fill(jets->GetNBJet(), eventWeight);
        for (auto& jet : jets->GetJetVec()) {
            hJet_btagDeepFlavB_after_Wmass200->Fill(jet.GetJet_btagDeepFlavB(), eventWeight);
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
    hGenEvtWeight_WMT200->SetBinContent(1, dSumOfGenEvtWeight_WMT200);
    hGenEvtWeight_WMT200To500->SetBinContent(1, dSumOfGenEvtWeight_WMT200To500);
    hGenEvtWeight_WMT500To1000->SetBinContent(1, dSumOfGenEvtWeight_WMT500To1000);
    hGenEvtWeight_WMT1000To2000->SetBinContent(1, dSumOfGenEvtWeight_WMT1000To2000);
    hGenEvtWeight_WMT2000ToInf->SetBinContent(1, dSumOfGenEvtWeight_WMT2000ToInf);
    hGenEvtWeight_WMT200_BVeto->SetBinContent(1, dSumOfGenEvtWeight_WMT200_BVeto);

    std::cout << "[Info] DYanalyzer::Analyze() - End of event loop" << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight for debug: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_debug << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after trigger: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_trigger << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after filter: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_filter << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after tight muon: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_tightMuon << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after loose veto: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_looseVeto << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after W MT > 200 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT200 << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after W MT > 200 GeV to 500 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT200To500 << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after W MT > 500 GeV to 1000 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT500To1000 << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after W MT > 1000 GeV to 2000 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT1000To2000 << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after W MT > 2000 GeV: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT2000ToInf << std::endl;
    std::cout << "[Info] DYanalyzer::Analyze() - Total sum of weight after W MT > 200 GeV b-veto: " << std::fixed << std::setprecision(2) << dSumOfGenEvtWeight_WMT200_BVeto << std::endl;
}

////////////////////////////////////////////////////////////
//////////////// Test event loop is here! //////////////////
////////////////////////////////////////////////////////////
void DYanalyzer::TestAnalyze() {
    // Check if DYanalyzer is initialized
    if (!bIsInit) {
        throw std::runtime_error("[Runtime Error] DYanalyzer::Analyze() - DYanalyzer is not initialized");
    }

    // Declare object classes
    Muons* muons = new Muons(cData);
    MuonSmearing* muonSmearing = new MuonSmearing(sEra);
    muonSmearing->Reset();
    muonSmearing->Init();
    Electrons* electrons = new Electrons(cData);
    MET* met = new MET(cData);
    GenPtcs* genPtcs = nullptr;
    if (bIsMC) {
        genPtcs = new GenPtcs(cData, bIsInclusiveW, bIsBoostedW, bIsOffshellW, bIsOffshellWToTauNu);
    }

    std::cout << "[Info] DYanalyzer::TestAnalyze() - Start event loop" << std::endl;
    int iEvt = 0;
    while (cData->ReadNextEntry()) {
        // Print progress and set current event number
        if (iEvt % 10000 == 0) PrintProgress(iEvt);
        iEvt++;

        // Reset object classes
        muons->Reset();
        electrons->Reset();
        met->Reset();
        // Initialize object classes
        muons->Init();
        electrons->Init();
        met->Init();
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
        Double_t eventWeight = 1.0;
        Double_t orgEventWeight = 1.0;
        Double_t debugEvtWeight = 1.0;
        if (bIsMC) {
            eventWeight = **(cData->GenWeight) < 0 ? -1.0 : 1.0;
        }
        std::vector<MuonHolder>& muonCollection = muons->GetMuons();
        for (MuonHolder& singleMuon : muonCollection) {
            std::cout << "[Info] DYanalyzer::TestAnalyze() - Muon " << singleMuon.GetIndex() << " Loose ID: " << singleMuon.IsLooseId() << " Medium ID: " << singleMuon.IsMediumId() << " Tight ID: " << singleMuon.IsTightId() << " HighPt Tracker ID: " << singleMuon.IsTrkHighPtId() << " HighPt Global ID: " << singleMuon.IsGlbHighPtId() << std::endl;
        }
        if (iEvt == 100) break;
    } // End of event loop
}

////////////////////////////////////////////////////////////
//////////////// Class initialization //////////////////////
////////////////////////////////////////////////////////////
void DYanalyzer::Init() {
    // Declare classes
    cData = new Data(sProcessName, sEra, sInputFileList, bIsMC);
    cPU = new PU(sEra);
    // cEfficiencySF = new EfficiencySF(sEra, sHistName_ID, sHistName_Iso, sHistName_Trig);    
    // HERE
    // cEfficiencySF = new EfficiencySF(sEra, "NUM_HighPtID_DEN_TrackerMuons_abseta_pt", "NUM_TightRelTkIso_DEN_HighPtIDandIPCut_abseta_pt", "NUM_Mu50_or_OldMu100_or_TkMu100_DEN_CutBasedIdGlobalHighPt_and_TkIsoLoose_abseta_pt");    
    // TODO: Update here
    // For correction
    cRochesterCorrection = new RoccoR(sRoccoFileName); // Rocco is initialized here

    // Initialize classes
    cData->Init();
    cPU->Init();
    // cEfficiencySF->Init(); // HERE
    // TODO: Update here
    // For correction
    std::cout << "sFileName_Reco: " << sFileName_Reco << "sTableName_Reco: " << sTableName_Reco << std::endl;
    std::cout << "sFileName_ID: " << sFileName_ID << "sTableName_ID: " << sTableName_ID << std::endl;
    std::cout << "sFileName_Iso: " << sFileName_Iso << "sTableName_Iso: " << sTableName_Iso << std::endl;
    std::cout << "sFileName_Trig: " << sFileName_Trig << "sTableName_Trig: " << sTableName_Trig << std::endl;
    cReco_SF = correction::CorrectionSet::from_file(sFileName_Reco)->at(sTableName_Reco);
    cID_SF = correction::CorrectionSet::from_file(sFileName_ID)->at(sTableName_ID);
    cISO_SF = correction::CorrectionSet::from_file(sFileName_Iso)->at(sTableName_Iso);
    cTrig_SF = correction::CorrectionSet::from_file(sFileName_Trig)->at(sTableName_Trig);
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
    ////////////////////////////////////////////////////////////
    // GenLevel event weights, before and after each correction
    ////////////////////////////////////////////////////////////
    hGenEvtWeight = new TH1D("hGenEvtWeight", "hGenEvtWeight", 1,0,1);
    hGenEvtWeight->Sumw2();
    hGenEvtWeight_trigger = new TH1D("hGenEvtWeight_trigger", "hGenEvtWeight_trigger", 1,0,1);
    hGenEvtWeight_trigger->Sumw2();
    hGenEvtWeight_filter = new TH1D("hGenEvtWeight_filter", "hGenEvtWeight_filter", 1,0,1);
    hGenEvtWeight_filter->Sumw2();
    hGenEvtWeight_tightMuon = new TH1D("hGenEvtWeight_tightMuon", "hGenEvtWeight_tightMuon", 1,0,1);
    hGenEvtWeight_tightMuon->Sumw2();
    hGenEvtWeight_looseVeto = new TH1D("hGenEvtWeight_looseVeto", "hGenEvtWeight_looseVeto", 1,0,1);
    hGenEvtWeight_looseVeto->Sumw2();
    hGenEvtWeight_WMT200 = new TH1D("hGenEvtWeight_WMT200", "hGenEvtWeight_WMT200", 1,0,1);
    hGenEvtWeight_WMT200->Sumw2();
    hGenEvtWeight_WMT200To500 = new TH1D("hGenEvtWeight_WMT200To500", "hGenEvtWeight_WMT200To500", 1,0,1);
    hGenEvtWeight_WMT200To500->Sumw2();
    hGenEvtWeight_WMT500To1000 = new TH1D("hGenEvtWeight_WMT500To1000", "hGenEvtWeight_WMT500To1000", 1,0,1);
    hGenEvtWeight_WMT500To1000->Sumw2();
    hGenEvtWeight_WMT1000To2000 = new TH1D("hGenEvtWeight_WMT1000To2000", "hGenEvtWeight_WMT1000To2000", 1,0,1);
    hGenEvtWeight_WMT1000To2000->Sumw2();
    hGenEvtWeight_WMT2000ToInf = new TH1D("hGenEvtWeight_WMT2000ToInf", "hGenEvtWeight_WMT2000ToInf", 1,0,1);
    hGenEvtWeight_WMT2000ToInf->Sumw2();
    hGenEvtWeight_WMT200_BVeto = new TH1D("hGenEvtWeight_WMT200_BVeto", "hGenEvtWeight_WMT200_BVeto", 1,0,1);
    hGenEvtWeight_WMT200_BVeto->Sumw2();
    ////////////////////////////////////////////////////////////
    // Before event selection
    ////////////////////////////////////////////////////////////

    // GenLevel Object histograms
    hGen_Muon_pT  = new TH1D("hGen_Muon_pT",  "hGen_Muon_pT",  6000, 0, 6000);
    hGen_Muon_pT->Sumw2();
    hGen_Muon_phi = new TH1D("hGen_Muon_phi", "hGen_Muon_phi", 72, -M_PI, M_PI);
    hGen_Muon_phi->Sumw2();
    hGen_Muon_eta = new TH1D("hGen_Muon_eta", "hGen_Muon_eta", 50, -2.5, 2.5);
    hGen_Muon_eta->Sumw2();

    hGen_Nu_pT  = new TH1D("hGen_Nu_pT",  "hGen_Nu_pT",  6000, 0, 6000);
    hGen_Nu_pT->Sumw2();
    hGen_Nu_phi = new TH1D("hGen_Nu_phi", "hGen_Nu_phi", 72, -M_PI, M_PI);
    hGen_Nu_phi->Sumw2();
    hGen_Nu_eta = new TH1D("hGen_Nu_eta", "hGen_Nu_eta", 50, -2.5, 2.5);
    hGen_Nu_eta->Sumw2();

    hGen_MET_phi   = new TH1D("hGen_MET_phi", "hGen_MET_phi", 72, -M_PI, M_PI);
    hGen_MET_phi->Sumw2();
    hGen_MET_pT    = new TH1D("hGen_MET_pT", "hGen_MET_pT", 6000, 0, 6000);
    hGen_MET_pT->Sumw2();
    
    // For GenLevel W decaying to muon and neutrino
    hGen_WToMuNu_pT    = new TH1D("hGen_WToMuNu_pT", "hGen_WToMuNu_pT", 6000, 0, 6000);
    hGen_WToMuNu_pT->Sumw2();
    hGen_WToMuNu_eta   = new TH1D("hGen_WToMuNu_eta", "hGen_WToMuNu_eta", 50, -2.5, 2.5);
    hGen_WToMuNu_eta->Sumw2();
    hGen_WToMuNu_phi   = new TH1D("hGen_WToMuNu_phi", "hGen_WToMuNu_phi", 72, -M_PI, M_PI);
    hGen_WToMuNu_phi->Sumw2();
    hGen_WToMuNu_mass  = new TH1D("hGen_WToMuNu_mass", "hGen_WToMuNu_mass", 6000, 0, 6000);
    hGen_WToMuNu_mass->Sumw2();
    hGen_WToMuNu_MT    = new TH1D("hGen_WToMuNu_MT", "hGen_WToMuNu_MT", 6000, 0, 6000);
    hGen_WToMuNu_MT->Sumw2();

    // For GenLevel inclusive decaying W
    hGen_W_pT    = new TH1D("hGen_W_pT", "hGen_W_pT", 6000, 0, 6000);
    hGen_W_pT->Sumw2();
    hGen_W_eta   = new TH1D("hGen_W_eta", "hGen_W_eta", 50, -2.5, 2.5);
    hGen_W_eta->Sumw2();
    hGen_W_phi   = new TH1D("hGen_W_phi", "hGen_W_phi", 72, -M_PI, M_PI);
    hGen_W_phi->Sumw2();
    hGen_W_mass  = new TH1D("hGen_W_mass", "hGen_W_mass", 6000, 0, 6000);
    hGen_W_mass->Sumw2();
    hGen_W_MT    = new TH1D("hGen_W_MT", "hGen_W_MT", 6000, 0, 6000);
    hGen_W_MT->Sumw2();
    
    // For LHE HT
    hLHE_HT = new TH1D("hLHE_HT", "hLHE_HT", 6000, 0, 6000);
    hLHE_HT->Sumw2();

    // Object histograms
    hMuon_pT  = new TH1D("hMuon_pT", "hMuon_pT", 6000, 0, 6000);
    hMuon_pT->Sumw2();
    hMuon_phi = new TH1D("hMuon_phi", "hMuon_phi", 72, -M_PI, M_PI);
    hMuon_phi->Sumw2();
    hMuon_eta = new TH1D("hMuon_eta", "hMuon_eta", 50, -2.5, 2.5);
    hMuon_eta->Sumw2();
    hMuon_mass = new TH1D("hMuon_mass", "hMuon_mass", 1000, 0, 1);
    hMuon_mass->Sumw2();
    hMuon_genPartFlav = new TH1D("hMuon_genPartFlav", "hMuon_genPartFlav", 20, 0, 20);
    hMuon_genPartFlav->Sumw2();
    hMuon_trkIso = new TH1D("hMuon_trkIso", "hMuon_trkIso", 1000, 0, 10);
    hMuon_trkIso->Sumw2();
    hMuon_pfIso = new TH1D("hMuon_pfIso", "hMuon_pfIso", 1000, 0, 10);
    hMuon_pfIso->Sumw2();


    hMET_phi   = new TH1D("hMET_phi", "hMET_phi", 72, -M_PI, M_PI);
    hMET_phi->Sumw2();
    hMET_pT    = new TH1D("hMET_pT", "hMET_pT", 6000, 0, 6000);
    hMET_pT->Sumw2();

    hPFMET_phi   = new TH1D("hPFMET_phi", "hPFMET_phi", 72, -M_PI, M_PI);
    hPFMET_phi->Sumw2();
    hPFMET_pT    = new TH1D("hPFMET_pT", "hPFMET_pT", 6000, 0, 6000);
    hPFMET_pT->Sumw2();

    hPFMET_corr_phi   = new TH1D("hPFMET_corr_phi", "hPFMET_corr_phi", 72, -M_PI, M_PI);
    hPFMET_corr_phi->Sumw2();
    hPFMET_corr_pT    = new TH1D("hPFMET_corr_pT", "hPFMET_corr_pT", 6000, 0, 6000);
    hPFMET_corr_pT->Sumw2();

    hResoDeepMET_phi   = new TH1D("hResoDeepMET_phi", "hResoDeepMET_phi", 72, -M_PI, M_PI);
    hResoDeepMET_phi->Sumw2();
    hResoDeepMET_pT    = new TH1D("hResoDeepMET_pT", "hResoDeepMET_pT", 6000, 0, 6000);
    hResoDeepMET_pT->Sumw2();

    hRespDeepMET_phi   = new TH1D("hRespDeepMET_phi", "hRespDeepMET_phi", 72, -M_PI, M_PI);
    hRespDeepMET_phi->Sumw2();
    hRespDeepMET_pT    = new TH1D("hRespDeepMET_pT", "hRespDeepMET_pT", 6000, 0, 6000);
    hRespDeepMET_pT->Sumw2();

    // Balance between muon and MET
    hPt_Mu_over_MET = new TH1D("hPt_Mu_over_MET", "hPt_Mu_over_MET", 100, 0, 5);
    hPt_Mu_over_MET->Sumw2();

    // Reconstructed W histograms
    hDeltaPhi_Mu_MET = new TH1D("hDeltaPhi_Mu_MET", "hDeltaPhi_Mu_MET", 72, 0, M_PI);
    hDeltaPhi_Mu_MET->Sumw2();
    hW_MT            = new TH1D("hW_MT", "hW_MT", 6000, 0, 6000);
    hW_MT->Sumw2();

    hDeltaPhi_Mu_PFMET = new TH1D("hDeltaPhi_Mu_PFMET", "hDeltaPhi_Mu_PFMET", 72, 0, M_PI);
    hDeltaPhi_Mu_PFMET->Sumw2();
    hW_MT_PFMET        = new TH1D("hW_MT_PFMET", "hW_MT_PFMET", 6000, 0, 6000);
    hW_MT_PFMET->Sumw2();

    hDeltaPhi_Mu_PFMET_corr = new TH1D("hDeltaPhi_Mu_PFMET_corr", "hDeltaPhi_Mu_PFMET_corr", 72, 0, M_PI);
    hDeltaPhi_Mu_PFMET_corr->Sumw2();
    hW_MT_PFMET_corr        = new TH1D("hW_MT_PFMET_corr", "hW_MT_PFMET_corr", 6000, 0, 6000);
    hW_MT_PFMET_corr->Sumw2();

    hDeltaPhi_Mu_ResoDeepMET = new TH1D("hDeltaPhi_Mu_ResoDeepMET", "hDeltaPhi_Mu_ResoDeepMET", 72, 0, M_PI);
    hDeltaPhi_Mu_ResoDeepMET->Sumw2();
    hW_MT_ResoDeepMET        = new TH1D("hW_MT_ResoDeepMET", "hW_MT_ResoDeepMET", 6000, 0, 6000);
    hW_MT_ResoDeepMET->Sumw2(); 

    hDeltaPhi_Mu_RespDeepMET = new TH1D("hDeltaPhi_Mu_RespDeepMET", "hDeltaPhi_Mu_RespDeepMET", 72, 0, M_PI);
    hDeltaPhi_Mu_RespDeepMET->Sumw2();
    hW_MT_RespDeepMET        = new TH1D("hW_MT_RespDeepMET", "hW_MT_RespDeepMET", 6000, 0, 6000);
    hW_MT_RespDeepMET->Sumw2();
    
    // For NPV, NPU, NTrueInt before event selection
    // For NTrueInt -> Only present in MC
    hNPV = new TH1D("hNPV", "hNPV", 100, 0, 100);
    hNPV->Sumw2();
    hNPU = new TH1D("hNPU", "hNPU", 100, 0, 100);
    hNPU->Sumw2();
    hNTrueInt = new TH1D("hNTrueInt", "hNTrueInt", 100, 0, 100);
    hNTrueInt->Sumw2();

    // Jet related histograms
    hNJet = new TH1D("hNJet", "hNJet", 10, 0, 10);
    hNJet->Sumw2();
    hNBJet = new TH1D("hNBJet", "hNBJet", 10, 0, 10);
    hNBJet->Sumw2();
    hJet_btagDeepFlavB = new TH1D("hJet_btagDeepFlavB", "hJet_btagDeepFlavB", 1000, 0, 1);
    hJet_btagDeepFlavB->Sumw2();
    hLeadingJet_pT = new TH1D("hLeadingJet_pT", "hLeadingJet_pT", 6000, 0, 6000);
    hLeadingJet_pT->Sumw2();
    hLeadingJet_phi = new TH1D("hLeadingJet_phi", "hLeadingJet_phi", 72, -M_PI, M_PI);
    hLeadingJet_phi->Sumw2();
    hLeadingJet_eta = new TH1D("hLeadingJet_eta", "hLeadingJet_eta", 50, -2.5, 2.5);
    hLeadingJet_eta->Sumw2();
    hLeadingJet_mass = new TH1D("hLeadingJet_mass", "hLeadingJet_mass", 6000, 0, 6000);
    hLeadingJet_mass->Sumw2();
    hLeadingBJet_pT = new TH1D("hLeadingBJet_pT", "hLeadingBJet_pT", 6000, 0, 6000);
    hLeadingBJet_pT->Sumw2();
    hLeadingBJet_phi = new TH1D("hLeadingBJet_phi", "hLeadingBJet_phi", 72, -M_PI, M_PI);
    hLeadingBJet_phi->Sumw2();
    hLeadingBJet_eta = new TH1D("hLeadingBJet_eta", "hLeadingBJet_eta", 50, -2.5, 2.5);
    hLeadingBJet_eta->Sumw2();
    hLeadingBJet_mass = new TH1D("hLeadingBJet_mass", "hLeadingBJet_mass", 6000, 0, 6000);
    hLeadingBJet_mass->Sumw2();

    ////////////////////////////////////////////////////////////
    // After event selection (no W mass cut)
    ////////////////////////////////////////////////////////////

    // GenLevel Object histograms    
    hGen_Muon_pT_after = new TH1D("hGen_Muon_pT_after", "hGen_Muon_pT_after", 6000, 0, 6000);
    hGen_Muon_pT_after->Sumw2();
    hGen_Muon_phi_after = new TH1D("hGen_Muon_phi_after", "hGen_Muon_phi_after", 72, -M_PI, M_PI);
    hGen_Muon_phi_after->Sumw2();
    hGen_Muon_eta_after = new TH1D("hGen_Muon_eta_after", "hGen_Muon_eta_after", 50, -2.5, 2.5);
    hGen_Muon_eta_after->Sumw2();

    hGen_Nu_pT_after = new TH1D("hGen_Nu_pT_after", "hGen_Nu_pT_after", 6000, 0, 6000);
    hGen_Nu_pT_after->Sumw2();
    hGen_Nu_phi_after = new TH1D("hGen_Nu_phi_after", "hGen_Nu_phi_after", 72, -M_PI, M_PI);
    hGen_Nu_phi_after->Sumw2();
    hGen_Nu_eta_after = new TH1D("hGen_Nu_eta_after", "hGen_Nu_eta_after", 50, -2.5, 2.5);
    hGen_Nu_eta_after->Sumw2();

    hGen_MET_phi_after   = new TH1D("hGen_MET_phi_after", "hGen_MET_phi_after", 72, -M_PI, M_PI);
    hGen_MET_phi_after->Sumw2();
    hGen_MET_pT_after    = new TH1D("hGen_MET_pT_after", "hGen_MET_pT_after", 6000, 0, 6000);
    hGen_MET_pT_after->Sumw2();
    
    // For GenLevel W decaying to muon and neutrino
    hGen_WToMuNu_pT_after    = new TH1D("hGen_WToMuNu_pT_after", "hGen_WToMuNu_pT_after", 6000, 0, 6000);
    hGen_WToMuNu_pT_after->Sumw2();
    hGen_WToMuNu_eta_after   = new TH1D("hGen_WToMuNu_eta_after", "hGen_WToMuNu_eta_after", 50, -2.5, 2.5);
    hGen_WToMuNu_eta_after->Sumw2();
    hGen_WToMuNu_phi_after   = new TH1D("hGen_WToMuNu_phi_after", "hGen_WToMuNu_phi_after", 72, -M_PI, M_PI);
    hGen_WToMuNu_phi_after->Sumw2();
    hGen_WToMuNu_mass_after  = new TH1D("hGen_WToMuNu_mass_after", "hGen_WToMuNu_mass_after", 6000, 0, 6000);
    hGen_WToMuNu_mass_after->Sumw2();
    hGen_WToMuNu_MT_after    = new TH1D("hGen_WToMuNu_MT_after", "hGen_WToMuNu_MT_after", 6000, 0, 6000);
    hGen_WToMuNu_MT_after->Sumw2();

    // For GenLevel inclusive decaying W
    hGen_W_pT_after    = new TH1D("hGen_W_pT_after", "hGen_W_pT_after", 6000, 0, 6000);
    hGen_W_pT_after->Sumw2();
    hGen_W_eta_after   = new TH1D("hGen_W_eta_after", "hGen_W_eta_after", 50, -2.5, 2.5);
    hGen_W_eta_after->Sumw2();
    hGen_W_phi_after   = new TH1D("hGen_W_phi_after", "hGen_W_phi_after", 72, -M_PI, M_PI);
    hGen_W_phi_after->Sumw2();
    hGen_W_mass_after  = new TH1D("hGen_W_mass_after", "hGen_W_mass_after", 6000, 0, 6000);
    hGen_W_mass_after->Sumw2();
    hGen_W_MT_after    = new TH1D("hGen_W_MT_after", "hGen_W_MT_after", 6000, 0, 6000);
    hGen_W_MT_after->Sumw2();
    
    // For LHE HT
    hLHE_HT_after = new TH1D("hLHE_HT_after", "hLHE_HT_after", 6000, 0, 6000);
    hLHE_HT_after->Sumw2();

    // For W MT resolution study
    hW_MT_GenMuon_GenMET_after = new TH1D("hW_MT_GenMuon_GenMET_after", "hW_MT_GenMuon_GenMET_after", 6000, 0, 6000);
    hW_MT_GenMuon_GenMET_after->Sumw2();
    hW_MT_Resolution_after = new TH1D("hW_MT_Resolution_after", "hW_MT_Resolution_after", 2000, -10, 10);
    hW_MT_Resolution_after->Sumw2();
    hW_MT_Resolution_GenMuon_GenMET_200_after = new TH1D("hW_MT_Resolution_GenMuon_GenMET_200_after", "hW_MT_Resolution_GenMuon_GenMET_200_after", 2000, -10, 10);
    hW_MT_Resolution_GenMuon_GenMET_200_after->Sumw2();
    hW_MT_Resolution_GenMuon_GenMET_500_after = new TH1D("hW_MT_Resolution_GenMuon_GenMET_500_after", "hW_MT_Resolution_GenMuon_GenMET_500_after", 2000, -10, 10);
    hW_MT_Resolution_GenMuon_GenMET_500_after->Sumw2();
    hW_MT_Resolution_GenMuon_GenMET_1000_after = new TH1D("hW_MT_Resolution_GenMuon_GenMET_1000_after", "hW_MT_Resolution_GenMuon_GenMET_1000_after", 2000, -10, 10);
    hW_MT_Resolution_GenMuon_GenMET_1000_after->Sumw2();
    hW_MT_Resolution_GenMuon_GenMET_2000_after = new TH1D("hW_MT_Resolution_GenMuon_GenMET_2000_after", "hW_MT_Resolution_GenMuon_GenMET_2000_after", 2000, -10, 10);
    hW_MT_Resolution_GenMuon_GenMET_2000_after->Sumw2();
    hW_MT_Resolution_GenMuon_GenMET_3000_after = new TH1D("hW_MT_Resolution_GenMuon_GenMET_3000_after", "hW_MT_Resolution_GenMuon_GenMET_3000_after", 2000, -10, 10);
    hW_MT_Resolution_GenMuon_GenMET_3000_after->Sumw2();
    hW_MT_Resolution_GenMuon_GenMET_4000_after = new TH1D("hW_MT_Resolution_GenMuon_GenMET_4000_after", "hW_MT_Resolution_GenMuon_GenMET_4000_after", 2000, -10, 10);
    hW_MT_Resolution_GenMuon_GenMET_4000_after->Sumw2();
    hW_MT_Resolution_GenMuon_GenMET_Inf_after = new TH1D("hW_MT_Resolution_GenMuon_GenMET_Inf_after", "hW_MT_Resolution_GenMuon_GenMET_Inf_after", 2000, -10, 10);
    hW_MT_Resolution_GenMuon_GenMET_Inf_after->Sumw2();
    // For MET resolution study
    hMET_resolution_after = new TH1D("hMET_resolution_after", "hMET_resolution_after", 2000, -10, 10);
    hMET_resolution_after->Sumw2();
    hMET_resolution_200_after = new TH1D("hMET_resolution_200_after", "hMET_resolution_200_after", 2000, -10, 10);
    hMET_resolution_200_after->Sumw2();
    hMET_resolution_500_after = new TH1D("hMET_resolution_500_after", "hMET_resolution_500_after", 2000, -10, 10);
    hMET_resolution_500_after->Sumw2();
    hMET_resolution_1000_after = new TH1D("hMET_resolution_1000_after", "hMET_resolution_1000_after", 2000, -10, 10);
    hMET_resolution_1000_after->Sumw2();
    hMET_resolution_2000_after = new TH1D("hMET_resolution_2000_after", "hMET_resolution_2000_after", 2000, -10, 10);
    hMET_resolution_2000_after->Sumw2();
    hMET_resolution_3000_after = new TH1D("hMET_resolution_3000_after", "hMET_resolution_3000_after", 2000, -10, 10);
    hMET_resolution_3000_after->Sumw2();
    hMET_resolution_4000_after = new TH1D("hMET_resolution_4000_after", "hMET_resolution_4000_after", 2000, -10, 10);
    hMET_resolution_4000_after->Sumw2();
    hMET_resolution_Inf_after = new TH1D("hMET_resolution_Inf_after", "hMET_resolution_Inf_after", 2000, -10, 10);
    hMET_resolution_Inf_after->Sumw2();

    // Object histograms
    hMuon_pT_after  = new TH1D("hMuon_pT_after", "hMuon_pT_after", 6000, 0, 6000);
    hMuon_pT_after->Sumw2();
    hMuon_pT_after_40GeVBin  = new TH1D("hMuon_pT_after_40GeVBin", "hMuon_pT_after_40GeVBin", 150, 0, 6000);
    hMuon_pT_after_40GeVBin->Sumw2();
    hMuon_pT_after_80GeVBin  = new TH1D("hMuon_pT_after_80GeVBin", "hMuon_pT_after_80GeVBin", 75, 0, 6000);
    hMuon_pT_after_80GeVBin->Sumw2();
    hMuon_phi_after = new TH1D("hMuon_phi_after", "hMuon_phi_after", 72, -M_PI, M_PI);
    hMuon_phi_after->Sumw2();
    hMuon_eta_after = new TH1D("hMuon_eta_after", "hMuon_eta_after", 50, -2.5, 2.5);
    hMuon_eta_after->Sumw2();
    hMuon_mass_after = new TH1D("hMuon_mass_after", "hMuon_mass_after", 1000, 0, 1);
    hMuon_mass_after->Sumw2();
    hMuon_dxy_after = new TH1D("hMuon_dxy_after", "hMuon_dxy_after", 1000, -5, 5);
    hMuon_dxy_after->Sumw2();
    hMuon_dz_after = new TH1D("hMuon_dz_after", "hMuon_dz_after", 1000, -5, 5);
    hMuon_dz_after->Sumw2();
    hMuon_ptUncertainty_after = new TH1D("hMuon_ptUncertainty_after", "hMuon_ptUncertainty_after", 100, 0, 5);
    hMuon_ptUncertainty_after->Sumw2();
    hMuon_nStations_after = new TH1D("hMuon_nStations_after", "hMuon_nStations_after", 20, 0, 20);
    hMuon_nStations_after->Sumw2();
    hMuon_nTrackerLayers_after = new TH1D("hMuon_nTrackerLayers_after", "hMuon_nTrackerLayers_after", 20, 0, 20);
    hMuon_nTrackerLayers_after->Sumw2();
    hMuon_genPartFlav_after = new TH1D("hMuon_genPartFlav_after", "hMuon_genPartFlav_after", 20, 0, 20);
    hMuon_genPartFlav_after->Sumw2();
    hMuon_trkIso_after = new TH1D("hMuon_trkIso_after", "hMuon_trkIso_after", 1000, 0, 10);
    hMuon_trkIso_after->Sumw2();
    hMuon_pfIso_after = new TH1D("hMuon_pfIso_after", "hMuon_pfIso_after", 1000, 0, 10);
    hMuon_pfIso_after->Sumw2();

    hMET_phi_after   = new TH1D("hMET_phi_after", "hMET_phi_after", 72, -M_PI, M_PI);
    hMET_phi_after->Sumw2();
    hMET_pT_after    = new TH1D("hMET_pT_after", "hMET_pT_after", 6000, 0, 6000);
    hMET_pT_after->Sumw2();
    hMET_pT_after_40GeVBin  = new TH1D("hMET_pT_after_40GeVBin", "hMET_pT_after_40GeVBin", 150, 0, 6000);
    hMET_pT_after_40GeVBin->Sumw2();
    hMET_pT_after_80GeVBin  = new TH1D("hMET_pT_after_80GeVBin", "hMET_pT_after_80GeVBin", 75, 0, 6000);
    hMET_pT_after_80GeVBin->Sumw2();
    
    hPFMET_phi_after   = new TH1D("hPFMET_phi_after", "hPFMET_phi_after", 72, -M_PI, M_PI);
    hPFMET_phi_after->Sumw2();
    hPFMET_pT_after    = new TH1D("hPFMET_pT_after", "hPFMET_pT_after", 6000, 0, 6000);
    hPFMET_pT_after->Sumw2();
    hPFMET_pT_after_40GeVBin  = new TH1D("hPFMET_pT_after_40GeVBin", "hPFMET_pT_after_40GeVBin", 150, 0, 6000);
    hPFMET_pT_after_40GeVBin->Sumw2();
    hPFMET_pT_after_80GeVBin  = new TH1D("hPFMET_pT_after_80GeVBin", "hPFMET_pT_after_80GeVBin", 75, 0, 6000);
    hPFMET_pT_after_80GeVBin->Sumw2();

    hPFMET_corr_phi_after   = new TH1D("hPFMET_corr_phi_after", "hPFMET_corr_phi_after", 72, -M_PI, M_PI);
    hPFMET_corr_phi_after->Sumw2();
    hPFMET_corr_pT_after    = new TH1D("hPFMET_corr_pT_after", "hPFMET_corr_pT_after", 6000, 0, 6000);
    hPFMET_corr_pT_after->Sumw2();
    hPFMET_corr_pT_after_40GeVBin  = new TH1D("hPFMET_corr_pT_after_40GeVBin", "hPFMET_corr_pT_after_40GeVBin", 150, 0, 6000);
    hPFMET_corr_pT_after_40GeVBin->Sumw2();
    hPFMET_corr_pT_after_80GeVBin  = new TH1D("hPFMET_corr_pT_after_80GeVBin", "hPFMET_corr_pT_after_80GeVBin", 75, 0, 6000);
    hPFMET_corr_pT_after_80GeVBin->Sumw2();

    hResoDeepMET_phi_after   = new TH1D("hResoDeepMET_phi_after", "hResoDeepMET_phi_after", 72, -M_PI, M_PI);
    hResoDeepMET_phi_after->Sumw2();
    hResoDeepMET_pT_after    = new TH1D("hResoDeepMET_pT_after", "hResoDeepMET_pT_after", 6000, 0, 6000);
    hResoDeepMET_pT_after->Sumw2();
    hResoDeepMET_pT_after_40GeVBin  = new TH1D("hResoDeepMET_pT_after_40GeVBin", "hResoDeepMET_pT_after_40GeVBin", 150, 0, 6000);
    hResoDeepMET_pT_after_40GeVBin->Sumw2();
    hResoDeepMET_pT_after_80GeVBin  = new TH1D("hResoDeepMET_pT_after_80GeVBin", "hResoDeepMET_pT_after_80GeVBin", 75, 0, 6000);
    hResoDeepMET_pT_after_80GeVBin->Sumw2();
    
    hRespDeepMET_phi_after   = new TH1D("hRespDeepMET_phi_after", "hRespDeepMET_phi_after", 72, -M_PI, M_PI);
    hRespDeepMET_phi_after->Sumw2();
    hRespDeepMET_pT_after    = new TH1D("hRespDeepMET_pT_after", "hRespDeepMET_pT_after", 6000, 0, 6000);
    hRespDeepMET_pT_after->Sumw2();
    hRespDeepMET_pT_after_40GeVBin  = new TH1D("hRespDeepMET_pT_after_40GeVBin", "hRespDeepMET_pT_after_40GeVBin", 150, 0, 6000);
    hRespDeepMET_pT_after_40GeVBin->Sumw2();
    hRespDeepMET_pT_after_80GeVBin  = new TH1D("hRespDeepMET_pT_after_80GeVBin", "hRespDeepMET_pT_after_80GeVBin", 75, 0, 6000);
    hRespDeepMET_pT_after_80GeVBin->Sumw2();

    // Balance between muon and MET
    hPt_Mu_over_MET_after = new TH1D("hPt_Mu_over_MET_after", "hPt_Mu_over_MET_after", 100, 0, 5);
    hPt_Mu_over_MET_after->Sumw2();
    hPt_Mu_over_PFMET_after = new TH1D("hPt_Mu_over_PFMET_after", "hPt_Mu_over_PFMET_after", 100, 0, 5);
    hPt_Mu_over_PFMET_after->Sumw2();
    hPt_Mu_over_PFMET_corr_after = new TH1D("hPt_Mu_over_PFMET_corr_after", "hPt_Mu_over_PFMET_corr_after", 100, 0, 5);
    hPt_Mu_over_PFMET_corr_after->Sumw2();
    hPt_Mu_over_ResoDeepMET_after = new TH1D("hPt_Mu_over_ResoDeepMET_after", "hPt_Mu_over_ResoDeepMET_after", 100, 0, 5);
    hPt_Mu_over_ResoDeepMET_after->Sumw2();
    hPt_Mu_over_RespDeepMET_after = new TH1D("hPt_Mu_over_RespDeepMET_after", "hPt_Mu_over_RespDeepMET_after", 100, 0, 5);
    hPt_Mu_over_RespDeepMET_after->Sumw2();

    // Reconstructed W histograms
    hDeltaPhi_Mu_MET_after = new TH1D("hDeltaPhi_Mu_MET_after", "hDeltaPhi_Mu_MET_after", 72, 0, M_PI);
    hDeltaPhi_Mu_MET_after->Sumw2();
    hW_MT_after            = new TH1D("hW_MT_after", "hW_MT_after", 6000, 0, 6000);
    hW_MT_after->Sumw2();
    hW_MT_after_40GeVBin  = new TH1D("hW_MT_after_40GeVBin", "hW_MT_after_40GeVBin", 150, 0, 6000);
    hW_MT_after_40GeVBin->Sumw2();
    hW_MT_after_80GeVBin  = new TH1D("hW_MT_after_80GeVBin", "hW_MT_after_80GeVBin", 75, 0, 6000);
    hW_MT_after_80GeVBin->Sumw2();

    hDeltaPhi_Mu_PFMET_after = new TH1D("hDeltaPhi_Mu_PFMET_after", "hDeltaPhi_Mu_PFMET_after", 72, 0, M_PI);
    hDeltaPhi_Mu_PFMET_after->Sumw2();
    hW_MT_PFMET_after        = new TH1D("hW_MT_PFMET_after", "hW_MT_PFMET_after", 6000, 0, 6000);
    hW_MT_PFMET_after->Sumw2();
    hW_MT_PFMET_after_40GeVBin  = new TH1D("hW_MT_PFMET_after_40GeVBin", "hW_MT_PFMET_after_40GeVBin", 150, 0, 6000);
    hW_MT_PFMET_after_40GeVBin->Sumw2();
    hW_MT_PFMET_after_80GeVBin  = new TH1D("hW_MT_PFMET_after_80GeVBin", "hW_MT_PFMET_after_80GeVBin", 75, 0, 6000);
    hW_MT_PFMET_after_80GeVBin->Sumw2();

    hDeltaPhi_Mu_PFMET_corr_after = new TH1D("hDeltaPhi_Mu_PFMET_corr_after", "hDeltaPhi_Mu_PFMET_corr_after", 72, 0, M_PI);
    hDeltaPhi_Mu_PFMET_corr_after->Sumw2();
    hW_MT_PFMET_corr_after        = new TH1D("hW_MT_PFMET_corr_after", "hW_MT_PFMET_corr_after", 6000, 0, 6000);
    hW_MT_PFMET_corr_after->Sumw2();
    hW_MT_PFMET_corr_after_40GeVBin  = new TH1D("hW_MT_PFMET_corr_after_40GeVBin", "hW_MT_PFMET_corr_after_40GeVBin", 150, 0, 6000);
    hW_MT_PFMET_corr_after_40GeVBin->Sumw2();
    hW_MT_PFMET_corr_after_80GeVBin  = new TH1D("hW_MT_PFMET_corr_after_80GeVBin", "hW_MT_PFMET_corr_after_80GeVBin", 75, 0, 6000);
    hW_MT_PFMET_corr_after_80GeVBin->Sumw2();

    hDeltaPhi_Mu_ResoDeepMET_after = new TH1D("hDeltaPhi_Mu_ResoDeepMET_after", "hDeltaPhi_Mu_ResoDeepMET_after", 72, 0, M_PI);
    hDeltaPhi_Mu_ResoDeepMET_after->Sumw2();
    hW_MT_ResoDeepMET_after        = new TH1D("hW_MT_ResoDeepMET_after", "hW_MT_ResoDeepMET_after", 6000, 0, 6000);
    hW_MT_ResoDeepMET_after->Sumw2();
    hW_MT_ResoDeepMET_after_40GeVBin  = new TH1D("hW_MT_ResoDeepMET_after_40GeVBin", "hW_MT_ResoDeepMET_after_40GeVBin", 150, 0, 6000);
    hW_MT_ResoDeepMET_after_40GeVBin->Sumw2();
    hW_MT_ResoDeepMET_after_80GeVBin  = new TH1D("hW_MT_ResoDeepMET_after_80GeVBin", "hW_MT_ResoDeepMET_after_80GeVBin", 75, 0, 6000);
    hW_MT_ResoDeepMET_after_80GeVBin->Sumw2();

    hDeltaPhi_Mu_RespDeepMET_after = new TH1D("hDeltaPhi_Mu_RespDeepMET_after", "hDeltaPhi_Mu_RespDeepMET_after", 72, 0, M_PI);
    hDeltaPhi_Mu_RespDeepMET_after->Sumw2();
    hW_MT_RespDeepMET_after        = new TH1D("hW_MT_RespDeepMET_after", "hW_MT_RespDeepMET_after", 6000, 0, 6000);
    hW_MT_RespDeepMET_after->Sumw2();
    hW_MT_RespDeepMET_after_40GeVBin  = new TH1D("hW_MT_RespDeepMET_after_40GeVBin", "hW_MT_RespDeepMET_after_40GeVBin", 150, 0, 6000);
    hW_MT_RespDeepMET_after_40GeVBin->Sumw2();
    hW_MT_RespDeepMET_after_80GeVBin  = new TH1D("hW_MT_RespDeepMET_after_80GeVBin", "hW_MT_RespDeepMET_after_80GeVBin", 75, 0, 6000);
    hW_MT_RespDeepMET_after_80GeVBin->Sumw2();
    
    // For NPV, NPU, NTrueInt before event selection
    // For NTrueInt -> Only present in MC
    hNPV_after = new TH1D("hNPV_after", "hNPV_after", 100, 0, 100);
    hNPV_after->Sumw2();
    hNPU_after = new TH1D("hNPU_after", "hNPU_after", 100, 0, 100);
    hNPU_after->Sumw2();
    hNTrueInt_after = new TH1D("hNTrueInt_after", "hNTrueInt_after", 100, 0, 100);
    hNTrueInt_after->Sumw2();

    // muon pT-binned distributions
    // eta
    hMuon_eta_after_pT53To100 = new TH1D("hMuon_eta_after_pT53To100"," hMuon_eta_after_pT53To100", 50, -2.5, 2.5);
    hMuon_eta_after_pT53To100->Sumw2();
    hMuon_eta_after_pT100To200 = new TH1D("hMuon_eta_after_pT100To200"," hMuon_eta_after_pT100To200", 50, -2.5, 2.5);
    hMuon_eta_after_pT100To200->Sumw2();
    hMuon_eta_after_pT200To400 = new TH1D("hMuon_eta_after_pT200To400"," hMuon_eta_after_pT200To400", 50, -2.5, 2.5);
    hMuon_eta_after_pT200To400->Sumw2();
    hMuon_eta_after_pT400ToInf = new TH1D("hMuon_eta_after_pT400ToInf"," hMuon_eta_after_pT400ToInf", 50, -2.5, 2.5);
    hMuon_eta_after_pT400ToInf->Sumw2();
    // phi
    hMuon_phi_after_pT53To100 = new TH1D("hMuon_phi_after_pT53To100"," hMuon_phi_after_pT53To100", 72, -M_PI, M_PI);
    hMuon_phi_after_pT53To100->Sumw2();
    hMuon_phi_after_pT100To200 = new TH1D("hMuon_phi_after_pT100To200"," hMuon_phi_after_pT100To200", 72, -M_PI, M_PI);
    hMuon_phi_after_pT100To200->Sumw2();
    hMuon_phi_after_pT200To400 = new TH1D("hMuon_phi_after_pT200To400"," hMuon_phi_after_pT200To400", 72, -M_PI, M_PI);
    hMuon_phi_after_pT200To400->Sumw2();
    hMuon_phi_after_pT400ToInf = new TH1D("hMuon_phi_after_pT400ToInf"," hMuon_phi_after_pT400ToInf", 72, -M_PI, M_PI);
    hMuon_phi_after_pT400ToInf->Sumw2();
    // nStations
    hMuon_nStations_after_pT53To100 = new TH1D("hMuon_nStations_after_pT53To100"," hMuon_nStations_after_pT53To100", 20, 0, 20);
    hMuon_nStations_after_pT53To100->Sumw2();
    hMuon_nStations_after_pT100To200 = new TH1D("hMuon_nStations_after_pT100To200"," hMuon_nStations_after_pT100To200", 20, 0, 20);
    hMuon_nStations_after_pT100To200->Sumw2();
    hMuon_nStations_after_pT200To400 = new TH1D("hMuon_nStations_after_pT200To400"," hMuon_nStations_after_pT200To400", 20, 0, 20);
    hMuon_nStations_after_pT200To400->Sumw2();
    hMuon_nStations_after_pT400ToInf = new TH1D("hMuon_nStations_after_pT400ToInf"," hMuon_nStations_after_pT400ToInf", 20, 0, 20);
    hMuon_nStations_after_pT400ToInf->Sumw2();
    // nTrackerLayers
    hMuon_nTrackerLayers_after_pT53To100 = new TH1D("hMuon_nTrackerLayers_after_pT53To100"," hMuon_nTrackerLayers_after_pT53To100", 20, 0, 20);
    hMuon_nTrackerLayers_after_pT53To100->Sumw2();
    hMuon_nTrackerLayers_after_pT100To200 = new TH1D("hMuon_nTrackerLayers_after_pT100To200"," hMuon_nTrackerLayers_after_pT100To200", 20, 0, 20);
    hMuon_nTrackerLayers_after_pT100To200->Sumw2();
    hMuon_nTrackerLayers_after_pT200To400 = new TH1D("hMuon_nTrackerLayers_after_pT200To400"," hMuon_nTrackerLayers_after_pT200To400", 20, 0, 20);
    hMuon_nTrackerLayers_after_pT200To400->Sumw2();
    hMuon_nTrackerLayers_after_pT400ToInf = new TH1D("hMuon_nTrackerLayers_after_pT400ToInf"," hMuon_nTrackerLayers_after_pT400ToInf", 20, 0, 20);
    hMuon_nTrackerLayers_after_pT400ToInf->Sumw2();
    // ptUncertainty
    hMuon_ptUncertainty_after_pT53To100 = new TH1D("hMuon_ptUncertainty_after_pT53To100"," hMuon_ptUncertainty_after_pT53To100", 100, 0, 10);
    hMuon_ptUncertainty_after_pT53To100->Sumw2();
    hMuon_ptUncertainty_after_pT100To200 = new TH1D("hMuon_ptUncertainty_after_pT100To200"," hMuon_ptUncertainty_after_pT100To200", 100, 0, 10);
    hMuon_ptUncertainty_after_pT100To200->Sumw2();
    hMuon_ptUncertainty_after_pT200To400 = new TH1D("hMuon_ptUncertainty_after_pT200To400"," hMuon_ptUncertainty_after_pT200To400", 100, 0, 10);
    hMuon_ptUncertainty_after_pT200To400->Sumw2();
    hMuon_ptUncertainty_after_pT400ToInf = new TH1D("hMuon_ptUncertainty_after_pT400ToInf"," hMuon_ptUncertainty_after_pT400ToInf", 100, 0, 10);
    hMuon_ptUncertainty_after_pT400ToInf->Sumw2();
    // pT over MET
    hPt_Mu_over_MET_after_pT53To100 = new TH1D("hPt_Mu_over_MET_after_pT53To100"," hPt_Mu_over_MET_after_pT53To100", 100, 0, 5);
    hPt_Mu_over_MET_after_pT53To100->Sumw2();
    hPt_Mu_over_MET_after_pT100To200 = new TH1D("hPt_Mu_over_MET_after_pT100To200"," hPt_Mu_over_MET_after_pT100To200", 100, 0, 5);
    hPt_Mu_over_MET_after_pT100To200->Sumw2();
    hPt_Mu_over_MET_after_pT200To400 = new TH1D("hPt_Mu_over_MET_after_pT200To400"," hPt_Mu_over_MET_after_pT200To400", 100, 0, 5);
    hPt_Mu_over_MET_after_pT200To400->Sumw2();
    hPt_Mu_over_MET_after_pT400ToInf = new TH1D("hPt_Mu_over_MET_after_pT400ToInf"," hPt_Mu_over_MET_after_pT400ToInf", 100, 0, 5);
    hPt_Mu_over_MET_after_pT400ToInf->Sumw2();
    // DeltaPhi(Mu, MET)
    hDeltaPhi_Mu_MET_after_pT53To100 = new TH1D("hDeltaPhi_Mu_MET_after_pT53To100"," hDeltaPhi_Mu_MET_after_pT53To100", 72, 0, M_PI);
    hDeltaPhi_Mu_MET_after_pT53To100->Sumw2();
    hDeltaPhi_Mu_MET_after_pT100To200 = new TH1D("hDeltaPhi_Mu_MET_after_pT100To200"," hDeltaPhi_Mu_MET_after_pT100To200", 72, 0, M_PI);
    hDeltaPhi_Mu_MET_after_pT100To200->Sumw2();
    hDeltaPhi_Mu_MET_after_pT200To400 = new TH1D("hDeltaPhi_Mu_MET_after_pT200To400"," hDeltaPhi_Mu_MET_after_pT200To400", 72, 0, M_PI);
    hDeltaPhi_Mu_MET_after_pT200To400->Sumw2();
    hDeltaPhi_Mu_MET_after_pT400ToInf = new TH1D("hDeltaPhi_Mu_MET_after_pT400ToInf"," hDeltaPhi_Mu_MET_after_pT400ToInf", 72, 0, M_PI);
    hDeltaPhi_Mu_MET_after_pT400ToInf->Sumw2();
    // genPartFlav
    hMuon_genPartFlav_after_pT53To100 = new TH1D("hMuon_genPartFlav_after_pT53To100"," hMuon_genPartFlav_after_pT53To100", 20, 0, 20);
    hMuon_genPartFlav_after_pT53To100->Sumw2();
    hMuon_genPartFlav_after_pT100To200 = new TH1D("hMuon_genPartFlav_after_pT100To200"," hMuon_genPartFlav_after_pT100To200", 20, 0, 20);
    hMuon_genPartFlav_after_pT100To200->Sumw2();
    hMuon_genPartFlav_after_pT200To400 = new TH1D("hMuon_genPartFlav_after_pT200To400"," hMuon_genPartFlav_after_pT200To400", 20, 0, 20);
    hMuon_genPartFlav_after_pT200To400->Sumw2();
    hMuon_genPartFlav_after_pT400ToInf = new TH1D("hMuon_genPartFlav_after_pT400ToInf"," hMuon_genPartFlav_after_pT400ToInf", 20, 0, 20);
    hMuon_genPartFlav_after_pT400ToInf->Sumw2();
    // trkIso
    hMuon_trkIso_after_pT53To100 = new TH1D("hMuon_trkIso_after_pT53To100"," hMuon_trkIso_after_pT53To100", 1000, 0, 10);
    hMuon_trkIso_after_pT53To100->Sumw2();
    hMuon_trkIso_after_pT100To200 = new TH1D("hMuon_trkIso_after_pT100To200"," hMuon_trkIso_after_pT100To200", 1000, 0, 10);
    hMuon_trkIso_after_pT100To200->Sumw2();
    hMuon_trkIso_after_pT200To400 = new TH1D("hMuon_trkIso_after_pT200To400"," hMuon_trkIso_after_pT200To400", 1000, 0, 10);
    hMuon_trkIso_after_pT200To400->Sumw2();
    hMuon_trkIso_after_pT400ToInf = new TH1D("hMuon_trkIso_after_pT400ToInf"," hMuon_trkIso_after_pT400ToInf", 1000, 0, 10);
    hMuon_trkIso_after_pT400ToInf->Sumw2();
    // pfIso
    hMuon_pfIso_after_pT53To100 = new TH1D("hMuon_pfIso_after_pT53To100"," hMuon_pfIso_after_pT53To100", 1000, 0, 10);
    hMuon_pfIso_after_pT53To100->Sumw2();
    hMuon_pfIso_after_pT100To200 = new TH1D("hMuon_pfIso_after_pT100To200"," hMuon_pfIso_after_pT100To200", 1000, 0, 10);
    hMuon_pfIso_after_pT100To200->Sumw2();
    hMuon_pfIso_after_pT200To400 = new TH1D("hMuon_pfIso_after_pT200To400"," hMuon_pfIso_after_pT200To400", 1000, 0, 10);
    hMuon_pfIso_after_pT200To400->Sumw2();
    hMuon_pfIso_after_pT400ToInf = new TH1D("hMuon_pfIso_after_pT400ToInf"," hMuon_pfIso_after_pT400ToInf", 1000, 0, 10);
    hMuon_pfIso_after_pT400ToInf->Sumw2();

    // ////////////////////////////////////////////////////////////
    // // After event selection (W mass > 50 GeV cut)
    // ////////////////////////////////////////////////////////////

    // // Object histograms
    // hMuon_pT_after_WMass50  = new TH1D("hMuon_pT_after_WMass50", "hMuon_pT_after_WMass50", 6000, 0, 6000);
    // hMuon_pT_after_WMass50->Sumw2();
    // hMuon_pT_after_WMass50_40GeVBin  = new TH1D("hMuon_pT_after_WMass50_40GeVBin", "hMuon_pT_after_WMass50_40GeVBin", 150, 0, 6000);
    // hMuon_pT_after_WMass50_40GeVBin->Sumw2();
    // hMuon_pT_after_WMass50_80GeVBin  = new TH1D("hMuon_pT_after_WMass50_80GeVBin", "hMuon_pT_after_WMass50_80GeVBin", 75, 0, 6000);
    // hMuon_pT_after_WMass50_80GeVBin->Sumw2();
    // hMuon_phi_after_WMass50 = new TH1D("hMuon_phi_after_WMass50", "hMuon_phi_after_WMass50", 72, -M_PI, M_PI);
    // hMuon_phi_after_WMass50->Sumw2();
    // hMuon_eta_after_WMass50 = new TH1D("hMuon_eta_after_WMass50", "hMuon_eta_after_WMass50", 50, -2.5, 2.5);
    // hMuon_eta_after_WMass50->Sumw2();
    // hMuon_mass_after_WMass50 = new TH1D("hMuon_mass_after_WMass50", "hMuon_mass_after_WMass50", 1000, 0, 1);
    // hMuon_mass_after_WMass50->Sumw2();

    // hMET_phi_after_WMass50   = new TH1D("hMET_phi_after_WMass50", "hMET_phi_after_WMass50", 72, -M_PI, M_PI);
    // hMET_phi_after_WMass50->Sumw2();
    // hMET_pT_after_WMass50    = new TH1D("hMET_pT_after_WMass50", "hMET_pT_after_WMass50", 6000, 0, 6000);
    // hMET_pT_after_WMass50->Sumw2();
    // hMET_pT_after_WMass50_40GeVBin  = new TH1D("hMET_pT_after_WMass50_40GeVBin", "hMET_pT_after_WMass50_40GeVBin", 150, 0, 6000);
    // hMET_pT_after_WMass50_40GeVBin->Sumw2();
    // hMET_pT_after_WMass50_80GeVBin  = new TH1D("hMET_pT_after_WMass50_80GeVBin", "hMET_pT_after_WMass50_80GeVBin", 75, 0, 6000);
    // hMET_pT_after_WMass50_80GeVBin->Sumw2();
    
    // hPFMET_phi_after_WMass50   = new TH1D("hPFMET_phi_after_WMass50", "hPFMET_phi_after_WMass50", 72, -M_PI, M_PI);
    // hPFMET_phi_after_WMass50->Sumw2();
    // hPFMET_pT_after_WMass50    = new TH1D("hPFMET_pT_after_WMass50", "hPFMET_pT_after_WMass50", 6000, 0, 6000);
    // hPFMET_pT_after_WMass50->Sumw2();
    // hPFMET_pT_after_WMass50_40GeVBin  = new TH1D("hPFMET_pT_after_WMass50_40GeVBin", "hPFMET_pT_after_WMass50_40GeVBin", 150, 0, 6000);
    // hPFMET_pT_after_WMass50_40GeVBin->Sumw2();
    // hPFMET_pT_after_WMass50_80GeVBin  = new TH1D("hPFMET_pT_after_WMass50_80GeVBin", "hPFMET_pT_after_WMass50_80GeVBin", 75, 0, 6000);
    // hPFMET_pT_after_WMass50_80GeVBin->Sumw2();

    // hPFMET_corr_phi_after_WMass50   = new TH1D("hPFMET_corr_phi_after_WMass50", "hPFMET_corr_phi_after_WMass50", 72, -M_PI, M_PI);
    // hPFMET_corr_phi_after_WMass50->Sumw2();
    // hPFMET_corr_pT_after_WMass50    = new TH1D("hPFMET_corr_pT_after_WMass50", "hPFMET_corr_pT_after_WMass50", 6000, 0, 6000);
    // hPFMET_corr_pT_after_WMass50->Sumw2();
    // hPFMET_corr_pT_after_WMass50_40GeVBin  = new TH1D("hPFMET_corr_pT_after_WMass50_40GeVBin", "hPFMET_corr_pT_after_WMass50_40GeVBin", 150, 0, 6000);
    // hPFMET_corr_pT_after_WMass50_40GeVBin->Sumw2();
    // hPFMET_corr_pT_after_WMass50_80GeVBin  = new TH1D("hPFMET_corr_pT_after_WMass50_80GeVBin", "hPFMET_corr_pT_after_WMass50_80GeVBin", 75, 0, 6000);
    // hPFMET_corr_pT_after_WMass50_80GeVBin->Sumw2();

    // // Balance between muon and MET
    // hPt_Mu_over_MET_after_WMass50 = new TH1D("hPt_Mu_over_MET_after_WMass50", "hPt_Mu_over_MET_after_WMass50", 100, 0, 5);
    // hPt_Mu_over_MET_after_WMass50->Sumw2();

    // // Reconstructed W histograms
    // hDeltaPhi_Mu_MET_after_WMass50 = new TH1D("hDeltaPhi_Mu_MET_after_WMass50", "hDeltaPhi_Mu_MET_after_WMass50", 72, 0, M_PI);
    // hDeltaPhi_Mu_MET_after_WMass50->Sumw2();
    // hW_MT_after_WMass50            = new TH1D("hW_MT_after_WMass50", "hW_MT_after_WMass50", 6000, 0, 6000);
    // hW_MT_after_WMass50->Sumw2();
    // hW_MT_after_WMass50_40GeVBin  = new TH1D("hW_MT_after_WMass50_40GeVBin", "hW_MT_after_WMass50_40GeVBin", 150, 0, 6000);
    // hW_MT_after_WMass50_40GeVBin->Sumw2();
    // hW_MT_after_WMass50_80GeVBin  = new TH1D("hW_MT_after_WMass50_80GeVBin", "hW_MT_after_WMass50_80GeVBin", 75, 0, 6000);
    // hW_MT_after_WMass50_80GeVBin->Sumw2();

    // hDeltaPhi_Mu_PFMET_after_WMass50 = new TH1D("hDeltaPhi_Mu_PFMET_after_WMass50", "hDeltaPhi_Mu_PFMET_after_WMass50", 72, 0, M_PI);
    // hDeltaPhi_Mu_PFMET_after_WMass50->Sumw2();
    // hW_MT_PFMET_after_WMass50        = new TH1D("hW_MT_PFMET_after_WMass50", "hW_MT_PFMET_after_WMass50", 6000, 0, 6000);
    // hW_MT_PFMET_after_WMass50->Sumw2();
    // hW_MT_PFMET_after_WMass50_40GeVBin  = new TH1D("hW_MT_PFMET_after_WMass50_40GeVBin", "hW_MT_PFMET_after_WMass50_40GeVBin", 150, 0, 6000);
    // hW_MT_PFMET_after_WMass50_40GeVBin->Sumw2();
    // hW_MT_PFMET_after_WMass50_80GeVBin  = new TH1D("hW_MT_PFMET_after_WMass50_80GeVBin", "hW_MT_PFMET_after_WMass50_80GeVBin", 75, 0, 6000);
    // hW_MT_PFMET_after_WMass50_80GeVBin->Sumw2();

    // hDeltaPhi_Mu_PFMET_corr_after_WMass50 = new TH1D("hDeltaPhi_Mu_PFMET_corr_after_WMass50", "hDeltaPhi_Mu_PFMET_corr_after_WMass50", 72, 0, M_PI);
    // hDeltaPhi_Mu_PFMET_corr_after_WMass50->Sumw2();
    // hW_MT_PFMET_corr_after_WMass50        = new TH1D("hW_MT_PFMET_corr_after_WMass50", "hW_MT_PFMET_corr_after_WMass50", 6000, 0, 6000);
    // hW_MT_PFMET_corr_after_WMass50->Sumw2();
    // hW_MT_PFMET_corr_after_WMass50_40GeVBin  = new TH1D("hW_MT_PFMET_corr_after_WMass50_40GeVBin", "hW_MT_PFMET_corr_after_WMass50_40GeVBin", 150, 0, 6000);
    // hW_MT_PFMET_corr_after_WMass50_40GeVBin->Sumw2();
    // hW_MT_PFMET_corr_after_WMass50_80GeVBin  = new TH1D("hW_MT_PFMET_corr_after_WMass50_80GeVBin", "hW_MT_PFMET_corr_after_WMass50_80GeVBin", 75, 0, 6000);
    // hW_MT_PFMET_corr_after_WMass50_80GeVBin->Sumw2();

    // // For NPV, NPU, NTrueInt before event selection
    // // For NTrueInt -> Only present in MC
    // hNPV_after_WMass50 = new TH1D("hNPV_after_WMass50", "hNPV_after_WMass50", 100, 0, 100);
    // hNPV_after_WMass50->Sumw2();
    // hNPU_after_WMass50 = new TH1D("hNPU_after_WMass50", "hNPU_after_WMass50", 100, 0, 100);
    // hNPU_after_WMass50->Sumw2();
    // hNTrueInt_after_WMass50 = new TH1D("hNTrueInt_after_WMass50", "hNTrueInt_after_WMass50", 100, 0, 100);
    // hNTrueInt_after_WMass50->Sumw2();

    ////////////////////////////////////////////////////////////
    // After event selection (W mass > 200 GeV cut)
    ////////////////////////////////////////////////////////////

    // For W MT resolution study
    hW_MT_GenMuon_GenMET_after_Wmass200 = new TH1D("hW_MT_GenMuon_GenMET_after_Wmass200", "hW_MT_GenMuon_GenMET_after_Wmass200", 6000, 0, 6000);
    hW_MT_GenMuon_GenMET_after_Wmass200->Sumw2();
    hW_MT_Resolution_after_Wmass200 = new TH1D("hW_MT_Resolution_after_Wmass200", "hW_MT_Resolution_after_Wmass200", 2000, -10, 10);
    hW_MT_Resolution_after_Wmass200->Sumw2();
    hW_MT_Resolution_GenMuon_GenMET_200_after_Wmass200 = new TH1D("hW_MT_Resolution_GenMuon_GenMET_200_after_Wmass200", "hW_MT_Resolution_GenMuon_GenMET_200_after_Wmass200", 2000, -10, 10);
    hW_MT_Resolution_GenMuon_GenMET_200_after_Wmass200->Sumw2();
    hW_MT_Resolution_GenMuon_GenMET_500_after_Wmass200 = new TH1D("hW_MT_Resolution_GenMuon_GenMET_500_after_Wmass200", "hW_MT_Resolution_GenMuon_GenMET_500_after_Wmass200", 2000, -10, 10);
    hW_MT_Resolution_GenMuon_GenMET_500_after_Wmass200->Sumw2();
    hW_MT_Resolution_GenMuon_GenMET_1000_after_Wmass200 = new TH1D("hW_MT_Resolution_GenMuon_GenMET_1000_after_Wmass200", "hW_MT_Resolution_GenMuon_GenMET_1000_after_Wmass200", 2000, -10, 10);
    hW_MT_Resolution_GenMuon_GenMET_1000_after_Wmass200->Sumw2();
    hW_MT_Resolution_GenMuon_GenMET_2000_after_Wmass200 = new TH1D("hW_MT_Resolution_GenMuon_GenMET_2000_after_Wmass200", "hW_MT_Resolution_GenMuon_GenMET_2000_after_Wmass200", 2000, -10, 10);
    hW_MT_Resolution_GenMuon_GenMET_2000_after_Wmass200->Sumw2();
    hW_MT_Resolution_GenMuon_GenMET_3000_after_Wmass200 = new TH1D("hW_MT_Resolution_GenMuon_GenMET_3000_after_Wmass200", "hW_MT_Resolution_GenMuon_GenMET_3000_after_Wmass200", 2000, -10, 10);
    hW_MT_Resolution_GenMuon_GenMET_3000_after_Wmass200->Sumw2();
    hW_MT_Resolution_GenMuon_GenMET_4000_after_Wmass200 = new TH1D("hW_MT_Resolution_GenMuon_GenMET_4000_after_Wmass200", "hW_MT_Resolution_GenMuon_GenMET_4000_after_Wmass200", 2000, -10, 10);
    hW_MT_Resolution_GenMuon_GenMET_4000_after_Wmass200->Sumw2();
    hW_MT_Resolution_GenMuon_GenMET_Inf_after_Wmass200 = new TH1D("hW_MT_Resolution_GenMuon_GenMET_Inf_after_Wmass200", "hW_MT_Resolution_GenMuon_GenMET_Inf_after_Wmass200", 2000, -10, 10);
    hW_MT_Resolution_GenMuon_GenMET_Inf_after_Wmass200->Sumw2();
    // For MET resolution study
    hMET_resolution_after_Wmass200 = new TH1D("hMET_resolution_after_Wmass200", "hMET_resolution_after_Wmass200", 2000, -10, 10);
    hMET_resolution_after_Wmass200->Sumw2();
    hMET_resolution_200_after_Wmass200 = new TH1D("hMET_resolution_200_after_Wmass200", "hMET_resolution_200_after_Wmass200", 2000, -10, 10);
    hMET_resolution_200_after_Wmass200->Sumw2();
    hMET_resolution_500_after_Wmass200 = new TH1D("hMET_resolution_500_after_Wmass200", "hMET_resolution_500_after_Wmass200", 2000, -10, 10);
    hMET_resolution_500_after_Wmass200->Sumw2();
    hMET_resolution_1000_after_Wmass200 = new TH1D("hMET_resolution_1000_after_Wmass200", "hMET_resolution_1000_after_Wmass200", 2000, -10, 10);
    hMET_resolution_1000_after_Wmass200->Sumw2();
    hMET_resolution_2000_after_Wmass200 = new TH1D("hMET_resolution_2000_after_Wmass200", "hMET_resolution_2000_after_Wmass200", 2000, -10, 10);
    hMET_resolution_2000_after_Wmass200->Sumw2();
    hMET_resolution_3000_after_Wmass200 = new TH1D("hMET_resolution_3000_after_Wmass200", "hMET_resolution_3000_after_Wmass200", 2000, -10, 10);
    hMET_resolution_3000_after_Wmass200->Sumw2();
    hMET_resolution_4000_after_Wmass200 = new TH1D("hMET_resolution_4000_after_Wmass200", "hMET_resolution_4000_after_Wmass200", 2000, -10, 10);
    hMET_resolution_4000_after_Wmass200->Sumw2();
    hMET_resolution_Inf_after_Wmass200 = new TH1D("hMET_resolution_Inf_after_Wmass200", "hMET_resolution_Inf_after_Wmass200", 2000, -10, 10);
    hMET_resolution_Inf_after_Wmass200->Sumw2();

    // GenLevel Object histograms
    hGen_Muon_pT_after_Wmass200 = new TH1D("hGen_Muon_pT_after_Wmass200", "hGen_Muon_pT_after_Wmass200", 6000, 0, 6000);
    hGen_Muon_pT_after_Wmass200->Sumw2();
    hGen_Muon_phi_after_Wmass200 = new TH1D("hGen_Muon_phi_after_Wmass200", "hGen_Muon_phi_after_Wmass200", 72, -M_PI, M_PI);
    hGen_Muon_phi_after_Wmass200->Sumw2();
    hGen_Muon_eta_after_Wmass200 = new TH1D("hGen_Muon_eta_after_Wmass200", "hGen_Muon_eta_after_Wmass200", 50, -2.5, 2.5);
    hGen_Muon_eta_after_Wmass200->Sumw2();

    hGen_Nu_pT_after_Wmass200 = new TH1D("hGen_Nu_pT_after_Wmass200", "hGen_Nu_pT_after_Wmass200", 6000, 0, 6000);
    hGen_Nu_pT_after_Wmass200->Sumw2();
    hGen_Nu_phi_after_Wmass200 = new TH1D("hGen_Nu_phi_after_Wmass200", "hGen_Nu_phi_after_Wmass200", 72, -M_PI, M_PI);
    hGen_Nu_phi_after_Wmass200->Sumw2();
    hGen_Nu_eta_after_Wmass200 = new TH1D("hGen_Nu_eta_after_Wmass200", "hGen_Nu_eta_after_Wmass200", 50, -2.5, 2.5);
    hGen_Nu_eta_after_Wmass200->Sumw2();

    hGen_MET_phi_after_Wmass200   = new TH1D("hGen_MET_phi_after_Wmass200", "hGen_MET_phi_after_Wmass200", 72, -M_PI, M_PI);
    hGen_MET_phi_after_Wmass200->Sumw2();
    hGen_MET_pT_after_Wmass200    = new TH1D("hGen_MET_pT_after_Wmass200", "hGen_MET_pT_after_Wmass200", 6000, 0, 6000);
    hGen_MET_pT_after_Wmass200->Sumw2();

    // For GenLevel W decaying to muon and neutrino
    hGen_WToMuNu_pT_after_Wmass200    = new TH1D("hGen_WToMuNu_pT_after_Wmass200", "hGen_WToMuNu_pT_after_Wmass200", 6000, 0, 6000);
    hGen_WToMuNu_pT_after_Wmass200->Sumw2();
    hGen_WToMuNu_eta_after_Wmass200   = new TH1D("hGen_WToMuNu_eta_after_Wmass200", "hGen_WToMuNu_eta_after_Wmass200", 50, -2.5, 2.5);
    hGen_WToMuNu_eta_after_Wmass200->Sumw2();
    hGen_WToMuNu_phi_after_Wmass200   = new TH1D("hGen_WToMuNu_phi_after_Wmass200", "hGen_WToMuNu_phi_after_Wmass200", 72, -M_PI, M_PI);
    hGen_WToMuNu_phi_after_Wmass200->Sumw2();
    hGen_WToMuNu_mass_after_Wmass200  = new TH1D("hGen_WToMuNu_mass_after_Wmass200", "hGen_WToMuNu_mass_after_Wmass200", 6000, 0, 6000);
    hGen_WToMuNu_mass_after_Wmass200->Sumw2();
    hGen_WToMuNu_MT_after_Wmass200    = new TH1D("hGen_WToMuNu_MT_after_Wmass200", "hGen_WToMuNu_MT_after_Wmass200", 6000, 0, 6000);
    hGen_WToMuNu_MT_after_Wmass200->Sumw2();

    // For GenLevel inclusive decaying W
    hGen_W_pT_after_Wmass200    = new TH1D("hGen_W_pT_after_Wmass200", "hGen_W_pT_after_Wmass200", 6000, 0, 6000);
    hGen_W_pT_after_Wmass200->Sumw2();
    hGen_W_eta_after_Wmass200   = new TH1D("hGen_W_eta_after_Wmass200", "hGen_W_eta_after_Wmass200", 50, -2.5, 2.5);
    hGen_W_eta_after_Wmass200->Sumw2();
    hGen_W_phi_after_Wmass200   = new TH1D("hGen_W_phi_after_Wmass200", "hGen_W_phi_after_Wmass200", 72, -M_PI, M_PI);
    hGen_W_phi_after_Wmass200->Sumw2();
    hGen_W_mass_after_Wmass200  = new TH1D("hGen_W_mass_after_Wmass200", "hGen_W_mass_after_Wmass200", 6000, 0, 6000);
    hGen_W_mass_after_Wmass200->Sumw2();
    hGen_W_MT_after_Wmass200    = new TH1D("hGen_W_MT_after_Wmass200", "hGen_W_MT_after_Wmass200", 6000, 0, 6000);
    hGen_W_MT_after_Wmass200->Sumw2();

    // For LHE HT
    hLHE_HT_after_Wmass200 = new TH1D("hLHE_HT_after_Wmass200", "hLHE_HT_after_Wmass200", 6000, 0, 6000);
    hLHE_HT_after_Wmass200->Sumw2();

    // Object histograms
    hMuon_pT_after_Wmass200  = new TH1D("hMuon_pT_after_Wmass200", "hMuon_pT_after_Wmass200", 6000, 0, 6000);
    hMuon_pT_after_Wmass200->Sumw2();
    hMuon_pT_after_Wmass200_40GeVBin  = new TH1D("hMuon_pT_after_Wmass200_40GeVBin", "hMuon_pT_after_Wmass200_40GeVBin", 150, 0, 6000);
    hMuon_pT_after_Wmass200_40GeVBin->Sumw2();
    hMuon_pT_after_Wmass200_80GeVBin  = new TH1D("hMuon_pT_after_Wmass200_80GeVBin", "hMuon_pT_after_Wmass200_80GeVBin", 75, 0, 6000);
    hMuon_pT_after_Wmass200_80GeVBin->Sumw2();
    hMuon_phi_after_Wmass200 = new TH1D("hMuon_phi_after_Wmass200", "hMuon_phi_after_Wmass200", 72, -M_PI, M_PI);
    hMuon_phi_after_Wmass200->Sumw2();
    hMuon_eta_after_Wmass200 = new TH1D("hMuon_eta_after_Wmass200", "hMuon_eta_after_Wmass200", 50, -2.5, 2.5);
    hMuon_eta_after_Wmass200->Sumw2();
    hMuon_mass_after_Wmass200 = new TH1D("hMuon_mass_after_Wmass200", "hMuon_mass_after_Wmass200", 1000, 0, 1);
    hMuon_mass_after_Wmass200->Sumw2();
    hMuon_dxy_after_Wmass200 = new TH1D("hMuon_dxy_after_Wmass200", "hMuon_dxy_after_Wmass200", 1000, -5, 5);
    hMuon_dxy_after_Wmass200->Sumw2();
    hMuon_dz_after_Wmass200 = new TH1D("hMuon_dz_after_Wmass200", "hMuon_dz_after_Wmass200", 1000, -5, 5);
    hMuon_dz_after_Wmass200->Sumw2();
    hMuon_ptUncertainty_after_Wmass200 = new TH1D("hMuon_ptUncertainty_after_Wmass200", "hMuon_ptUncertainty_after_Wmass200", 100, 0, 5);
    hMuon_ptUncertainty_after_Wmass200->Sumw2();
    hMuon_nStations_after_Wmass200 = new TH1D("hMuon_nStations_after_Wmass200", "hMuon_nStations_after_Wmass200", 20, 0, 20);
    hMuon_nStations_after_Wmass200->Sumw2();
    hMuon_nTrackerLayers_after_Wmass200 = new TH1D("hMuon_nTrackerLayers_after_Wmass200", "hMuon_nTrackerLayers_after_Wmass200", 20, 0, 20);
    hMuon_nTrackerLayers_after_Wmass200->Sumw2();
    hMuon_genPartFlav_after_Wmass200 = new TH1D("hMuon_genPartFlav_after_Wmass200", "hMuon_genPartFlav_after_Wmass200", 20, 0, 20);
    hMuon_genPartFlav_after_Wmass200->Sumw2();
    hMuon_trkIso_after_Wmass200 = new TH1D("hMuon_trkIso_after_Wmass200", "hMuon_trkIso_after_Wmass200", 1000, 0, 10);
    hMuon_trkIso_after_Wmass200->Sumw2();
    hMuon_pfIso_after_Wmass200 = new TH1D("hMuon_pfIso_after_Wmass200", "hMuon_pfIso_after_Wmass200", 1000, 0, 10);
    hMuon_pfIso_after_Wmass200->Sumw2();
    // Muon plots for barrel region (|eta| < 0.9)
    hMuon_pT_after_Wmass200_barrel = new TH1D("hMuon_pT_after_Wmass200_barrel", "hMuon_pT_after_Wmass200_barrel", 6000, 0, 6000);
    hMuon_pT_after_Wmass200_barrel->Sumw2();
    hMuon_pT_after_Wmass200_40GeVBin_barrel  = new TH1D("hMuon_pT_after_Wmass200_40GeVBin_barrel", "hMuon_pT_after_Wmass200_40GeVBin_barrel", 150, 0, 6000);
    hMuon_pT_after_Wmass200_40GeVBin_barrel->Sumw2();
    hMuon_pT_after_Wmass200_80GeVBin_barrel  = new TH1D("hMuon_pT_after_Wmass200_80GeVBin_barrel", "hMuon_pT_after_Wmass200_80GeVBin_barrel", 75, 0, 6000);
    hMuon_pT_after_Wmass200_80GeVBin_barrel->Sumw2();
    hMuon_phi_after_Wmass200_barrel = new TH1D("hMuon_phi_after_Wmass200_barrel", "hMuon_phi_after_Wmass200_barrel", 72, -M_PI, M_PI);
    hMuon_phi_after_Wmass200_barrel->Sumw2();
    hMuon_eta_after_Wmass200_barrel = new TH1D("hMuon_eta_after_Wmass200_barrel", "hMuon_eta_after_Wmass200_barrel", 50, -2.5, 2.5);
    hMuon_eta_after_Wmass200_barrel->Sumw2();
    hMuon_mass_after_Wmass200_barrel = new TH1D("hMuon_mass_after_Wmass200_barrel", "hMuon_mass_after_Wmass200_barrel", 1000, 0, 1);
    hMuon_mass_after_Wmass200_barrel->Sumw2();
    hMuon_dxy_after_Wmass200_barrel = new TH1D("hMuon_dxy_after_Wmass200_barrel", "hMuon_dxy_after_Wmass200_barrel", 1000, -5, 5);
    hMuon_dxy_after_Wmass200_barrel->Sumw2();
    hMuon_dz_after_Wmass200_barrel = new TH1D("hMuon_dz_after_Wmass200_barrel", "hMuon_dz_after_Wmass200_barrel", 1000, -5, 5);
    hMuon_dz_after_Wmass200_barrel->Sumw2();
    hMuon_ptUncertainty_after_Wmass200_barrel = new TH1D("hMuon_ptUncertainty_after_Wmass200_barrel", "hMuon_ptUncertainty_after_Wmass200_barrel", 100, 0, 5);
    hMuon_ptUncertainty_after_Wmass200_barrel->Sumw2();
    hMuon_nStations_after_Wmass200_barrel = new TH1D("hMuon_nStations_after_Wmass200_barrel", "hMuon_nStations_after_Wmass200_barrel", 20, 0, 20);
    hMuon_nStations_after_Wmass200_barrel->Sumw2();
    hMuon_nTrackerLayers_after_Wmass200_barrel = new TH1D("hMuon_nTrackerLayers_after_Wmass200_barrel", "hMuon_nTrackerLayers_after_Wmass200_barrel", 20, 0, 20);
    hMuon_nTrackerLayers_after_Wmass200_barrel->Sumw2();
    hPt_Mu_over_MET_after_Wmass200_barrel = new TH1D("hPt_Mu_over_MET_after_Wmass200_barrel", "hPt_Mu_over_MET_after_Wmass200_barrel", 100, 0, 10);
    hPt_Mu_over_MET_after_Wmass200_barrel->Sumw2();
    hDeltaPhi_Mu_MET_after_Wmass200_barrel = new TH1D("hDeltaPhi_Mu_MET_after_Wmass200_barrel", "hDeltaPhi_Mu_MET_after_Wmass200_barrel", 72, 0, M_PI);
    hDeltaPhi_Mu_MET_after_Wmass200_barrel->Sumw2();
    hMuon_genPartFlav_after_Wmass200_barrel = new TH1D("hMuon_genPartFlav_after_Wmass200_barrel", "hMuon_genPartFlav_after_Wmass200_barrel", 20, 0, 20);
    hMuon_genPartFlav_after_Wmass200_barrel->Sumw2();
    hMuon_trkIso_after_Wmass200_barrel = new TH1D("hMuon_trkIso_after_Wmass200_barrel", "hMuon_trkIso_after_Wmass200_barrel", 1000, 0, 10);
    hMuon_trkIso_after_Wmass200_barrel->Sumw2();
    hMuon_pfIso_after_Wmass200_barrel = new TH1D("hMuon_pfIso_after_Wmass200_barrel", "hMuon_pfIso_after_Wmass200_barrel", 1000, 0, 10);
    hMuon_pfIso_after_Wmass200_barrel->Sumw2();
    // Muon plots for overlap region (0.9 < |eta| < 1.2)
    hMuon_pT_after_Wmass200_overlap = new TH1D("hMuon_pT_after_Wmass200_overlap", "hMuon_pT_after_Wmass200_overlap", 6000, 0, 6000);
    hMuon_pT_after_Wmass200_overlap->Sumw2();
    hMuon_pT_after_Wmass200_40GeVBin_overlap  = new TH1D("hMuon_pT_after_Wmass200_40GeVBin_overlap", "hMuon_pT_after_Wmass200_40GeVBin_overlap", 150, 0, 6000);
    hMuon_pT_after_Wmass200_40GeVBin_overlap->Sumw2();
    hMuon_pT_after_Wmass200_80GeVBin_overlap  = new TH1D("hMuon_pT_after_Wmass200_80GeVBin_overlap", "hMuon_pT_after_Wmass200_80GeVBin_overlap", 75, 0, 6000);
    hMuon_pT_after_Wmass200_80GeVBin_overlap->Sumw2();
    hMuon_phi_after_Wmass200_overlap = new TH1D("hMuon_phi_after_Wmass200_overlap", "hMuon_phi_after_Wmass200_overlap", 72, -M_PI, M_PI);
    hMuon_phi_after_Wmass200_overlap->Sumw2();
    hMuon_eta_after_Wmass200_overlap = new TH1D("hMuon_eta_after_Wmass200_overlap", "hMuon_eta_after_Wmass200_overlap", 50, -2.5, 2.5);
    hMuon_eta_after_Wmass200_overlap->Sumw2();
    hMuon_mass_after_Wmass200_overlap = new TH1D("hMuon_mass_after_Wmass200_overlap", "hMuon_mass_after_Wmass200_overlap", 1000, 0, 1);
    hMuon_mass_after_Wmass200_overlap->Sumw2();
    hMuon_dxy_after_Wmass200_overlap = new TH1D("hMuon_dxy_after_Wmass200_overlap", "hMuon_dxy_after_Wmass200_overlap", 1000, -5, 5);
    hMuon_dxy_after_Wmass200_overlap->Sumw2();
    hMuon_dz_after_Wmass200_overlap = new TH1D("hMuon_dz_after_Wmass200_overlap", "hMuon_dz_after_Wmass200_overlap", 1000, -5, 5);
    hMuon_dz_after_Wmass200_overlap->Sumw2();
    hMuon_ptUncertainty_after_Wmass200_overlap = new TH1D("hMuon_ptUncertainty_after_Wmass200_overlap", "hMuon_ptUncertainty_after_Wmass200_overlap", 100, 0, 5);
    hMuon_ptUncertainty_after_Wmass200_overlap->Sumw2();
    hMuon_nStations_after_Wmass200_overlap = new TH1D("hMuon_nStations_after_Wmass200_overlap", "hMuon_nStations_after_Wmass200_overlap", 20, 0, 20);
    hMuon_nStations_after_Wmass200_overlap->Sumw2();
    hMuon_nTrackerLayers_after_Wmass200_overlap = new TH1D("hMuon_nTrackerLayers_after_Wmass200_overlap", "hMuon_nTrackerLayers_after_Wmass200_overlap", 20, 0, 20);
    hMuon_nTrackerLayers_after_Wmass200_overlap->Sumw2();
    hPt_Mu_over_MET_after_Wmass200_overlap = new TH1D("hPt_Mu_over_MET_after_Wmass200_overlap", "hPt_Mu_over_MET_after_Wmass200_overlap", 100, 0, 10);
    hPt_Mu_over_MET_after_Wmass200_overlap->Sumw2();
    hDeltaPhi_Mu_MET_after_Wmass200_overlap = new TH1D("hDeltaPhi_Mu_MET_after_Wmass200_overlap", "hDeltaPhi_Mu_MET_after_Wmass200_overlap", 72, 0, M_PI);
    hDeltaPhi_Mu_MET_after_Wmass200_overlap->Sumw2();
    hMuon_genPartFlav_after_Wmass200_overlap = new TH1D("hMuon_genPartFlav_after_Wmass200_overlap", "hMuon_genPartFlav_after_Wmass200_overlap", 20, 0, 20);
    hMuon_genPartFlav_after_Wmass200_overlap->Sumw2();
    hMuon_trkIso_after_Wmass200_overlap = new TH1D("hMuon_trkIso_after_Wmass200_overlap", "hMuon_trkIso_after_Wmass200_overlap", 1000, 0, 10);
    hMuon_trkIso_after_Wmass200_overlap->Sumw2();
    hMuon_pfIso_after_Wmass200_overlap = new TH1D("hMuon_pfIso_after_Wmass200_overlap", "hMuon_pfIso_after_Wmass200_overlap", 1000, 0, 10);
    hMuon_pfIso_after_Wmass200_overlap->Sumw2();
    // Muon plots for endcap region (1.2 < |eta| < 2.4)
    hMuon_pT_after_Wmass200_endcap = new TH1D("hMuon_pT_after_Wmass200_endcap", "hMuon_pT_after_Wmass200_endcap", 6000, 0, 6000);
    hMuon_pT_after_Wmass200_endcap->Sumw2();
    hMuon_pT_after_Wmass200_40GeVBin_endcap  = new TH1D("hMuon_pT_after_Wmass200_40GeVBin_endcap", "hMuon_pT_after_Wmass200_40GeVBin_endcap", 150, 0, 6000);
    hMuon_pT_after_Wmass200_40GeVBin_endcap->Sumw2();
    hMuon_pT_after_Wmass200_80GeVBin_endcap  = new TH1D("hMuon_pT_after_Wmass200_80GeVBin_endcap", "hMuon_pT_after_Wmass200_80GeVBin_endcap", 75, 0, 6000);
    hMuon_pT_after_Wmass200_80GeVBin_endcap->Sumw2();
    hMuon_phi_after_Wmass200_endcap = new TH1D("hMuon_phi_after_Wmass200_endcap", "hMuon_phi_after_Wmass200_endcap", 72, -M_PI, M_PI);
    hMuon_phi_after_Wmass200_endcap->Sumw2();
    hMuon_eta_after_Wmass200_endcap = new TH1D("hMuon_eta_after_Wmass200_endcap", "hMuon_eta_after_Wmass200_endcap", 50, -2.5, 2.5);
    hMuon_eta_after_Wmass200_endcap->Sumw2();
    hMuon_mass_after_Wmass200_endcap = new TH1D("hMuon_mass_after_Wmass200_endcap", "hMuon_mass_after_Wmass200_endcap", 1000, 0, 1);
    hMuon_mass_after_Wmass200_endcap->Sumw2();
    hMuon_dxy_after_Wmass200_endcap = new TH1D("hMuon_dxy_after_Wmass200_endcap", "hMuon_dxy_after_Wmass200_endcap", 1000, -5, 5);
    hMuon_dxy_after_Wmass200_endcap->Sumw2();
    hMuon_dz_after_Wmass200_endcap = new TH1D("hMuon_dz_after_Wmass200_endcap", "hMuon_dz_after_Wmass200_endcap", 1000, -5, 5);
    hMuon_dz_after_Wmass200_endcap->Sumw2();
    hMuon_ptUncertainty_after_Wmass200_endcap = new TH1D("hMuon_ptUncertainty_after_Wmass200_endcap", "hMuon_ptUncertainty_after_Wmass200_endcap", 100, 0, 5);
    hMuon_ptUncertainty_after_Wmass200_endcap->Sumw2();
    hMuon_nStations_after_Wmass200_endcap = new TH1D("hMuon_nStations_after_Wmass200_endcap", "hMuon_nStations_after_Wmass200_endcap", 20, 0, 20);
    hMuon_nStations_after_Wmass200_endcap->Sumw2();
    hMuon_nTrackerLayers_after_Wmass200_endcap = new TH1D("hMuon_nTrackerLayers_after_Wmass200_endcap", "hMuon_nTrackerLayers_after_Wmass200_endcap", 20, 0, 20);
    hMuon_nTrackerLayers_after_Wmass200_endcap->Sumw2();
    hPt_Mu_over_MET_after_Wmass200_endcap = new TH1D("hPt_Mu_over_MET_after_Wmass200_endcap", "hPt_Mu_over_MET_after_Wmass200_endcap", 100, 0, 10);
    hPt_Mu_over_MET_after_Wmass200_endcap->Sumw2();
    hDeltaPhi_Mu_MET_after_Wmass200_endcap = new TH1D("hDeltaPhi_Mu_MET_after_Wmass200_endcap", "hDeltaPhi_Mu_MET_after_Wmass200_endcap", 72, 0, M_PI);
    hDeltaPhi_Mu_MET_after_Wmass200_endcap->Sumw2();
    hMuon_genPartFlav_after_Wmass200_endcap = new TH1D("hMuon_genPartFlav_after_Wmass200_endcap", "hMuon_genPartFlav_after_Wmass200_endcap", 20, 0, 20);
    hMuon_genPartFlav_after_Wmass200_endcap->Sumw2();
    hMuon_trkIso_after_Wmass200_endcap = new TH1D("hMuon_trkIso_after_Wmass200_endcap", "hMuon_trkIso_after_Wmass200_endcap", 1000, 0, 10);
    hMuon_trkIso_after_Wmass200_endcap->Sumw2();
    hMuon_pfIso_after_Wmass200_endcap = new TH1D("hMuon_pfIso_after_Wmass200_endcap", "hMuon_pfIso_after_Wmass200_endcap", 1000, 0, 10);
    hMuon_pfIso_after_Wmass200_endcap->Sumw2();
    // Muon plots for forward region (2.0 < |eta| < 2.4)
    hMuon_pT_after_Wmass200_forward = new TH1D("hMuon_pT_after_Wmass200_forward", "hMuon_pT_after_Wmass200_forward", 6000, 0, 6000);
    hMuon_pT_after_Wmass200_forward->Sumw2();
    hMuon_pT_after_Wmass200_40GeVBin_forward  = new TH1D("hMuon_pT_after_Wmass200_40GeVBin_forward", "hMuon_pT_after_Wmass200_40GeVBin_forward", 150, 0, 6000);
    hMuon_pT_after_Wmass200_40GeVBin_forward->Sumw2();
    hMuon_pT_after_Wmass200_80GeVBin_forward  = new TH1D("hMuon_pT_after_Wmass200_80GeVBin_forward", "hMuon_pT_after_Wmass200_80GeVBin_forward", 75, 0, 6000);
    hMuon_pT_after_Wmass200_80GeVBin_forward->Sumw2();
    hMuon_phi_after_Wmass200_forward = new TH1D("hMuon_phi_after_Wmass200_forward", "hMuon_phi_after_Wmass200_forward", 72, -M_PI, M_PI);
    hMuon_phi_after_Wmass200_forward->Sumw2();
    hMuon_eta_after_Wmass200_forward = new TH1D("hMuon_eta_after_Wmass200_forward", "hMuon_eta_after_Wmass200_forward", 50, -2.5, 2.5);
    hMuon_eta_after_Wmass200_forward->Sumw2();
    hMuon_mass_after_Wmass200_forward = new TH1D("hMuon_mass_after_Wmass200_forward", "hMuon_mass_after_Wmass200_forward", 1000, 0, 1);
    hMuon_mass_after_Wmass200_forward->Sumw2();
    hMuon_dxy_after_Wmass200_forward = new TH1D("hMuon_dxy_after_Wmass200_forward", "hMuon_dxy_after_Wmass200_forward", 1000, -5, 5);
    hMuon_dxy_after_Wmass200_forward->Sumw2();
    hMuon_dz_after_Wmass200_forward = new TH1D("hMuon_dz_after_Wmass200_forward", "hMuon_dz_after_Wmass200_forward", 1000, -5, 5);
    hMuon_dz_after_Wmass200_forward->Sumw2();
    hMuon_ptUncertainty_after_Wmass200_forward = new TH1D("hMuon_ptUncertainty_after_Wmass200_forward", "hMuon_ptUncertainty_after_Wmass200_forward", 100, 0, 5);
    hMuon_ptUncertainty_after_Wmass200_forward->Sumw2();
    hMuon_nStations_after_Wmass200_forward = new TH1D("hMuon_nStations_after_Wmass200_forward", "hMuon_nStations_after_Wmass200_forward", 20, 0, 20);
    hMuon_nStations_after_Wmass200_forward->Sumw2();
    hMuon_nTrackerLayers_after_Wmass200_forward = new TH1D("hMuon_nTrackerLayers_after_Wmass200_forward", "hMuon_nTrackerLayers_after_Wmass200_forward", 20, 0, 20);
    hMuon_nTrackerLayers_after_Wmass200_forward->Sumw2();
    hPt_Mu_over_MET_after_Wmass200_forward = new TH1D("hPt_Mu_over_MET_after_Wmass200_forward", "hPt_Mu_over_MET_after_Wmass200_forward", 100, 0, 10);
    hPt_Mu_over_MET_after_Wmass200_forward->Sumw2();
    hDeltaPhi_Mu_MET_after_Wmass200_forward = new TH1D("hDeltaPhi_Mu_MET_after_Wmass200_forward", "hDeltaPhi_Mu_MET_after_Wmass200_forward", 72, 0, M_PI);
    hDeltaPhi_Mu_MET_after_Wmass200_forward->Sumw2();
    hMuon_genPartFlav_after_Wmass200_forward = new TH1D("hMuon_genPartFlav_after_Wmass200_forward", "hMuon_genPartFlav_after_Wmass200_forward", 20, 0, 20);
    hMuon_genPartFlav_after_Wmass200_forward->Sumw2();
    hMuon_trkIso_after_Wmass200_forward = new TH1D("hMuon_trkIso_after_Wmass200_forward", "hMuon_trkIso_after_Wmass200_forward", 1000, 0, 10);
    hMuon_trkIso_after_Wmass200_forward->Sumw2();
    hMuon_pfIso_after_Wmass200_forward = new TH1D("hMuon_pfIso_after_Wmass200_forward", "hMuon_pfIso_after_Wmass200_forward", 1000, 0, 10);
    hMuon_pfIso_after_Wmass200_forward->Sumw2();
    // 2D hist, inclusive eta range (|eta| < 2.4)
    hMET_pT_Muon_eta_after_Wmass200 = new TH2D("hMET_pT_Muon_eta_after_Wmass200", "hMET_pT_Muon_eta_after_Wmass200", 50, 0, 5000, 50, -2.5, 2.5);
    hMET_pT_Muon_eta_after_Wmass200->Sumw2();
    hMuon_pT_phi_after_Wmass200 = new TH2D("hMuon_pT_phi_after_Wmass200", "hMuon_pT_phi_after_Wmass200", 50, 0, 5000, 36, -M_PI, M_PI);
    hMuon_pT_phi_after_Wmass200->Sumw2();
    hMuon_pT_eta_after_Wmass200 = new TH2D("hMuon_pT_eta_after_Wmass200", "hMuon_pT_eta_after_Wmass200", 50, 0, 5000, 50, -2.5, 2.5);
    hMuon_pT_eta_after_Wmass200->Sumw2();
    hMuon_pT_nStations_after_Wmass200 = new TH2D("hMuon_pT_nStations_after_Wmass200", "hMuon_pT_nStations_after_Wmass200", 50, 0, 5000, 20, 0, 20);
    hMuon_pT_nStations_after_Wmass200->Sumw2();
    hMuon_pT_nTrackerLayers_after_Wmass200 = new TH2D("hMuon_pT_nTrackerLayers_after_Wmass200", "hMuon_pT_nTrackerLayers_after_Wmass200", 50, 0, 5000, 20, 0, 20);
    hMuon_pT_nTrackerLayers_after_Wmass200->Sumw2();
    hMuon_pT_dxy_after_Wmass200 = new TH2D("hMuon_pT_dxy_after_Wmass200", "hMuon_pT_dxy_after_Wmass200", 50, 0, 5000, 100, -5, 5);
    hMuon_pT_dxy_after_Wmass200->Sumw2();
    hMuon_pT_dz_after_Wmass200 = new TH2D("hMuon_pT_dz_after_Wmass200", "hMuon_pT_dz_after_Wmass200", 50, 0, 5000, 100, -5, 5);
    hMuon_pT_dz_after_Wmass200->Sumw2();
    hMuon_pT_ptUncertainty_after_Wmass200 = new TH2D("hMuon_pT_ptUncertainty_after_Wmass200", "hMuon_pT_ptUncertainty_after_Wmass200", 50, 0, 5000, 100, 0, 5);
    hMuon_pT_ptUncertainty_after_Wmass200->Sumw2();
    // Isolation study - overall eta range (|eta| < 2.4)
    hMuon_pT_PFRelIso04_all_after_Wmass200 = new TH2D("hMuon_pT_PFRelIso04_all_after_Wmass200", "hMuon_pT_PFRelIso04_all_after_Wmass200", 500, 0, 5000, 100, 0, 1);
    hMuon_pT_PFRelIso04_all_after_Wmass200->Sumw2();
    hMuon_pT_TkRelIso_after_Wmass200 = new TH2D("hMuon_pT_TkRelIso_after_Wmass200", "hMuon_pT_TkRelIso_after_Wmass200", 500, 0, 5000, 100, 0, 1);
    hMuon_pT_TkRelIso_after_Wmass200->Sumw2();
    hMuon_pT_PFAbsIso04_all_after_Wmass200 = new TH2D("hMuon_pT_PFAbsIso04_all_after_Wmass200", "hMuon_pT_PFAbsIso04_all_after_Wmass200", 500, 0, 5000, 500, 0, 5000);
    hMuon_pT_PFAbsIso04_all_after_Wmass200->Sumw2();
    hMuon_pT_TkAbsIso_after_Wmass200 = new TH2D("hMuon_pT_TkAbsIso_after_Wmass200", "hMuon_pT_TkAbsIso_after_Wmass200", 500, 0, 5000, 500, 0, 5000);
    hMuon_pT_TkAbsIso_after_Wmass200->Sumw2();
    // Isolation study - barrel region (|eta| < 0.9)
    hMuon_pT_PFRelIso04_all_after_Wmass200_barrel = new TH2D("hMuon_pT_PFRelIso04_all_after_Wmass200_barrel", "hMuon_pT_PFRelIso04_all_after_Wmass200_barrel", 500, 0, 5000, 100, 0, 1);
    hMuon_pT_PFRelIso04_all_after_Wmass200_barrel->Sumw2();
    hMuon_pT_TkRelIso_after_Wmass200_barrel = new TH2D("hMuon_pT_TkRelIso_after_Wmass200_barrel", "hMuon_pT_TkRelIso_after_Wmass200_barrel", 500, 0, 5000, 100, 0, 1);
    hMuon_pT_TkRelIso_after_Wmass200_barrel->Sumw2();
    hMuon_pT_PFAbsIso04_all_after_Wmass200_barrel = new TH2D("hMuon_pT_PFAbsIso04_all_after_Wmass200_barrel", "hMuon_pT_PFAbsIso04_all_after_Wmass200_barrel", 500, 0, 5000, 500, 0, 5000);
    hMuon_pT_PFAbsIso04_all_after_Wmass200_barrel->Sumw2();
    hMuon_pT_TkAbsIso_after_Wmass200_barrel = new TH2D("hMuon_pT_TkAbsIso_after_Wmass200_barrel", "hMuon_pT_TkAbsIso_after_Wmass200_barrel", 500, 0, 5000, 500, 0, 5000);
    hMuon_pT_TkAbsIso_after_Wmass200_barrel->Sumw2();
    // Isolation study - overlap region (0.9 < |eta| < 1.2)
    hMuon_pT_PFRelIso04_all_after_Wmass200_overlap = new TH2D("hMuon_pT_PFRelIso04_all_after_Wmass200_overlap", "hMuon_pT_PFRelIso04_all_after_Wmass200_overlap", 500, 0, 5000, 100, 0, 1);
    hMuon_pT_PFRelIso04_all_after_Wmass200_overlap->Sumw2();
    hMuon_pT_TkRelIso_after_Wmass200_overlap = new TH2D("hMuon_pT_TkRelIso_after_Wmass200_overlap", "hMuon_pT_TkRelIso_after_Wmass200_overlap", 500, 0, 5000, 100, 0, 1);
    hMuon_pT_TkRelIso_after_Wmass200_overlap->Sumw2();
    hMuon_pT_PFAbsIso04_all_after_Wmass200_overlap = new TH2D("hMuon_pT_PFAbsIso04_all_after_Wmass200_overlap", "hMuon_pT_PFAbsIso04_all_after_Wmass200_overlap", 500, 0, 5000, 500, 0, 5000);
    hMuon_pT_PFAbsIso04_all_after_Wmass200_overlap->Sumw2();
    hMuon_pT_TkAbsIso_after_Wmass200_overlap = new TH2D("hMuon_pT_TkAbsIso_after_Wmass200_overlap", "hMuon_pT_TkAbsIso_after_Wmass200_overlap", 500, 0, 5000, 500, 0, 5000);
    hMuon_pT_TkAbsIso_after_Wmass200_overlap->Sumw2();
    // Isolation study - endcap region (1.2 < |eta| < 2.4)
    hMuon_pT_PFRelIso04_all_after_Wmass200_endcap = new TH2D("hMuon_pT_PFRelIso04_all_after_Wmass200_endcap", "hMuon_pT_PFRelIso04_all_after_Wmass200_endcap", 500, 0, 5000, 100, 0, 1);
    hMuon_pT_PFRelIso04_all_after_Wmass200_endcap->Sumw2();
    hMuon_pT_TkRelIso_after_Wmass200_endcap = new TH2D("hMuon_pT_TkRelIso_after_Wmass200_endcap", "hMuon_pT_TkRelIso_after_Wmass200_endcap", 500, 0, 5000, 100, 0, 1);
    hMuon_pT_TkRelIso_after_Wmass200_endcap->Sumw2();
    hMuon_pT_PFAbsIso04_all_after_Wmass200_endcap = new TH2D("hMuon_pT_PFAbsIso04_all_after_Wmass200_endcap", "hMuon_pT_PFAbsIso04_all_after_Wmass200_endcap", 500, 0, 5000, 500, 0, 5000);
    hMuon_pT_PFAbsIso04_all_after_Wmass200_endcap->Sumw2();
    hMuon_pT_TkAbsIso_after_Wmass200_endcap = new TH2D("hMuon_pT_TkAbsIso_after_Wmass200_endcap", "hMuon_pT_TkAbsIso_after_Wmass200_endcap", 500, 0, 5000, 500, 0, 5000);
    hMuon_pT_TkAbsIso_after_Wmass200_endcap->Sumw2();
    // Isolation study - forward region (2.0 < |eta| < 2.4)
    hMuon_pT_PFRelIso04_all_after_Wmass200_forward = new TH2D("hMuon_pT_PFRelIso04_all_after_Wmass200_forward", "hMuon_pT_PFRelIso04_all_after_Wmass200_forward", 500, 0, 5000, 100, 0, 1);
    hMuon_pT_PFRelIso04_all_after_Wmass200_forward->Sumw2();
    hMuon_pT_TkRelIso_after_Wmass200_forward = new TH2D("hMuon_pT_TkRelIso_after_Wmass200_forward", "hMuon_pT_TkRelIso_after_Wmass200_forward", 500, 0, 5000, 100, 0, 1);
    hMuon_pT_TkRelIso_after_Wmass200_forward->Sumw2();
    hMuon_pT_PFAbsIso04_all_after_Wmass200_forward = new TH2D("hMuon_pT_PFAbsIso04_all_after_Wmass200_forward", "hMuon_pT_PFAbsIso04_all_after_Wmass200_forward", 500, 0, 5000, 500, 0, 5000);
    hMuon_pT_PFAbsIso04_all_after_Wmass200_forward->Sumw2();
    hMuon_pT_TkAbsIso_after_Wmass200_forward = new TH2D("hMuon_pT_TkAbsIso_after_Wmass200_forward", "hMuon_pT_TkAbsIso_after_Wmass200_forward", 500, 0, 5000, 500, 0, 5000);
    hMuon_pT_TkAbsIso_after_Wmass200_forward->Sumw2();

    // muon pT-binned distributions
    // eta
    hMuon_eta_after_Wmass200_pT53To100 = new TH1D("hMuon_eta_after_Wmass200_pT53To100"," hMuon_eta_after_Wmass200_pT53To100", 50, -2.5, 2.5);
    hMuon_eta_after_Wmass200_pT53To100->Sumw2();
    hMuon_eta_after_Wmass200_pT100To200 = new TH1D("hMuon_eta_after_Wmass200_pT100To200"," hMuon_eta_after_Wmass200_pT100To200", 50, -2.5, 2.5);
    hMuon_eta_after_Wmass200_pT100To200->Sumw2();
    hMuon_eta_after_Wmass200_pT200To400 = new TH1D("hMuon_eta_after_Wmass200_pT200To400"," hMuon_eta_after_Wmass200_pT200To400", 50, -2.5, 2.5);
    hMuon_eta_after_Wmass200_pT200To400->Sumw2();
    hMuon_eta_after_Wmass200_pT400ToInf = new TH1D("hMuon_eta_after_Wmass200_pT400ToInf"," hMuon_eta_after_Wmass200_pT400ToInf", 50, -2.5, 2.5);
    hMuon_eta_after_Wmass200_pT400ToInf->Sumw2();
    // phi
    hMuon_phi_after_Wmass200_pT53To100 = new TH1D("hMuon_phi_after_Wmass200_pT53To100"," hMuon_phi_after_Wmass200_pT53To100", 72, -M_PI, M_PI);
    hMuon_phi_after_Wmass200_pT53To100->Sumw2();
    hMuon_phi_after_Wmass200_pT100To200 = new TH1D("hMuon_phi_after_Wmass200_pT100To200"," hMuon_phi_after_Wmass200_pT100To200", 72, -M_PI, M_PI);
    hMuon_phi_after_Wmass200_pT100To200->Sumw2();
    hMuon_phi_after_Wmass200_pT200To400 = new TH1D("hMuon_phi_after_Wmass200_pT200To400"," hMuon_phi_after_Wmass200_pT200To400", 72, -M_PI, M_PI);
    hMuon_phi_after_Wmass200_pT200To400->Sumw2();
    hMuon_phi_after_Wmass200_pT400ToInf = new TH1D("hMuon_phi_after_Wmass200_pT400ToInf"," hMuon_phi_after_Wmass200_pT400ToInf", 72, -M_PI, M_PI);
    hMuon_phi_after_Wmass200_pT400ToInf->Sumw2();
    // nStations
    hMuon_nStations_after_Wmass200_pT53To100 = new TH1D("hMuon_nStations_after_Wmass200_pT53To100"," hMuon_nStations_after_Wmass200_pT53To100", 20, 0, 20);
    hMuon_nStations_after_Wmass200_pT53To100->Sumw2();
    hMuon_nStations_after_Wmass200_pT100To200 = new TH1D("hMuon_nStations_after_Wmass200_pT100To200"," hMuon_nStations_after_Wmass200_pT100To200", 20, 0, 20);
    hMuon_nStations_after_Wmass200_pT100To200->Sumw2();
    hMuon_nStations_after_Wmass200_pT200To400 = new TH1D("hMuon_nStations_after_Wmass200_pT200To400"," hMuon_nStations_after_Wmass200_pT200To400", 20, 0, 20);
    hMuon_nStations_after_Wmass200_pT200To400->Sumw2();
    hMuon_nStations_after_Wmass200_pT400ToInf = new TH1D("hMuon_nStations_after_Wmass200_pT400ToInf"," hMuon_nStations_after_Wmass200_pT400ToInf", 20, 0, 20);
    hMuon_nStations_after_Wmass200_pT400ToInf->Sumw2();
    // nTrackerLayers
    hMuon_nTrackerLayers_after_Wmass200_pT53To100 = new TH1D("hMuon_nTrackerLayers_after_Wmass200_pT53To100"," hMuon_nTrackerLayers_after_Wmass200_pT53To100", 20, 0, 20);
    hMuon_nTrackerLayers_after_Wmass200_pT53To100->Sumw2();
    hMuon_nTrackerLayers_after_Wmass200_pT100To200 = new TH1D("hMuon_nTrackerLayers_after_Wmass200_pT100To200"," hMuon_nTrackerLayers_after_Wmass200_pT100To200", 20, 0, 20);
    hMuon_nTrackerLayers_after_Wmass200_pT100To200->Sumw2();
    hMuon_nTrackerLayers_after_Wmass200_pT200To400 = new TH1D("hMuon_nTrackerLayers_after_Wmass200_pT200To400"," hMuon_nTrackerLayers_after_Wmass200_pT200To400", 20, 0, 20);
    hMuon_nTrackerLayers_after_Wmass200_pT200To400->Sumw2();
    hMuon_nTrackerLayers_after_Wmass200_pT400ToInf = new TH1D("hMuon_nTrackerLayers_after_Wmass200_pT400ToInf"," hMuon_nTrackerLayers_after_Wmass200_pT400ToInf", 20, 0, 20);
    hMuon_nTrackerLayers_after_Wmass200_pT400ToInf->Sumw2();
    // ptUncertainty
    hMuon_ptUncertainty_after_Wmass200_pT53To100 = new TH1D("hMuon_ptUncertainty_after_Wmass200_pT53To100"," hMuon_ptUncertainty_after_Wmass200_pT53To100", 100, 0, 10);
    hMuon_ptUncertainty_after_Wmass200_pT53To100->Sumw2();
    hMuon_ptUncertainty_after_Wmass200_pT100To200 = new TH1D("hMuon_ptUncertainty_after_Wmass200_pT100To200"," hMuon_ptUncertainty_after_Wmass200_pT100To200", 100, 0, 10);
    hMuon_ptUncertainty_after_Wmass200_pT100To200->Sumw2();
    hMuon_ptUncertainty_after_Wmass200_pT200To400 = new TH1D("hMuon_ptUncertainty_after_Wmass200_pT200To400"," hMuon_ptUncertainty_after_Wmass200_pT200To400", 100, 0, 10);
    hMuon_ptUncertainty_after_Wmass200_pT200To400->Sumw2();
    hMuon_ptUncertainty_after_Wmass200_pT400ToInf = new TH1D("hMuon_ptUncertainty_after_Wmass200_pT400ToInf"," hMuon_ptUncertainty_after_Wmass200_pT400ToInf", 100, 0, 10);
    hMuon_ptUncertainty_after_Wmass200_pT400ToInf->Sumw2();
    // pT over MET
    hPt_Mu_over_MET_after_Wmass200_pT53To100 = new TH1D("hPt_Mu_over_MET_after_Wmass200_pT53To100"," hPt_Mu_over_MET_after_Wmass200_pT53To100", 100, 0, 5);
    hPt_Mu_over_MET_after_Wmass200_pT53To100->Sumw2();
    hPt_Mu_over_MET_after_Wmass200_pT100To200 = new TH1D("hPt_Mu_over_MET_after_Wmass200_pT100To200"," hPt_Mu_over_MET_after_Wmass200_pT100To200", 100, 0, 5);
    hPt_Mu_over_MET_after_Wmass200_pT100To200->Sumw2();
    hPt_Mu_over_MET_after_Wmass200_pT200To400 = new TH1D("hPt_Mu_over_MET_after_Wmass200_pT200To400"," hPt_Mu_over_MET_after_Wmass200_pT200To400", 100, 0, 5);
    hPt_Mu_over_MET_after_Wmass200_pT200To400->Sumw2();
    hPt_Mu_over_MET_after_Wmass200_pT400ToInf = new TH1D("hPt_Mu_over_MET_after_Wmass200_pT400ToInf"," hPt_Mu_over_MET_after_Wmass200_pT400ToInf", 100, 0, 5);
    hPt_Mu_over_MET_after_Wmass200_pT400ToInf->Sumw2();
    // DeltaPhi(Mu, MET)
    hDeltaPhi_Mu_MET_after_Wmass200_pT53To100 = new TH1D("hDeltaPhi_Mu_MET_after_Wmass200_pT53To100"," hDeltaPhi_Mu_MET_after_Wmass200_pT53To100", 72, 0, M_PI);
    hDeltaPhi_Mu_MET_after_Wmass200_pT53To100->Sumw2();
    hDeltaPhi_Mu_MET_after_Wmass200_pT100To200 = new TH1D("hDeltaPhi_Mu_MET_after_Wmass200_pT100To200"," hDeltaPhi_Mu_MET_after_Wmass200_pT100To200", 72, 0, M_PI);
    hDeltaPhi_Mu_MET_after_Wmass200_pT100To200->Sumw2();
    hDeltaPhi_Mu_MET_after_Wmass200_pT200To400 = new TH1D("hDeltaPhi_Mu_MET_after_Wmass200_pT200To400"," hDeltaPhi_Mu_MET_after_Wmass200_pT200To400", 72, 0, M_PI);
    hDeltaPhi_Mu_MET_after_Wmass200_pT200To400->Sumw2();
    hDeltaPhi_Mu_MET_after_Wmass200_pT400ToInf = new TH1D("hDeltaPhi_Mu_MET_after_Wmass200_pT400ToInf"," hDeltaPhi_Mu_MET_after_Wmass200_pT400ToInf", 72, 0, M_PI);
    hDeltaPhi_Mu_MET_after_Wmass200_pT400ToInf->Sumw2();
    // genPartFlav
    hMuon_genPartFlav_after_Wmass200_pT53To100 = new TH1D("hMuon_genPartFlav_after_Wmass200_pT53To100"," hMuon_genPartFlav_after_Wmass200_pT53To100", 20, 0, 20);
    hMuon_genPartFlav_after_Wmass200_pT53To100->Sumw2();
    hMuon_genPartFlav_after_Wmass200_pT100To200 = new TH1D("hMuon_genPartFlav_after_Wmass200_pT100To200"," hMuon_genPartFlav_after_Wmass200_pT100To200", 20, 0, 20);
    hMuon_genPartFlav_after_Wmass200_pT100To200->Sumw2();
    hMuon_genPartFlav_after_Wmass200_pT200To400 = new TH1D("hMuon_genPartFlav_after_Wmass200_pT200To400"," hMuon_genPartFlav_after_Wmass200_pT200To400", 20, 0, 20);
    hMuon_genPartFlav_after_Wmass200_pT200To400->Sumw2();
    hMuon_genPartFlav_after_Wmass200_pT400ToInf = new TH1D("hMuon_genPartFlav_after_Wmass200_pT400ToInf"," hMuon_genPartFlav_after_Wmass200_pT400ToInf", 20, 0, 20);
    hMuon_genPartFlav_after_Wmass200_pT400ToInf->Sumw2();
    // trkIso
    hMuon_trkIso_after_Wmass200_pT53To100 = new TH1D("hMuon_trkIso_after_Wmass200_pT53To100"," hMuon_trkIso_after_Wmass200_pT53To100", 1000, 0, 10);
    hMuon_trkIso_after_Wmass200_pT53To100->Sumw2();
    hMuon_trkIso_after_Wmass200_pT100To200 = new TH1D("hMuon_trkIso_after_Wmass200_pT100To200"," hMuon_trkIso_after_Wmass200_pT100To200", 1000, 0, 10);
    hMuon_trkIso_after_Wmass200_pT100To200->Sumw2();
    hMuon_trkIso_after_Wmass200_pT200To400 = new TH1D("hMuon_trkIso_after_Wmass200_pT200To400"," hMuon_trkIso_after_Wmass200_pT200To400", 1000, 0, 10);
    hMuon_trkIso_after_Wmass200_pT200To400->Sumw2();
    hMuon_trkIso_after_Wmass200_pT400ToInf = new TH1D("hMuon_trkIso_after_Wmass200_pT400ToInf"," hMuon_trkIso_after_Wmass200_pT400ToInf", 1000, 0, 10);
    hMuon_trkIso_after_Wmass200_pT400ToInf->Sumw2();
    // pfIso
    hMuon_pfIso_after_Wmass200_pT53To100 = new TH1D("hMuon_pfIso_after_Wmass200_pT53To100"," hMuon_pfIso_after_Wmass200_pT53To100", 1000, 0, 10);
    hMuon_pfIso_after_Wmass200_pT53To100->Sumw2();
    hMuon_pfIso_after_Wmass200_pT100To200 = new TH1D("hMuon_pfIso_after_Wmass200_pT100To200"," hMuon_pfIso_after_Wmass200_pT100To200", 1000, 0, 10);
    hMuon_pfIso_after_Wmass200_pT100To200->Sumw2();
    hMuon_pfIso_after_Wmass200_pT200To400 = new TH1D("hMuon_pfIso_after_Wmass200_pT200To400"," hMuon_pfIso_after_Wmass200_pT200To400", 1000, 0, 10);
    hMuon_pfIso_after_Wmass200_pT200To400->Sumw2();
    hMuon_pfIso_after_Wmass200_pT400ToInf = new TH1D("hMuon_pfIso_after_Wmass200_pT400ToInf"," hMuon_pfIso_after_Wmass200_pT400ToInf", 1000, 0, 10);
    hMuon_pfIso_after_Wmass200_pT400ToInf->Sumw2();

    // MET study
    hMET_phi_after_Wmass200   = new TH1D("hMET_phi_after_Wmass200", "hMET_phi_after_Wmass200", 72, -M_PI, M_PI);
    hMET_phi_after_Wmass200->Sumw2();
    hMET_pT_after_Wmass200    = new TH1D("hMET_pT_after_Wmass200", "hMET_pT_after_Wmass200", 6000, 0, 6000);
    hMET_pT_after_Wmass200->Sumw2();
    hMET_pT_after_Wmass200_40GeVBin  = new TH1D("hMET_pT_after_Wmass200_40GeVBin", "hMET_pT_after_Wmass200_40GeVBin", 150, 0, 6000);
    hMET_pT_after_Wmass200_40GeVBin->Sumw2();
    hMET_pT_after_Wmass200_80GeVBin  = new TH1D("hMET_pT_after_Wmass200_80GeVBin", "hMET_pT_after_Wmass200_80GeVBin", 75, 0, 6000);
    hMET_pT_after_Wmass200_80GeVBin->Sumw2();
    
    hPFMET_phi_after_Wmass200   = new TH1D("hPFMET_phi_after_Wmass200", "hPFMET_phi_after_Wmass200", 72, -M_PI, M_PI);
    hPFMET_phi_after_Wmass200->Sumw2();
    hPFMET_pT_after_Wmass200    = new TH1D("hPFMET_pT_after_Wmass200", "hPFMET_pT_after_Wmass200", 6000, 0, 6000);
    hPFMET_pT_after_Wmass200->Sumw2();
    hPFMET_pT_after_Wmass200_40GeVBin  = new TH1D("hPFMET_pT_after_Wmass200_40GeVBin", "hPFMET_pT_after_Wmass200_40GeVBin", 150, 0, 6000);
    hPFMET_pT_after_Wmass200_40GeVBin->Sumw2();
    hPFMET_pT_after_Wmass200_80GeVBin  = new TH1D("hPFMET_pT_after_Wmass200_80GeVBin", "hPFMET_pT_after_Wmass200_80GeVBin", 75, 0, 6000);
    hPFMET_pT_after_Wmass200_80GeVBin->Sumw2();

    hPFMET_corr_phi_after_Wmass200   = new TH1D("hPFMET_corr_phi_after_Wmass200", "hPFMET_corr_phi_after_Wmass200", 72, -M_PI, M_PI);
    hPFMET_corr_phi_after_Wmass200->Sumw2();
    hPFMET_corr_pT_after_Wmass200    = new TH1D("hPFMET_corr_pT_after_Wmass200", "hPFMET_corr_pT_after_Wmass200", 6000, 0, 6000);
    hPFMET_corr_pT_after_Wmass200->Sumw2();
    hPFMET_corr_pT_after_Wmass200_40GeVBin  = new TH1D("hPFMET_corr_pT_after_Wmass200_40GeVBin", "hPFMET_corr_pT_after_Wmass200_40GeVBin", 150, 0, 6000);
    hPFMET_corr_pT_after_Wmass200_40GeVBin->Sumw2();
    hPFMET_corr_pT_after_Wmass200_80GeVBin  = new TH1D("hPFMET_corr_pT_after_Wmass200_80GeVBin", "hPFMET_corr_pT_after_Wmass200_80GeVBin", 75, 0, 6000);
    hPFMET_corr_pT_after_Wmass200_80GeVBin->Sumw2();

    hResoDeepMET_phi_after_Wmass200   = new TH1D("hResoDeepMET_phi_after_Wmass200", "hResoDeepMET_phi_after_Wmass200", 72, -M_PI, M_PI);
    hResoDeepMET_phi_after_Wmass200->Sumw2();
    hResoDeepMET_pT_after_Wmass200    = new TH1D("hResoDeepMET_pT_after_Wmass200", "hResoDeepMET_pT_after_Wmass200", 6000, 0, 6000);
    hResoDeepMET_pT_after_Wmass200->Sumw2();
    hResoDeepMET_pT_after_Wmass200_40GeVBin  = new TH1D("hResoDeepMET_pT_after_Wmass200_40GeVBin", "hResoDeepMET_pT_after_Wmass200_40GeVBin", 150, 0, 6000);
    hResoDeepMET_pT_after_Wmass200_40GeVBin->Sumw2();
    hResoDeepMET_pT_after_Wmass200_80GeVBin  = new TH1D("hResoDeepMET_pT_after_Wmass200_80GeVBin", "hResoDeepMET_pT_after_Wmass200_80GeVBin", 75, 0, 6000);
    hResoDeepMET_pT_after_Wmass200_80GeVBin->Sumw2();

    hRespDeepMET_phi_after_Wmass200   = new TH1D("hRespDeepMET_phi_after_Wmass200", "hRespDeepMET_phi_after_Wmass200", 72, -M_PI, M_PI);
    hRespDeepMET_phi_after_Wmass200->Sumw2();
    hRespDeepMET_pT_after_Wmass200    = new TH1D("hRespDeepMET_pT_after_Wmass200", "hRespDeepMET_pT_after_Wmass200", 6000, 0, 6000);
    hRespDeepMET_pT_after_Wmass200->Sumw2();
    hRespDeepMET_pT_after_Wmass200_40GeVBin  = new TH1D("hRespDeepMET_pT_after_Wmass200_40GeVBin", "hRespDeepMET_pT_after_Wmass200_40GeVBin", 150, 0, 6000);
    hRespDeepMET_pT_after_Wmass200_40GeVBin->Sumw2();
    hRespDeepMET_pT_after_Wmass200_80GeVBin  = new TH1D("hRespDeepMET_pT_after_Wmass200_80GeVBin", "hRespDeepMET_pT_after_Wmass200_80GeVBin", 75, 0, 6000);
    hRespDeepMET_pT_after_Wmass200_80GeVBin->Sumw2();

    // Balance between muon and MET
    hPt_Mu_over_MET_after_Wmass200 = new TH1D("hPt_Mu_over_MET_after_Wmass200", "hPt_Mu_over_MET_after_Wmass200", 100, 0, 5);
    hPt_Mu_over_MET_after_Wmass200->Sumw2();

    hPt_Mu_over_PFMET_after_Wmass200 = new TH1D("hPt_Mu_over_PFMET_after_Wmass200", "hPt_Mu_over_PFMET_after_Wmass200", 100, 0, 5);
    hPt_Mu_over_PFMET_after_Wmass200->Sumw2();

    hPt_Mu_over_PFMET_corr_after_Wmass200 = new TH1D("hPt_Mu_over_PFMET_corr_after_Wmass200", "hPt_Mu_over_PFMET_corr_after_Wmass200", 100, 0, 5);
    hPt_Mu_over_PFMET_corr_after_Wmass200->Sumw2();
    
    hPt_Mu_over_ResoDeepMET_after_Wmass200 = new TH1D("hPt_Mu_over_ResoDeepMET_after_Wmass200", "hPt_Mu_over_ResoDeepMET_after_Wmass200", 100, 0, 5);
    hPt_Mu_over_ResoDeepMET_after_Wmass200->Sumw2();

    hPt_Mu_over_RespDeepMET_after_Wmass200 = new TH1D("hPt_Mu_over_RespDeepMET_after_Wmass200", "hPt_Mu_over_RespDeepMET_after_Wmass200", 100, 0, 5);
    hPt_Mu_over_RespDeepMET_after_Wmass200->Sumw2();

    // Reconstructed W histograms
    hDeltaPhi_Mu_MET_after_Wmass200 = new TH1D("hDeltaPhi_Mu_MET_after_Wmass200", "hDeltaPhi_Mu_MET_after_Wmass200", 72, 0, M_PI);
    hDeltaPhi_Mu_MET_after_Wmass200->Sumw2();
    hW_MT_after_Wmass200            = new TH1D("hW_MT_after_Wmass200", "hW_MT_after_Wmass200", 6000, 0, 6000);
    hW_MT_after_Wmass200->Sumw2();
    hW_MT_after_Wmass200_40GeVBin  = new TH1D("hW_MT_after_Wmass200_40GeVBin", "hW_MT_after_Wmass200_40GeVBin", 150, 0, 6000);
    hW_MT_after_Wmass200_40GeVBin->Sumw2();
    hW_MT_after_Wmass200_80GeVBin  = new TH1D("hW_MT_after_Wmass200_80GeVBin", "hW_MT_after_Wmass200_80GeVBin", 75, 0, 6000);
    hW_MT_after_Wmass200_80GeVBin->Sumw2();
    // For W MT binning study
    // Double_t aOptBinEdges[13] = {200., 250., 300., 350., 425., 500., 600., 750., 900., 1100., 1400., 2000., 5000.};
    hW_MT_after_Wmass200_OptBin = new TH1D("hW_MT_after_Wmass200_OptBin", "hW_MT_after_Wmass200_OptBin", 12, aOptBinEdges);
    hW_MT_after_Wmass200_OptBin->Sumw2();

    hDeltaPhi_Mu_PFMET_after_Wmass200 = new TH1D("hDeltaPhi_Mu_PFMET_after_Wmass200", "hDeltaPhi_Mu_PFMET_after_Wmass200", 72, 0, M_PI);
    hDeltaPhi_Mu_PFMET_after_Wmass200->Sumw2();
    hW_MT_PFMET_after_Wmass200        = new TH1D("hW_MT_PFMET_after_Wmass200", "hW_MT_PFMET_after_Wmass200", 6000, 0, 6000);
    hW_MT_PFMET_after_Wmass200->Sumw2();
    hW_MT_PFMET_after_Wmass200_40GeVBin  = new TH1D("hW_MT_PFMET_after_Wmass200_40GeVBin", "hW_MT_PFMET_after_Wmass200_40GeVBin", 150, 0, 6000);
    hW_MT_PFMET_after_Wmass200_40GeVBin->Sumw2();
    hW_MT_PFMET_after_Wmass200_80GeVBin  = new TH1D("hW_MT_PFMET_after_Wmass200_80GeVBin", "hW_MT_PFMET_after_Wmass200_80GeVBin", 75, 0, 6000);
    hW_MT_PFMET_after_Wmass200_80GeVBin->Sumw2();

    hDeltaPhi_Mu_PFMET_corr_after_Wmass200 = new TH1D("hDeltaPhi_Mu_PFMET_corr_after_Wmass200", "hDeltaPhi_Mu_PFMET_corr_after_Wmass200", 72, 0, M_PI);
    hDeltaPhi_Mu_PFMET_corr_after_Wmass200->Sumw2();
    hW_MT_PFMET_corr_after_Wmass200        = new TH1D("hW_MT_PFMET_corr_after_Wmass200", "hW_MT_PFMET_corr_after_Wmass200", 6000, 0, 6000);
    hW_MT_PFMET_corr_after_Wmass200->Sumw2();
    hW_MT_PFMET_corr_after_Wmass200_40GeVBin  = new TH1D("hW_MT_PFMET_corr_after_Wmass200_40GeVBin", "hW_MT_PFMET_corr_after_Wmass200_40GeVBin", 150, 0, 6000);
    hW_MT_PFMET_corr_after_Wmass200_40GeVBin->Sumw2();
    hW_MT_PFMET_corr_after_Wmass200_80GeVBin  = new TH1D("hW_MT_PFMET_corr_after_Wmass200_80GeVBin", "hW_MT_PFMET_corr_after_Wmass200_80GeVBin", 75, 0, 6000);
    hW_MT_PFMET_corr_after_Wmass200_80GeVBin->Sumw2();

    hDeltaPhi_Mu_ResoDeepMET_after_Wmass200 = new TH1D("hDeltaPhi_Mu_ResoDeepMET_after_Wmass200", "hDeltaPhi_Mu_ResoDeepMET_after_Wmass200", 72, 0, M_PI);
    hDeltaPhi_Mu_ResoDeepMET_after_Wmass200->Sumw2();
    hW_MT_ResoDeepMET_after_Wmass200        = new TH1D("hW_MT_ResoDeepMET_after_Wmass200", "hW_MT_ResoDeepMET_after_Wmass200", 6000, 0, 6000);
    hW_MT_ResoDeepMET_after_Wmass200->Sumw2();
    hW_MT_ResoDeepMET_after_Wmass200_40GeVBin  = new TH1D("hW_MT_ResoDeepMET_after_Wmass200_40GeVBin", "hW_MT_ResoDeepMET_after_Wmass200_40GeVBin", 150, 0, 6000);
    hW_MT_ResoDeepMET_after_Wmass200_40GeVBin->Sumw2();
    hW_MT_ResoDeepMET_after_Wmass200_80GeVBin  = new TH1D("hW_MT_ResoDeepMET_after_Wmass200_80GeVBin", "hW_MT_ResoDeepMET_after_Wmass200_80GeVBin", 75, 0, 6000);
    hW_MT_ResoDeepMET_after_Wmass200_80GeVBin->Sumw2();

    hDeltaPhi_Mu_RespDeepMET_after_Wmass200 = new TH1D("hDeltaPhi_Mu_RespDeepMET_after_Wmass200", "hDeltaPhi_Mu_RespDeepMET_after_Wmass200", 72, 0, M_PI);
    hDeltaPhi_Mu_RespDeepMET_after_Wmass200->Sumw2();
    hW_MT_RespDeepMET_after_Wmass200        = new TH1D("hW_MT_RespDeepMET_after_Wmass200", "hW_MT_RespDeepMET_after_Wmass200", 6000, 0, 6000);
    hW_MT_RespDeepMET_after_Wmass200->Sumw2();
    hW_MT_RespDeepMET_after_Wmass200_40GeVBin  = new TH1D("hW_MT_RespDeepMET_after_Wmass200_40GeVBin", "hW_MT_RespDeepMET_after_Wmass200_40GeVBin", 150, 0, 6000);
    hW_MT_RespDeepMET_after_Wmass200_40GeVBin->Sumw2();
    hW_MT_RespDeepMET_after_Wmass200_80GeVBin  = new TH1D("hW_MT_RespDeepMET_after_Wmass200_80GeVBin", "hW_MT_RespDeepMET_after_Wmass200_80GeVBin", 75, 0, 6000);
    hW_MT_RespDeepMET_after_Wmass200_80GeVBin->Sumw2();
    
    // For NPV, NPU, NTrueInt before event selection
    // For NTrueInt -> Only present in MC
    hNPV_after_Wmass200 = new TH1D("hNPV_after_Wmass200", "hNPV_after_Wmass200", 100, 0, 100);
    hNPV_after_Wmass200->Sumw2();
    hNPU_after_Wmass200 = new TH1D("hNPU_after_Wmass200", "hNPU_after_Wmass200", 100, 0, 100);
    hNPU_after_Wmass200->Sumw2();
    hNTrueInt_after_Wmass200 = new TH1D("hNTrueInt_after_Wmass200", "hNTrueInt_after_Wmass200", 100, 0, 100);
    hNTrueInt_after_Wmass200->Sumw2();

    // Jet related histograms
    hNJet_after_Wmass200 = new TH1D("hNJet_after_Wmass200", "hNJet_after_Wmass200", 10, 0, 10);
    hNJet_after_Wmass200->Sumw2();
    hNBJet_after_Wmass200 = new TH1D("hNBJet_after_Wmass200", "hNBJet_after_Wmass200", 10, 0, 10);
    hNBJet_after_Wmass200->Sumw2();
    hJet_btagDeepFlavB_after_Wmass200 = new TH1D("hJet_btagDeepFlavB_after_Wmass200", "hJet_btagDeepFlavB_after_Wmass200", 1000, 0, 1);
    hJet_btagDeepFlavB_after_Wmass200->Sumw2();
    hLeadingJet_pT_after_Wmass200 = new TH1D("hLeadingJet_pT_after_Wmass200", "hLeadingJet_pT_after_Wmass200", 6000, 0, 6000);
    hLeadingJet_pT_after_Wmass200->Sumw2();
    hLeadingJet_phi_after_Wmass200 = new TH1D("hLeadingJet_phi_after_Wmass200", "hLeadingJet_phi_after_Wmass200", 72, -M_PI, M_PI);
    hLeadingJet_phi_after_Wmass200->Sumw2();
    hLeadingJet_eta_after_Wmass200 = new TH1D("hLeadingJet_eta_after_Wmass200", "hLeadingJet_eta_after_Wmass200", 50, -2.5, 2.5);
    hLeadingJet_eta_after_Wmass200->Sumw2();
    hLeadingJet_mass_after_Wmass200 = new TH1D("hLeadingJet_mass_after_Wmass200", "hLeadingJet_mass_after_Wmass200", 6000, 0, 6000);
    hLeadingJet_mass_after_Wmass200->Sumw2();
    hLeadingBJet_pT_after_Wmass200 = new TH1D("hLeadingBJet_pT_after_Wmass200", "hLeadingBJet_pT_after_Wmass200", 6000, 0, 6000);
    hLeadingBJet_pT_after_Wmass200->Sumw2();
    hLeadingBJet_phi_after_Wmass200 = new TH1D("hLeadingBJet_phi_after_Wmass200", "hLeadingBJet_phi_after_Wmass200", 72, -M_PI, M_PI);
    hLeadingBJet_phi_after_Wmass200->Sumw2();
    hLeadingBJet_eta_after_Wmass200 = new TH1D("hLeadingBJet_eta_after_Wmass200", "hLeadingBJet_eta_after_Wmass200", 50, -2.5, 2.5);
    hLeadingBJet_eta_after_Wmass200->Sumw2();
    hLeadingBJet_mass_after_Wmass200 = new TH1D("hLeadingBJet_mass_after_Wmass200", "hLeadingBJet_mass_after_Wmass200", 6000, 0, 6000);
    hLeadingBJet_mass_after_Wmass200->Sumw2();

    ////////////////////////////////////////////////////////////
    // For Z peak mass study
    ////////////////////////////////////////////////////////////
    hDilepton_org_mass     = new TH1D("hDilepton_org_mass", "hDilepton_org_mass", 6000, 0, 6000);
    hDilepton_org_mass->Sumw2();
    hDilepton_rocco_mass   = new TH1D("hDilepton_rocco_mass", "hDilepton_rocco_mass", 6000, 0, 6000);
    hDilepton_rocco_mass->Sumw2();

    hDilepton_org_mass_after     = new TH1D("hDilepton_org_mass_after", "hDilepton_org_mass_after", 6000, 0, 6000);
    hDilepton_org_mass_after->Sumw2();
    hDilepton_rocco_mass_after   = new TH1D("hDilepton_rocco_mass_after", "hDilepton_rocco_mass_after", 6000, 0, 6000);
    hDilepton_rocco_mass_after->Sumw2();
}

// Write histograms to file
void DYanalyzer::WriteHistograms(TFile* f_output) {
    f_output->cd();

    ////////////////////////////////////////////////////////////
    // GenLevel event weights, before and after each correction
    ////////////////////////////////////////////////////////////
    hGenEvtWeight->Write();
    hGenEvtWeight_trigger->Write();
    hGenEvtWeight_filter->Write();
    hGenEvtWeight_tightMuon->Write();
    hGenEvtWeight_looseVeto->Write();
    hGenEvtWeight_WMT200->Write();
    hGenEvtWeight_WMT200To500->Write();
    hGenEvtWeight_WMT500To1000->Write();
    hGenEvtWeight_WMT1000To2000->Write();
    hGenEvtWeight_WMT2000ToInf->Write();
    hGenEvtWeight_WMT200_BVeto->Write();

    ////////////////////////////////////////////////////////////
    // Before event selection
    ////////////////////////////////////////////////////////////

    // GenLevel Object histograms
    hGen_Muon_pT->Write();
    hGen_Muon_phi->Write();
    hGen_Muon_eta->Write();

    hGen_Nu_pT->Write();
    hGen_Nu_phi->Write();
    hGen_Nu_eta->Write();

    hGen_MET_phi->Write();
    hGen_MET_pT->Write();

    // For GenLevel W decaying to muon and neutrino
    hGen_WToMuNu_pT->Write();
    hGen_WToMuNu_eta->Write();
    hGen_WToMuNu_phi->Write();
    hGen_WToMuNu_mass->Write();
    hGen_WToMuNu_MT->Write();

    // For GenLevel inclusive decaying W
    hGen_W_pT->Write();
    hGen_W_eta->Write();
    hGen_W_phi->Write();
    hGen_W_mass->Write();
    hGen_W_MT->Write();

    // For LHE HT
    hLHE_HT->Write();

    // Object histograms
    hMuon_pT->Write();
    hMuon_phi->Write();
    hMuon_eta->Write();
    hMuon_mass->Write();
    hMuon_genPartFlav->Write();
    hMuon_trkIso->Write();
    hMuon_pfIso->Write();

    hMET_phi->Write();
    hMET_pT->Write();

    hPFMET_phi->Write();
    hPFMET_pT->Write();

    hPFMET_corr_phi->Write();
    hPFMET_corr_pT->Write();

    hResoDeepMET_phi->Write();
    hResoDeepMET_pT->Write();


    hRespDeepMET_phi->Write();
    hRespDeepMET_pT->Write();


    // Balance between muon and MET
    hPt_Mu_over_MET->Write();

    // Reconstructed W histograms
    hDeltaPhi_Mu_MET->Write();
    hW_MT->Write();

    hDeltaPhi_Mu_PFMET->Write();
    hW_MT_PFMET->Write();

    hDeltaPhi_Mu_PFMET_corr->Write();
    hW_MT_PFMET_corr->Write();

    hDeltaPhi_Mu_ResoDeepMET->Write();
    hW_MT_ResoDeepMET->Write();


    hDeltaPhi_Mu_RespDeepMET->Write();
    hW_MT_RespDeepMET->Write();


    // For NPV, NPU, NTrueInt before event selection
    // For NTrueInt -> Only present in MC
    hNPV->Write();
    hNPU->Write();
    hNTrueInt->Write();

    // Jet related histograms
    hNJet->Write();
    hNBJet->Write();
    hJet_btagDeepFlavB->Write();
    hLeadingJet_pT->Write();
    hLeadingJet_phi->Write();
    hLeadingJet_eta->Write();
    hLeadingJet_mass->Write();
    hLeadingBJet_pT->Write();
    hLeadingBJet_phi->Write();
    hLeadingBJet_eta->Write();
    hLeadingBJet_mass->Write();

    ////////////////////////////////////////////////////////////
    // After event selection (no W mass cut)
    ////////////////////////////////////////////////////////////

    // GenLevel Object histograms
    hGen_Muon_pT_after->Write();
    hGen_Muon_phi_after->Write();
    hGen_Muon_eta_after->Write();

    hGen_Nu_pT_after->Write();
    hGen_Nu_phi_after->Write();
    hGen_Nu_eta_after->Write();

    hGen_MET_phi_after->Write();
    hGen_MET_pT_after->Write();

    // For GenLevel W decaying to muon and neutrino
    hGen_WToMuNu_pT_after->Write();
    hGen_WToMuNu_eta_after->Write();
    hGen_WToMuNu_phi_after->Write();
    hGen_WToMuNu_mass_after->Write();
    hGen_WToMuNu_MT_after->Write();

    // For GenLevel inclusive decaying W
    // This cannot exist because after event selection, muon filtering is already done
    hGen_W_pT_after->Write();
    hGen_W_eta_after->Write();
    hGen_W_phi_after->Write();
    hGen_W_mass_after->Write();
    hGen_W_MT_after->Write();

    // For LHE HT
    hLHE_HT_after->Write();

    // For W MT resolution study
    hW_MT_GenMuon_GenMET_after->Write();
    hW_MT_Resolution_after->Write();
    hW_MT_Resolution_GenMuon_GenMET_200_after->Write();
    hW_MT_Resolution_GenMuon_GenMET_500_after->Write();
    hW_MT_Resolution_GenMuon_GenMET_1000_after->Write();
    hW_MT_Resolution_GenMuon_GenMET_2000_after->Write();
    hW_MT_Resolution_GenMuon_GenMET_3000_after->Write();
    hW_MT_Resolution_GenMuon_GenMET_4000_after->Write();
    hW_MT_Resolution_GenMuon_GenMET_Inf_after->Write();
    // For MET resolution study
    hMET_resolution_after->Write();
    hMET_resolution_200_after->Write();
    hMET_resolution_500_after->Write();
    hMET_resolution_1000_after->Write();
    hMET_resolution_2000_after->Write();
    hMET_resolution_3000_after->Write();
    hMET_resolution_4000_after->Write();
    hMET_resolution_Inf_after->Write();

    // Object histograms
    // Muon study
    // Inclusive eta range (|eta| < 2.4)
    hMuon_pT_after->Write();
    hMuon_pT_after_40GeVBin->Write();
    hMuon_pT_after_80GeVBin->Write();
    hMuon_phi_after->Write();
    hMuon_eta_after->Write();
    hMuon_mass_after->Write();
    hMuon_dxy_after->Write();
    hMuon_dz_after->Write();
    hMuon_ptUncertainty_after->Write();
    hMuon_nStations_after->Write();
    hMuon_nTrackerLayers_after->Write();
    hMuon_genPartFlav_after->Write();
    hMuon_trkIso_after->Write();
    hMuon_pfIso_after->Write();
    // muon pT-binned distributions
    // eta
    hMuon_eta_after_pT53To100->Write();
    hMuon_eta_after_pT100To200->Write();
    hMuon_eta_after_pT200To400->Write();
    hMuon_eta_after_pT400ToInf->Write();
    // phi
    hMuon_phi_after_pT53To100->Write();
    hMuon_phi_after_pT100To200->Write();
    hMuon_phi_after_pT200To400->Write();
    hMuon_phi_after_pT400ToInf->Write();
    // nStations
    hMuon_nStations_after_pT53To100->Write();
    hMuon_nStations_after_pT100To200->Write();
    hMuon_nStations_after_pT200To400->Write();
    hMuon_nStations_after_pT400ToInf->Write();
    // nTrackerLayers
    hMuon_nTrackerLayers_after_pT53To100->Write();
    hMuon_nTrackerLayers_after_pT100To200->Write();
    hMuon_nTrackerLayers_after_pT200To400->Write();
    hMuon_nTrackerLayers_after_pT400ToInf->Write();
    // ptUncertainty
    hMuon_ptUncertainty_after_pT53To100->Write();
    hMuon_ptUncertainty_after_pT100To200->Write();
    hMuon_ptUncertainty_after_pT200To400->Write();
    hMuon_ptUncertainty_after_pT400ToInf->Write();
    // pT over MET
    hPt_Mu_over_MET_after_pT53To100->Write();
    hPt_Mu_over_MET_after_pT100To200->Write();
    hPt_Mu_over_MET_after_pT200To400->Write();
    hPt_Mu_over_MET_after_pT400ToInf->Write();
    // DeltaPhi(Mu, MET)
    hDeltaPhi_Mu_MET_after_pT53To100->Write();
    hDeltaPhi_Mu_MET_after_pT100To200->Write();
    hDeltaPhi_Mu_MET_after_pT200To400->Write();
    hDeltaPhi_Mu_MET_after_pT400ToInf->Write();
    // genPartFlav
    hMuon_genPartFlav_after_pT53To100->Write();
    hMuon_genPartFlav_after_pT100To200->Write();
    hMuon_genPartFlav_after_pT200To400->Write();
    hMuon_genPartFlav_after_pT400ToInf->Write();
    // trkIso
    hMuon_trkIso_after_pT53To100->Write();
    hMuon_trkIso_after_pT100To200->Write();
    hMuon_trkIso_after_pT200To400->Write();
    hMuon_trkIso_after_pT400ToInf->Write();
    // pfIso
    hMuon_pfIso_after_pT53To100->Write();
    hMuon_pfIso_after_pT100To200->Write();
    hMuon_pfIso_after_pT200To400->Write();
    hMuon_pfIso_after_pT400ToInf->Write();


    // MET study
    hMET_phi_after->Write();
    hMET_pT_after->Write();
    hMET_pT_after_40GeVBin->Write();
    hMET_pT_after_80GeVBin->Write();

    hPFMET_phi_after->Write();
    hPFMET_pT_after->Write();
    hPFMET_pT_after_40GeVBin->Write();
    hPFMET_pT_after_80GeVBin->Write();

    hPFMET_corr_phi_after->Write();
    hPFMET_corr_pT_after->Write();
    hPFMET_corr_pT_after_40GeVBin->Write();
    hPFMET_corr_pT_after_80GeVBin->Write();

    hResoDeepMET_phi_after->Write();
    hResoDeepMET_pT_after->Write();
    hResoDeepMET_pT_after_40GeVBin->Write();
    hResoDeepMET_pT_after_80GeVBin->Write();

    hRespDeepMET_phi_after->Write();
    hRespDeepMET_pT_after->Write();
    hRespDeepMET_pT_after_40GeVBin->Write();
    hRespDeepMET_pT_after_80GeVBin->Write();

    // Balance between muon and MET
    hPt_Mu_over_MET_after->Write();
    hPt_Mu_over_PFMET_after->Write();
    hPt_Mu_over_PFMET_corr_after->Write();
    hPt_Mu_over_ResoDeepMET_after->Write();
    hPt_Mu_over_RespDeepMET_after->Write();

    // Reconstructed W histograms
    hDeltaPhi_Mu_MET_after->Write();
    hW_MT_after->Write();
    hW_MT_after_40GeVBin->Write();
    hW_MT_after_80GeVBin->Write();

    hDeltaPhi_Mu_PFMET_after->Write();
    hW_MT_PFMET_after->Write();
    hW_MT_PFMET_after_40GeVBin->Write();
    hW_MT_PFMET_after_80GeVBin->Write();

    hDeltaPhi_Mu_PFMET_corr_after->Write();
    hW_MT_PFMET_corr_after->Write();
    hW_MT_PFMET_corr_after_40GeVBin->Write();
    hW_MT_PFMET_corr_after_80GeVBin->Write();

    hDeltaPhi_Mu_ResoDeepMET_after->Write();
    hW_MT_ResoDeepMET_after->Write();
    hW_MT_ResoDeepMET_after_40GeVBin->Write();
    hW_MT_ResoDeepMET_after_80GeVBin->Write();

    hDeltaPhi_Mu_RespDeepMET_after->Write();
    hW_MT_RespDeepMET_after->Write();
    hW_MT_RespDeepMET_after_40GeVBin->Write();
    hW_MT_RespDeepMET_after_80GeVBin->Write();

    // For NPV, NPU, NTrueInt before event selection
    // For NTrueInt -> Only present in MC
    hNPV_after->Write();
    hNPU_after->Write();
    hNTrueInt_after->Write();

    // ////////////////////////////////////////////////////////////
    // // After event selection (W mass > 50 GeV cut)
    // ////////////////////////////////////////////////////////////
    // // Object histograms
    // hMuon_pT_after_WMass50->Write();
    // hMuon_pT_after_WMass50_40GeVBin->Write();
    // hMuon_pT_after_WMass50_80GeVBin->Write();
    // hMuon_phi_after_WMass50->Write();
    // hMuon_eta_after_WMass50->Write();
    // hMuon_mass_after_WMass50->Write();

    // hMET_phi_after_WMass50->Write();
    // hMET_pT_after_WMass50->Write();
    // hMET_pT_after_WMass50_40GeVBin->Write();
    // hMET_pT_after_WMass50_80GeVBin->Write();

    // hPFMET_phi_after_WMass50->Write();
    // hPFMET_pT_after_WMass50->Write();
    // hPFMET_pT_after_WMass50_40GeVBin->Write();
    // hPFMET_pT_after_WMass50_80GeVBin->Write();

    // hPFMET_corr_phi_after_WMass50->Write();
    // hPFMET_corr_pT_after_WMass50->Write();
    // hPFMET_corr_pT_after_WMass50_40GeVBin->Write();
    // hPFMET_corr_pT_after_WMass50_80GeVBin->Write();

    // // Balance between muon and MET
    // hPt_Mu_over_MET_after_WMass50->Write();

    // // Reconstructed W histograms
    // hDeltaPhi_Mu_MET_after_WMass50->Write();
    // hW_MT_after_WMass50->Write();
    // hW_MT_after_WMass50_40GeVBin->Write();
    // hW_MT_after_WMass50_80GeVBin->Write();

    // hDeltaPhi_Mu_PFMET_after_WMass50->Write();
    // hW_MT_PFMET_after_WMass50->Write();
    // hW_MT_PFMET_after_WMass50_40GeVBin->Write();
    // hW_MT_PFMET_after_WMass50_80GeVBin->Write();

    // hDeltaPhi_Mu_PFMET_corr_after_WMass50->Write();
    // hW_MT_PFMET_corr_after_WMass50->Write();
    // hW_MT_PFMET_corr_after_WMass50_40GeVBin->Write();
    // hW_MT_PFMET_corr_after_WMass50_80GeVBin->Write();

    // // For NPV, NPU, NTrueInt before event selection
    // // For NTrueInt -> Only present in MC
    // hNPV_after_WMass50->Write();
    // hNPU_after_WMass50->Write();
    // hNTrueInt_after_WMass50->Write();

    ////////////////////////////////////////////////////////////
    // After event selection (W mass > 200 GeV cut)
    ////////////////////////////////////////////////////////////
    // GenLevel Object histograms
    hGen_Muon_pT_after_Wmass200->Write();
    hGen_Muon_phi_after_Wmass200->Write();
    hGen_Muon_eta_after_Wmass200->Write();
    hGen_Nu_pT_after_Wmass200->Write();
    hGen_Nu_phi_after_Wmass200->Write();
    hGen_Nu_eta_after_Wmass200->Write();
    hGen_MET_phi_after_Wmass200->Write();
    hGen_MET_pT_after_Wmass200->Write();

    // GenLevel W to mu nu
    hGen_WToMuNu_pT_after_Wmass200->Write();
    hGen_WToMuNu_eta_after_Wmass200->Write();
    hGen_WToMuNu_phi_after_Wmass200->Write();
    hGen_WToMuNu_mass_after_Wmass200->Write();
    hGen_WToMuNu_MT_after_Wmass200->Write();

    // Inclusive Gen W
    hGen_W_pT_after_Wmass200->Write();
    hGen_W_eta_after_Wmass200->Write();
    hGen_W_phi_after_Wmass200->Write();
    hGen_W_mass_after_Wmass200->Write();
    hGen_W_MT_after_Wmass200->Write();

    // LHE HT
    hLHE_HT_after_Wmass200->Write();

    // For W MT resolution study
    hW_MT_GenMuon_GenMET_after_Wmass200->Write();
    hW_MT_Resolution_after_Wmass200->Write();
    hW_MT_Resolution_GenMuon_GenMET_200_after_Wmass200->Write();
    hW_MT_Resolution_GenMuon_GenMET_500_after_Wmass200->Write();
    hW_MT_Resolution_GenMuon_GenMET_1000_after_Wmass200->Write();
    hW_MT_Resolution_GenMuon_GenMET_2000_after_Wmass200->Write();
    hW_MT_Resolution_GenMuon_GenMET_3000_after_Wmass200->Write();
    hW_MT_Resolution_GenMuon_GenMET_4000_after_Wmass200->Write();
    hW_MT_Resolution_GenMuon_GenMET_Inf_after_Wmass200->Write();

    // MET resolution study
    hMET_resolution_after_Wmass200->Write();
    hMET_resolution_200_after_Wmass200->Write();
    hMET_resolution_500_after_Wmass200->Write();
    hMET_resolution_1000_after_Wmass200->Write();
    hMET_resolution_2000_after_Wmass200->Write();
    hMET_resolution_3000_after_Wmass200->Write();
    hMET_resolution_4000_after_Wmass200->Write();
    hMET_resolution_Inf_after_Wmass200->Write();

    // Object histograms
    hMuon_pT_after_Wmass200->Write();
    hMuon_pT_after_Wmass200_40GeVBin->Write();
    hMuon_pT_after_Wmass200_80GeVBin->Write();
    hMuon_phi_after_Wmass200->Write();
    hMuon_eta_after_Wmass200->Write();
    hMuon_mass_after_Wmass200->Write();
    hMuon_dxy_after_Wmass200->Write();
    hMuon_dz_after_Wmass200->Write();
    hMuon_ptUncertainty_after_Wmass200->Write();
    hMuon_nStations_after_Wmass200->Write();
    hMuon_nTrackerLayers_after_Wmass200->Write();
    hMuon_genPartFlav_after_Wmass200->Write();
    hMuon_trkIso_after_Wmass200->Write();
    hMuon_pfIso_after_Wmass200->Write();
    // Muon plots for barrel region (|eta| < 0.9)
    hMuon_pT_after_Wmass200_barrel->Write();
    hMuon_pT_after_Wmass200_40GeVBin_barrel->Write();
    hMuon_pT_after_Wmass200_80GeVBin_barrel->Write();
    hMuon_phi_after_Wmass200_barrel->Write();
    hMuon_eta_after_Wmass200_barrel->Write();
    hMuon_mass_after_Wmass200_barrel->Write();
    hMuon_nStations_after_Wmass200_barrel->Write();
    hMuon_nTrackerLayers_after_Wmass200_barrel->Write();
    hMuon_dxy_after_Wmass200_barrel->Write();
    hMuon_dz_after_Wmass200_barrel->Write();
    hMuon_ptUncertainty_after_Wmass200_barrel->Write();
    hPt_Mu_over_MET_after_Wmass200_barrel->Write();
    hDeltaPhi_Mu_MET_after_Wmass200_barrel->Write();
    hMuon_genPartFlav_after_Wmass200_barrel->Write();
    hMuon_trkIso_after_Wmass200_barrel->Write();
    hMuon_pfIso_after_Wmass200_barrel->Write();
    // Muon plots for overlap region (0.9 < |eta| < 1.2)
    hMuon_pT_after_Wmass200_overlap->Write();
    hMuon_pT_after_Wmass200_40GeVBin_overlap->Write();
    hMuon_pT_after_Wmass200_80GeVBin_overlap->Write();
    hMuon_phi_after_Wmass200_overlap->Write();
    hMuon_eta_after_Wmass200_overlap->Write();
    hMuon_mass_after_Wmass200_overlap->Write();
    hMuon_nStations_after_Wmass200_overlap->Write();
    hMuon_nTrackerLayers_after_Wmass200_overlap->Write();
    hMuon_dxy_after_Wmass200_overlap->Write();
    hMuon_dz_after_Wmass200_overlap->Write();
    hMuon_ptUncertainty_after_Wmass200_overlap->Write();
    hPt_Mu_over_MET_after_Wmass200_overlap->Write();
    hDeltaPhi_Mu_MET_after_Wmass200_overlap->Write();
    hMuon_genPartFlav_after_Wmass200_overlap->Write();
    hMuon_trkIso_after_Wmass200_overlap->Write();
    hMuon_pfIso_after_Wmass200_overlap->Write();
    // Muon plots for endcap region (1.2 < |eta| < 2.4)
    hMuon_pT_after_Wmass200_endcap->Write();
    hMuon_pT_after_Wmass200_40GeVBin_endcap->Write();
    hMuon_pT_after_Wmass200_80GeVBin_endcap->Write();
    hMuon_phi_after_Wmass200_endcap->Write();
    hMuon_eta_after_Wmass200_endcap->Write();
    hMuon_mass_after_Wmass200_endcap->Write();
    hMuon_nStations_after_Wmass200_endcap->Write();
    hMuon_nTrackerLayers_after_Wmass200_endcap->Write();
    hMuon_dxy_after_Wmass200_endcap->Write();
    hMuon_dz_after_Wmass200_endcap->Write();
    hMuon_ptUncertainty_after_Wmass200_endcap->Write();
    hPt_Mu_over_MET_after_Wmass200_endcap->Write();
    hDeltaPhi_Mu_MET_after_Wmass200_endcap->Write();
    hMuon_genPartFlav_after_Wmass200_endcap->Write();
    hMuon_trkIso_after_Wmass200_endcap->Write();
    hMuon_pfIso_after_Wmass200_endcap->Write();
    // Muon plots for forward region (2.0 < |eta| < 2.4)
    hMuon_pT_after_Wmass200_forward->Write();
    hMuon_pT_after_Wmass200_40GeVBin_forward->Write();
    hMuon_pT_after_Wmass200_80GeVBin_forward->Write();
    hMuon_phi_after_Wmass200_forward->Write();
    hMuon_eta_after_Wmass200_forward->Write();
    hMuon_mass_after_Wmass200_forward->Write();
    hMuon_nStations_after_Wmass200_forward->Write();
    hMuon_nTrackerLayers_after_Wmass200_forward->Write();
    hMuon_dxy_after_Wmass200_forward->Write();
    hMuon_dz_after_Wmass200_forward->Write();
    hMuon_ptUncertainty_after_Wmass200_forward->Write();
    hPt_Mu_over_MET_after_Wmass200_forward->Write();
    hDeltaPhi_Mu_MET_after_Wmass200_forward->Write();
    hMuon_genPartFlav_after_Wmass200_forward->Write();
    hMuon_trkIso_after_Wmass200_forward->Write();
    hMuon_pfIso_after_Wmass200_forward->Write();
    // 2D hist, inclusive eta range (|eta| < 2.4)
    hMET_pT_Muon_eta_after_Wmass200->Write();
    hMuon_pT_phi_after_Wmass200->Write();
    hMuon_pT_eta_after_Wmass200->Write();
    hMuon_pT_nStations_after_Wmass200->Write();
    hMuon_pT_nTrackerLayers_after_Wmass200->Write();
    hMuon_pT_dxy_after_Wmass200->Write();
    hMuon_pT_dz_after_Wmass200->Write();
    hMuon_pT_ptUncertainty_after_Wmass200->Write();
    // Isolation study - overall eta range (|eta| < 2.4)
    hMuon_pT_PFRelIso04_all_after_Wmass200->Write();
    hMuon_pT_TkRelIso_after_Wmass200->Write();
    hMuon_pT_PFAbsIso04_all_after_Wmass200->Write();
    hMuon_pT_TkAbsIso_after_Wmass200->Write();
    // Isolation study - barrel region (|eta| < 0.9)
    hMuon_pT_PFRelIso04_all_after_Wmass200_barrel->Write();
    hMuon_pT_TkRelIso_after_Wmass200_barrel->Write();
    hMuon_pT_PFAbsIso04_all_after_Wmass200_barrel->Write();
    hMuon_pT_TkAbsIso_after_Wmass200_barrel->Write();
    // Isolation study - overlap region (0.9 < |eta| < 1.2)
    hMuon_pT_PFRelIso04_all_after_Wmass200_overlap->Write();
    hMuon_pT_TkRelIso_after_Wmass200_overlap->Write();
    hMuon_pT_PFAbsIso04_all_after_Wmass200_overlap->Write();
    hMuon_pT_TkAbsIso_after_Wmass200_overlap->Write();
    // Isolation study - endcap region (1.2 < |eta| < 2.4)
    hMuon_pT_PFRelIso04_all_after_Wmass200_endcap->Write();
    hMuon_pT_TkRelIso_after_Wmass200_endcap->Write();
    hMuon_pT_PFAbsIso04_all_after_Wmass200_endcap->Write();
    hMuon_pT_TkAbsIso_after_Wmass200_endcap->Write();
    // Isolation study - forward region (2.0 < |eta| < 2.4)
    hMuon_pT_PFRelIso04_all_after_Wmass200_forward->Write();
    hMuon_pT_TkRelIso_after_Wmass200_forward->Write();
    hMuon_pT_PFAbsIso04_all_after_Wmass200_forward->Write();
    hMuon_pT_TkAbsIso_after_Wmass200_forward->Write();

    // muon pT-binned distributions
    // eta
    hMuon_eta_after_Wmass200_pT53To100->Write();
    hMuon_eta_after_Wmass200_pT100To200->Write();
    hMuon_eta_after_Wmass200_pT200To400->Write();
    hMuon_eta_after_Wmass200_pT400ToInf->Write();
    // phi
    hMuon_phi_after_Wmass200_pT53To100->Write();
    hMuon_phi_after_Wmass200_pT100To200->Write();
    hMuon_phi_after_Wmass200_pT200To400->Write();
    hMuon_phi_after_Wmass200_pT400ToInf->Write();
    // nStations
    hMuon_nStations_after_Wmass200_pT53To100->Write();
    hMuon_nStations_after_Wmass200_pT100To200->Write();
    hMuon_nStations_after_Wmass200_pT200To400->Write();
    hMuon_nStations_after_Wmass200_pT400ToInf->Write();
    // nTrackerLayers
    hMuon_nTrackerLayers_after_Wmass200_pT53To100->Write();
    hMuon_nTrackerLayers_after_Wmass200_pT100To200->Write();
    hMuon_nTrackerLayers_after_Wmass200_pT200To400->Write();
    hMuon_nTrackerLayers_after_Wmass200_pT400ToInf->Write();
    // ptUncertainty
    hMuon_ptUncertainty_after_Wmass200_pT53To100->Write();
    hMuon_ptUncertainty_after_Wmass200_pT100To200->Write();
    hMuon_ptUncertainty_after_Wmass200_pT200To400->Write();
    hMuon_ptUncertainty_after_Wmass200_pT400ToInf->Write();
    // pT over MET
    hPt_Mu_over_MET_after_Wmass200_pT53To100->Write();
    hPt_Mu_over_MET_after_Wmass200_pT100To200->Write();
    hPt_Mu_over_MET_after_Wmass200_pT200To400->Write();
    hPt_Mu_over_MET_after_Wmass200_pT400ToInf->Write();
    // DeltaPhi(Mu, MET)
    hDeltaPhi_Mu_MET_after_Wmass200_pT53To100->Write();
    hDeltaPhi_Mu_MET_after_Wmass200_pT100To200->Write();
    hDeltaPhi_Mu_MET_after_Wmass200_pT200To400->Write();
    hDeltaPhi_Mu_MET_after_Wmass200_pT400ToInf->Write();
    // genPartFlav
    hMuon_genPartFlav_after_Wmass200_pT53To100->Write();
    hMuon_genPartFlav_after_Wmass200_pT100To200->Write();
    hMuon_genPartFlav_after_Wmass200_pT200To400->Write();
    hMuon_genPartFlav_after_Wmass200_pT400ToInf->Write();
    // trkIso
    hMuon_trkIso_after_Wmass200_pT53To100->Write();
    hMuon_trkIso_after_Wmass200_pT100To200->Write();
    hMuon_trkIso_after_Wmass200_pT200To400->Write();
    hMuon_trkIso_after_Wmass200_pT400ToInf->Write();
    // pfIso
    hMuon_pfIso_after_Wmass200_pT53To100->Write();
    hMuon_pfIso_after_Wmass200_pT100To200->Write();
    hMuon_pfIso_after_Wmass200_pT200To400->Write();
    hMuon_pfIso_after_Wmass200_pT400ToInf->Write();

    hMET_phi_after_Wmass200->Write();
    hMET_pT_after_Wmass200->Write();
    hMET_pT_after_Wmass200_40GeVBin->Write();
    hMET_pT_after_Wmass200_80GeVBin->Write();

    hPFMET_phi_after_Wmass200->Write();
    hPFMET_pT_after_Wmass200->Write();
    hPFMET_pT_after_Wmass200_40GeVBin->Write();
    hPFMET_pT_after_Wmass200_80GeVBin->Write();

    hPFMET_corr_phi_after_Wmass200->Write();
    hPFMET_corr_pT_after_Wmass200->Write();
    hPFMET_corr_pT_after_Wmass200_40GeVBin->Write();
    hPFMET_corr_pT_after_Wmass200_80GeVBin->Write();

    hResoDeepMET_phi_after_Wmass200->Write();
    hResoDeepMET_pT_after_Wmass200->Write();
    hResoDeepMET_pT_after_Wmass200_40GeVBin->Write();   
    hResoDeepMET_pT_after_Wmass200_80GeVBin->Write();

    hRespDeepMET_phi_after_Wmass200->Write();
    hRespDeepMET_pT_after_Wmass200->Write();
    hRespDeepMET_pT_after_Wmass200_40GeVBin->Write();
    hRespDeepMET_pT_after_Wmass200_80GeVBin->Write();

    // Balance between muon and MET
    hPt_Mu_over_MET_after_Wmass200->Write();
    hPt_Mu_over_PFMET_after_Wmass200->Write();
    hPt_Mu_over_PFMET_corr_after_Wmass200->Write();
    hPt_Mu_over_ResoDeepMET_after_Wmass200->Write();
    hPt_Mu_over_RespDeepMET_after_Wmass200->Write();

    // Reconstructed W histograms
    hDeltaPhi_Mu_MET_after_Wmass200->Write();
    hW_MT_after_Wmass200->Write();
    hW_MT_after_Wmass200_40GeVBin->Write();
    hW_MT_after_Wmass200_80GeVBin->Write();
    hW_MT_after_Wmass200_OptBin->Write();

    hDeltaPhi_Mu_PFMET_after_Wmass200->Write();
    hW_MT_PFMET_after_Wmass200->Write();
    hW_MT_PFMET_after_Wmass200_40GeVBin->Write();
    hW_MT_PFMET_after_Wmass200_80GeVBin->Write();

    hDeltaPhi_Mu_PFMET_corr_after_Wmass200->Write();
    hW_MT_PFMET_corr_after_Wmass200->Write();
    hW_MT_PFMET_corr_after_Wmass200_40GeVBin->Write();
    hW_MT_PFMET_corr_after_Wmass200_80GeVBin->Write();

    hDeltaPhi_Mu_ResoDeepMET_after_Wmass200->Write();
    hW_MT_ResoDeepMET_after_Wmass200->Write();
    hW_MT_ResoDeepMET_after_Wmass200_40GeVBin->Write();
    hW_MT_ResoDeepMET_after_Wmass200_80GeVBin->Write();

    hDeltaPhi_Mu_RespDeepMET_after_Wmass200->Write();   
    hW_MT_RespDeepMET_after_Wmass200->Write();
    hW_MT_RespDeepMET_after_Wmass200_40GeVBin->Write();
    hW_MT_RespDeepMET_after_Wmass200_80GeVBin->Write();

    // For NPV, NPU, NTrueInt before event selection
    // For NTrueInt -> Only present in MC
    hNPV_after_Wmass200->Write();
    hNPU_after_Wmass200->Write();
    hNTrueInt_after_Wmass200->Write();

    // Jet related histograms
    hNJet_after_Wmass200->Write();
    hNBJet_after_Wmass200->Write();
    hJet_btagDeepFlavB_after_Wmass200->Write();
    hLeadingJet_pT_after_Wmass200->Write();
    hLeadingJet_phi_after_Wmass200->Write();
    hLeadingJet_eta_after_Wmass200->Write();
    hLeadingJet_mass_after_Wmass200->Write();
    hLeadingBJet_pT_after_Wmass200->Write();
    hLeadingBJet_phi_after_Wmass200->Write();
    hLeadingBJet_eta_after_Wmass200->Write();
    hLeadingBJet_mass_after_Wmass200->Write();

    ////////////////////////////////////////////////////////////
    // For Z peak mass study
    ////////////////////////////////////////////////////////////

    hDilepton_org_mass->Write();
    hDilepton_rocco_mass->Write();

    hDilepton_org_mass_after->Write();
    hDilepton_rocco_mass_after->Write();
}

DYanalyzer::~DYanalyzer() {
    Clear();
}

void DYanalyzer::Clear() {
    // delete classes
    delete cData;
    delete cPU;
    delete cEfficiencySF;
    delete cRochesterCorrection;

    // TODO: Update here
    // For correction
    cReco_SF.reset();
    cID_SF.reset();
    cISO_SF.reset();
    cTrig_SF.reset();
}