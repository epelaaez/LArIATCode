#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TCanvas.h"
#include "TColor.h"
#include "TTree.h"
#include "TVector3.h"
#include "TMatrixDSym.h"
#include "TMatrixDSymEigen.h"
#include "TVectorD.h"
#include "TEfficiency.h"
#include "TMVA/Reader.h"

#include <vector>

#include "Helpers.cc"

void RecoClassify3Cat() {
    // Set defaults
    gStyle->SetOptStat(0); // get rid of stats box
    TH1D::SetDefaultSumw2();
    TH2D::SetDefaultSumw2();
    TH1::AddDirectory(false);
    gStyle->SetPalette(kRainBow);

    TGraph* gProton = new TGraph();
    TGraph* gPion   = new TGraph();
    TGraph* gMuonTG = new TGraph();

    // Initialize points
    initializeProtonPoints(gProton);
    initializePionPoints(gPion);
    initializeMuonNoBraggPoints(gMuonTG);

    int FontStyle = 132;
    double TextSize = 0.06;
    //TString SaveDir = "/exp/lariat/app/users/epelaez/analysis/figs/Classify3Cat/";
    TString SaveDir = "/exp/lariat/app/users/mking/abs4/analysis/LArIATCode/figs/Classify3Cat/";

    // Load files
    TChain* Chain = new TChain("anatree/anatree");
    Chain->Add("/exp/lariat/app/users/epelaez/files/anatree_60a/chunks/*.root");
    std::cout << "Files:   " << Chain->GetListOfFiles()->GetEntries() << std::endl;

    // Load weights
    TH1D* hWeightsFrontFace = dynamic_cast<TH1D*>(fWeights->Get(WEIGHTS_NAME));
    hWeightsFrontFace->SetDirectory(nullptr);
    fWeights->Close();

    ///////////////////
    // Load branches //
    ///////////////////

    // Run information
    int run, subrun, event; bool isData = false;
    Chain->SetBranchAddress("run", &run); 
    Chain->SetBranchAddress("subrun", &subrun); 
    Chain->SetBranchAddress("event", &event);

    // Track information
    int   ntracks_reco;                       Chain->SetBranchAddress("ntracks_reco",    &ntracks_reco);
    static float trkvtxx[kMaxTrack];                 Chain->SetBranchAddress("trkvtxx",          &trkvtxx);
    static float trkvtxy[kMaxTrack];                 Chain->SetBranchAddress("trkvtxy",          &trkvtxy);
    static float trkvtxz[kMaxTrack];                 Chain->SetBranchAddress("trkvtxz",          &trkvtxz);
    static float trkendx[kMaxTrack];                 Chain->SetBranchAddress("trkendx",          &trkendx);
    static float trkendy[kMaxTrack];                 Chain->SetBranchAddress("trkendy",          &trkendy);
    static float trkendz[kMaxTrack];                 Chain->SetBranchAddress("trkendz",          &trkendz);
    static int   trkWCtoTPCMatch[kMaxTrack];         Chain->SetBranchAddress("trkWCtoTPCMatch",  &trkWCtoTPCMatch);

    // Wire-chamber track information
    int   nwctrks;                              Chain->SetBranchAddress("nwctrks",           &nwctrks);
    static float wctrk_momentum[kMaxWCTracks];         Chain->SetBranchAddress("wctrk_momentum",    &wctrk_momentum);
    static float wctrk_theta[kMaxWCTracks];            Chain->SetBranchAddress("wctrk_theta",        &wctrk_theta);
    static float wctrk_phi[kMaxWCTracks];              Chain->SetBranchAddress("wctrk_phi",          &wctrk_phi);
    static int   wctrk_picky[kMaxWCTracks];            Chain->SetBranchAddress("wctrk_picky",        &wctrk_picky);
    static float WC4xPos[kMaxWCTracks];                 Chain->SetBranchAddress("WC4xPos",            &WC4xPos);

    // Calorimetry information
    static int   ntrkcalopts[kMaxTrack][2];                    Chain->SetBranchAddress("ntrkcalopts", &ntrkcalopts);
    static float trkdedx[kMaxTrack][2][kMaxTrackHits];         Chain->SetBranchAddress("trkdedx",     &trkdedx);
    static float trkrr[kMaxTrack][2][kMaxTrackHits];           Chain->SetBranchAddress("trkrr",       &trkrr);
    static float trkpitch[kMaxTrack][2][kMaxTrackHits];        Chain->SetBranchAddress("trkpitch",    &trkpitch);
    static float trkxyz[kMaxTrack][2][kMaxTrackHits][3];       Chain->SetBranchAddress("trkxyz",      &trkxyz);

    // Match information
    static int trkg4id[kMaxTrack]; Chain->SetBranchAddress("trkg4id", &trkg4id);

    // Trajectory information for tracks
    int   nTrajPoint[kMaxTrack];                  Chain->SetBranchAddress("nTrajPoint", &nTrajPoint);
    static float trjPt_X[kMaxTrack][kMaxTrajHits];       Chain->SetBranchAddress("trjPt_X",    &trjPt_X);
    static float trjPt_Y[kMaxTrack][kMaxTrajHits];       Chain->SetBranchAddress("trjPt_Y",    &trjPt_Y);
    static float trjPt_Z[kMaxTrack][kMaxTrajHits];       Chain->SetBranchAddress("trjPt_Z",    &trjPt_Z);

    // Primary track index
    static int primarytrkkey; Chain->SetBranchAddress("primarytrkkey", &primarytrkkey);

    // Geant4 information for truth tracks
    int   no_primaries;                                   Chain->SetBranchAddress("no_primaries",        &no_primaries);
    int   geant_list_size;                                Chain->SetBranchAddress("geant_list_size",      &geant_list_size);
    static int   pdg[kMaxPrimaries];                             Chain->SetBranchAddress("pdg",                  &pdg);
    static float Mass[kMaxPrimaries];                            Chain->SetBranchAddress("Mass",                 &Mass);
    static float StartPointz[kMaxPrimaries];                     Chain->SetBranchAddress("StartPointz",          &StartPointz);
    static float Eng[kMaxPrimaries];                             Chain->SetBranchAddress("Eng",                  &Eng);
    static float Px[kMaxPrimaries];                              Chain->SetBranchAddress("Px",                   &Px);
    static float Py[kMaxPrimaries];                              Chain->SetBranchAddress("Py",                   &Py);
    static float Pz[kMaxPrimaries];                              Chain->SetBranchAddress("Pz",                   &Pz);
    static float EndPointx[kMaxPrimaries];                       Chain->SetBranchAddress("EndPointx",            &EndPointx);
    static float EndPointy[kMaxPrimaries];                       Chain->SetBranchAddress("EndPointy",            &EndPointy);
    static float EndPointz[kMaxPrimaries];                       Chain->SetBranchAddress("EndPointz",            &EndPointz);
    static float EndEng[kMaxPrimaries];                          Chain->SetBranchAddress("EndEng",               &EndEng);
    static float EndPx[kMaxPrimaries];                           Chain->SetBranchAddress("EndPx",                &EndPx);
    static float EndPy[kMaxPrimaries];                           Chain->SetBranchAddress("EndPy",                &EndPy);
    static float EndPz[kMaxPrimaries];                           Chain->SetBranchAddress("EndPz",                &EndPz);
    static int   Process[kMaxPrimaries];                         Chain->SetBranchAddress("Process",              &Process);
    static int   NumberDaughters[kMaxPrimaries];                 Chain->SetBranchAddress("NumberDaughters",      &NumberDaughters);
    static int   TrackId[kMaxPrimaries];                         Chain->SetBranchAddress("TrackId",              &TrackId);
    static int   Mother[kMaxPrimaries];                          Chain->SetBranchAddress("Mother",               &Mother);
    static int   process_primary[kMaxPrimaries];                 Chain->SetBranchAddress("process_primary",      &process_primary);
    std::vector<int>* InteractionPoint = nullptr;                Chain->SetBranchAddress("InteractionPoint",     &InteractionPoint);
    std::vector<int>* InteractionPointType = nullptr;            Chain->SetBranchAddress("InteractionPointType", &InteractionPointType);
    static int   NTrTrajPts[kMaxPrimaryPart];                    Chain->SetBranchAddress("NTrTrajPts",           &NTrTrajPts);
    static float MidPosX[kMaxPrimaryPart][kMaxTruePrimaryPts];   Chain->SetBranchAddress("MidPosX",              &MidPosX);
    static float MidPosY[kMaxPrimaryPart][kMaxTruePrimaryPts];   Chain->SetBranchAddress("MidPosY",              &MidPosY);
    static float MidPosZ[kMaxPrimaryPart][kMaxTruePrimaryPts];   Chain->SetBranchAddress("MidPosZ",              &MidPosZ);
    static float MidPx[kMaxPrimaryPart][kMaxTruePrimaryPts];     Chain->SetBranchAddress("MidPx",                &MidPx);
    static float MidPy[kMaxPrimaryPart][kMaxTruePrimaryPts];     Chain->SetBranchAddress("MidPy",                &MidPy);
    static float MidPz[kMaxPrimaryPart][kMaxTruePrimaryPts];     Chain->SetBranchAddress("MidPz",                &MidPz);

    // Information about wire plane hits
    int    nhits;                              Chain->SetBranchAddress("nhits",              &nhits);
    static int    hit_plane[kMaxHits];                Chain->SetBranchAddress("hit_plane",           hit_plane);
    static int    hit_channel[kMaxHits];              Chain->SetBranchAddress("hit_channel",         hit_channel);
    static int    hit_trkid[kMaxHits];               Chain->SetBranchAddress("hit_trkid",           hit_trkid);
    static float  hit_driftT[kMaxHits];              Chain->SetBranchAddress("hit_driftT",           hit_driftT);
    static float  hit_x[kMaxHits];                  Chain->SetBranchAddress("hit_x",                hit_x);
    static float  hit_y[kMaxHits];                  Chain->SetBranchAddress("hit_y",                hit_y);
    static float  hit_z[kMaxHits];                  Chain->SetBranchAddress("hit_z",                hit_z);

    // Simchannel information
    int maxTrackIDE;          Chain->SetBranchAddress("maxTrackIDE", &maxTrackIDE);
    static float IDEEnergy[kMaxIDE]; Chain->SetBranchAddress("IDEEnergy",   &IDEEnergy);
    static float IDEPos[kMaxIDE][3]; Chain->SetBranchAddress("IDEPos",      &IDEPos);

    /////////////////////////////////
    // Files for event information //
    /////////////////////////////////

    std::ofstream outFileEvents("files/Classify3Cat/GoodEvents.txt");

    //TFile* comparisonsFile = new TFile("/exp/lariat/app/users/epelaez/files/DataMCComparisons.root", "RECREATE");
    //TFile* nominalFile     = new TFile("/exp/lariat/app/users/epelaez/histos/nominal/Reco.root", "RECREATE");

    TFile* comparisonsFile = new TFile("/exp/lariat/app/users/mking/abs4/analysis/LArIATCode/files/DataMCComparisons.root", "RECREATE");
    TFile* nominalFile     = new TFile("/exp/lariat/app/users/mking/abs4/analysis/LArIATCode/histos/nominal/Reco.root", "RECREATE");

    ///////////////////////
    // Create histograms //
    ///////////////////////

    TH1D* hTotalEvents = new TH1D("hTotalEvents", "hTotalEvents", NUM_BACKGROUND_TYPES, 0, NUM_BACKGROUND_TYPES);

    // Histograms with classified events
    TH1D* hPionAbs0p     = new TH1D("hPionAbs0p", "hPionAbs0p;;", NUM_BACKGROUND_TYPES, 0, NUM_BACKGROUND_TYPES);
    TH1D* hPionAbsNp     = new TH1D("hPionAbsNp", "hPionAbsNp;;", NUM_BACKGROUND_TYPES, 0, NUM_BACKGROUND_TYPES);
    TH1D* hPionScatter   = new TH1D("hPionScatter", "hPionScatter;;", NUM_BACKGROUND_TYPES, 0, NUM_BACKGROUND_TYPES);

    // Events composition after each cut
    TH1D* hDataProdsAndWC2TPC = new TH1D("hDataProdsAndWC2TPC", "hDataProdsAndWC2TPC;;", NUM_BACKGROUND_TYPES, 0, NUM_BACKGROUND_TYPES);
    TH1D* hNotManyTGTracks    = new TH1D("hNotManyTGTracks", "hNotManyTGTracks;;", NUM_BACKGROUND_TYPES, 0, NUM_BACKGROUND_TYPES);
    TH1D* hNotAnElectron      = new TH1D("hNotAnElectron", "hNotAnElectron;;", NUM_BACKGROUND_TYPES, 0, NUM_BACKGROUND_TYPES);
    TH1D* hPrimaryInRedVol    = new TH1D("hPrimaryInRedVol", "hPrimaryInRedVol;;", NUM_BACKGROUND_TYPES, 0, NUM_BACKGROUND_TYPES);
    TH1D* hPrimaryPID         = new TH1D("hPrimaryPID", "hPrimaryPID;;", NUM_BACKGROUND_TYPES, 0, NUM_BACKGROUND_TYPES);
    TH1D* hNotScatter         = new TH1D("hNotScatter", "hNotScatter;;", NUM_BACKGROUND_TYPES, 0, NUM_BACKGROUND_TYPES);
    TH1D* hNotPionAbsNp       = new TH1D("hNotPionAbsNp", "hNotPionAbsNp;;", NUM_BACKGROUND_TYPES, 0, NUM_BACKGROUND_TYPES);
    TH1D* hNotChExch          = new TH1D("hNotChExch", "hNotChExch;;", NUM_BACKGROUND_TYPES, 0, NUM_BACKGROUND_TYPES);
    TH1D* hNotPionAbs0p       = new TH1D("hNotPionAbs0p", "hNotPionAbs0p;;", NUM_BACKGROUND_TYPES, 0, NUM_BACKGROUND_TYPES);

    // Incident kinetic energy
    TH1D* hIncidentKE         = new TH1D("hIncidentKE", "hIncidentKE;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hIncidentKEPion     = new TH1D("hIncidentKEPion", "hIncidentKEPion;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hIncidentKEElectron = new TH1D("hIncidentKEElectron", "hIncidentKEElectron;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hIncidentKEMuon     = new TH1D("hIncidentKEMuon", "hIncidentKEMuon;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueIncidentKE     = new TH1D("hTrueIncidentKE", "hTrueIncidentKE;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    // Incident kinetic energy (finer binning)
    TH1D* hIncidentKEFine         = new TH1D("hIncidentKEFine", "hIncidentKEFine;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hIncidentKEPionFine     = new TH1D("hIncidentKEPionFine", "hIncidentKEPionFine;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hIncidentKEElectronFine = new TH1D("hIncidentKEElectronFine", "hIncidentKEElectronFine;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hIncidentKEMuonFine     = new TH1D("hIncidentKEMuonFine", "hIncidentKEMuonFine;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());

    // Front-face kinetic energy
    TH1D* hFrontFaceKE         = new TH1D("hFrontFaceKE", "hFrontFaceKE;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hFrontFaceKEPion     = new TH1D("hFrontFaceKEPion", "hFrontFaceKEPion;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hFrontFaceKEElectron = new TH1D("hFrontFaceKEElectron", "hFrontFaceKEElectron;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hFrontFaceKEMuon     = new TH1D("hFrontFaceKEMuon", "hFrontFaceKEMuon;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());

    TH1D* hFrontFacePionKE         = new TH1D("hFrontFacePionKE", "hFrontFacePionKE;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hFrontFacePionKEPion     = new TH1D("hFrontFacePionKEPion", "hFrontFacePionKEPion;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hFrontFacePionKEElectron = new TH1D("hFrontFacePionKEElectron", "hFrontFacePionKEElectron;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hFrontFacePionKEMuon     = new TH1D("hFrontFacePionKEMuon", "hFrontFacePionKEMuon;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());


    // Stopping-pion candidates (primary best fit by the stopping-pion template), for the upstream energy-loss study
    TTree* tStopPion = new TTree("StoppingPions", "Contained, pion-like primary tracks (flags: inRV, pionBest)");
    tStopPion->SetDirectory(nullptr);
    float spWCKE, spELossUsed, spInitialKE, spWC4X, spHaloDisc, spRRMax, spStraightLen, spStartZ, spEndX, spEndY, spEndZ;
    float spPionChi2, spMIPChi2, spProtonChi2, spStitchChi2, spTrueFFKE, spTrueFFZ, spWeight;
    int   spNCalo, spTruePDG, spBackground;
    std::vector<float> spDEDX, spRR, spPitch;
    int spInRV, spPionBest;
    tStopPion->Branch("WCKE", &spWCKE);             tStopPion->Branch("ELossUsed", &spELossUsed);
    tStopPion->Branch("initialKE", &spInitialKE);   tStopPion->Branch("WC4X", &spWC4X);
    tStopPion->Branch("haloDisc", &spHaloDisc);     tStopPion->Branch("rrMax", &spRRMax);
    tStopPion->Branch("straightLen", &spStraightLen); tStopPion->Branch("startZ", &spStartZ);
    tStopPion->Branch("endX", &spEndX); tStopPion->Branch("endY", &spEndY); tStopPion->Branch("endZ", &spEndZ);
    tStopPion->Branch("pionChi2", &spPionChi2);     tStopPion->Branch("MIPChi2", &spMIPChi2);
    tStopPion->Branch("protonChi2", &spProtonChi2); tStopPion->Branch("stitchChi2", &spStitchChi2);
    tStopPion->Branch("trueFFKE", &spTrueFFKE);     tStopPion->Branch("trueFFZ", &spTrueFFZ);
    tStopPion->Branch("weight", &spWeight);         tStopPion->Branch("nCalo", &spNCalo);
    tStopPion->Branch("truePDG", &spTruePDG);       tStopPion->Branch("background", &spBackground);
    tStopPion->Branch("dedx", &spDEDX);             tStopPion->Branch("rr", &spRR);
    tStopPion->Branch("pitch", &spPitch); tStopPion->Branch("inRV", &spInRV); tStopPion->Branch("pionBest", &spPionBest);

    // Beamline muon fraction fit inputs (after small-track cut, before reduced-volume cut), split by true primary
    // PionInt / PionNoInt split pions by whether the true primary ends (interacts or stops) inside the TPC,
    // used to vary the pion interaction probability in the fit
    const std::vector<TString> MuFitSpecies = {"Pion", "Muon", "Electron", "PionInt", "PionNoInt"};
    std::vector<TH1D*> hMuFitVertexZ, hMuFitSlices;
    for (const TString& sp : MuFitSpecies) {
        hMuFitVertexZ.push_back(new TH1D("hMuFitVertexZ" + sp, "hMuFitVertexZ" + sp + ";Primary vertex / end z [cm];Events", MUON_FIT_NBINS_Z, MUON_FIT_ZMIN, MUON_FIT_ZMAX));
        hMuFitSlices.push_back(new TH1D("hMuFitSlices" + sp, "hMuFitSlices" + sp + ";Incident-flux entries per event;Events", MUON_FIT_NBINS_SLICES, 0, MUON_FIT_SLICES_MAX));
    }
    // Ho-style composition fit inputs (after the WC/TPC match), split by true primary
    std::vector<TH1D*> hHoIntLen, hHoNonIntLen;
    for (const TString& sp : {TString("Pion"), TString("Muon"), TString("Electron")}) {
        hHoIntLen.push_back(new TH1D("hHoIntLen" + sp, "hHoIntLen" + sp + ";Interacting length [cm];Events", HO_FIT_NBINS, 0, HO_FIT_MAX));
        hHoNonIntLen.push_back(new TH1D("hHoNonIntLen" + sp, "hHoNonIntLen" + sp + ";Non-interacting length [cm];Events", HO_FIT_NBINS, 0, HO_FIT_MAX));
    }
    auto muFitSpeciesIndex = [](int primaryPDG) {
        if (primaryPDG == -211) return 0;
        if (primaryPDG == 13)   return 1;
        if (primaryPDG == 11)   return 2;
        return -1;
    };

    TH1D* hFrontFaceKENoWeight         = new TH1D("hFrontFaceKENoWeight", "hFrontFaceKENoWeight;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hFrontFaceKEPionNoWeight     = new TH1D("hFrontFaceKEPionNoWeight", "hFrontFaceKEPionNoWeight;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hFrontFaceKEElectronNoWeight = new TH1D("hFrontFaceKEElectronNoWeight", "hFrontFaceKEElectronNoWeight;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hFrontFaceKEMuonNoWeight     = new TH1D("hFrontFaceKEMuonNoWeight", "hFrontFaceKEMuonNoWeight;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());

    TH1D* hFrontFaceKENoWeightPre         = new TH1D("hFrontFaceKENoWeightPre", "hFrontFaceKENoWeightPre;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hFrontFaceKEPionNoWeightPre     = new TH1D("hFrontFaceKEPionNoWeightPre", "hFrontFaceKEPionNoWeightPre;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hFrontFaceKEElectronNoWeightPre = new TH1D("hFrontFaceKEElectronNoWeightPre", "hFrontFaceKEElectronNoWeightPre;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hFrontFaceKEMuonNoWeightPre     = new TH1D("hFrontFaceKEMuonNoWeightPre", "hFrontFaceKEMuonNoWeightPre;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());

    // Wire-chamber momentum
    TH1D* hWCKE         = new TH1D("hWCKE", "hWCKE;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());  
    TH1D* hWCKEPion     = new TH1D("hWCKEPion", "hWCKEPion;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());  
    TH1D* hWCKEMuon     = new TH1D("hWCKEMuon", "hWCKEMuon;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());  
    TH1D* hWCKEElectron = new TH1D("hWCKEElectron", "hWCKEElectron;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());  

    // True interacting flux
    TH1D* hTrueAllKE   = new TH1D("hTrueAllKE", "hTrueAllKE;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueOtherKE = new TH1D("hTrueOtherKE", "hTrueOtherKE;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    // Interacting pion abs 0p energy
    TH1D* hPionAbs0pKE         = new TH1D("hPionAbs0pKE", "hPionAbs0pKE;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionAbs0pKETrue     = new TH1D("hPionAbs0pKETrue", "hPionAbs0pKETrue;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionAbs0pKEAbsNp    = new TH1D("hPionAbs0pKEAbsNp", "hPionAbs0pKEAbsNp;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionAbs0pKEScatter  = new TH1D("hPionAbs0pKEScatter", "hPionAbs0pKEScatter;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionAbs0pKEChExch   = new TH1D("hPionAbs0pKEChExch", "hPionAbs0pKEChExch;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionAbs0pKEMuon     = new TH1D("hPionAbs0pKEMuon", "hPionAbs0pKEMuon;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionAbs0pKEElectron = new TH1D("hPionAbs0pKEElectron", "hPionAbs0pKEElectron;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionAbs0pKEOther    = new TH1D("hPionAbs0pKEOther", "hPionAbs0pKEOther;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    TH1D* hPionAbs0pKEMuonTG    = new TH1D("hPionAbs0pKEMuonTG", "hPionAbs0pKEMuonTG;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionAbs0pKEMuonDecay = new TH1D("hPionAbs0pKEMuonDecay", "hPionAbs0pKEMuonDecay;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionAbs0pKEMuonCAR   = new TH1D("hPionAbs0pKEMuonCAR", "hPionAbs0pKEMuonCAR;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    // Estimated backgrounds for pion abs 0p
    std::vector<TH1*> PionAbs0pBkg = {
        hPionAbs0pKEChExch, hPionAbs0pKEMuon, hPionAbs0pKEElectron, hPionAbs0pKEOther
    };

    // Interacting pion abs Np energy
    TH1D* hPionAbsNpKE         = new TH1D("hPionAbsNpKE", "hPionAbsNpKE;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionAbsNpKETrue     = new TH1D("hPionAbsNpKETrue", "hPionAbsNpKETrue;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionAbsNpKEAbs0p    = new TH1D("hPionAbsNpKEAbs0p", "hPionAbsNpKEAbs0p;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionAbsNpKEScatter  = new TH1D("hPionAbsNpKEScatter", "hPionAbsNpKEScatter;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionAbsNpKEChExch   = new TH1D("hPionAbsNpKEChExch", "hPionAbsNpKEChExch;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionAbsNpKEMuon     = new TH1D("hPionAbsNpKEMuon", "hPionAbsNpKEMuon;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionAbsNpKEElectron = new TH1D("hPionAbsNpKEElectron", "hPionAbsNpKEElectron;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionAbsNpKEOther    = new TH1D("hPionAbsNpKEOther", "hPionAbsNpKEOther;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    // Estimated backgrounds for pion abs Np
    std::vector<TH1*> PionAbsNpBkg = {
        hPionAbsNpKEChExch, hPionAbsNpKEMuon, hPionAbsNpKEElectron, hPionAbsNpKEOther
    };

    // Interacting pion scattering energy
    TH1D* hPionScatterKE         = new TH1D("hPionScatterKE", "hPionScatterKE;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionScatterKETrue     = new TH1D("hPionScatterKETrue", "hPionScatterKETrue;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionScatterKEAbs0p    = new TH1D("hPionScatterKEAbs0p", "hPionScatterKEAbs0p;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionScatterKEAbsNp    = new TH1D("hPionScatterKEAbsNp", "hPionScatterKEAbsNp;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionScatterKEChExch   = new TH1D("hPionScatterKEChExch", "hPionScatterKEChExch;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionScatterKEMuon     = new TH1D("hPionScatterKEMuon", "hPionScatterKEMuon;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionScatterKEElectron = new TH1D("hPionScatterKEElectron", "hPionScatterKEElectron;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionScatterKEOther    = new TH1D("hPionScatterKEOther", "hPionScatterKEOther;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    TH1D* hPionScatterKEMuonTG    = new TH1D("hPionScatterKEMuonTG", "hPionScatterKEMuonTG;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionScatterKEMuonDecay = new TH1D("hPionScatterKEMuonDecay", "hPionScatterKEMuonDecay;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hPionScatterKEMuonCAR   = new TH1D("hPionScatterKEMuonCAR", "hPionScatterKEMuonCAR;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    // Estimated backgrounds for pion scattering
    std::vector<TH1*> PionScatterBkg = {
        hPionScatterKEChExch, hPionScatterKEMuon, hPionScatterKEElectron, hPionScatterKEOther
    };

    // All our reconstructed backgrounds 
    std::vector<std::vector<TH1*>> RecoSignalBackgrounds = {
        PionAbs0pBkg, PionAbsNpBkg, PionScatterBkg
    };

    // All our reconstructed signals
    std::vector<TH1*> RecoSignals = {
        hPionAbs0pKE, hPionAbsNpKE, hPionScatterKE
    };

    // True abs 0p
    TH1D* hTrueAbs0pKE            = new TH1D("hTrueAbs0pKE", "hTrueAbs0pKE;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbs0pKEAsAbs0p     = new TH1D("hTrueAbs0pKEAsAbs0p", "hTrueAbs0pKEAsAbs0p;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbs0pKEAsAbsNp     = new TH1D("hTrueAbs0pKEAsAbsNp", "hTrueAbs0pKEAsAbsNp;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbs0pKEAsScatter   = new TH1D("hTrueAbs0pKEAsScatter", "hTrueAbs0pKEAsScatter;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbs0pKERejected    = new TH1D("hTrueAbs0pKERejected", "hTrueAbs0pKERejected;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    // For each TRUE energy bin, what are abs 0p events reconstructed as?
    std::vector<std::vector<TH1D*>> TrueAbs0pAsByBin;
    for (int iEnergyBin = 0; iEnergyBin < NUM_BINS_KE; ++iEnergyBin) {
        std::vector<TH1D*> TempVec;
        for (int iInt = 0; iInt < NUM_SIGNAL_TYPES; ++iInt) {
            TH1D* hTempHist = new TH1D(Form("hTrueAbs0p_%d_Bin_As_%d", iEnergyBin, iInt), Form("True Abs 0p KE As %d in bin %d", iInt, iEnergyBin), NUM_BINS_KE, ARRAY_KE_BINS.data());
            TempVec.push_back(hTempHist);
        }
        TrueAbs0pAsByBin.push_back(TempVec);
    }

    TH1D* hTrueAbs0pKERejDataProds  = new TH1D("hTrueAbs0pKERejDataProds", "hTrueAbs0pKERejDataProds;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbs0pKERejElectron   = new TH1D("hTrueAbs0pKERejElectron", "hTrueAbs0pKERejElectron;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbs0pKERejRedVol     = new TH1D("hTrueAbs0pKERejRedVol", "hTrueAbs0pKERejRedVol;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbs0pKERejPID        = new TH1D("hTrueAbs0pKERejPID", "hTrueAbs0pKERejPID;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbs0pKERejManyPions  = new TH1D("hTrueAbs0pKERejManyPions", "hTrueAbs0pKERejManyPions;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbs0pKERejProtonDEDX = new TH1D("hTrueAbs0pKERejProtonDEDX", "hTrueAbs0pKERejProtonDEDX;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbs0pKERejClusters   = new TH1D("hTrueAbs0pKERejClusters", "hTrueAbs0pKERejClusters;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    // True abs Np
    TH1D* hTrueAbsNpKE          = new TH1D("hTrueAbsNpKE", "hTrueAbsNpKE;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbsNpKEAsAbs0p   = new TH1D("hTrueAbsNpKEAsAbs0p", "hTrueAbsNpKEAsAbs0p;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbsNpKEAsAbsNp   = new TH1D("hTrueAbsNpKEAsAbsNp", "hTrueAbsNpKEAsAbsNp;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbsNpKEAsScatter = new TH1D("hTrueAbsNpKEAsScatter", "hTrueAbsNpKEAsScatter;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbsNpKERejected  = new TH1D("hTrueAbsNpKERejected", "hTrueAbsNpKERejected;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    // For each TRUE energy bin, what are abs Np events reconstructed as?
    std::vector<std::vector<TH1D*>> TrueAbsNpAsByBin;
    for (int iEnergyBin = 0; iEnergyBin < NUM_BINS_KE; ++iEnergyBin) {
        std::vector<TH1D*> TempVec;
        for (int iInt = 0; iInt < NUM_SIGNAL_TYPES; ++iInt) {
            TH1D* hTempHist = new TH1D(Form("hTrueAbsNp_%d_Bin_As_%d", iEnergyBin, iInt), Form("True Abs Np KE As %d in bin %d", iInt, iEnergyBin), NUM_BINS_KE, ARRAY_KE_BINS.data());
            TempVec.push_back(hTempHist);
        }
        TrueAbsNpAsByBin.push_back(TempVec);
    }

    TH1D* hTrueAbsNpKERejDataProds  = new TH1D("hTrueAbsNpKERejDataProds", "hTrueAbsNpKERejDataProds;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbsNpKERejElectron   = new TH1D("hTrueAbsNpKERejElectron", "hTrueAbsNpKERejElectron;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbsNpKERejRedVol     = new TH1D("hTrueAbsNpKERejRedVol", "hTrueAbsNpKERejRedVol;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbsNpKERejPID        = new TH1D("hTrueAbsNpKERejPID", "hTrueAbsNpKERejPID;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbsNpKERejManyPions  = new TH1D("hTrueAbsNpKERejManyPions", "hTrueAbsNpKERejManyPions;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbsNpKERejProtonDEDX = new TH1D("hTrueAbsNpKERejProtonDEDX", "hTrueAbsNpKERejProtonDEDX;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueAbsNpKERejClusters   = new TH1D("hTrueAbsNpKERejClusters", "hTrueAbsNpKERejClusters;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    // True scatter
    TH1D* hTrueScatterKE          = new TH1D("hTrueScatterKE", "hTrueScatterKE;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueScatterKEAsAbs0p   = new TH1D("hTrueScatterKEAsAbs0p", "hTrueScatterKEAsAbs0p;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueScatterKEAsAbsNp   = new TH1D("hTrueScatterKEAsAbsNp", "hTrueScatterKEAsAbsNp;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueScatterKEAsScatter = new TH1D("hTrueScatterKEAsScatter", "hTrueScatterKEAsScatter;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueScatterKERejected  = new TH1D("hTrueScatterKERejected", "hTrueScatterKERejected;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    // For each TRUE energy bin, what are scatter events reconstructed as?
    std::vector<std::vector<TH1D*>> TrueScatterAsByBin;
    for (int iEnergyBin = 0; iEnergyBin < NUM_BINS_KE; ++iEnergyBin) {
        std::vector<TH1D*> TempVec;
        for (int iInt = 0; iInt < NUM_SIGNAL_TYPES; ++iInt) {
            TH1D* hTempHist = new TH1D(Form("hTrueScatter_%d_Bin_As_%d", iEnergyBin, iInt), Form("True Scatter KE As %d in bin %d", iInt, iEnergyBin), NUM_BINS_KE, ARRAY_KE_BINS.data());
            TempVec.push_back(hTempHist);
        }
        TrueScatterAsByBin.push_back(TempVec);
    }

    TH1D* hTrueScatterKERejDataProds  = new TH1D("hTrueScatterKERejDataProds", "hTrueScatterKERejDataProds;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueScatterKERejElectron   = new TH1D("hTrueScatterKERejElectron", "hTrueScatterKERejElectron;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueScatterKERejRedVol     = new TH1D("hTrueScatterKERejRedVol", "hTrueScatterKERejRedVol;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueScatterKERejPID        = new TH1D("hTrueScatterKERejPID", "hTrueScatterKERejPID;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueScatterKERejManyPions  = new TH1D("hTrueScatterKERejManyPions", "hTrueScatterKERejManyPions;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueScatterKERejProtonDEDX = new TH1D("hTrueScatterKERejProtonDEDX", "hTrueScatterKERejProtonDEDX;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueScatterKERejClusters   = new TH1D("hTrueScatterKERejClusters", "hTrueScatterKERejClusters;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    // True charge exchange
    TH1D* hTrueChExchKE          = new TH1D("hTrueChExchKE", "hTrueChExchKE;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueChExchKEAsAbs0p   = new TH1D("hTrueChExchKEAsAbs0p", "hTrueChExchKEAsAbs0p;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueChExchKEAsAbsNp   = new TH1D("hTrueChExchKEAsAbsNp", "hTrueChExchKEAsAbsNp;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueChExchKEAsScatter = new TH1D("hTrueChExchKEAsScatter", "hTrueChExchKEAsScatter;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueChExchKERejected  = new TH1D("hTrueChExchKERejected", "hTrueChExchKERejected;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    //////////////////////////
    // Through-going tracks //
    //////////////////////////

    TH1D* hNumTGTracksAbs0p    = new TH1D("hNumTGTracksAbs0p", "hNumTGTracksAbs0p", 10, 0, 10);
    TH1D* hNumTGTracksAbsNp    = new TH1D("hNumTGTracksAbsNp", "hNumTGTracksAbsNp", 10, 0, 10);
    TH1D* hNumTGTracksMuon     = new TH1D("hNumTGTracksMuon", "hNumTGTracksMuon", 10, 0, 10);
    TH1D* hNumTGTracksElectron = new TH1D("hNumTGTracksElectron", "hNumTGTracksElectron", 10, 0, 10);
    TH1D* hNumTGTracksScatter  = new TH1D("hNumTGTracksScatter", "hNumTGTracksScatter", 10, 0, 10);
    TH1D* hNumTGTracksChExch   = new TH1D("hNumTGTracksChExch", "hNumTGTracksChExch", 10, 0, 10);
    TH1D* hNumTGTracksOther    = new TH1D("hNumTGTracksOther", "hNumTGTracksOther", 10, 0, 10);

    TH1D* hNumTGTracksPrimaryMuon     = new TH1D("hNumTGTracksPrimaryMuon", "hNumTGTracksPrimaryMuon", 10, 0, 10);
    TH1D* hNumTGTracksPrimaryPion     = new TH1D("hNumTGTracksPrimaryPion", "hNumTGTracksPrimaryPion", 10, 0, 10);
    TH1D* hNumTGTracksPrimaryElectron = new TH1D("hNumTGTracksPrimaryElectron", "hNumTGTracksPrimaryElectron", 10, 0, 10);

    ////////////////////
    // Reconstruction //
    ////////////////////

    TH1D* hAllSecondaryPions  = new TH1D("hAllSecondaryPions", "hAllSecondaryPions;;", 25, 0, 0.5);
    TH1D* hRecoSecondaryPions = new TH1D("hRecoSecondaryPions", "hRecoSecondaryPions;;", 25, 0, 0.5);

    TH1D* hAllSecondaryProtons  = new TH1D("hAllSecondaryProtons", "hAllSecondaryProtons;;", 25, 0, 0.5);
    TH1D* hRecoSecondaryProtons = new TH1D("hRecoSecondaryProtons", "hRecoSecondaryProtons", 25, 0, 0.5); 

    ///////////////////////////////////////////////////
    // Secondary studies (thresholds, data/MC 0p/Np) //
    ///////////////////////////////////////////////////

    // All histograms below are filled for events reaching the secondary track PID stage

    // Number of events reaching secondary PID (used to normalize MC to data)
    TH1D* hSecStudyNumEvents = new TH1D("hSecStudyNumEvents", "hSecStudyNumEvents", 1, 0, 1);

    // Fine-binned efficiency for true daughters of the primary pion
    TH1D* hEffProtonAll     = new TH1D("hEffProtonAll", ";True KE [MeV];", 60, 0, 300);
    TH1D* hEffProtonReco    = new TH1D("hEffProtonReco", ";True KE [MeV];", 60, 0, 300);
    TH1D* hEffProtonTagChi2 = new TH1D("hEffProtonTagChi2", ";True KE [MeV];", 60, 0, 300);
    TH1D* hEffProtonTagAny  = new TH1D("hEffProtonTagAny", ";True KE [MeV];", 60, 0, 300);

    TH1D* hEffPionAll     = new TH1D("hEffPionAll", ";True KE [MeV];", 30, 0, 300);
    TH1D* hEffPionReco    = new TH1D("hEffPionReco", ";True KE [MeV];", 30, 0, 300);
    TH1D* hEffPionTagChi2 = new TH1D("hEffPionTagChi2", ";True KE [MeV];", 30, 0, 300);
    TH1D* hEffPionTagAny  = new TH1D("hEffPionTagAny", ";True KE [MeV];", 30, 0, 300);

    // Reco (calorimetric) KE of secondary tracks near the vertex, split by true particle
    // Protons and pions are split by whether their true KE is above or below the signal threshold
    std::vector<TString> secTrueNames = {"ProtonAbove", "ProtonBelow", "PionAbove", "PionBelow", "Muon", "EM", "Other"};
    std::vector<TH1D*> hSecRecoKE, hSecRecoKEProtonChi2, hSecRecoKEProtonDEDX, hSecProtonChi2Value, hSecLength;
    std::vector<TH1D*> hSecCosZ, hSecCosZProtonTag, hSecLeadProtonCosZ, hSecLeadProtonRecoKE;
    std::vector<TH1D*> hSecRecoKEPionChi2, hSecRecoKEPionDEDX;
    std::vector<TH1D*> hSecLengthProtonChi2, hSecLengthProtonDEDX, hSecLengthPionChi2, hSecLengthPionDEDX;
    for (const TString& name : secTrueNames) {
        hSecRecoKE.push_back(new TH1D("hSecRecoKE" + name, ";Reco KE [MeV];", 40, 0, 400));
        hSecRecoKEProtonChi2.push_back(new TH1D("hSecRecoKEProtonChi2" + name, ";Reco KE [MeV];", 40, 0, 400));
        hSecRecoKEProtonDEDX.push_back(new TH1D("hSecRecoKEProtonDEDX" + name, ";Reco KE [MeV];", 40, 0, 400));
        hSecProtonChi2Value.push_back(new TH1D("hSecProtonChi2Value" + name, ";Proton #chi^{2};", 50, 0, 10));
        hSecLength.push_back(new TH1D("hSecLength" + name, ";Track length [cm];", 50, 0, 50));
        hSecCosZ.push_back(new TH1D("hSecCosZ" + name, ";cos#theta_{z};", 20, -1, 1));
        hSecCosZProtonTag.push_back(new TH1D("hSecCosZProtonTag" + name, ";cos#theta_{z};", 20, -1, 1));
        hSecLeadProtonCosZ.push_back(new TH1D("hSecLeadProtonCosZ" + name, ";cos#theta_{z};", 20, -1, 1));
        hSecLeadProtonRecoKE.push_back(new TH1D("hSecLeadProtonRecoKE" + name, ";Reco KE [MeV];", 40, 0, 400));
        hSecRecoKEPionChi2.push_back(new TH1D("hSecRecoKEPionChi2" + name, ";Reco KE [MeV];", 40, 0, 400));
        hSecRecoKEPionDEDX.push_back(new TH1D("hSecRecoKEPionDEDX" + name, ";Reco KE [MeV];", 40, 0, 400));
        hSecLengthProtonChi2.push_back(new TH1D("hSecLengthProtonChi2" + name, ";Track length [cm];", 50, 0, 50));
        hSecLengthProtonDEDX.push_back(new TH1D("hSecLengthProtonDEDX" + name, ";Track length [cm];", 50, 0, 50));
        hSecLengthPionChi2.push_back(new TH1D("hSecLengthPionChi2" + name, ";Track length [cm];", 50, 0, 50));
        hSecLengthPionDEDX.push_back(new TH1D("hSecLengthPionDEDX" + name, ";Track length [cm];", 50, 0, 50));
    }

    // Reco KE of secondaries near the vertex in selected events: [selected category][PID tag][containment][true particle]
    std::vector<TH1D*> hSelSecRecoKE[3][7][3];
    for (int cat = 0; cat < 3; ++cat) for (int tag = 0; tag < 7; ++tag) for (int cont = 0; cont < 3; ++cont)
        for (const TString& name : secTrueNames)
            hSelSecRecoKE[cat][tag][cont].push_back(new TH1D(secSelKEName(cat, tag, cont) + name, ";Reco KE [MeV];", 40, 0, 400));
    TH1D* hSelNumEvents = new TH1D("hSelNumEvents", ";Selected category;", 3, 0, 3);
    auto secTrueCategory = [](int trackPDG, double trueKE) {
        if (trackPDG == 2212)                           return (trueKE >= PROTON_ENERGY_LOWER_BOUND) ? 0 : 1;
        if (std::abs(trackPDG) == 211)                  return (trueKE >= PION_SCATTERING_ENERGY_THRESHOLD) ? 2 : 3;
        if (std::abs(trackPDG) == 13)                   return 4;
        if (std::abs(trackPDG) == 11 || trackPDG == 22) return 5;
        return 6;
    };

    // True vs reco KE for secondary tracks near the vertex, by true species
    std::vector<TString> secSpeciesNames = {"Proton", "Pion", "Muon", "EM", "Other"};
    std::vector<TH2D*> hSecTrueVsRecoKE, hSecDEDXvsResR;
    for (const TString& name : secSpeciesNames) {
        hSecTrueVsRecoKE.push_back(new TH2D("hSecTrueVsRecoKE" + name, ";True KE [MeV];Reco calorimetric KE [MeV]", 40, 0, 400, 40, 0, 400));
        hSecDEDXvsResR.push_back(new TH2D("hSecDEDXvsResR" + name, ";Residual range [cm];dE/dx [MeV/cm]", 60, 0, 30, 60, 0, 30));
    }
    auto secSpecies = [](int trackPDG) {
        if (trackPDG == 2212)                           return 0;
        if (std::abs(trackPDG) == 211)                  return 1;
        if (std::abs(trackPDG) == 13)                   return 2;
        if (std::abs(trackPDG) == 11 || trackPDG == 22) return 3;
        return 4;
    };

    // Efficiency vs true angle for true daughter protons above threshold
    TH1D* hEffProtonCosAll     = new TH1D("hEffProtonCosAll", ";True cos#theta_{z};", 20, -1, 1);
    TH1D* hEffProtonCosReco    = new TH1D("hEffProtonCosReco", ";True cos#theta_{z};", 20, -1, 1);
    TH1D* hEffProtonCosTagChi2 = new TH1D("hEffProtonCosTagChi2", ";True cos#theta_{z};", 20, -1, 1);
    TH1D* hEffProtonCosTagAny  = new TH1D("hEffProtonCosTagAny", ";True cos#theta_{z};", 20, -1, 1);

    // Number of proton-tagged secondaries per event
    TH1D* hSecNumProtonTagged = new TH1D("hSecNumProtonTagged", ";Number of proton-tagged tracks;", 5, 0, 5);

    // True KE of the outgoing pion that decided scatter vs absorption, by reco outcome
    std::vector<TString> outcomeNames = {"All", "RecoScatter", "RecoNp", "Reco0pCandidate", "Rejected"};
    std::vector<TH1D*> hDecidingPionKE;
    for (const TString& name : outcomeNames) {
        hDecidingPionKE.push_back(new TH1D("hDecidingPionKE" + name, ";True outgoing #pi^{-} KE [MeV];", 30, 0, 300));
    }

    // True absorption events: leading true proton KE / angle by reco outcome (bin [-10, 0) holds events with no proton)
    std::vector<TH1D*> hLeadingProtonKE, hLeadingProtonCos;
    for (const TString& name : outcomeNames) {
        hLeadingProtonKE.push_back(new TH1D("hLeadingProtonKE" + name, ";True leading proton KE [MeV];", 31, -10, 300));
        hLeadingProtonCos.push_back(new TH1D("hLeadingProtonCos" + name, ";True leading proton cos#theta_{z};", 10, -1, 1));
    }

    // Selected events (for event displays)
    TTree* tSelected = new TTree("SelectedEvents", "SelectedEvents");
    tSelected->SetDirectory(nullptr);
    int selCategory, selRun, selSubrun, selEvent, selBackground; Long64_t selEntry;
    double selWeight, selVertexX, selVertexY, selVertexZ, selKE;
    std::string selFile, selTracks;
    tSelected->Branch("category", &selCategory); // 0 = abs 0p, 1 = abs Np, 2 = scatter
    tSelected->Branch("file", &selFile);
    tSelected->Branch("entry", &selEntry);
    tSelected->Branch("run", &selRun);
    tSelected->Branch("subrun", &selSubrun);
    tSelected->Branch("event", &selEvent);
    tSelected->Branch("background", &selBackground);
    tSelected->Branch("weight", &selWeight);
    tSelected->Branch("vertexX", &selVertexX);
    tSelected->Branch("vertexY", &selVertexY);
    tSelected->Branch("vertexZ", &selVertexZ);
    tSelected->Branch("energyAtVertex", &selKE);
    tSelected->Branch("tracks", &selTracks);
    int selStitched;
    tSelected->Branch("stitched", &selStitched);
    double selTrueVertexX, selTrueVertexY, selTrueVertexZ;
    tSelected->Branch("trueVertexX", &selTrueVertexX);
    tSelected->Branch("trueVertexY", &selTrueVertexY);
    tSelected->Branch("trueVertexZ", &selTrueVertexZ);

    // Events rejected at each selection stage (same branches, plus the stage; see REJECTION_STAGE_NAMES in Helpers.h),
    // capped at MAX_SAVED_REJECTED_PER_STAGE events per stage
    TTree* tRejected = new TTree("RejectedEvents", "RejectedEvents");
    tRejected->SetDirectory(nullptr);
    int selStage;
    tRejected->Branch("stage", &selStage);
    tRejected->Branch("category", &selCategory);
    tRejected->Branch("file", &selFile);
    tRejected->Branch("entry", &selEntry);
    tRejected->Branch("run", &selRun);
    tRejected->Branch("subrun", &selSubrun);
    tRejected->Branch("event", &selEvent);
    tRejected->Branch("background", &selBackground);
    tRejected->Branch("weight", &selWeight);
    tRejected->Branch("vertexX", &selVertexX);
    tRejected->Branch("vertexY", &selVertexY);
    tRejected->Branch("vertexZ", &selVertexZ);
    tRejected->Branch("energyAtVertex", &selKE);
    tRejected->Branch("tracks", &selTracks);
    tRejected->Branch("stitched", &selStitched);
    tRejected->Branch("trueVertexX", &selTrueVertexX);
    tRejected->Branch("trueVertexY", &selTrueVertexY);
    tRejected->Branch("trueVertexZ", &selTrueVertexZ);
    std::vector<int> numSavedRejected(NUM_REJECTION_STAGES + 1, 0);

    // Stitched-primary outcome at the secondary PID stage, and for selected Np events
    TH1D* hSecStitched   = new TH1D("hSecStitched", ";Stitched segment tag;", 5, 0, 5);
    TH1D* hSecStitchedNp = new TH1D("hSecStitchedNp", ";Stitched segment tag;", 5, 0, 5);

    // Containment of secondaries near the vertex (bin 0 = exiting, bin 1 = contained), for all / proton-tagged / pion-tagged tracks
    std::vector<TString> secContainedTags = {"", "ProtonTag", "PionTag"};
    std::vector<std::vector<TH1D*>> hSecContained(secContainedTags.size());
    for (size_t iTag = 0; iTag < secContainedTags.size(); ++iTag) {
        for (const TString& name : secTrueNames) {
            hSecContained[iTag].push_back(new TH1D("hSecContained" + secContainedTags[iTag] + name, ";;", 2, 0, 2));
        }
    }

    // True vs reco KE for secondaries near the vertex, split by containment
    std::vector<TH2D*> hSecTrueVsRecoKEContained, hSecTrueVsRecoKEExiting;
    for (const TString& name : secSpeciesNames) {
        hSecTrueVsRecoKEContained.push_back(new TH2D("hSecTrueVsRecoKEContained" + name, ";True KE [MeV];Reco calorimetric KE [MeV]", 40, 0, 400, 40, 0, 400));
        hSecTrueVsRecoKEExiting.push_back(new TH2D("hSecTrueVsRecoKEExiting" + name, ";True KE [MeV];Reco calorimetric KE [MeV]", 40, 0, 400, 40, 0, 400));
    }

    // Mean dE/dx of secondaries near the vertex, for all tracks and by the PID tag used in the selection
    std::vector<TString> secMeanDEDXTags = {"", "PionChi2", "ProtonChi2", "NoChi2"};
    std::vector<std::vector<TH1D*>> hSecMeanDEDX(secMeanDEDXTags.size());
    for (size_t iTag = 0; iTag < secMeanDEDXTags.size(); ++iTag) {
        for (const TString& name : secTrueNames) {
            hSecMeanDEDX[iTag].push_back(new TH1D("hSecMeanDEDX" + secMeanDEDXTags[iTag] + name, ";Mean dE/dx [MeV/cm];", 40, 0, 10));
        }
    }

    // Length vs opening angle (w.r.t. the incident direction) of secondaries near the vertex
    // Before = vertex at the end of the primary track, After = vertex at the stitching break point (stitched segment included)
    // The Stitched versions only include events where the primary track was stitched
    std::vector<TString> secLenAngleNames = {"Before", "After", "BeforeStitched", "AfterStitched"};
    std::vector<TString> secLenAngleCats  = secTrueNames; secLenAngleCats.push_back("StitchedSegment");
    std::vector<std::vector<TH2D*>> hSecLenAngle(secLenAngleNames.size());
    for (size_t iVtx = 0; iVtx < secLenAngleNames.size(); ++iVtx) {
        for (const TString& name : secLenAngleCats) {
            hSecLenAngle[iVtx].push_back(new TH2D("hSecLenAngle" + secLenAngleNames[iVtx] + name, ";Opening angle [deg];Track length [cm]", 36, 0, 180, 50, 0, 50));
        }
    }

    /////////////////////////////////
    // Mean dE/dx secondary tracks //
    /////////////////////////////////

    TH1D* hMeandEdxSecondaryTracks = new TH1D("hMeandEdxSecondaryTracks", "hMeandEdxSecondaryTracks", 40, 0, 10);
    TH1D* hMeandEdxSecondaryPions  = new TH1D("hMeandEdxSecondaryPions", "hMeandEdxSecondaryPions", 40, 0, 10);
    TH1D* hMeandEdxSecondaryProton = new TH1D("hMeandEdxSecondaryProton", "hMeandEdxSecondaryProton", 40, 0, 10);
    TH1D* hMeandEdxSecondaryOther  = new TH1D("hMeandEdxSecondaryOther", "hMeandEdxSecondaryOther", 40, 0, 10);

    ///////////////////////////
    // Track pitch and dE/dx //
    ///////////////////////////

    TH1D* hTrackPitch         = new TH1D("hTrackPitch", "hTrackPitch", 40, 0.2, 0.8);
    TH1D* hTrackPitchPion     = new TH1D("hTrackPitchPion", "hTrackPitchPion", 40, 0.2, 0.8);
    TH1D* hTrackPitchMuon     = new TH1D("hTrackPitchMuon", "hTrackPitchMuon", 40, 0.2, 0.8);
    TH1D* hTrackPitchElectron = new TH1D("hTrackPitchElectron", "hTrackPitchElectron", 40, 0.2, 0.8);

    TH1D* hTrackdEdx         = new TH1D("hTrackdEdx", "hTrackdEdx", 48, 0, 6);
    TH1D* hTrackdEdxPion     = new TH1D("hTrackdEdxPion", "hTrackdEdxPion", 48, 0, 6);
    TH1D* hTrackdEdxMuon     = new TH1D("hTrackdEdxMuon", "hTrackdEdxMuon", 48, 0, 6);
    TH1D* hTrackdEdxElectron = new TH1D("hTrackdEdxElectron", "hTrackdEdxElectron", 48, 0, 6);

    //////////////////////////////
    // Small tracks in cylinder //
    //////////////////////////////

    TH1D* hSmallTrksInCylinder          = new TH1D("hSmallTrksInCylinder", "hSmallTrksInCylinder", 10, 0, 10);
    TH1D* hSmallTrksInCylinderPions     = new TH1D("hSmallTrksInCylinderPions", "hSmallTrksInCylinderPions", 10, 0, 10);
    TH1D* hSmallTrksInCylinderMuons     = new TH1D("hSmallTrksInCylinderMuons", "hSmallTrksInCylinderMuons", 10, 0, 10);
    TH1D* hSmallTrksInCylinderElectrons = new TH1D("hSmallTrksInCylinderElectrons", "hSmallTrksInCylinderElectrons", 10, 0, 10);

    ////////////////////////////////
    // Study unreconstructed hits //
    ////////////////////////////////

    TH1D* hNegativeTimePrimaryHits = new TH1D("hNegativeTimePrimaryHits", "hNegativeTimePrimaryHits", 30, -20, 10);
    TH1D* hTimePrimaryHits         = new TH1D("hTimePrimaryHits", "hTimePrimaryHits", 60, -20, 300);

    TH1D* hUnRecoHitsInductionAbs0p    = new TH1D("hUnRecoHitsInductionAbs0p", "hUnRecoHitsInductionAbs0p", 25, 0, 50);
    TH1D* hUnRecoHitsInductionAbsNp    = new TH1D("hUnRecoHitsInductionAbsNp", "hUnRecoHitsInductionAbsNp", 25, 0, 50);
    TH1D* hUnRecoHitsInductionMuon     = new TH1D("hUnRecoHitsInductionMuon", "hUnRecoHitsInductionMuon", 25, 0, 50);
    TH1D* hUnRecoHitsInductionElectron = new TH1D("hUnRecoHitsInductionElectron", "hUnRecoHitsInductionElectron", 25, 0, 50);
    TH1D* hUnRecoHitsInductionScatter  = new TH1D("hUnRecoHitsInductionScatter", "hUnRecoHitsInductionScatter", 25, 0, 50);
    TH1D* hUnRecoHitsInductionChExch   = new TH1D("hUnRecoHitsInductionChExch", "hUnRecoHitsInductionChExch", 25, 0, 50);
    TH1D* hUnRecoHitsInductionOther    = new TH1D("hUnRecoHitsInductionOther", "hUnRecoHitsInductionOther", 25, 0, 50);

    TH1D* hUnRecoHitsCollectionAbs0p    = new TH1D("hUnRecoHitsCollectionAbs0p", "hUnRecoHitsCollectionAbs0p", 25, 0, 50);
    TH1D* hUnRecoHitsCollectionAbsNp    = new TH1D("hUnRecoHitsCollectionAbsNp", "hUnRecoHitsCollectionAbsNp", 25, 0, 50);
    TH1D* hUnRecoHitsCollectionMuon     = new TH1D("hUnRecoHitsCollectionMuon", "hUnRecoHitsCollectionMuon", 25, 0, 50);
    TH1D* hUnRecoHitsCollectionElectron = new TH1D("hUnRecoHitsCollectionElectron", "hUnRecoHitsCollectionElectron", 25, 0, 50);
    TH1D* hUnRecoHitsCollectionScatter  = new TH1D("hUnRecoHitsCollectionScatter", "hUnRecoHitsCollectionScatter", 25, 0, 50);
    TH1D* hUnRecoHitsCollectionChExch   = new TH1D("hUnRecoHitsCollectionChExch", "hUnRecoHitsCollectionChExch", 25, 0, 50);
    TH1D* hUnRecoHitsCollectionOther    = new TH1D("hUnRecoHitsCollectionOther", "hUnRecoHitsCollectionOther", 25, 0, 50);

    TH1D* hHitClusterInductionSizesAbs0p    = new TH1D("hHitClusterInductionSizesAbs0p", "hHitClusterInductionSizesAbs0p;;", 20, 0, 20);
    TH1D* hHitClusterInductionSizesAbsNp    = new TH1D("hHitClusterInductionSizesAbsNp", "hHitClusterInductionSizesAbsNp;;", 20, 0, 20);
    TH1D* hHitClusterInductionSizesMuon     = new TH1D("hHitClusterInductionSizesMuon", "hHitClusterInductionSizesMuon;;", 20, 0, 20);
    TH1D* hHitClusterInductionSizesElectron = new TH1D("hHitClusterInductionSizesElectron", "hHitClusterInductionSizesElectron;;", 20, 0, 20);
    TH1D* hHitClusterInductionSizesScatter  = new TH1D("hHitClusterInductionSizesScatter", "hHitClusterInductionSizesScatter;;", 20, 0, 20);
    TH1D* hHitClusterInductionSizesChExch   = new TH1D("hHitClusterInductionSizesChExch", "hHitClusterInductionSizesChExch;;", 20, 0, 20);
    TH1D* hHitClusterInductionSizesOther    = new TH1D("hHitClusterInductionSizesOther", "hHitClusterInductionSizesOther;;", 20, 0, 20);

    TH1D* hHitClusterCollectionSizesAbs0p    = new TH1D("hHitClusterCollectionSizesAbs0p", "hHitClusterCollectionSizesAbs0p;;", 20, 0, 20);
    TH1D* hHitClusterCollectionSizesAbsNp    = new TH1D("hHitClusterCollectionSizesAbsNp", "hHitClusterCollectionSizesAbsNp;;", 20, 0, 20);
    TH1D* hHitClusterCollectionSizesMuon     = new TH1D("hHitClusterCollectionSizesMuon", "hHitClusterCollectionSizesMuon;;", 20, 0, 20);
    TH1D* hHitClusterCollectionSizesElectron = new TH1D("hHitClusterCollectionSizesElectron", "hHitClusterCollectionSizesElectron;;", 20, 0, 20);
    TH1D* hHitClusterCollectionSizesScatter  = new TH1D("hHitClusterCollectionSizesScatter", "hHitClusterCollectionSizesScatter;;", 20, 0, 20);
    TH1D* hHitClusterCollectionSizesChExch   = new TH1D("hHitClusterCollectionSizesChExch", "hHitClusterCollectionSizesChExch;;", 20, 0, 20);
    TH1D* hHitClusterCollectionSizesOther    = new TH1D("hHitClusterCollectionSizesOther", "hHitClusterCollectionSizesOther;;", 20, 0, 20);

    TH1D* hLargestHitClusterInductionAbs0p    = new TH1D("hLargestHitClusterInductionAbs0p", "hLargestHitClusterInductionAbs0p;;", 40, 0, 20);
    TH1D* hLargestHitClusterInductionAbsNp    = new TH1D("hLargestHitClusterInductionAbsNp", "hLargestHitClusterInductionAbsNp;;", 40, 0, 20);
    TH1D* hLargestHitClusterInductionMuon     = new TH1D("hLargestHitClusterInductionMuon", "hLargestHitClusterInductionMuon;;", 40, 0, 20);
    TH1D* hLargestHitClusterInductionElectron = new TH1D("hLargestHitClusterInductionElectron", "hLargestHitClusterInductionElectron;;", 40, 0, 20);
    TH1D* hLargestHitClusterInductionScatter  = new TH1D("hLargestHitClusterInductionScatter", "hLargestHitClusterInductionScatter;;", 40, 0, 20);
    TH1D* hLargestHitClusterInductionChExch   = new TH1D("hLargestHitClusterInductionChExch", "hLargestHitClusterInductionChExch;;", 40, 0, 20);
    TH1D* hLargestHitClusterInductionOther    = new TH1D("hLargestHitClusterInductionOther", "hLargestHitClusterInductionOther;;", 40, 0, 20);

    TH1D* hLargestHitClusterCollectionAbs0p    = new TH1D("hLargestHitClusterCollectionAbs0p", "hLargestHitClusterCollectionAbs0p;;", 40, 0, 20);
    TH1D* hLargestHitClusterCollectionAbsNp    = new TH1D("hLargestHitClusterCollectionAbsNp", "hLargestHitClusterCollectionAbsNp;;", 40, 0, 20);
    TH1D* hLargestHitClusterCollectionMuon     = new TH1D("hLargestHitClusterCollectionMuon", "hLargestHitClusterCollectionMuon;;", 40, 0, 20);
    TH1D* hLargestHitClusterCollectionElectron = new TH1D("hLargestHitClusterCollectionElectron", "hLargestHitClusterCollectionElectron;;", 40, 0, 20);
    TH1D* hLargestHitClusterCollectionScatter  = new TH1D("hLargestHitClusterCollectionScatter", "hLargestHitClusterCollectionScatter;;", 40, 0, 20);
    TH1D* hLargestHitClusterCollectionChExch   = new TH1D("hLargestHitClusterCollectionChExch", "hLargestHitClusterCollectionChExch;;", 40, 0, 20);
    TH1D* hLargestHitClusterCollectionOther    = new TH1D("hLargestHitClusterCollectionOther", "hLargestHitClusterCollectionOther;;", 40, 0, 20);

    TH1D* hNumClustersInductionAbs0p    = new TH1D("hNumClustersInductionAbs0p", "hNumClustersInductionAbs0p;;", 10, 0, 10);
    TH1D* hNumClustersInductionAbsNp    = new TH1D("hNumClustersInductionAbsNp", "hNumClustersInductionAbsNp;;", 10, 0, 10);
    TH1D* hNumClustersInductionMuon     = new TH1D("hNumClustersInductionMuon", "hNumClustersInductionMuon;;", 10, 0, 10);
    TH1D* hNumClustersInductionElectron = new TH1D("hNumClustersInductionElectron", "hNumClustersInductionElectron;;", 10, 0, 10);
    TH1D* hNumClustersInductionScatter  = new TH1D("hNumClustersInductionScatter", "hNumClustersInductionScatter;;", 10, 0, 10);
    TH1D* hNumClustersInductionChExch   = new TH1D("hNumClustersInductionChExch", "hNumClustersInductionChExch;;", 10, 0, 10);
    TH1D* hNumClustersInductionOther    = new TH1D("hNumClustersInductionOther", "hNumClustersInductionOther;;", 10, 0, 10);

    TH1D* hNumClustersCollectionAbs0p    = new TH1D("hNumClustersCollectionAbs0p", "hNumClustersCollectionAbs0p;;", 10, 0, 10);
    TH1D* hNumClustersCollectionAbsNp    = new TH1D("hNumClustersCollectionAbsNp", "hNumClustersCollectionAbsNp;;", 10, 0, 10);
    TH1D* hNumClustersCollectionMuon     = new TH1D("hNumClustersCollectionMuon", "hNumClustersCollectionMuon;;", 10, 0, 10);
    TH1D* hNumClustersCollectionElectron = new TH1D("hNumClustersCollectionElectron", "hNumClustersCollectionElectron;;", 10, 0, 10);
    TH1D* hNumClustersCollectionScatter  = new TH1D("hNumClustersCollectionScatter", "hNumClustersCollectionScatter;;", 10, 0, 10);
    TH1D* hNumClustersCollectionChExch   = new TH1D("hNumClustersCollectionChExch", "hNumClustersCollectionChExch;;", 10, 0, 10);
    TH1D* hNumClustersCollectionOther    = new TH1D("hNumClustersCollectionOther", "hNumClustersCollectionOther;;", 10, 0, 10);

    TH1D* hLargeHitClusterInductionAbs0p    = new TH1D("hLargeHitClusterInductionAbs0p", "hLargeHitClusterInductionAbs0p;;", 5, 0, 5);
    TH1D* hLargeHitClusterInductionAbsNp    = new TH1D("hLargeHitClusterInductionAbsNp", "hLargeHitClusterInductionAbsNp;;", 5, 0, 5);
    TH1D* hLargeHitClusterInductionMuon     = new TH1D("hLargeHitClusterInductionMuon", "hLargeHitClusterInductionMuon;;", 5, 0, 5);
    TH1D* hLargeHitClusterInductionElectron = new TH1D("hLargeHitClusterInductionElectron", "hLargeHitClusterInductionElectron;;", 5, 0, 5);
    TH1D* hLargeHitClusterInductionScatter  = new TH1D("hLargeHitClusterInductionScatter", "hLargeHitClusterInductionScatter;;", 5, 0, 5);
    TH1D* hLargeHitClusterInductionChExch   = new TH1D("hLargeHitClusterInductionChExch", "hLargeHitClusterInductionChExch;;", 5, 0, 5);
    TH1D* hLargeHitClusterInductionOther    = new TH1D("hLargeHitClusterInductionOther", "hLargeHitClusterInductionOther;;", 5, 0, 5);

    TH1D* hLargeHitClusterCollectionAbs0p    = new TH1D("hLargeHitClusterCollectionAbs0p", "hLargeHitClusterCollectionAbs0p;;", 5, 0, 5);
    TH1D* hLargeHitClusterCollectionAbsNp    = new TH1D("hLargeHitClusterCollectionAbsNp", "hLargeHitClusterCollectionAbsNp;;", 5, 0, 5);
    TH1D* hLargeHitClusterCollectionMuon     = new TH1D("hLargeHitClusterCollectionMuon", "hLargeHitClusterCollectionMuon;;", 5, 0, 5);
    TH1D* hLargeHitClusterCollectionElectron = new TH1D("hLargeHitClusterCollectionElectron", "hLargeHitClusterCollectionElectron;;", 5, 0, 5);
    TH1D* hLargeHitClusterCollectionScatter  = new TH1D("hLargeHitClusterCollectionScatter", "hLargeHitClusterCollectionScatter;;", 5, 0, 5);
    TH1D* hLargeHitClusterCollectionChExch   = new TH1D("hLargeHitClusterCollectionChExch", "hLargeHitClusterCollectionChExch;;", 5, 0, 5);
    TH1D* hLargeHitClusterCollectionOther    = new TH1D("hLargeHitClusterCollectionOther", "hLargeHitClusterCollectionOther;;", 5, 0, 5);

    //////////////
    // Matrices //
    //////////////

    std::vector<TH1D*> TotalEventsHistos = {
        hTrueAbs0pKE, hTrueAbsNpKE, hTrueScatterKE
    };

    std::vector<std::vector<std::vector<TH1D*>>> TrueRecoAsByBin = {
        TrueAbs0pAsByBin, TrueAbsNpAsByBin, TrueScatterAsByBin
    };

    ///////////////////////////////////
    // Data-MC comparison histograms //
    ///////////////////////////////////

    TH1D* hMCValidFrontFaceKE         = new TH1D("hMCValidFrontFaceKE", "hMCValidFrontFaceKE;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hMCValidFrontFaceKEPion     = new TH1D("hMCValidFrontFaceKEPion", "hMCValidFrontFaceKEPion;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hMCValidFrontFaceKEMuon     = new TH1D("hMCValidFrontFaceKEMuon", "hMCValidFrontFaceKEMuon;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());
    TH1D* hMCValidFrontFaceKEElectron = new TH1D("hMCValidFrontFaceKEElectron", "hMCValidFrontFaceKEElectron;;", NUM_BINS_KE_FINE, ARRAY_KE_FINE_BINS.data());

    TH1D* hMCNumWC2TPCMatch = new TH1D("hMCNumWC2TPCMatch", "hMCNumWC2TPCMatch", 10, 0, 10);

    TH1D* hMCNumTracksInCylinder    = new TH1D("hMCNumTracksInCylinder", "hMCNumTracksInCylinder", 10, 0, 10);
    TH1D* hMCNumTracksInCylinder0TG = new TH1D("hMCNumTracksInCylinder0TG", "hMCNumTracksInCylinder0TG", 10, 0, 10);
    TH1D* hMCNumTracksInCylinder1TG = new TH1D("hMCNumTracksInCylinder1TG", "hMCNumTracksInCylinder1TG", 10, 0, 10);
    TH1D* hMCNumTracksInCylinder2TG = new TH1D("hMCNumTracksInCylinder2TG", "hMCNumTracksInCylinder2TG", 10, 0, 10);
    TH1D* hMCNumTracksInCylinderNTG = new TH1D("hMCNumTracksInCylinderNTG", "hMCNumTracksInCylinderNTG", 10, 0, 10);

    TH1D* hMCNumSmallTracksInCylinder    = new TH1D("hMCNumSmallTracksInCylinder", "hMCNumSmallTracksInCylinder", 10, 0, 10);
    TH1D* hMCNumSmallTracksInCylinder0TG = new TH1D("hMCNumSmallTracksInCylinder0TG", "hMCNumSmallTracksInCylinder0TG", 10, 0, 10);
    TH1D* hMCNumSmallTracksInCylinder1TG = new TH1D("hMCNumSmallTracksInCylinder1TG", "hMCNumSmallTracksInCylinder1TG", 10, 0, 10);
    TH1D* hMCNumSmallTracksInCylinder2TG = new TH1D("hMCNumSmallTracksInCylinder2TG", "hMCNumSmallTracksInCylinder2TG", 10, 0, 10);
    TH1D* hMCNumSmallTracksInCylinderNTG = new TH1D("hMCNumSmallTracksInCylinderNTG", "hMCNumSmallTracksInCylinderNTG", 10, 0, 10);

    TH1D* hMCTGSmallTracks    = new TH1D("hMCTGSmallTracks", "hMCTGSmallTracks;;", 10, 0, 10);
    TH1D* hMCTGSmallTracks0TG = new TH1D("hMCTGSmallTracks0TG", "hMCTGSmallTracks0TG;;", 10, 0, 10);
    TH1D* hMCTGSmallTracks1TG = new TH1D("hMCTGSmallTracks1TG", "hMCTGSmallTracks1TG;;", 10, 0, 10);
    TH1D* hMCTGSmallTracks2TG = new TH1D("hMCTGSmallTracks2TG", "hMCTGSmallTracks2TG;;", 10, 0, 10);
    TH1D* hMCTGSmallTracksNTG = new TH1D("hMCTGSmallTracksNTG", "hMCTGSmallTracksNTG;;", 10, 0, 10);

    TH1D* hMCTGTrackLengths         = new TH1D("hMCTGTrackLengths", "hMCTGTrackLengths;;", 25, 0, 50);
    TH1D* hMCTracksNearVertex       = new TH1D("hMCTracksNearVertex", "hMCTracksNearVertex;;", 10, 0, 10);
    TH1D* hMCTrackLengthsNearVertex = new TH1D("hMCTrackLengthsNearVertex", "hMCTrackLengthsNearVertex;;", 50, 0, 100);
    TH1D* hMCNumTGTracks            = new TH1D("hMCNumTGTracks", "hMCNumTGTracks;;", 10, 0, 10);

    TH2D* hMCSmallVsTGTracks          = new TH2D("hMCSmallVsTGTracks", "MCSmallVsTGTracks;Small Tracks;TG Tracks", 15, 0, 15, 15, 0, 15);
    TH2D* hMCTGNumSmallTracksVsThresh = new TH2D("hMCTGNumSmallTracksVsThresh", "MCTGNumSmallTracksVsThresh;Small Track Length Threshold (cm);Num Small Tracks", 10, 0, 40, 15, 0, 15);

    TH1D* hMCTGUnreconstructedHitsInduction    = new TH1D("hMCTGUnreconstructedHitsInduction", "hMCTGUnreconstructedHitsInduction;;", 30, 0, 30);
    TH1D* hMCTGUnreconstructedHitsInduction0TG = new TH1D("hMCTGUnreconstructedHitsInduction0TG", "hMCTGUnreconstructedHitsInduction0TG;;", 30, 0, 30);
    TH1D* hMCTGUnreconstructedHitsInduction1TG = new TH1D("hMCTGUnreconstructedHitsInduction1TG", "hMCTGUnreconstructedHitsInduction1TG;;", 30, 0, 30);
    TH1D* hMCTGUnreconstructedHitsInduction2TG = new TH1D("hMCTGUnreconstructedHitsInduction2TG", "hMCTGUnreconstructedHitsInduction2TG;;", 30, 0, 30);
    TH1D* hMCTGUnreconstructedHitsInductionNTG = new TH1D("hMCTGUnreconstructedHitsInductionNTG", "hMCTGUnreconstructedHitsInductionNTG;;", 30, 0, 30);

    TH1D* hMCTGUnreconstructedHitsCollection    = new TH1D("hMCTGUnreconstructedHitsCollection", "hMCTGUnreconstructedHitsCollection;;", 30, 0, 30);
    TH1D* hMCTGUnreconstructedHitsCollection0TG = new TH1D("hMCTGUnreconstructedHitsCollection0TG", "hMCTGUnreconstructedHitsCollection0TG;;", 30, 0, 30);
    TH1D* hMCTGUnreconstructedHitsCollection1TG = new TH1D("hMCTGUnreconstructedHitsCollection1TG", "hMCTGUnreconstructedHitsCollection1TG;;", 30, 0, 30);
    TH1D* hMCTGUnreconstructedHitsCollection2TG = new TH1D("hMCTGUnreconstructedHitsCollection2TG", "hMCTGUnreconstructedHitsCollection2TG;;", 30, 0, 30);
    TH1D* hMCTGUnreconstructedHitsCollectionNTG = new TH1D("hMCTGUnreconstructedHitsCollectionNTG", "hMCTGUnreconstructedHitsCollectionNTG;;", 30, 0, 30);

    TH1D* hMCTGLargestClusterInduction    = new TH1D("hMCTGLargestClusterInduction", "hMCTGLargestClusterInduction;;", 40, 0, 20);
    TH1D* hMCTGLargestClusterInduction0TG = new TH1D("hMCTGLargestClusterInduction0TG", "hMCTGLargestClusterInduction0TG;;", 40, 0, 20);
    TH1D* hMCTGLargestClusterInduction1TG = new TH1D("hMCTGLargestClusterInduction1TG", "hMCTGLargestClusterInduction1TG;;", 40, 0, 20);
    TH1D* hMCTGLargestClusterInduction2TG = new TH1D("hMCTGLargestClusterInduction2TG", "hMCTGLargestClusterInduction2TG;;", 40, 0, 20);
    TH1D* hMCTGLargestClusterInductionNTG = new TH1D("hMCTGLargestClusterInductionNTG", "hMCTGLargestClusterInductionNTG;;", 40, 0, 20);

    TH1D* hMCTGLargestClusterCollection    = new TH1D("hMCTGLargestClusterCollection", "hMCTGLargestClusterCollection;;", 40, 0, 20);
    TH1D* hMCTGLargestClusterCollection0TG = new TH1D("hMCTGLargestClusterCollection0TG", "hMCTGLargestClusterCollection0TG;;", 40, 0, 20);
    TH1D* hMCTGLargestClusterCollection1TG = new TH1D("hMCTGLargestClusterCollection1TG", "hMCTGLargestClusterCollection1TG;;", 40, 0, 20);
    TH1D* hMCTGLargestClusterCollection2TG = new TH1D("hMCTGLargestClusterCollection2TG", "hMCTGLargestClusterCollection2TG;;", 40, 0, 20);
    TH1D* hMCTGLargestClusterCollectionNTG = new TH1D("hMCTGLargestClusterCollectionNTG", "hMCTGLargestClusterCollectionNTG;;", 40, 0, 20);

    TH1D* hMCTGNumLargeClustersInduction    = new TH1D("hMCTGNumLargeClustersInduction", "hMCTGNumLargeClustersInduction;;", 5, 0, 5);
    TH1D* hMCTGNumLargeClustersInduction0TG = new TH1D("hMCTGNumLargeClustersInduction0TG", "hMCTGNumLargeClustersInduction0TG;;", 5, 0, 5);
    TH1D* hMCTGNumLargeClustersInduction1TG = new TH1D("hMCTGNumLargeClustersInduction1TG", "hMCTGNumLargeClustersInduction1TG;;", 5, 0, 5);
    TH1D* hMCTGNumLargeClustersInduction2TG = new TH1D("hMCTGNumLargeClustersInduction2TG", "hMCTGNumLargeClustersInduction2TG;;", 5, 0, 5);
    TH1D* hMCTGNumLargeClustersInductionNTG = new TH1D("hMCTGNumLargeClustersInductionNTG", "hMCTGNumLargeClustersInductionNTG;;", 5, 0, 5);

    TH1D* hMCTGNumLargeClustersCollection    = new TH1D("hMCTGNumLargeClustersCollection", "hMCTGNumLargeClustersCollection;;", 5, 0, 5);
    TH1D* hMCTGNumLargeClustersCollection0TG = new TH1D("hMCTGNumLargeClustersCollection0TG", "hMCTGNumLargeClustersCollection0TG;;", 5, 0, 5);
    TH1D* hMCTGNumLargeClustersCollection1TG = new TH1D("hMCTGNumLargeClustersCollection1TG", "hMCTGNumLargeClustersCollection1TG;;", 5, 0, 5);
    TH1D* hMCTGNumLargeClustersCollection2TG = new TH1D("hMCTGNumLargeClustersCollection2TG", "hMCTGNumLargeClustersCollection2TG;;", 5, 0, 5);
    TH1D* hMCTGNumLargeClustersCollectionNTG = new TH1D("hMCTGNumLargeClustersCollectionNTG", "hMCTGNumLargeClustersCollectionNTG;;", 5, 0, 5);

    TH1D* hMCTGNumClustersInduction    = new TH1D("hMCTGNumClustersInduction", "hMCTGNumClustersInduction;;", 10, 0, 10);
    TH1D* hMCTGNumClustersInduction0TG = new TH1D("hMCTGNumClustersInduction0TG", "hMCTGNumClustersInduction0TG;;", 10, 0, 10);
    TH1D* hMCTGNumClustersInduction1TG = new TH1D("hMCTGNumClustersInduction1TG", "hMCTGNumClustersInduction1TG;;", 10, 0, 10);
    TH1D* hMCTGNumClustersInduction2TG = new TH1D("hMCTGNumClustersInduction2TG", "hMCTGNumClustersInduction2TG;;", 10, 0, 10);
    TH1D* hMCTGNumClustersInductionNTG = new TH1D("hMCTGNumClustersInductionNTG", "hMCTGNumClustersInductionNTG;;", 10, 0, 10);

    TH1D* hMCTGNumClustersCollection    = new TH1D("hMCTGNumClustersCollection", "hMCTGNumClustersCollection;;", 10, 0, 10);
    TH1D* hMCTGNumClustersCollection0TG = new TH1D("hMCTGNumClustersCollection0TG", "hMCTGNumClustersCollection0TG;;", 10, 0, 10);
    TH1D* hMCTGNumClustersCollection1TG = new TH1D("hMCTGNumClustersCollection1TG", "hMCTGNumClustersCollection1TG;;", 10, 0, 10);
    TH1D* hMCTGNumClustersCollection2TG = new TH1D("hMCTGNumClustersCollection2TG", "hMCTGNumClustersCollection2TG;;", 10, 0, 10);
    TH1D* hMCTGNumClustersCollectionNTG = new TH1D("hMCTGNumClustersCollectionNTG", "hMCTGNumClustersCollectionNTG;;", 10, 0, 10);

    TH1D* hMCTGClusterSizesInduction    = new TH1D("hMCTGClusterSizesInduction", "hMCTGClusterSizesInduction;;", 15, 0, 30);
    TH1D* hMCTGClusterSizesInduction0TG = new TH1D("hMCTGClusterSizesInduction0TG", "hMCTGClusterSizesInduction0TG;;", 15, 0, 30);
    TH1D* hMCTGClusterSizesInduction1TG = new TH1D("hMCTGClusterSizesInduction1TG", "hMCTGClusterSizesInduction1TG;;", 15, 0, 30);
    TH1D* hMCTGClusterSizesInduction2TG = new TH1D("hMCTGClusterSizesInduction2TG", "hMCTGClusterSizesInduction2TG;;", 15, 0, 30);
    TH1D* hMCTGClusterSizesInductionNTG = new TH1D("hMCTGClusterSizesInductionNTG", "hMCTGClusterSizesInductionNTG;;", 15, 0, 30);

    TH1D* hMCTGClusterSizesCollection    = new TH1D("hMCTGClusterSizesCollection", "hMCTGClusterSizesCollection;;", 15, 0, 30);
    TH1D* hMCTGClusterSizesCollection0TG = new TH1D("hMCTGClusterSizesCollection0TG", "hMCTGClusterSizesCollection0TG;;", 15, 0, 30);
    TH1D* hMCTGClusterSizesCollection1TG = new TH1D("hMCTGClusterSizesCollection1TG", "hMCTGClusterSizesCollection1TG;;", 15, 0, 30);
    TH1D* hMCTGClusterSizesCollection2TG = new TH1D("hMCTGClusterSizesCollection2TG", "hMCTGClusterSizesCollection2TG;;", 15, 0, 30);
    TH1D* hMCTGClusterSizesCollectionNTG = new TH1D("hMCTGClusterSizesCollectionNTG", "hMCTGClusterSizesCollectionNTG;;", 15, 0, 30);

    // Data-MC comparisons for secondary particle kinematics to validate unfolding
    TH1D* hMCNumCandidateProtons    = new TH1D("hMCNumCandidateProtons", "hMCNumCandidateProtons;;", 10, 0, 10);
    TH1D* hMCLengthCandidateProtons = new TH1D("hMCLengthCandidateProtons", "hMCLengthCandidateProtons;;", 40, 0, 80);

    ///////////////////////////////////
    // Distribution of primary track //
    ///////////////////////////////////

    TH2D* hMCPrimaryTrackPosition = new TH2D(
        "hMCPrimaryTrackPosition", "MCPrimaryTrackPosition;x-position;y-position",
        20, minX, maxX,
        20, minY, maxY
    );

    ////////////////
    // Muon types //
    ////////////////

    TH1D* hTrueMuonTypes = new TH1D("hTrueMuonTypes", "hTrueMuonTypes", 4, 0, 4);

    //////////////////////
    // Loop over events //
    //////////////////////

    int scatteringsModified = 0;

    int numEventsPrimaryReco  = 0;
    int numEventsNoCollection = 0;
    int numEventsNoInduction  = 0;
    int numEventsNoEither     = 0;

    int numEventsPrimaryHitNegativeTime = 0;

    // Keep track of event counts for stat estimations
    int eventCount0TG = 0;
    int eventCount1TG = 0;
    int eventCount2TG = 0;

    bool verbose = false;

    Long64_t i = 0;
    while (true) {
	if (i % 1000 == 0) {    std::cout << "Processed " << i << " events" << std::endl;}
        if (SKIP_INDICES.count(i)) { i++; continue; }
        if (Chain->GetEntry(i++) <= 0) break;

        // Make script go faster
        // if (i > USE_NUM_EVENTS) break;

        // Reset variables
        if (verbose) std::cout << std::endl;
        if (verbose) std::cout << "=================================" << std::endl;
        if (verbose) std::cout << "Got tree entry: " << i << std::endl;
        EventVariables ev;
        if (verbose) std::cout << "Variables reset" << std::endl;
        if (verbose) std::cout << "=================================" << std::endl;

        //////////////////////////////////////
        // Construct variables I care about //
        //////////////////////////////////////

        // Load track information
        if (verbose) std::cout << std::endl;
        if (verbose) std::cout << "=================================" << std::endl;
        if (verbose) std::cout << "Event: " << event << std::endl;
        if (verbose) std::cout << "Geant4 list size: " << geant_list_size << std::endl;
        if (verbose) std::cout << "Number of primaries: " << no_primaries << std::endl;
        
        // First, we just want to grab WC to TPC match
        int primaryTrackIdx = -1;
        for (size_t trk_idx = 0; trk_idx < std::min(ntracks_reco, kMaxTrack); ++trk_idx) {
            if (trkWCtoTPCMatch[trk_idx] == 1) {
                // Grab position information
                ev.WC2TPCPrimaryBeginX = trkvtxx[trk_idx];
                ev.WC2TPCPrimaryBeginY = trkvtxy[trk_idx];
                ev.WC2TPCPrimaryBeginZ = trkvtxz[trk_idx];
                ev.WC2TPCPrimaryEndX   = trkendx[trk_idx];
                ev.WC2TPCPrimaryEndY   = trkendy[trk_idx];
                ev.WC2TPCPrimaryEndZ   = trkendz[trk_idx];

                if (verbose) std::cout << "Begin: " << ev.WC2TPCPrimaryBeginX << " " << ev.WC2TPCPrimaryBeginY << " " << ev.WC2TPCPrimaryBeginZ << std::endl;
                if (verbose) std::cout << "End:   " << ev.WC2TPCPrimaryEndX << " " << ev.WC2TPCPrimaryEndY << " " << ev.WC2TPCPrimaryEndZ << std::endl;

                // Grab calorimetry information (in collection plane)
                int npts_dedx = std::min(ntrkcalopts[trk_idx][1], kMaxTrackHits);
                ev.wcMatchResR.assign(trkrr[trk_idx][1], trkrr[trk_idx][1] + npts_dedx);
                ev.wcMatchDEDX.assign(trkdedx[trk_idx][1], trkdedx[trk_idx][1] + npts_dedx);
                ev.wcMatchPitch.assign(trkpitch[trk_idx][1], trkpitch[trk_idx][1] + npts_dedx);

                for (size_t dep_idx = 0; dep_idx < std::min(ntrkcalopts[trk_idx][1], kMaxTrackHits); ++dep_idx) {
                    ev.wcMatchEDep.push_back(trkdedx[trk_idx][1][dep_idx] * trkpitch[trk_idx][1][dep_idx]);
                    ev.wcMatchXPos.push_back(trkxyz[trk_idx][1][dep_idx][0]);
                    ev.wcMatchYPos.push_back(trkxyz[trk_idx][1][dep_idx][1]);
                    ev.wcMatchZPos.push_back(trkxyz[trk_idx][1][dep_idx][2]);
                }

                // Get location information
                int npts_wc2tpc = std::min(nTrajPoint[trk_idx], kMaxTrajHits);
                ev.WC2TPCLocationsX.assign(trjPt_X[trk_idx], trjPt_X[trk_idx] + npts_wc2tpc);
                ev.WC2TPCLocationsY.assign(trjPt_Y[trk_idx], trjPt_Y[trk_idx] + npts_wc2tpc);
                ev.WC2TPCLocationsZ.assign(trjPt_Z[trk_idx], trjPt_Z[trk_idx] + npts_wc2tpc);

                if (verbose) std::cout << nTrajPoint[trk_idx] << "  " << kMaxTrajHits << std::endl;
                if (verbose) std::cout << "(loc.) Begin: " << ev.WC2TPCLocationsX[0] << " " << ev.WC2TPCLocationsY[0] << " " << ev.WC2TPCLocationsZ[0] << std::endl;
                if (verbose) std::cout << "(loc.) End:   " << ev.WC2TPCLocationsX[npts_wc2tpc - 1] << " " << ev.WC2TPCLocationsY[npts_wc2tpc - 1] << " " << ev.WC2TPCLocationsZ[npts_wc2tpc - 1] << std::endl;

                // Set flag and index
                primaryTrackIdx = trk_idx;
                ev.WC2TPCMatch     = true;
                ev.WC2TPCsize++;
            }
        }
        if (verbose) std::cout << "Found WC2TPC match: " << ev.WC2TPCMatch  << std::endl;

        // Copy vertex and end for all tracks
        int npts_trk = std::min(ntracks_reco, kMaxTrack);
        ev.recoEndX.assign(trkendx,  trkendx  + npts_trk);
        ev.recoEndY.assign(trkendy,  trkendy  + npts_trk);
        ev.recoEndZ.assign(trkendz,  trkendz  + npts_trk);
        ev.recoBeginX.assign(trkvtxx, trkvtxx + npts_trk);
        ev.recoBeginY.assign(trkvtxy, trkvtxy + npts_trk);
        ev.recoBeginZ.assign(trkvtxz, trkvtxz + npts_trk);

        // Now, we want to loop through all tracks
        for (size_t trk_idx = 0; trk_idx < std::min(ntracks_reco, kMaxTrack); ++trk_idx) {
            // Grab calorimetry information
            ev.recoResR.push_back(std::vector<double>(trkrr[trk_idx][1], trkrr[trk_idx][1] + std::min(ntrkcalopts[trk_idx][1], kMaxTrackHits)));
            ev.recoDEDX.push_back(std::vector<double>(trkdedx[trk_idx][1], trkdedx[trk_idx][1] + std::min(ntrkcalopts[trk_idx][1], kMaxTrackHits)));

            // Check reversed
            double startDistance = distance(trkvtxx[trk_idx], ev.WC2TPCPrimaryEndX, trkvtxy[trk_idx], ev.WC2TPCPrimaryEndY, trkvtxz[trk_idx], ev.WC2TPCPrimaryEndZ);
            double endDistance   = distance(trkendx[trk_idx], ev.WC2TPCPrimaryEndX, trkendy[trk_idx], ev.WC2TPCPrimaryEndY, trkendz[trk_idx], ev.WC2TPCPrimaryEndZ);

            if (startDistance > endDistance && !trkWCtoTPCMatch[trk_idx]) {
                ev.isTrackInverted.push_back(true);

                std::swap(ev.recoEndX[trk_idx], ev.recoBeginX[trk_idx]);
                std::swap(ev.recoEndY[trk_idx], ev.recoBeginY[trk_idx]);
                std::swap(ev.recoEndZ[trk_idx], ev.recoBeginZ[trk_idx]);
                std::reverse(ev.recoDEDX[trk_idx].begin(), ev.recoDEDX[trk_idx].end());
            } else {
                ev.isTrackInverted.push_back(false);
            }
        }

        // Load wire-chamber track information
        ev.WCTrackMomentum = wctrk_momentum[0];
        ev.WCTheta         = wctrk_theta[0];
        ev.WCPhi           = wctrk_phi[0];
        ev.WC4PrimaryX     = WC4xPos[0];

        // In case we overwrite for elastic scattering
        double primaryGeantEndX, primaryGeantEndY, primaryGeantEndZ; 

        // Get information about Geant4 primary particles
        int iPrimary = 0;
        int primaryTrackID = -1;
        TVector3 vtxPion, outPion;
        float lastTPCX = -999, lastTPCY = -999, lastTPCZ = -999;
        for (size_t true_idx = 0; true_idx < geant_list_size; ++true_idx) {
            // Get truth primary
            if (process_primary[true_idx] && StartPointz[true_idx] == -100.) {
                primaryTrackID            = TrackId[true_idx];
                ev.truthPrimaryPDG        = pdg[true_idx];
                ev.truthPrimaryVertexKE   = EndEng[true_idx] - Mass[true_idx];
                vtxPion                   = TVector3(EndPx[true_idx], EndPy[true_idx], EndPz[true_idx]);

                primaryGeantEndX = EndPointx[true_idx]; primaryGeantEndY = EndPointy[true_idx]; primaryGeantEndZ = EndPointz[true_idx];

                if (verbose) std::cout << "Interacting pion mom.: " << EndPx[true_idx] << "   " << EndPy[true_idx] << "   " << EndPz[true_idx] << std::endl;
                if (verbose) std::cout << "Primary id: " << TrackId[true_idx] << std::endl;
                if (verbose) std::cout << "Primary pdg: " << pdg[true_idx] << std::endl;
                if (verbose) std::cout << "Number traj points " << NTrTrajPts[true_idx] << std::endl;
                if (verbose) std::cout << "Number daughters " << NumberDaughters[true_idx] << std::endl;
                int found = 0;

                // Get daughters
                for (size_t inner_idx = 0; inner_idx < geant_list_size; ++inner_idx) {
                    // Find daughters of primary
                    if (Mother[inner_idx] == TrackId[true_idx]) {
                        found++;
                        ev.truthPrimaryDaughtersPDG.push_back(pdg[inner_idx]);
                        ev.truthPrimaryDaughtersProcess.push_back(ProcessToString(Process[inner_idx]));
                        ev.truthPrimaryDaughtersKE.push_back(Eng[inner_idx] - Mass[inner_idx]);

                        // Get daughter -211
                        if (pdg[inner_idx] == -211) {
                            ev.truthScatteredPionKE = Eng[inner_idx] - Mass[inner_idx];
                            outPion                 = TVector3(Px[inner_idx], Py[inner_idx], Pz[inner_idx]);
                        }
                    }
                }
                if (verbose) std::cout << "Found primary daughters: " << found << std::endl;
                
                // Get initial momentum for energy loss
                ev.trajectoryInitialMomentumX = 1000 * MidPx[iPrimary][0];

                // Get trajectory information
                int npts_truth = std::min(NTrTrajPts[true_idx], kMaxTruePrimaryPts);
                ev.truthPrimaryLocationX.assign(MidPosX[iPrimary], MidPosX[iPrimary] + npts_truth);
                ev.truthPrimaryLocationY.assign(MidPosY[iPrimary], MidPosY[iPrimary] + npts_truth);
                ev.truthPrimaryLocationZ.assign(MidPosZ[iPrimary], MidPosZ[iPrimary] + npts_truth);

                ev.truthPrimaryVertexX = MidPosX[iPrimary][NTrTrajPts[true_idx] - 1];
                ev.truthPrimaryVertexY = MidPosY[iPrimary][NTrTrajPts[true_idx] - 1];
                ev.truthPrimaryVertexZ = MidPosZ[iPrimary][NTrTrajPts[true_idx] - 1];

                // Get interaction in trajectory
                ev.interactionInTrajectory = false;
                if (verbose) std::cout << "Looking at trajectory" << std::endl;
                if (InteractionPoint->at(0) != NTrTrajPts[true_idx] - 1) {
                    for (int i_point = 0; i_point < InteractionPoint->size(); ++i_point) {
                        if (i_point >= InteractionPointType->size()) continue;
                        if (!isWithinReducedVolume(
                            MidPosX[iPrimary][InteractionPoint->at(i_point)], 
                            MidPosY[iPrimary][InteractionPoint->at(i_point)], 
                            MidPosZ[iPrimary][InteractionPoint->at(i_point)]
                        )) continue;

                        if (verbose) std::cout << "   Point: " << InteractionPoint->at(i_point) << "   Interaction: " << InteractionPointType->at(i_point) << std::endl;

                        // "hadElastic" is type 3
                        if (InteractionPointType->at(i_point) == 3) {
                            // Get kinetic energy at this point
                            float KE = std::sqrt(
                                MidPx[iPrimary][InteractionPoint->at(i_point)] * MidPx[iPrimary][InteractionPoint->at(i_point)] + 
                                MidPy[iPrimary][InteractionPoint->at(i_point)] * MidPy[iPrimary][InteractionPoint->at(i_point)] + 
                                MidPz[iPrimary][InteractionPoint->at(i_point)] * MidPz[iPrimary][InteractionPoint->at(i_point)] +
                                Mass[true_idx] * Mass[true_idx]
                            ) - Mass[true_idx];

                            if (!ev.interactionInTrajectory) {
                                // First interaction in trajectory
                                ev.interactionInTrajectory    = true;
                                ev.trajectoryInteractionLabel = "hadElastic";
                                ev.trajectoryInteractionKE    = KE;

                                lastTPCX = MidPosX[iPrimary][InteractionPoint->at(i_point)];
                                lastTPCY = MidPosY[iPrimary][InteractionPoint->at(i_point)];
                                lastTPCZ = MidPosZ[iPrimary][InteractionPoint->at(i_point)];

                                ev.truthPrimaryVertexX = lastTPCX;
                                ev.truthPrimaryVertexY = lastTPCY;
                                ev.truthPrimaryVertexZ = lastTPCZ;

                                TVector3 momBefore, momAfter;
                                if (InteractionPoint->at(i_point) - 1 >= 0) {
                                    momBefore = TVector3(
                                        MidPx[iPrimary][InteractionPoint->at(i_point)-1], 
                                        MidPy[iPrimary][InteractionPoint->at(i_point)-1], 
                                        MidPz[iPrimary][InteractionPoint->at(i_point)-1]
                                    );
                                } else {
                                    momBefore = TVector3(
                                        MidPx[iPrimary][InteractionPoint->at(i_point)], 
                                        MidPy[iPrimary][InteractionPoint->at(i_point)],
                                        MidPz[iPrimary][InteractionPoint->at(i_point)]
                                    );
                                }
                                momAfter = TVector3(
                                    MidPx[iPrimary][InteractionPoint->at(i_point)], 
                                    MidPy[iPrimary][InteractionPoint->at(i_point)], 
                                    MidPz[iPrimary][InteractionPoint->at(i_point)]
                                );
                                ev.trajectoryInteractionAngle = momBefore.Angle(momAfter);
                            } else if (ev.interactionInTrajectory) {
                                // Subsequent interactions in trajectory
                                ev.secondaryInteractionTypes.push_back(12);
                                ev.secondaryInteractionXPosition.push_back(MidPosX[iPrimary][InteractionPoint->at(i_point)]);
                                ev.secondaryInteractionYPosition.push_back(MidPosY[iPrimary][InteractionPoint->at(i_point)]);
                                ev.secondaryInteractionZPosition.push_back(MidPosZ[iPrimary][InteractionPoint->at(i_point)]);
                                ev.secondaryInteractionInteractingKE.push_back(KE);

                                ev.secondaryInteractionDaughtersPDG.push_back({});
                                ev.secondaryInteractionDaughtersKE.push_back({});

                                TVector3 momBefore, momAfter;
                                if (InteractionPoint->at(i_point) - 1 >= 0) {
                                    momBefore = TVector3(
                                        MidPx[iPrimary][InteractionPoint->at(i_point)-1], 
                                        MidPy[iPrimary][InteractionPoint->at(i_point)-1], 
                                        MidPz[iPrimary][InteractionPoint->at(i_point)-1]
                                    );
                                } else {
                                    momBefore = TVector3(
                                        MidPx[iPrimary][InteractionPoint->at(i_point)], 
                                        MidPy[iPrimary][InteractionPoint->at(i_point)],
                                        MidPz[iPrimary][InteractionPoint->at(i_point)]
                                    );
                                }
                                momAfter = TVector3(
                                    MidPx[iPrimary][InteractionPoint->at(i_point)], 
                                    MidPy[iPrimary][InteractionPoint->at(i_point)], 
                                    MidPz[iPrimary][InteractionPoint->at(i_point)]
                                );
                                ev.secondaryInteractionAngle.push_back(momBefore.Angle(momAfter));
                            }
                        }
                    }
                }
                if (verbose) std::cout << "Finished trajectory" << std::endl;

                // If no interaction in trajectory, last point found by looping backwards
                if (!ev.interactionInTrajectory) {
                    for (int i = ev.truthPrimaryLocationX.size() - 1; i >= 0; i--) {
                        if (isWithinActiveVolume(ev.truthPrimaryLocationX.at(i), ev.truthPrimaryLocationY.at(i), ev.truthPrimaryLocationZ.at(i))) {
                            lastTPCX = ev.truthPrimaryLocationX.at(i);
                            lastTPCY = ev.truthPrimaryLocationY.at(i);
                            lastTPCZ = ev.truthPrimaryLocationZ.at(i);
                            break;
                        }
                    }
                }

                // Find first point in TPC
                float firstTPCX  = -999, firstTPCY  = -999, firstTPCZ  = -999;
                float firstTPCPx = -999, firstTPCPy = -999, firstTPCPz = -999;
                for (size_t i = 0; i < ev.truthPrimaryLocationX.size() - 1; i++) {
                    if (isWithinActiveVolume(ev.truthPrimaryLocationX.at(i), ev.truthPrimaryLocationY.at(i), ev.truthPrimaryLocationZ.at(i))) {
                        firstTPCX = ev.truthPrimaryLocationX.at(i);
                        firstTPCY = ev.truthPrimaryLocationY.at(i);
                        firstTPCZ = ev.truthPrimaryLocationZ.at(i);

                        firstTPCPx = MidPx[iPrimary][i];
                        firstTPCPy = MidPy[iPrimary][i];
                        firstTPCPz = MidPz[iPrimary][i];
                        break;
                    }
                }

                // Get true incident KE
                ev.validTrueIncidentKE = true;
                if (ev.truthPrimaryPDG != -211) ev.validTrueIncidentKE = false;
                if (firstTPCX == -999 || firstTPCY == -999 || firstTPCZ == -999) ev.validTrueIncidentKE = false;
                if (
                    firstTPCX == lastTPCX ||
                    firstTPCY == lastTPCY ||
                    firstTPCZ == lastTPCZ
                ) ev.validTrueIncidentKE = false;

                double totalLength = distance(firstTPCX, lastTPCX, firstTPCY, lastTPCY, firstTPCZ, lastTPCZ);
                
                if (verbose) std::cout << "First TPC point: " << firstTPCX << "  " << firstTPCY << "  " << firstTPCZ << std::endl;
                if (verbose) std::cout << "Last TPC point:  " << lastTPCX << "  " << lastTPCY << "  " << lastTPCZ << std::endl;
                if (verbose) std::cout << "Total length:    " << totalLength << std::endl;
                if (verbose) std::cout << "Is true incident valid: " << ev.validTrueIncidentKE << std::endl;

                // If length more than track pitch, get contributions
                if (ev.validTrueIncidentKE && totalLength >= TRACK_PITCH) {
                    std::map<double, TVector3> orderedUniformTrjPts;
                    auto positionVector0 = TVector3(firstTPCX, firstTPCY, firstTPCZ);
                    auto positionVector1 = TVector3(lastTPCX, lastTPCY, lastTPCZ);
                    orderedUniformTrjPts[positionVector0.Z()] = positionVector0;
                    orderedUniformTrjPts[positionVector1.Z()] = positionVector1;

                    int numberPts = (int) (totalLength / TRACK_PITCH);
                    for (int iPoint = 1; iPoint <= numberPts; ++iPoint) {
                        auto newPoint = positionVector0 + iPoint * (TRACK_PITCH / totalLength) * (positionVector1 - positionVector0);
                        orderedUniformTrjPts[newPoint.Z()] = newPoint;
                    }

                    // If distance between last point and second to last is less than 0.235, eliminate second to last
                    auto lastPt         = (orderedUniformTrjPts.rbegin())->second;
                    auto secondtoLastPt = (std::next(orderedUniformTrjPts.rbegin()))->second;
                    double lastDist     = distance(lastPt.X(), secondtoLastPt.X(), lastPt.Y(), secondtoLastPt.Y(), lastPt.Z(), secondtoLastPt.Z());
                    if (lastDist < (TRACK_PITCH / 2)) orderedUniformTrjPts.erase((std::next(orderedUniformTrjPts.rbegin()))->first);

                    double trueKineticEnergy = 1000 * (
                        TMath::Sqrt(
                            firstTPCPx * firstTPCPx + 
                            firstTPCPy * firstTPCPy +
                            firstTPCPz * firstTPCPz +
                            Mass[true_idx] * Mass[true_idx]
                        ) - Mass[true_idx]
                    );
                    ev.truthFrontFaceKE = trueKineticEnergy; ev.truthFrontFaceZ = firstTPCZ;
                    for (auto it = std::next(orderedUniformTrjPts.begin()), old_it = orderedUniformTrjPts.begin(); it != orderedUniformTrjPts.end(); it++, old_it++) {
                        auto oldPos        = old_it->second;
                        auto currentPos    = it->second;
                        double uniformDist = (currentPos - oldPos).Mag();

                        double currentDepEnergy = 0.;
                        for (int i = 0; i < std::min(maxTrackIDE, kMaxIDE); i++) {
                            if (IDEPos[i][2] < oldPos.Z())     continue;
                            if (IDEPos[i][2] > currentPos.Z()) continue;
                            currentDepEnergy += IDEEnergy[i];
                        }

                        // Skip tiny depositions
                        // if (currentDepEnergy / uniformDist < 0.1) continue;

                        // Calculate current KE
                        trueKineticEnergy -= currentDepEnergy;

                        if (isWithinReducedVolume(currentPos.X(), currentPos.Y(), currentPos.Z())) {
                            ev.trueIncidentKEContributions.push_back(trueKineticEnergy);
                        }

                        // std::cout << "Step " << std::distance(orderedUniformTrjPts.begin(), it)
                        // << ": oldPos=("     << oldPos.X()     << ", " << oldPos.Y()     << ", " << oldPos.Z()     << ")"
                        // << "  currentPos=(" << currentPos.X() << ", " << currentPos.Y() << ", " << currentPos.Z() << ")"
                        // << "  within red vol? " << isWithinReducedVolume(currentPos.X(), currentPos.Y(), currentPos.Z())
                        // << "  dist="        << uniformDist
                        // << "  KE="          << trueKineticEnergy
                        // << "  depEnergy="   << currentDepEnergy
                        // << std::endl;
                    }
                } else if (ev.validTrueIncidentKE) {
                    // If length less than track pitch, empty contributions
                    ev.trueIncidentKEContributions.push_back({});
                }

                // Only one primary starting at -100 (particle gun)
                break;
            } else if (process_primary[true_idx]) iPrimary++;
        }

        if (!(ev.truthPrimaryPDG == -211 || ev.truthPrimaryPDG == 11 || ev.truthPrimaryPDG == 13)) {
            std::cout << "Weird primary PDG: " << ev.truthPrimaryPDG << ", skipping event" << std::endl;
            continue;
        }

        // Get scattering angle
        ev.truthScatteringAngle = vtxPion.Angle(outPion);

        // Get information about wire hits
        std::map<int, std::vector<int>>    trackHitMap;
        std::map<int, std::vector<double>> trackHitXMap;
        std::map<int, std::vector<double>> trackHitYMap;
        std::map<int, std::vector<double>> trackHitZMap;

        if (verbose) std::cout << "Filling out hit information" << std::endl;
        for (size_t i_hit = 0; i_hit < std::min(nhits, kMaxHits); ++i_hit) {
            ev.fHitPlane.push_back(hit_plane[i_hit]);
            ev.fHitT.push_back(SAMPLING_RATE * hit_driftT[i_hit]);
            ev.fHitX.push_back(SAMPLING_RATE * hit_driftT[i_hit] * DRIFT_VELOCITY);
            if (hit_channel[i_hit] < 240) {
                ev.fHitW.push_back(hit_channel[i_hit] * 0.4);
            } else {
                ev.fHitW.push_back((hit_channel[i_hit] - 240) * 0.4);
            }

            // If it is -9, no match to a track
            if (hit_trkid[i_hit] != -9) {
                ev.hitRecoAsTrackKey.push_back(i_hit);
                if (hit_trkid[i_hit] == primaryTrackIdx) ev.hitWC2TPCKey.push_back(i_hit);

                trackHitMap[hit_trkid[i_hit]].push_back(i_hit);
                trackHitXMap[hit_trkid[i_hit]].push_back(hit_x[i_hit]);
                trackHitYMap[hit_trkid[i_hit]].push_back(hit_y[i_hit]);
                trackHitZMap[hit_trkid[i_hit]].push_back(hit_z[i_hit]);
            }
        }

        // Fill out vectors
        for (auto& [trkid, hits] : trackHitMap) {
            if (trkid < 0 || trkid >= ntracks_reco) {
                std::cerr << "WARNING: unexpected trkid=" << trkid << " for entry " << i << ", skipping\n";
                continue;
            }
            if (trkid >= (int) ev.recoTrackHitIndices.size()) {
                ev.recoTrackHitIndices.resize(trkid + 1);
                ev.recoTrackHitX.resize(trkid + 1);
                ev.recoTrackHitY.resize(trkid + 1);
                ev.recoTrackHitZ.resize(trkid + 1);
            }
            ev.recoTrackHitIndices[trkid] = hits;
            ev.recoTrackHitX[trkid]       = trackHitXMap[trkid];
            ev.recoTrackHitY[trkid]       = trackHitYMap[trkid];
            ev.recoTrackHitZ[trkid]       = trackHitZMap[trkid];
        }

        // Sanity check
        // for (size_t i_trk = 0; i_trk < recoTrackHitIndices->size(); ++i_trk) {
        //     std::cout << "Track " << i_trk << ":" << std::endl;
        //     for (int idx : (*recoTrackHitIndices)[i_trk]) {
        //         std::cout << "  hit index=" << idx << "  hit_trkid=" << hit_trkid[idx] << std::endl;
        //     }
        // }

        if (verbose) std::cout << "Hits associated to WC2TPC match: " << ev.hitWC2TPCKey.size() << std::endl;

        // Get truth background type
        ev.backgroundType = fillSignalInformation(
            ev.truthPrimaryPDG,
            ev.truthPrimaryVertexX,
            ev.truthPrimaryVertexY,
            ev.truthPrimaryVertexZ,
            ev.interactionInTrajectory,
            ev.trajectoryInteractionLabel,
            ev.truthPrimaryDaughtersPDG,
            ev.truthPrimaryDaughtersProcess,
            ev.truthPrimaryDaughtersKE,
            true,
            ev.numVisibleProtons
        );

        if (verbose) std::cout << "Background type: " << ev.backgroundType << std::endl;

        // For elastic scattering, record what happens at end of track
        if (ev.backgroundType == 12) {
            ev.secondaryInteractionTypes.push_back(
                fillSignalInformation(
                    ev.truthPrimaryPDG,
                    primaryGeantEndX,
                    primaryGeantEndY,
                    primaryGeantEndZ,
                    false,
                    "",
                    ev.truthPrimaryDaughtersPDG,
                    ev.truthPrimaryDaughtersProcess,
                    ev.truthPrimaryDaughtersKE,
                    false,
                    ev.numVisibleProtons
                )
            );
            ev.secondaryInteractionInteractingKE.push_back(ev.truthPrimaryVertexKE);
            ev.secondaryInteractionAngle.push_back(ev.truthScatteringAngle);
            ev.secondaryInteractionXPosition.push_back(primaryGeantEndX);
            ev.secondaryInteractionYPosition.push_back(primaryGeantEndY);
            ev.secondaryInteractionZPosition.push_back(primaryGeantEndZ);
            ev.secondaryInteractionDaughtersPDG.push_back(ev.truthPrimaryDaughtersPDG);
            ev.secondaryInteractionDaughtersKE.push_back(ev.truthPrimaryDaughtersKE);

            ev.truthPrimaryVertexKE = ev.trajectoryInteractionKE;
        }

        // Grab incident KE for secondary interactions along primary track
        for (int i_seg = 0; i_seg < ev.secondaryInteractionXPosition.size(); i_seg++) {
            TVector3 segStart;
            if (i_seg == 0) {
                segStart = TVector3(
                    primaryGeantEndX,
                    primaryGeantEndY,
                    primaryGeantEndZ
                );
            } else {
                segStart = TVector3(
                    ev.secondaryInteractionXPosition.at(i_seg - 1),
                    ev.secondaryInteractionYPosition.at(i_seg - 1),
                    ev.secondaryInteractionZPosition.at(i_seg - 1)
                );
            }
            
            auto segEnd   = TVector3(
                ev.secondaryInteractionXPosition.at(i_seg),
                ev.secondaryInteractionYPosition.at(i_seg),
                ev.secondaryInteractionZPosition.at(i_seg)
            );

            if ((segEnd - segStart).Mag() < TRACK_PITCH) {
                ev.secondaryIncidentKEContributions.push_back({});
                continue;
            }

            std::map<double, TVector3> orderedUniformTrjPtsSecondary;
            orderedUniformTrjPtsSecondary[segStart.Z()] = segStart;
            orderedUniformTrjPtsSecondary[segEnd.Z()]   = segEnd;

            double segLength = (segEnd - segStart).Mag();
            int numberPts    = (int)(segLength / TRACK_PITCH);
            for (int iPoint = 1; iPoint <= numberPts; ++iPoint) {
                auto newPoint = segStart + iPoint * (TRACK_PITCH / segLength) * (segEnd - segStart);
                orderedUniformTrjPtsSecondary[newPoint.Z()] = newPoint;
            }

            // If distance between last point and second to last is less than half pitch, eliminate second to last
            auto lastPt         = (orderedUniformTrjPtsSecondary.rbegin())->second;
            auto secondtoLastPt = (std::next(orderedUniformTrjPtsSecondary.rbegin()))->second;
            double lastDist     = distance(lastPt.X(), secondtoLastPt.X(), lastPt.Y(), secondtoLastPt.Y(), lastPt.Z(), secondtoLastPt.Z());
            if (lastDist < (TRACK_PITCH / 2)) orderedUniformTrjPtsSecondary.erase((std::next(orderedUniformTrjPtsSecondary.rbegin()))->first);

            std::vector<double> segIncidentKE = {};
            double segKineticEnergy;
            if (i_seg == 0) {
                segKineticEnergy = ev.truthPrimaryVertexKE * 1000;
            } else {
                segKineticEnergy = ev.secondaryInteractionInteractingKE.at(i_seg-1) * 1000;
            }
            for (auto it = std::next(orderedUniformTrjPtsSecondary.begin()), old_it = orderedUniformTrjPtsSecondary.begin(); it != orderedUniformTrjPtsSecondary.end(); it++, old_it++) {
                auto oldPos     = old_it->second;
                auto currentPos = it->second;
                double uniformDist = (currentPos - oldPos).Mag();

                double currentDepEnergy = 0.;
                for (int i = 0; i < std::min(maxTrackIDE, kMaxIDE); i++) {
                    if (IDEPos[i][2] < oldPos.Z())     continue;
                    if (IDEPos[i][2] > currentPos.Z()) continue;
                    currentDepEnergy += IDEEnergy[i];
                }

                if (currentDepEnergy / uniformDist < 0.1) continue;

                segKineticEnergy -= currentDepEnergy;

                if (isWithinReducedVolume(currentPos.X(), currentPos.Y(), currentPos.Z())) {
                    segIncidentKE.push_back(segKineticEnergy);
                }
            }
            ev.secondaryIncidentKEContributions.push_back(segIncidentKE);
        }

        // Get unordered set for hits in tracks
        std::unordered_set<int> hitsInTracks(ev.hitRecoAsTrackKey.begin(), ev.hitRecoAsTrackKey.end());

        // Sanity check
        removeRepeatedPoints(&ev.WC2TPCLocationsX, &ev.WC2TPCLocationsY, &ev.WC2TPCLocationsZ);

        // Extend reco cylinder
        std::vector<double> wcX(ev.WC2TPCLocationsX);
        std::vector<double> wcY(ev.WC2TPCLocationsY);
        std::vector<double> wcZ(ev.WC2TPCLocationsZ);

        // Get direction to end cylinder
        int numPoints = wcX.size();
        int numTail   = std::min(10, numPoints - 1);
        std::vector<std::vector<double>> points;
        for (int j = numPoints - numTail - 1; j < numPoints; ++j) {
            points.push_back({
                wcX.at(j),
                wcY.at(j),
                wcZ.at(j)
            });
        }

        std::vector<double> avgDir(3, 0);
        if (numTail > 0) {
            avgDir = getAverageDir(points);

            // Extrapolate track to end
            double scale = (maxZ - points.back()[2]) / avgDir[2];
            wcX.push_back(points.back()[0] + scale * avgDir[0]);
            wcY.push_back(points.back()[1] + scale * avgDir[1]);
            wcZ.push_back(points.back()[2] + scale * avgDir[2]);
        }

        //////////////////////////////////
        // Look at unreconstructed hits //
        //////////////////////////////////

        // Units for coordinates:
        //     W: (channel) * (channel width) = cm
        //     X: (drift velocity) * (time) = (cm / us) * us = cm

        // First, find hits near the primary track that were not
        // reconstructed into any of the already existing tracks
        std::vector<int> candidateHits;

        int numTotalHitsNearPrimary            = 0;
        int numUnRecoHitsNearPrimaryInduction  = 0;
        int numUnRecoHitsNearPrimaryCollection = 0;
        for (size_t iHit = 0; iHit < std::min(nhits, kMaxHits); ++iHit) {
            double hitX     = ev.fHitX.at(iHit);
            double hitW     = ev.fHitW.at(iHit);
            int    hitPlane = ev.fHitPlane.at(iHit);

            // Check if hit is near vertex of the primary
            if (isHitNearPrimary(
                &ev.hitWC2TPCKey,
                &ev.fHitX,
                &ev.fHitW,
                &ev.fHitPlane,
                hitX,
                hitW,
                hitPlane,
                DISTANCE_TO_PRIMARY_THRESHOLD,
                true
            )) {
                numTotalHitsNearPrimary++;

                // Skip hits already in tracks
                if (hitsInTracks.count(iHit) > 0) continue;

                if (hitPlane == 0) numUnRecoHitsNearPrimaryInduction++;
                else if (hitPlane == 1) numUnRecoHitsNearPrimaryCollection++;

                candidateHits.push_back(iHit); 
            }
        }

        // Now cluster using those hits as starting points
        std::unordered_set<int> usedHits;
        std::vector<HitCluster> hitClusters;
        int nCandidateHits = candidateHits.size();

        // Hits in the same cluster must be separated by at most some number of wires
        for (int iHit = 0; iHit < nCandidateHits; ++iHit) {
            // The candidate hits are only STARTING points, as this could make up 
            // really long tracks in the induction plane that are no longer near 
            // the ending point of the primary track
            
            // First, check if we have already used this hit
            int   thisHitKey       = candidateHits.at(iHit);
            int   thisHitPlane     = ev.fHitPlane.at(thisHitKey);
            float thisHitW         = ev.fHitW.at(thisHitKey);
            float thisHitX         = ev.fHitX.at(thisHitKey);
            float thisHitCharge    = -1;
            float thisHitChargeCol = -1;
            
            if (usedHits.count(thisHitKey)) continue;
            
            std::vector<int> clusterKeys;
            std::vector<float> clusterX;
            std::vector<float> clusterW;
            std::vector<float> clusterCharge;
            std::vector<float> clusterChargeCol;

            clusterKeys.push_back(thisHitKey);
            clusterX.push_back(thisHitX);
            clusterW.push_back(thisHitW);
            clusterCharge.push_back(thisHitCharge);
            clusterChargeCol.push_back(thisHitChargeCol);
            
            for (int iAllHit = 0; iAllHit < std::min(nhits, kMaxHits); ++iAllHit) {
                // Skip already used hits, and those reconstructed in tracks
                if (usedHits.count(iAllHit) || hitsInTracks.count(iAllHit)) continue;

                // Clusters have to be in same plane
                if (ev.fHitPlane.at(iAllHit) != thisHitPlane) continue;

                float internalHitW  = ev.fHitW.at(iAllHit);
                float internalHitX  = ev.fHitX.at(iAllHit);
                float dW            = std::abs(internalHitW - thisHitW);
                float dX            = std::abs(internalHitX - thisHitX);
                float distance      = std::sqrt(std::pow(dW, 2) + std::pow(dX, 2));

                int nClusterSoFar = clusterW.size();
                for (int iCluster = 0; iCluster < nClusterSoFar; ++iCluster) {
                    float tempdW       = std::abs(internalHitW - clusterW.at(iCluster));
                    float tempdX       = std::abs(internalHitX - clusterX.at(iCluster));
                    float tempDistance = std::sqrt(std::pow(tempdW, 2) + std::pow(tempdX, 2));

                    if (tempDistance < distance) distance = tempDistance;
                    if (distance < MAX_IN_CLUSTER_SEPARATION) break;
                }

                if (distance < MAX_IN_CLUSTER_SEPARATION) {
                    usedHits.insert(iAllHit);
                    clusterKeys.push_back(iAllHit);
                    clusterX.push_back(ev.fHitX.at(iAllHit));
                    clusterW.push_back(ev.fHitW.at(iAllHit));
                    clusterCharge.push_back(-1);
                    clusterChargeCol.push_back(-1);
                }
            }

            if (clusterKeys.size() > MINIMUM_HITS_FOR_CLUSTER) {
                HitCluster thisCluster;

                double clusterSize = 0;
                for (int j = 0; j < clusterW.size() - 1; ++j) {
                    for (int k = j + 1; k < clusterW.size(); ++k) {
                        double wSeparation = clusterW[j] - clusterW[k];
                        double xSeparation = clusterX[j] - clusterX[k];

                        double thisDiameter = std::sqrt(
                            std::pow(wSeparation, 2) + 
                            std::pow(xSeparation, 2)
                        );

                        if (thisDiameter > clusterSize) clusterSize = thisDiameter;
                    }
                }
                thisCluster.plane        = thisHitPlane;
                thisCluster.hitKeys      = clusterKeys;
                thisCluster.hitX         = clusterX;
                thisCluster.hitW         = clusterW;
                thisCluster.hitCharge    = clusterCharge;
                thisCluster.hitChargeCol = clusterChargeCol;
                thisCluster.clusterSize  = clusterSize;
                
                usedHits.insert(thisHitKey);
                hitClusters.push_back(thisCluster);
            }
        }

        // Separate primary hits into collection and induction
        std::vector<int> hitWC2TPCKeyInduction;
        std::vector<int> hitWC2TPCKeyCollection;

        bool sawPrimaryInduction  = false; 
        bool sawPrimaryCollection = false;

        bool foundHitNegativeTime = false;
        for (size_t i = 0; i < ev.hitWC2TPCKey.size(); ++i) {
            // Only care about hits inside the reduced volume
            auto [i_hit, j_hit] = find_unique_position(&ev.recoTrackHitIndices, ev.hitWC2TPCKey.at(i));

            if (ev.fHitPlane.at(ev.hitWC2TPCKey.at(i)) == 0) sawPrimaryInduction = true;
            else if (ev.fHitPlane.at(ev.hitWC2TPCKey.at(i)) == 1) sawPrimaryCollection = true;

            if (!isWithinReducedVolume(
                ev.recoTrackHitX.at(i_hit)[j_hit],
                ev.recoTrackHitY.at(i_hit)[j_hit],
                ev.recoTrackHitZ.at(i_hit)[j_hit]
            )) continue;

            if (ev.fHitPlane.at(ev.hitWC2TPCKey.at(i)) == 0) hitWC2TPCKeyInduction.push_back(ev.hitWC2TPCKey.at(i));
            else if (ev.fHitPlane.at(ev.hitWC2TPCKey.at(i)) == 1) hitWC2TPCKeyCollection.push_back(ev.hitWC2TPCKey.at(i));

            // Look at hits with negative time
            if (ev.fHitT.at(ev.hitWC2TPCKey.at(i)) < 0) {
                foundHitNegativeTime = true;
                hNegativeTimePrimaryHits->Fill(ev.fHitT.at(ev.hitWC2TPCKey.at(i)), ev.weight);
            }
            hTimePrimaryHits->Fill(ev.fHitT.at(ev.hitWC2TPCKey.at(i)), ev.weight);
        }
        if (foundHitNegativeTime) numEventsPrimaryHitNegativeTime++;

        if (!sawPrimaryCollection) numEventsNoCollection++;
        if (!sawPrimaryInduction) numEventsNoInduction++;
        if (!sawPrimaryCollection && !sawPrimaryInduction) numEventsNoEither++;

        ///////////////////////
        // Get front face KE //
        ///////////////////////

        double WCKE             = TMath::Sqrt(ev.WCTrackMomentum * ev.WCTrackMomentum + PionMass * PionMass) - PionMass;
        double onTheFlyPxForLoss = ev.trajectoryInitialMomentumX;
        double calculatedEnLoss = energyLossCalculation(); 
        if (isData) {
            double tanThetaCosPhi = TMath::Tan(ev.WCTheta) * TMath::Cos(ev.WCPhi);
            double tanThetaSinPhi = TMath::Tan(ev.WCTheta) * TMath::Sin(ev.WCPhi);
            double den            = TMath::Sqrt(1 + tanThetaCosPhi * tanThetaCosPhi);
            double onTheFlyPz     = ev.WCTrackMomentum / den;
            double onTheFlyPx     = onTheFlyPz * tanThetaSinPhi;
            calculatedEnLoss      = energyLossCalculation(ev.WC4PrimaryX, onTheFlyPx, isData, WCKE);
        } else { calculatedEnLoss = energyLossCalculation(ev.WC4PrimaryX, ev.trajectoryInitialMomentumX, isData, WCKE); }
        const double initialKE = WCKE - calculatedEnLoss;

        hFrontFaceKENoWeightPre->Fill(initialKE, CompositionCVWeight(ev.truthPrimaryPDG));
        if (ev.truthPrimaryPDG == -211) {
            hFrontFaceKEPionNoWeightPre->Fill(initialKE, CompositionCVWeight(ev.truthPrimaryPDG));
        } else if (ev.truthPrimaryPDG == 13) {
            hFrontFaceKEMuonNoWeightPre->Fill(initialKE, CompositionCVWeight(ev.truthPrimaryPDG));
        } else if (ev.truthPrimaryPDG == 11) {
            hFrontFaceKEElectronNoWeightPre->Fill(initialKE, CompositionCVWeight(ev.truthPrimaryPDG));
        }

        // Reweigh!
        ev.weight *= GetKEWeight(hWeightsFrontFace, initialKE);
        ev.weight *= CompositionCVWeight(ev.truthPrimaryPDG); // = 1 unless MUON_CV_R is set

        /////////////////////////
        // Data-MC comparisons //
        /////////////////////////

        // For data-MC comparisons
        hMCNumWC2TPCMatch->Fill(ev.WC2TPCsize, ev.weight);
        if (ev.WC2TPCMatch && ev.WC2TPCsize == 1) {
            hMCPrimaryTrackPosition->Fill(ev.WC2TPCPrimaryBeginX, ev.WC2TPCPrimaryBeginY, ev.weight);

            bool isPrimaryTG = (
                !isWithinReducedVolume(ev.WC2TPCPrimaryEndX, ev.WC2TPCPrimaryEndY, ev.WC2TPCPrimaryEndZ) &&
                !isWithinReducedVolume(ev.WC2TPCPrimaryBeginX, ev.WC2TPCPrimaryBeginY, ev.WC2TPCPrimaryBeginZ) &&
                ev.WC2TPCPrimaryEndZ > RmaxZ && ev.WC2TPCPrimaryBeginZ < RminZ
            );

            int smallTracksComp = 0;
            int tracksNearVertexComp = 0;
            int numTGTracksComp = 0;
            int smallTracksTPCStart = 0;
            int numTracksInCylinder = 0;
            int numSmallTracksInCylinder = 0;

            // Secondary particle kinematics
            std::vector<double> candidateProtonLengths;

            // We want to look at multiple random points in the induction and collection plane
            std::vector<int> randomInduction; std::vector<int> randomCollection;
            
            numEventsPrimaryReco++;
            if (hitWC2TPCKeyInduction.size() != 0) {
                randomInduction.push_back(0);

                for (int i = 1; i < (int) hitWC2TPCKeyInduction.size(); ++i) {
                    double dX = std::abs(ev.fHitX.at(hitWC2TPCKeyInduction[randomInduction[randomInduction.size() - 1]]) - ev.fHitX.at(hitWC2TPCKeyInduction[i]));
                    double dW = std::abs(ev.fHitW.at(hitWC2TPCKeyInduction[randomInduction[randomInduction.size() - 1]]) - ev.fHitW.at(hitWC2TPCKeyInduction[i]));

                    if (dX > MAX_IN_CLUSTER_X_SEPARATION && dW > MAX_IN_CLUSTER_W_SEPARATION) randomInduction.push_back(i);
                }
            }
            if (hitWC2TPCKeyCollection.size() != 0) {
                randomCollection.push_back(0);

                for (int i = 1; i < (int) hitWC2TPCKeyCollection.size(); ++i) {
                    double dX = std::abs(ev.fHitX.at(hitWC2TPCKeyCollection[randomCollection[randomCollection.size() - 1]]) - ev.fHitX.at(hitWC2TPCKeyCollection[i]));
                    double dW = std::abs(ev.fHitW.at(hitWC2TPCKeyCollection[randomCollection[randomCollection.size() - 1]]) - ev.fHitW.at(hitWC2TPCKeyCollection[i]));

                    if (dX > MAX_IN_CLUSTER_X_SEPARATION && dW > MAX_IN_CLUSTER_W_SEPARATION) randomCollection.push_back(i);
                }
            }

            int numUnrecoHitsInduction  = 0;
            int numUnrecoHitsCollection = 0;

            std::vector<int> candidateRandomHitsInduction;
            std::vector<int> candidateRandomHitsCollection;

            for (size_t iHit = 0; iHit < std::min(nhits, kMaxHits); ++iHit) {
                // Skip hits already in tracks
                if (hitsInTracks.count(iHit) > 0) continue;

                double hitX     = ev.fHitX.at(iHit);
                double hitW     = ev.fHitW.at(iHit);
                int    hitPlane = ev.fHitPlane.at(iHit);

                if (hitPlane == 0 && hitWC2TPCKeyInduction.size() > 0) {
                    for (int idx : randomInduction) {
                        double dW = (hitW - ev.fHitW.at(hitWC2TPCKeyInduction[idx]));
                        double dX = (hitX - ev.fHitX.at(hitWC2TPCKeyInduction[idx]));
                        double d  = std::sqrt(std::pow(dW, 2) + std::pow(dX, 2));
                        if (d < DISTANCE_TO_PRIMARY_THRESHOLD) {
                            numUnrecoHitsInduction++;
                            candidateRandomHitsInduction.push_back(iHit);
                        }
                    }
                } else if (hitPlane == 1 && hitWC2TPCKeyCollection.size() > 0) {
                    for (int idx : randomCollection) {
                        double dW = (hitW - ev.fHitW.at(hitWC2TPCKeyCollection[idx]));
                        double dX = (hitX - ev.fHitX.at(hitWC2TPCKeyCollection[idx]));
                        double d  = std::sqrt(std::pow(dW, 2) + std::pow(dX, 2));
                        if (d < DISTANCE_TO_PRIMARY_THRESHOLD) {
                            numUnrecoHitsCollection++;
                            candidateRandomHitsCollection.push_back(iHit);
                        }
                    }
                }
            }

            // Information about tracks
            for (size_t trk_idx = 0; trk_idx < ev.recoBeginX.size(); ++trk_idx) {
                // Skip WC2TPC match itself
                if (trkWCtoTPCMatch[trk_idx]) continue;

                // Get distance from start and end of WC2TPC match
                double distanceFromStart = distance(
                    ev.recoBeginX.at(trk_idx), ev.WC2TPCPrimaryEndX, 
                    ev.recoBeginY.at(trk_idx), ev.WC2TPCPrimaryEndY,
                    ev.recoBeginZ.at(trk_idx), ev.WC2TPCPrimaryEndZ
                );
                double distanceFromEnd = distance(
                    ev.recoEndX.at(trk_idx), ev.WC2TPCPrimaryEndX, 
                    ev.recoEndY.at(trk_idx), ev.WC2TPCPrimaryEndY,
                    ev.recoEndZ.at(trk_idx), ev.WC2TPCPrimaryEndZ
                );

                // Get track length
                double trackLength = sqrt(
                    pow(ev.recoEndX.at(trk_idx) - ev.recoBeginX.at(trk_idx), 2) +
                    pow(ev.recoEndY.at(trk_idx) - ev.recoBeginY.at(trk_idx), 2) +
                    pow(ev.recoEndZ.at(trk_idx) - ev.recoBeginZ.at(trk_idx), 2)
                );

                // Is track contained in 10 cm cylinder?
                bool startInCylinder = IsPointInsideTrackCylinder(
                    &wcX, &wcY, &wcZ,
                    ev.recoBeginX.at(trk_idx), ev.recoBeginY.at(trk_idx), ev.recoBeginZ.at(trk_idx),
                    CYLINDER_RADIUS
                );
                bool endInCylinder = IsPointInsideTrackCylinder(
                    &wcX, &wcY, &wcZ,
                    ev.recoEndX.at(trk_idx), ev.recoEndY.at(trk_idx), ev.recoEndZ.at(trk_idx),
                    CYLINDER_RADIUS
                );
                if (startInCylinder && endInCylinder) {
                    numTracksInCylinder++;
                    if (trackLength < CYLINDER_SMALL_TRACK) numSmallTracksInCylinder++;
                }

                // Is track throughgoing?
                if (
                    !isWithinReducedVolume(ev.recoBeginX.at(trk_idx), ev.recoBeginY.at(trk_idx), ev.recoBeginZ.at(trk_idx)) &&
                    !isWithinReducedVolume(ev.recoEndX.at(trk_idx), ev.recoEndY.at(trk_idx), ev.recoEndZ.at(trk_idx))
                ) {
                    numTGTracksComp++;
                }

                // If the primary track is a throughgoing, record track length
                if (isPrimaryTG) hMCTGTrackLengths->Fill(trackLength, ev.weight);

                // Start of TPC
                if (
                    ev.recoEndZ.at(trk_idx) < 30.0 && 
                    ev.recoBeginZ.at(trk_idx) < 30.0
                ) {
                    if (trackLength < SMALL_TRACK_LENGTH_CHEX) smallTracksTPCStart++;
                }

                // Candidate protons
                if (
                    !isPrimaryTG &&
                    (distanceFromStart < VERTEX_RADIUS || distanceFromEnd < VERTEX_RADIUS)
                ) {
                    tracksNearVertexComp++;
                    hMCTrackLengthsNearVertex->Fill(trackLength, ev.weight);
                    candidateProtonLengths.push_back(trackLength);
                }

                // Small tracks
                if (trackLength < SMALL_TRACK_LENGTH_CHEX) smallTracksComp++;
            }

            hMCNumTGTracks->Fill(numTGTracksComp, ev.weight);

            if (!isPrimaryTG) hMCTracksNearVertex->Fill(tracksNearVertexComp, ev.weight);

            if (isPrimaryTG) {
                hMCSmallVsTGTracks->Fill(smallTracksComp, numTGTracksComp, ev.weight);
                hMCTGSmallTracks->Fill(smallTracksComp, ev.weight);
                hMCNumTracksInCylinder->Fill(numTracksInCylinder, ev.weight);
                hMCNumSmallTracksInCylinder->Fill(numSmallTracksInCylinder, ev.weight);
                hMCTGUnreconstructedHitsInduction->Fill(numUnrecoHitsInduction, ev.weight);
                hMCTGUnreconstructedHitsCollection->Fill(numUnrecoHitsCollection, ev.weight);

                if (numTGTracksComp == 0) {
                    hMCTGSmallTracks0TG->Fill(smallTracksComp, ev.weight);
                    hMCNumTracksInCylinder0TG->Fill(numTracksInCylinder, ev.weight);
                    hMCNumSmallTracksInCylinder0TG->Fill(numSmallTracksInCylinder, ev.weight);
                    hMCTGUnreconstructedHitsInduction0TG->Fill(numUnrecoHitsInduction, ev.weight);
                    hMCTGUnreconstructedHitsCollection0TG->Fill(numUnrecoHitsCollection, ev.weight);
                }
                if (numTGTracksComp <= 1) {
                    hMCTGSmallTracks1TG->Fill(smallTracksComp, ev.weight);
                    hMCNumTracksInCylinder1TG->Fill(numTracksInCylinder, ev.weight);
                    hMCNumSmallTracksInCylinder1TG->Fill(numSmallTracksInCylinder, ev.weight);
                    hMCTGUnreconstructedHitsInduction1TG->Fill(numUnrecoHitsInduction, ev.weight);
                    hMCTGUnreconstructedHitsCollection1TG->Fill(numUnrecoHitsCollection, ev.weight);
                }
                if (numTGTracksComp <= 2) {
                    hMCTGSmallTracks2TG->Fill(smallTracksComp, ev.weight);
                    hMCNumTracksInCylinder2TG->Fill(numTracksInCylinder, ev.weight);
                    hMCNumSmallTracksInCylinder2TG->Fill(numSmallTracksInCylinder, ev.weight);
                    hMCTGUnreconstructedHitsInduction2TG->Fill(numUnrecoHitsInduction, ev.weight);
                    hMCTGUnreconstructedHitsCollection2TG->Fill(numUnrecoHitsCollection, ev.weight);
                }
                if (numTGTracksComp <= N_TG_TRACKS) {
                    hMCTGSmallTracksNTG->Fill(smallTracksComp, ev.weight);
                    hMCNumTracksInCylinderNTG->Fill(numTracksInCylinder, ev.weight);
                    hMCNumSmallTracksInCylinderNTG->Fill(numSmallTracksInCylinder, ev.weight);
                    hMCTGUnreconstructedHitsInductionNTG->Fill(numUnrecoHitsInduction, ev.weight);
                    hMCTGUnreconstructedHitsCollectionNTG->Fill(numUnrecoHitsCollection, ev.weight);
                }

                // Scan over small track length thresholds and fill 2D histogram
                for (int threshBin = 1; threshBin <= hMCTGNumSmallTracksVsThresh->GetNbinsX(); ++threshBin) {
                    double threshold = hMCTGNumSmallTracksVsThresh->GetXaxis()->GetBinCenter(threshBin);
                    int nSmallTracks = 0;
                    for (size_t trk_idx = 0; trk_idx < ev.recoBeginX.size(); ++trk_idx) {
                        if (trkWCtoTPCMatch[trk_idx]) continue;
                        double trackLength = sqrt(
                            pow(ev.recoEndX.at(trk_idx) - ev.recoBeginX.at(trk_idx), 2) +
                            pow(ev.recoEndY.at(trk_idx) - ev.recoBeginY.at(trk_idx), 2) +
                            pow(ev.recoEndZ.at(trk_idx) - ev.recoBeginZ.at(trk_idx), 2)
                        );
                        if (trackLength < threshold) nSmallTracks++;
                    }
                    hMCTGNumSmallTracksVsThresh->Fill(threshold, nSmallTracks, ev.weight);
                }
            }

            // Look at front-face KE for valid tracks
            if (
                numTGTracksComp <= MAX_NUM_TG_TRACKS &&
                numSmallTracksInCylinder <= ALLOWED_CYLINDER_SMALL_TRACKS
            ) {
                hMCValidFrontFaceKE->Fill(initialKE, ev.weight);
                if (ev.truthPrimaryPDG == -211) {
                    hMCValidFrontFaceKEPion->Fill(WCKE, ev.weight);
                } else if (ev.truthPrimaryPDG == 13) {
                    hMCValidFrontFaceKEMuon->Fill(WCKE, ev.weight);
                } else if (ev.truthPrimaryPDG == 11) {
                    hMCValidFrontFaceKEElectron->Fill(WCKE, ev.weight);
                }
            }

            // Apply basic selection cuts and look at secondary particles
            if (
                numTGTracksComp <= MAX_NUM_TG_TRACKS &&
                numSmallTracksInCylinder <= ALLOWED_CYLINDER_SMALL_TRACKS &&
                !isPrimaryTG
            ) {
                hMCNumCandidateProtons->Fill(tracksNearVertexComp, ev.weight);
                for (auto x : candidateProtonLengths) hMCLengthCandidateProtons->Fill(x, ev.weight);
            }

            // Loop through clusters and see which would be close to random points
            int numClustersInduction = 0; int numClustersCollection = 0;
            int numLargeClustersInduction = 0; int numLargeClustersCollection = 0;

            // Largest cluster
            double largestClusterSizeInduction  = 0; double largestClusterSizeCollection = 0;

            for (size_t iCluster = 0; iCluster < hitClusters.size(); ++iCluster) {
                HitCluster thisCluster = hitClusters[iCluster];
                double clusterSize = thisCluster.clusterSize;

                if (thisCluster.plane == 0) {
                    if (clusterSize > largestClusterSizeInduction) largestClusterSizeInduction = clusterSize;
                    numClustersInduction++;
                    if (isPrimaryTG) hMCTGClusterSizesInduction->Fill(clusterSize);
                    if (numTGTracksComp == 0 && isPrimaryTG) hMCTGClusterSizesInduction0TG->Fill(clusterSize);
                    if (numTGTracksComp <= 1 && isPrimaryTG) hMCTGClusterSizesInduction1TG->Fill(clusterSize);
                    if (numTGTracksComp <= 2 && isPrimaryTG) hMCTGClusterSizesInduction2TG->Fill(clusterSize);
                    if (numTGTracksComp <= N_TG_TRACKS && isPrimaryTG) hMCTGClusterSizesInductionNTG->Fill(clusterSize);
                    if (clusterSize > LARGE_CLUSTER_THRESHOLD) numLargeClustersInduction++;
                }
                else if (thisCluster.plane == 1) {
                    if (clusterSize > largestClusterSizeCollection) largestClusterSizeCollection = clusterSize;
                    numClustersCollection++;
                    if (isPrimaryTG) hMCTGClusterSizesCollection->Fill(clusterSize);
                    if (numTGTracksComp == 0 && isPrimaryTG) hMCTGClusterSizesCollection0TG->Fill(clusterSize);
                    if (numTGTracksComp <= 1 && isPrimaryTG) hMCTGClusterSizesCollection1TG->Fill(clusterSize);
                    if (numTGTracksComp <= 2 && isPrimaryTG) hMCTGClusterSizesCollection2TG->Fill(clusterSize);
                    if (numTGTracksComp <= N_TG_TRACKS && isPrimaryTG) hMCTGClusterSizesCollectionNTG->Fill(clusterSize);
                    if (clusterSize > LARGE_CLUSTER_THRESHOLD) numLargeClustersCollection++;
                }
            }

            if (isPrimaryTG) {
                hMCTGNumClustersInduction->Fill(numClustersInduction, ev.weight);
                hMCTGNumClustersCollection->Fill(numClustersCollection, ev.weight);
                hMCTGLargestClusterInduction->Fill(largestClusterSizeInduction, ev.weight);
                hMCTGLargestClusterCollection->Fill(largestClusterSizeCollection, ev.weight);
                hMCTGNumLargeClustersInduction->Fill(numLargeClustersInduction, ev.weight);
                hMCTGNumLargeClustersCollection->Fill(numLargeClustersCollection, ev.weight);

                if (numTGTracksComp == 0) {
                    hMCTGNumClustersInduction0TG->Fill(numClustersInduction, ev.weight);
                    hMCTGNumClustersCollection0TG->Fill(numClustersCollection, ev.weight);
                    hMCTGLargestClusterInduction0TG->Fill(largestClusterSizeInduction, ev.weight);
                    hMCTGLargestClusterCollection0TG->Fill(largestClusterSizeCollection, ev.weight);
                    hMCTGNumLargeClustersInduction0TG->Fill(numLargeClustersInduction, ev.weight);
                    hMCTGNumLargeClustersCollection0TG->Fill(numLargeClustersCollection, ev.weight);
                }
                if (numTGTracksComp <= 1) {
                    hMCTGNumClustersInduction1TG->Fill(numClustersInduction, ev.weight);
                    hMCTGNumClustersCollection1TG->Fill(numClustersCollection, ev.weight);
                    hMCTGLargestClusterInduction1TG->Fill(largestClusterSizeInduction, ev.weight);
                    hMCTGLargestClusterCollection1TG->Fill(largestClusterSizeCollection, ev.weight);
                    hMCTGNumLargeClustersInduction1TG->Fill(numLargeClustersInduction, ev.weight);
                    hMCTGNumLargeClustersCollection1TG->Fill(numLargeClustersCollection, ev.weight);
                }
                if (numTGTracksComp <= 2) {
                    hMCTGNumClustersInduction2TG->Fill(numClustersInduction, ev.weight);
                    hMCTGNumClustersCollection2TG->Fill(numClustersCollection, ev.weight);
                    hMCTGLargestClusterInduction2TG->Fill(largestClusterSizeInduction, ev.weight);
                    hMCTGLargestClusterCollection2TG->Fill(largestClusterSizeCollection, ev.weight);
                    hMCTGNumLargeClustersInduction2TG->Fill(numLargeClustersInduction, ev.weight);
                    hMCTGNumLargeClustersCollection2TG->Fill(numLargeClustersCollection, ev.weight);
                }
                if (numTGTracksComp <= N_TG_TRACKS) {
                    hMCTGNumClustersInductionNTG->Fill(numClustersInduction, ev.weight);
                    hMCTGNumClustersCollectionNTG->Fill(numClustersCollection, ev.weight);
                    hMCTGLargestClusterInductionNTG->Fill(largestClusterSizeInduction, ev.weight);
                    hMCTGLargestClusterCollectionNTG->Fill(largestClusterSizeCollection, ev.weight);
                    hMCTGNumLargeClustersInductionNTG->Fill(numLargeClustersInduction, ev.weight);
                    hMCTGNumLargeClustersCollectionNTG->Fill(numLargeClustersCollection, ev.weight);
                }
            }
        }

        ////////////////////////////
        // Save truth information //
        ////////////////////////////

        // Scattering only if degree > THRESHOLD and energy > THRESHOLD
        double scatteringAngle  = -9999;
        double scatteringEnergy = -9999;

        // Outgoing pion KE [GeV] of the interaction that decided scatter vs absorption (-1 if not a scatter candidate)
        double decidingPionKE = -1;
        
        // Modify scatterings
        if (ev.backgroundType == 12 || ev.backgroundType == 6) {
            if (ev.backgroundType == 12) {
                scatteringAngle  = ev.trajectoryInteractionAngle;
                scatteringEnergy = ev.trajectoryInteractionKE;
            }
            else if (ev.backgroundType == 6) {
                scatteringAngle  = ev.truthScatteringAngle;
                scatteringEnergy = ev.truthScatteredPionKE;
            }

            if (verbose) std::cout << "Checking if elastic scattering is above threshold, with angle " << scatteringAngle << " and KE " << scatteringEnergy << std::endl;

            // If outgoing pion below threshold, absorption
            if (scatteringEnergy >= PION_SCATTERING_ENERGY_THRESHOLD && scatteringAngle >= SCATTERING_ANGLE_THRESHOLD) decidingPionKE = scatteringEnergy;
            if (scatteringEnergy < PION_SCATTERING_ENERGY_THRESHOLD) {
                decidingPionKE = scatteringEnergy;
                if (ev.backgroundType == 12) ev.backgroundType = 0;
                else if (ev.backgroundType == 6) {
                    int tempNumVisibleProtons = 0;
                    for (int i = 0; i < ev.truthPrimaryDaughtersPDG.size(); ++i) {
                        if (
                            ev.truthPrimaryDaughtersPDG.at(i) == 2212 &&
                            ev.truthPrimaryDaughtersProcess.at(i) == "pi-Inelastic" &&
                            ev.truthPrimaryDaughtersKE.at(i) >= PROTON_ENERGY_LOWER_BOUND &&
                            ev.truthPrimaryDaughtersKE.at(i) <= PROTON_ENERGY_UPPER_BOUND
                        ) {
                            tempNumVisibleProtons++;
                        }
                    }
                    if (tempNumVisibleProtons == 0) ev.backgroundType = 0;
                    else ev.backgroundType = 1;
                    ev.numVisibleProtons = tempNumVisibleProtons;
                }
            }
            // If pion above threshold but angle not large enough, go to next interaction and check there
            else if (scatteringAngle < SCATTERING_ANGLE_THRESHOLD) {
                scatteringsModified++;
                // Use secondary interaction for 
                for (int iInteraction = 0; iInteraction < ev.secondaryInteractionTypes.size(); ++iInteraction) {
                    int currentInteraction = ev.secondaryInteractionTypes.at(iInteraction);
                    scatteringAngle        = ev.secondaryInteractionAngle.at(iInteraction);
                    scatteringEnergy       = ev.secondaryInteractionInteractingKE.at(iInteraction);

                    // Get scattering energy for inelastic scattering from outgoing pion kinematics
                    if (currentInteraction == 6) {
                        for (int i = 0; i < ev.secondaryInteractionDaughtersPDG.at(iInteraction).size(); ++i) {
                            if (ev.secondaryInteractionDaughtersPDG.at(iInteraction)[i] == -211) {
                                scatteringEnergy = ev.secondaryInteractionDaughtersKE.at(iInteraction)[i];
                                break;
                            }
                        }
                    }

                    // Add incident slices true contributions
                    for (int iContribution = 0; iContribution < ev.secondaryIncidentKEContributions.at(iInteraction).size(); ++iContribution) {
                        ev.trueIncidentKEContributions.push_back(ev.secondaryIncidentKEContributions.at(iInteraction)[iContribution]);
                    }

                    // If scattering but outgoing below threshold, absorption
                    if (
                        (currentInteraction == 6 || currentInteraction == 12) &&
                        scatteringEnergy < PION_SCATTERING_ENERGY_THRESHOLD
                    ) {
                        decidingPionKE = scatteringEnergy;
                        if (currentInteraction == 12) ev.backgroundType = 0;
                        else if (currentInteraction == 6) {
                            int tempNumVisibleProtons = 0;
                            for (int i = 0; i < ev.secondaryInteractionDaughtersPDG.at(iInteraction).size(); ++i) {
                                if (
                                    ev.secondaryInteractionDaughtersPDG.at(iInteraction)[i] == 2212 &&
                                    ev.secondaryInteractionDaughtersKE.at(iInteraction)[i] >= PROTON_ENERGY_LOWER_BOUND &&
                                    ev.secondaryInteractionDaughtersKE.at(iInteraction)[i] <= PROTON_ENERGY_UPPER_BOUND
                                ) {
                                    tempNumVisibleProtons++;
                                }
                            }
                            if (tempNumVisibleProtons == 0) ev.backgroundType = 0;
                            else ev.backgroundType = 1;
                            ev.numVisibleProtons = tempNumVisibleProtons;
                        }
                        ev.truthPrimaryVertexKE = ev.secondaryInteractionInteractingKE.at(iInteraction);
                        ev.truthPrimaryVertexX  = ev.secondaryInteractionXPosition.at(iInteraction);
                        ev.truthPrimaryVertexY  = ev.secondaryInteractionYPosition.at(iInteraction);
                        ev.truthPrimaryVertexZ  = ev.secondaryInteractionZPosition.at(iInteraction);
                        break;
                    }
                    // If scattering energy above threshold but angle not large enough, keep going
                    else if (
                        (currentInteraction == 6 || currentInteraction == 12) &&
                        scatteringAngle < SCATTERING_ANGLE_THRESHOLD
                    ) {
                        // We want to keep going
                        continue;
                    } else {
                        // We found non-scattering interaction or scattering interaction with angle and energy above our threshold value
                        if (currentInteraction == 6 || currentInteraction == 12) decidingPionKE = scatteringEnergy;
                        ev.backgroundType       = currentInteraction;
                        ev.truthPrimaryVertexKE = ev.secondaryInteractionInteractingKE.at(iInteraction);
                        ev.truthPrimaryVertexX  = ev.secondaryInteractionXPosition.at(iInteraction);
                        ev.truthPrimaryVertexY  = ev.secondaryInteractionYPosition.at(iInteraction);
                        ev.truthPrimaryVertexZ  = ev.secondaryInteractionZPosition.at(iInteraction);
                        break;
                    }
                }
            }
        }

        // Further classify muon backgrounds
        int muonType = -1; // 0: through-going, 1: decaying, 2: capture at rest
        if (ev.backgroundType == 2) {
            if (!isWithinReducedVolume(ev.truthPrimaryVertexX, ev.truthPrimaryVertexY, ev.truthPrimaryVertexZ)) {
                // through-going muon
                muonType = 0;
            } else {
                bool sawElectron = false;
                for (int i = 0; i < ev.truthPrimaryDaughtersPDG.size(); ++i) {
                    if (ev.truthPrimaryDaughtersProcess.at(i) == "muMinusCaptureAtRest") {
                        // muon capture at rest
                        muonType = 2;
                        break;
                    }
                    if (ev.truthPrimaryDaughtersPDG.at(i) == 11) {
                        sawElectron = true;
                    }
                }

                if (muonType == -1 && sawElectron) {
                    // muon decay
                    muonType = 1;
                }
            }
            
            if (muonType != 0 && muonType != 1 && muonType != 2) {
                // I don't know what this event is
                muonType = 3;
            }

            hTrueMuonTypes->Fill(muonType, ev.weight);
        }

        ///////////////////////////
        // Fill true interacting //
        ///////////////////////////

        if (verbose) std::cout << "Original interacting KE: " << ev.truthPrimaryVertexKE << std::endl;
        if (ev.trueIncidentKEContributions.size() == 0) ev.truthPrimaryVertexKE = 0;
        else ev.truthPrimaryVertexKE = ev.trueIncidentKEContributions.back() / 1000.0;
        if (verbose) for (const auto& ke : ev.trueIncidentKEContributions) {std::cout << ke << " ";}
        if (verbose) if (ev.trueIncidentKEContributions.size() > 0) std::cout << std::endl;
        if (verbose) std::cout << "Final interacting KE: " << ev.truthPrimaryVertexKE << std::endl;

        // Get true energy bin
        int TrueEnergyBin = getBin(ev.truthPrimaryVertexKE * 1000, ARRAY_KE_BINS);

        // Add true incident KE
        if (ev.validTrueIncidentKE) {
            for (double x : ev.trueIncidentKEContributions) hTrueIncidentKE->Fill(x, ev.weight);
        }

        // Fill in true interaction energy histograms
        if (ev.backgroundType == 0) {
            hTrueAbs0pKE->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            hTrueAllKE->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
        } else if (ev.backgroundType == 1) {
            hTrueAbsNpKE->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            hTrueAllKE->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
        } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
            hTrueScatterKE->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            hTrueAllKE->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
        } else if (ev.backgroundType == 7) {
            hTrueChExchKE->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            hTrueAllKE->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
        } else if (
            ev.backgroundType == 8 ||
            ev.backgroundType == 9 ||
            ev.backgroundType == 10 ||
            ev.backgroundType == 11
        ) {
            hTrueOtherKE->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            hTrueAllKE->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
        }
        hTotalEvents->Fill(ev.backgroundType, ev.weight);

        //////////////////////
        // WC2TPC match cut //
        //////////////////////

        // If no track matched to wire-chamber, skip
        if (!ev.WC2TPCMatch || ev.WC2TPCsize != 1) {
            if (ev.backgroundType == 0) {
                hTrueAbs0pKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                hTrueAbs0pKERejDataProds->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            } else if (ev.backgroundType == 1) {
                hTrueAbsNpKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                hTrueAbsNpKERejDataProds->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
                hTrueScatterKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                hTrueScatterKERejDataProds->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            } else if (ev.backgroundType == 7) {
                hTrueChExchKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            }
            continue;
        }
        hDataProdsAndWC2TPC->Fill(ev.backgroundType, ev.weight);

        // Ho-style composition fit inputs
        {
            int idx = ev.truthPrimaryPDG == -211 ? 0 : ev.truthPrimaryPDG == 13 ? 1 : ev.truthPrimaryPDG == 11 ? 2 : -1;
            double sl = HoSignedLength(ev.WC2TPCPrimaryBeginX, ev.WC2TPCPrimaryBeginY, ev.WC2TPCPrimaryBeginZ, ev.WC2TPCPrimaryEndX, ev.WC2TPCPrimaryEndY, ev.WC2TPCPrimaryEndZ);
            if (idx >= 0) (sl >= 0 ? hHoIntLen[idx] : hHoNonIntLen[idx])->Fill(std::fabs(sl), ev.weight);
        }

        //////////////////////////////////
        // Check WC/front-face momentum //
        //////////////////////////////////

        hWCKE->Fill(WCKE, ev.weight);
        if (ev.truthPrimaryPDG == -211) {
            hWCKEPion->Fill(WCKE, ev.weight);
        } else if (ev.truthPrimaryPDG == 13) {
            hWCKEMuon->Fill(WCKE, ev.weight);
        } else if (ev.truthPrimaryPDG == 11) {
            hWCKEElectron->Fill(WCKE, ev.weight);
        }

        hFrontFaceKE->Fill(initialKE, ev.weight);
        hFrontFaceKENoWeight->Fill(initialKE, CompositionCVWeight(ev.truthPrimaryPDG));
        if (ev.truthPrimaryPDG == -211) {
            hFrontFaceKEPion->Fill(initialKE, ev.weight);
            hFrontFaceKEPionNoWeight->Fill(initialKE, CompositionCVWeight(ev.truthPrimaryPDG));
        } else if (ev.truthPrimaryPDG == 13) {
            hFrontFaceKEMuon->Fill(initialKE, ev.weight);
            hFrontFaceKEMuonNoWeight->Fill(initialKE, CompositionCVWeight(ev.truthPrimaryPDG));
        } else if (ev.truthPrimaryPDG == 11) {
            hFrontFaceKEElectron->Fill(initialKE, ev.weight);
            hFrontFaceKEElectronNoWeight->Fill(initialKE, CompositionCVWeight(ev.truthPrimaryPDG));
        }

        /////////////////////
        // Reco efficiency //
        /////////////////////

        for (size_t i = 0; i < ev.truthPrimaryDaughtersPDG.size(); ++i) {
            if (ev.truthPrimaryDaughtersPDG.at(i) == 2212) {
                hAllSecondaryProtons->Fill(ev.truthPrimaryDaughtersKE.at(i), ev.weight);
            } else if (ev.truthPrimaryDaughtersPDG.at(i) == -211) {
                hAllSecondaryPions->Fill(ev.truthPrimaryDaughtersKE.at(i), ev.weight);
            }
        }

        //////////////////////////////////////
        // Back to classification algorithm //
        //////////////////////////////////////

        ///////////////////////
        // Primary track PID //
        ///////////////////////

        int totalCaloPoints = ev.wcMatchDEDX.size();
        int nRemoveOutliers = 2;
        int nRemoveEnds     = 3;
        int minPoints       = 5;

        // Get chi^2 fits, primary tracks are already checked for reversal in first module
        double pionChi2   = computeReducedChi2(  gPion, ev.wcMatchResR, ev.wcMatchDEDX, false, totalCaloPoints, nRemoveOutliers, nRemoveEnds);
        double MIPChi2    = computeReducedChi2(gMuonTG, ev.wcMatchResR, ev.wcMatchDEDX, false, totalCaloPoints, nRemoveOutliers, nRemoveEnds);
        double protonChi2 = computeReducedChi2(gProton, ev.wcMatchResR, ev.wcMatchDEDX, false, totalCaloPoints, nRemoveOutliers, nRemoveEnds);

        double minStitchedChi2 = std::numeric_limits<double>::max();
        int bestBreakPoint = -1;
        if (totalCaloPoints >= 4 * nRemoveEnds + 2 * nRemoveOutliers + 2 * minPoints) {
            for (int caloBreakPoint = 2 * nRemoveEnds + nRemoveOutliers + minPoints; caloBreakPoint < totalCaloPoints - (2 * nRemoveEnds + nRemoveOutliers + minPoints); ++caloBreakPoint) {
                std::vector<double> leftResR(ev.wcMatchResR.begin(), ev.wcMatchResR.begin() + caloBreakPoint);
                std::vector<double> leftDEDX(ev.wcMatchDEDX.begin(), ev.wcMatchDEDX.begin() + caloBreakPoint);

                std::vector<double> rightResR(ev.wcMatchResR.begin() + caloBreakPoint, ev.wcMatchResR.end());
                std::vector<double> rightDEDX(ev.wcMatchDEDX.begin() + caloBreakPoint, ev.wcMatchDEDX.end());

                // Shift right-hand side to fix r.r.
                for (int i = 0; i < rightResR.size(); ++i) {
                    rightResR[i] = rightResR[i] - rightResR[0];
                }

                double chi2LHS = computeReducedChi2(gProton, leftResR, leftDEDX, false, leftResR.size(), nRemoveOutliers, nRemoveEnds);
                double chi2RHS = computeReducedChi2(gMuonTG, rightResR, rightDEDX, false, rightResR.size(), nRemoveOutliers, nRemoveEnds);

                double totalChi2 = (chi2LHS * leftResR.size() + chi2RHS * rightResR.size()) / totalCaloPoints;
                
                if (totalChi2 < minStitchedChi2) {
                    minStitchedChi2 = totalChi2;
                    bestBreakPoint  = caloBreakPoint;
                }
            }
        }

        // Get smallest chi^2 value for primary track
        double minChi2 = std::min({minStitchedChi2, pionChi2, MIPChi2, protonChi2});
        if (verbose) std::cout << "Chi2 results:" << std::endl;
        if (verbose) std::cout << "    Pion: " << pionChi2 << std::endl;
        if (verbose) std::cout << "    MIP: " << MIPChi2 << std::endl;
        if (verbose) std::cout << "    Proton: " << protonChi2 << std::endl;
        if (verbose) std::cout << "    Stitch: " << minStitchedChi2 << std::endl;

        // If primary track stitched, get break point, otherwise break point is end of track
        double breakPointX = ev.WC2TPCPrimaryEndX; 
        double breakPointY = ev.WC2TPCPrimaryEndY; 
        double breakPointZ = ev.WC2TPCPrimaryEndZ;
        if (minChi2 == minStitchedChi2) {
            breakPointX = ev.wcMatchXPos.at(bestBreakPoint);
            breakPointY = ev.wcMatchYPos.at(bestBreakPoint);
            breakPointZ = ev.wcMatchZPos.at(bestBreakPoint);
        }

        // Check reco efficiency
        for (size_t trk_idx = 0; trk_idx < ev.recoBeginX.size(); ++trk_idx) {
            if (trkWCtoTPCMatch[trk_idx]) continue;

            // Find out track PDG
            int trackPDG = 0; double trackKE = 0.0;
            for (size_t true_idx = 0; true_idx < geant_list_size; ++true_idx) {
                if (trkg4id[trk_idx] == TrackId[true_idx]) {
                    trackPDG = pdg[true_idx];
                    trackKE  = Eng[true_idx] - Mass[true_idx];
                    break;
                }
            }

            // Have to re-check track ordering for stitched case
            double distanceFromStart = distance(
                ev.recoBeginX.at(trk_idx), breakPointX, 
                ev.recoBeginY.at(trk_idx), breakPointY,
                ev.recoBeginZ.at(trk_idx), breakPointZ
            );
            double distanceFromEnd = distance(
                ev.recoEndX.at(trk_idx), breakPointX, 
                ev.recoEndY.at(trk_idx), breakPointY,
                ev.recoEndZ.at(trk_idx), breakPointZ
            );

            if (distanceFromStart < VERTEX_RADIUS || distanceFromEnd < VERTEX_RADIUS) {
                if (trackPDG == 2212) {
                    hRecoSecondaryProtons->Fill(trackKE, ev.weight);
                } else if (trackPDG == -211) {
                    hRecoSecondaryPions->Fill(trackKE, ev.weight);
                }
            }
        }

        ////////////////////////////////
        // Cylinder and TG track cuts //
        ////////////////////////////////

        int numTGTracks              = 0;
        int numSmallTracksInCylinder = 0;
        int numTracksInCylinder      = 0;

        for (int trk_idx = 0; trk_idx < ev.recoBeginX.size(); ++trk_idx) {
            if (trkWCtoTPCMatch[trk_idx]) continue;

            // Check if track is through-going
            if (
                !isWithinReducedVolume(ev.recoBeginX.at(trk_idx), ev.recoBeginY.at(trk_idx), ev.recoBeginZ.at(trk_idx)) &&
                !isWithinReducedVolume(ev.recoEndX.at(trk_idx), ev.recoEndY.at(trk_idx), ev.recoEndZ.at(trk_idx))
            ) numTGTracks++;

            double trackLength = sqrt(
                pow(ev.recoEndX.at(trk_idx) - ev.recoBeginX.at(trk_idx), 2) +
                pow(ev.recoEndY.at(trk_idx) - ev.recoBeginY.at(trk_idx), 2) +
                pow(ev.recoEndZ.at(trk_idx) - ev.recoBeginZ.at(trk_idx), 2)
            );

            bool startInCylinder = IsPointInsideTrackCylinder(
                &wcX, &wcY, &wcZ,
                ev.recoBeginX.at(trk_idx), ev.recoBeginY.at(trk_idx), ev.recoBeginZ.at(trk_idx),
                CYLINDER_RADIUS
            );
            bool endInCylinder = IsPointInsideTrackCylinder(
                &wcX, &wcY, &wcZ,
                ev.recoEndX.at(trk_idx), ev.recoEndY.at(trk_idx), ev.recoEndZ.at(trk_idx),
                CYLINDER_RADIUS
            );

            if (startInCylinder && endInCylinder) numTracksInCylinder++;

            if (
                startInCylinder && endInCylinder &&
                trackLength < CYLINDER_SMALL_TRACK
            ) {
                numSmallTracksInCylinder++;
            }
        }
        
        // Save data about TG tracks
        if (ev.backgroundType == 0) {
            hNumTGTracksAbs0p->Fill(numTGTracks, ev.weight);
            hNumTGTracksPrimaryPion->Fill(numTGTracks, ev.weight);
        } else if (ev.backgroundType == 1) {
            hNumTGTracksAbsNp->Fill(numTGTracks, ev.weight);
            hNumTGTracksPrimaryPion->Fill(numTGTracks, ev.weight);
        } else if (ev.backgroundType == 2) {
            hNumTGTracksMuon->Fill(numTGTracks, ev.weight);
            hNumTGTracksPrimaryMuon->Fill(numTGTracks, ev.weight);
        } else if (ev.backgroundType == 3) {
            hNumTGTracksElectron->Fill(numTGTracks, ev.weight);
            hNumTGTracksPrimaryElectron->Fill(numTGTracks, ev.weight);
        } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
            hNumTGTracksScatter->Fill(numTGTracks, ev.weight);
            hNumTGTracksPrimaryPion->Fill(numTGTracks, ev.weight);
        } else if (ev.backgroundType == 7) {
            hNumTGTracksChExch->Fill(numTGTracks, ev.weight);
            hNumTGTracksPrimaryPion->Fill(numTGTracks, ev.weight);
        } else {
            hNumTGTracksOther->Fill(numTGTracks, ev.weight);
            hNumTGTracksPrimaryPion->Fill(numTGTracks, ev.weight);
        }

        // Grab data about number of events with each cutoff
        if (numTGTracks <= 0) eventCount0TG++;
        if (numTGTracks <= 1) eventCount1TG++;
        if (numTGTracks <= 2) eventCount2TG++;

        // Secondary studies: save events for event displays (selected events, and events rejected at each selection stage).
        // Before the primary PID the vertex is the end of the WC-matched track; the KE at the vertex and the secondary
        // summary are only available once they have been computed.
        auto saveEvent = [&](TTree* tree, int category, int stage, double vx, double vy, double vz, double ke, const std::string& tracksSummary, int stitched) {
            selCategory   = category;
            selStage      = stage;
            selFile       = Chain->GetCurrentFile()->GetName();
            selEntry      = Chain->GetTree()->GetReadEntry();
            selRun        = run; selSubrun = subrun; selEvent = event;
            selBackground = ev.backgroundType;
            selWeight     = ev.weight;
            selTrueVertexX = ev.truthPrimaryVertexX; selTrueVertexY = ev.truthPrimaryVertexY; selTrueVertexZ = ev.truthPrimaryVertexZ;
            selVertexX    = vx; selVertexY = vy; selVertexZ = vz;
            selKE         = ke;
            selTracks     = tracksSummary;
            selStitched   = stitched;
            tree->Fill();
        };
        auto saveRejected = [&](int stage, double vx, double vy, double vz, double ke = -1, const std::string& tracksSummary = "", int stitched = 0) {
            if (numSavedRejected[stage] >= MAX_SAVED_REJECTED_PER_STAGE) return;
            numSavedRejected[stage]++;
            saveEvent(tRejected, -1, stage, vx, vy, vz, ke, tracksSummary, stitched);
        };

        // Perform TG track cut
        if (numTGTracks > MAX_NUM_TG_TRACKS) {
            saveRejected(1, ev.WC2TPCPrimaryEndX, ev.WC2TPCPrimaryEndY, ev.WC2TPCPrimaryEndZ);
            continue;
        }
        hNotManyTGTracks->Fill(ev.backgroundType, ev.weight);

        // Save data about small tracks in cylinder
        if (ev.truthPrimaryPDG == -211) {
            hSmallTrksInCylinderPions->Fill(numSmallTracksInCylinder, ev.weight);
        } else if (ev.truthPrimaryPDG == 13) {
            hSmallTrksInCylinderMuons->Fill(numSmallTracksInCylinder, ev.weight);
        } else if (ev.truthPrimaryPDG == 11) {
            hSmallTrksInCylinderElectrons->Fill(numSmallTracksInCylinder, ev.weight);
        }
        hSmallTrksInCylinder->Fill(numSmallTracksInCylinder, ev.weight);

        // Cut on small tracks
        if (numSmallTracksInCylinder > ALLOWED_CYLINDER_SMALL_TRACKS) {
            if (ev.backgroundType == 0) {
                hTrueAbs0pKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                hTrueAbs0pKERejElectron->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            } else if (ev.backgroundType == 1) {
                hTrueAbsNpKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                hTrueAbsNpKERejElectron->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
                hTrueScatterKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                hTrueScatterKERejElectron->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            } else if (ev.backgroundType == 7) {
                hTrueChExchKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            }
            saveRejected(2, ev.WC2TPCPrimaryEndX, ev.WC2TPCPrimaryEndY, ev.WC2TPCPrimaryEndZ);
            continue;
        }
        hNotAnElectron->Fill(ev.backgroundType, ev.weight);

        //////////////////////////////
        // Save stuff after pion ID //
        //////////////////////////////

        hFrontFacePionKE->Fill(initialKE, ev.weight);
        if (ev.truthPrimaryPDG == -211) {
            hFrontFacePionKEPion->Fill(initialKE, ev.weight);
        } else if (ev.truthPrimaryPDG == 13) {
            hFrontFacePionKEMuon->Fill(initialKE, ev.weight);
        } else if (ev.truthPrimaryPDG == 11) {
            hFrontFacePionKEElectron->Fill(initialKE, ev.weight);
        }

        //////////////////////
        // Incident KE fill //
        int muFitNumSlices = 0; // number of incident-flux entries for this event (muon fraction fit)
        //////////////////////

        // Check these are in order
        bool reverseBack = false;
        if (ev.wcMatchZPos.size() > 1 && ev.wcMatchZPos.front() > ev.wcMatchZPos.back()) {
            std::reverse(ev.wcMatchDEDX.begin(), ev.wcMatchDEDX.end());
            std::reverse(ev.wcMatchPitch.begin(), ev.wcMatchPitch.end());
            std::reverse(ev.wcMatchEDep.begin(), ev.wcMatchEDep.end());
            std::reverse(ev.wcMatchXPos.begin(), ev.wcMatchXPos.end());
            std::reverse(ev.wcMatchYPos.begin(), ev.wcMatchYPos.end());
            std::reverse(ev.wcMatchZPos.begin(), ev.wcMatchZPos.end());
            reverseBack = true;
        }

        double energyDeposited = 0.0;
        for (size_t iDep = 0; iDep < ev.wcMatchDEDX.size(); ++iDep) {
            // If we are past detected breaking point, exit loop
            if (ev.wcMatchZPos.at(iDep) > breakPointZ) break;

            // Fill histograms
            if (isWithinReducedVolume(ev.wcMatchXPos.at(iDep), ev.wcMatchYPos.at(iDep), ev.wcMatchZPos.at(iDep))) {
                hTrackPitch->Fill(ev.wcMatchPitch.at(iDep), ev.weight);
                hTrackdEdx->Fill(ev.wcMatchDEDX.at(iDep), ev.weight);
                if (ev.truthPrimaryPDG == -211) {
                    hTrackPitchPion->Fill(ev.wcMatchPitch.at(iDep), ev.weight);
                    hTrackdEdxPion->Fill(ev.wcMatchDEDX.at(iDep), ev.weight);
                } else if (ev.truthPrimaryPDG == 13) {
                    hTrackPitchMuon->Fill(ev.wcMatchPitch.at(iDep), ev.weight);
                    hTrackdEdxMuon->Fill(ev.wcMatchDEDX.at(iDep), ev.weight);
                } else if (ev.truthPrimaryPDG == 11) {
                    hTrackPitchElectron->Fill(ev.wcMatchPitch.at(iDep), ev.weight);
                    hTrackdEdxElectron->Fill(ev.wcMatchDEDX.at(iDep), ev.weight);
                }
            }            

            // If larger than threshold, continue
            if (ev.wcMatchDEDX.at(iDep) > HIT_DEDX_THRESHOLD) continue;

            // Else, add to energy deposited so far
            energyDeposited += ev.wcMatchEDep.at(iDep);

            // Add to incident KE if inside reduced volume
            if (isWithinReducedVolume(ev.wcMatchXPos.at(iDep), ev.wcMatchYPos.at(iDep), ev.wcMatchZPos.at(iDep))) {
                hIncidentKE->Fill(initialKE - energyDeposited, ev.weight);
                hIncidentKEFine->Fill(initialKE - energyDeposited, ev.weight);
                muFitNumSlices++;

                // Background breakdown
                if (ev.truthPrimaryPDG == -211) {
                    hIncidentKEPion->Fill(initialKE - energyDeposited, ev.weight);
                    hIncidentKEPionFine->Fill(initialKE - energyDeposited, ev.weight);
                } else if (ev.truthPrimaryPDG == 13) {
                    hIncidentKEMuon->Fill(initialKE - energyDeposited, ev.weight);
                    hIncidentKEMuonFine->Fill(initialKE - energyDeposited, ev.weight);
                } else if (ev.truthPrimaryPDG == 11) {
                    hIncidentKEElectron->Fill(initialKE - energyDeposited, ev.weight);
                    hIncidentKEElectronFine->Fill(initialKE - energyDeposited, ev.weight);
                }
            }
        }
        double energyAtVertex = initialKE - energyDeposited;

        // Muon fraction fit inputs
        int muFitIdx = muFitSpeciesIndex(ev.truthPrimaryPDG);
        if (muFitIdx >= 0) {
            hMuFitVertexZ[muFitIdx]->Fill(breakPointZ, ev.weight);
            hMuFitSlices[muFitIdx]->Fill(muFitNumSlices, ev.weight);
        }
        if (muFitIdx == 0) {
            const double margin = 2.0; // cm from the TPC boundary
            bool endsInside =
                ev.truthPrimaryVertexX > minX + margin && ev.truthPrimaryVertexX < maxX - margin &&
                ev.truthPrimaryVertexY > minY + margin && ev.truthPrimaryVertexY < maxY - margin &&
                ev.truthPrimaryVertexZ > minZ + margin && ev.truthPrimaryVertexZ < maxZ - margin;
            int idx = endsInside ? 3 : 4;
            hMuFitVertexZ[idx]->Fill(breakPointZ, ev.weight);
            hMuFitSlices[idx]->Fill(muFitNumSlices, ev.weight);
        }

        if (reverseBack) {
            std::reverse(ev.wcMatchDEDX.begin(), ev.wcMatchDEDX.end());
            std::reverse(ev.wcMatchPitch.begin(), ev.wcMatchPitch.end());
            std::reverse(ev.wcMatchEDep.begin(), ev.wcMatchEDep.end());
            std::reverse(ev.wcMatchXPos.begin(), ev.wcMatchXPos.end());
            std::reverse(ev.wcMatchYPos.begin(), ev.wcMatchYPos.end());
            std::reverse(ev.wcMatchZPos.begin(), ev.wcMatchZPos.end());
        }

        // Contained pion-like candidates for the upstream energy-loss study: primary ends inside the TPC and is more
        // pion- than proton-like. Filled before the reduced-volume and PID cuts (flags stored) to keep the statistics
        {
            const double m = 2.0; // cm from the TPC boundary
            bool contained = breakPointX > minX + m && breakPointX < maxX - m && breakPointY > minY + m && breakPointY < maxY - m && breakPointZ < maxZ - m;
            if (contained && pionChi2 < protonChi2) {
            spInRV = isWithinReducedVolume(breakPointX, breakPointY, breakPointZ); spPionBest = (minChi2 == pionChi2);
            spPitch.assign(ev.wcMatchPitch.begin(), ev.wcMatchPitch.end());
            spWCKE = WCKE; spELossUsed = calculatedEnLoss; spInitialKE = initialKE; spWC4X = ev.WC4PrimaryX;
            spHaloDisc = 0.0733 * onTheFlyPxForLoss + 1.3 * ev.WC4PrimaryX - 31;
            spRRMax = ev.wcMatchResR.empty() ? 0 : *std::max_element(ev.wcMatchResR.begin(), ev.wcMatchResR.end());
            spStraightLen = distance(ev.WC2TPCPrimaryBeginX, ev.WC2TPCPrimaryEndX, ev.WC2TPCPrimaryBeginY, ev.WC2TPCPrimaryEndY, ev.WC2TPCPrimaryBeginZ, ev.WC2TPCPrimaryEndZ);
            spStartZ = std::min(ev.WC2TPCPrimaryBeginZ, ev.WC2TPCPrimaryEndZ);
            spEndX = breakPointX; spEndY = breakPointY; spEndZ = breakPointZ;
            spPionChi2 = pionChi2; spMIPChi2 = MIPChi2; spProtonChi2 = protonChi2; spStitchChi2 = minStitchedChi2;
            spTrueFFKE = ev.truthFrontFaceKE; spTrueFFZ = ev.truthFrontFaceZ;
            spWeight = ev.weight; spNCalo = ev.wcMatchDEDX.size();
            spTruePDG = ev.truthPrimaryPDG; spBackground = ev.backgroundType;
            spDEDX.assign(ev.wcMatchDEDX.begin(), ev.wcMatchDEDX.end()); spRR.assign(ev.wcMatchResR.begin(), ev.wcMatchResR.end());
            tStopPion->Fill();
            }
        }

        ////////////////////////
        // Reduced volume cut //
        ////////////////////////

        if (!isWithinReducedVolume(breakPointX, breakPointY, breakPointZ)) {
            if (ev.backgroundType == 0) {
                hTrueAbs0pKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                hTrueAbs0pKERejRedVol->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            } else if (ev.backgroundType == 1) {
                hTrueAbsNpKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                hTrueAbsNpKERejRedVol->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
                hTrueScatterKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                hTrueScatterKERejRedVol->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            } else if (ev.backgroundType == 7) {
                hTrueChExchKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            }
            saveRejected(3, breakPointX, breakPointY, breakPointZ, energyAtVertex);
            continue;
        }
        hPrimaryInRedVol->Fill(ev.backgroundType, ev.weight);

        /////////////////////
        // Primary PID cut //
        /////////////////////

        if (minChi2 == pionChi2 || minChi2 == protonChi2) {
            if (ev.backgroundType == 0) {
                hTrueAbs0pKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                hTrueAbs0pKERejPID->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            } else if (ev.backgroundType == 1) {
                hTrueAbsNpKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                hTrueAbsNpKERejPID->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
                hTrueScatterKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                hTrueScatterKERejPID->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            } else if (ev.backgroundType == 7) {
                hTrueChExchKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            }
            saveRejected(4, breakPointX, breakPointY, breakPointZ, energyAtVertex);
            continue;
        }
        hPrimaryPID->Fill(ev.backgroundType, ev.weight);

        /////////////////////////
        // Secondary track PID //
        /////////////////////////

        int secondaryTaggedPion   = 0;
        int secondaryTaggedProton = 0;
        int secondaryTaggedOther  = 0;

        int otherTaggedPion   = 0;
        int otherTaggedProton = 0;

        // Secondary studies: PID outcome of reco tracks matched to each true particle
        std::map<int, std::array<bool, 5>> secMatchedTags; // g4 id -> {reco, pion chi2, pion any, proton chi2, proton any}

        // Secondary studies: leading proton-tagged track and per-track summary for event displays
        double secLeadProtonKE = -1, secLeadProtonCos = -2; int secLeadProtonCat = -1;
        std::vector<SecTrackInfo> secTracksNearVertex; // filled into hSelSecRecoKE once the event is classified
        std::string secTrackSummary;

        for (size_t trk_idx = 0; trk_idx < ev.recoBeginX.size(); ++trk_idx) {
            if (trkWCtoTPCMatch[trk_idx]) continue;

            // Find out track PDG
            int trackPDG = 0; double trackKE = 0.0;
            for (size_t true_idx = 0; true_idx < geant_list_size; ++true_idx) {
                if (trkg4id[trk_idx] == TrackId[true_idx]) {
                    trackPDG = pdg[true_idx];
                    trackKE  = Eng[true_idx] - Mass[true_idx];
                    break;
                }
            }

            // Have to re-check track ordering for stitched case
            double distanceFromStart = distance(
                ev.recoBeginX.at(trk_idx), breakPointX, 
                ev.recoBeginY.at(trk_idx), breakPointY,
                ev.recoBeginZ.at(trk_idx), breakPointZ
            );
            double distanceFromEnd = distance(
                ev.recoEndX.at(trk_idx), breakPointX, 
                ev.recoEndY.at(trk_idx), breakPointY,
                ev.recoEndZ.at(trk_idx), breakPointZ
            );
            
            double thisTrackLength = sqrt(
                pow(ev.recoBeginX.at(trk_idx) - ev.recoEndX.at(trk_idx), 2) +
                pow(ev.recoBeginY.at(trk_idx) - ev.recoEndY.at(trk_idx), 2) + 
                pow(ev.recoBeginZ.at(trk_idx) - ev.recoEndZ.at(trk_idx), 2)
            );

            if ((distanceFromStart < VERTEX_RADIUS || distanceFromEnd < VERTEX_RADIUS)) {
                std::vector<double> secondaryDEDX = ev.recoDEDX.at(trk_idx);
                std::vector<double> secondaryResR = ev.recoResR.at(trk_idx);

                bool secondaryReversed  = false;
                bool originallyReversed = ev.isTrackInverted.at(trk_idx);
                if (distanceFromEnd < distanceFromStart) secondaryReversed = true;
                // If it was originally reversed, we do not reverse again
                if (originallyReversed && secondaryReversed) secondaryReversed = false; 

                double pionChi2          = computeReducedChi2(gPion, secondaryResR, secondaryDEDX, secondaryReversed, secondaryDEDX.size(), nRemoveOutliers, nRemoveEnds);
                double protonChi2        = computeReducedChi2(gProton, secondaryResR, secondaryDEDX, secondaryReversed, secondaryDEDX.size(), nRemoveOutliers, nRemoveEnds);
                double secondaryMeanDEDX = meanDEDX(secondaryDEDX, secondaryReversed, MEAN_DEDX_NUM_TRAJ_POINTS);

                // Secondary studies
                {
                    bool tagPionChi2   = (pionChi2 < PION_CHI2_PION_VALUE) && (protonChi2 > PROTON_CHI2_PION_VALUE);
                    bool tagProtonChi2 = !tagPionChi2 && (pionChi2 > PION_CHI2_PROTON_VALUE) && (protonChi2 < PROTON_CHI2_PROTON_VALUE);
                    bool tagByDEDX     = !tagPionChi2 && !tagProtonChi2;
                    bool tagPionDEDX   = tagByDEDX && (secondaryMeanDEDX <= MEAN_DEDX_THRESHOLD);
                    bool tagProtonDEDX = tagByDEDX && (secondaryMeanDEDX > MEAN_DEDX_THRESHOLD);

                    int nCalo     = std::min(ntrkcalopts[trk_idx][1], kMaxTrackHits);
                    double recoKE = calorimetricKE(trkdedx[trk_idx][1], trkpitch[trk_idx][1], nCalo);
                    int cat       = secTrueCategory(trackPDG, trackKE);

                    // Direction pointing away from the vertex
                    double dirX = ev.recoEndX.at(trk_idx) - ev.recoBeginX.at(trk_idx);
                    double dirY = ev.recoEndY.at(trk_idx) - ev.recoBeginY.at(trk_idx);
                    double dirZ = ev.recoEndZ.at(trk_idx) - ev.recoBeginZ.at(trk_idx);
                    if (distanceFromEnd < distanceFromStart) { dirX = -dirX; dirY = -dirY; dirZ = -dirZ; }
                    double cosZ = (thisTrackLength > 0) ? dirZ / thisTrackLength : 1.0;

                    hSecRecoKE[cat]->Fill(recoKE, ev.weight);
                    hSecLength[cat]->Fill(thisTrackLength, ev.weight);
                    hSecProtonChi2Value[cat]->Fill(protonChi2, ev.weight);
                    hSecCosZ[cat]->Fill(cosZ, ev.weight);
                    hSecTrueVsRecoKE[secSpecies(trackPDG)]->Fill(1000 * trackKE, recoKE, ev.weight);

                    // Containment of the far end of the track
                    bool contained = (distanceFromEnd < distanceFromStart) ?
                        isSecondaryContained(ev.recoBeginX.at(trk_idx), ev.recoBeginY.at(trk_idx), ev.recoBeginZ.at(trk_idx)) :
                        isSecondaryContained(ev.recoEndX.at(trk_idx), ev.recoEndY.at(trk_idx), ev.recoEndZ.at(trk_idx));
                    hSecContained[0][cat]->Fill(contained, ev.weight);
                    secTracksNearVertex.push_back({recoKE, tagPionChi2 ? 4 : tagProtonChi2 ? 1 : tagPionDEDX ? 5 : 2, contained, cat});
                    if (tagProtonChi2 || tagProtonDEDX) hSecContained[1][cat]->Fill(contained, ev.weight);
                    if (tagPionChi2 || tagPionDEDX)     hSecContained[2][cat]->Fill(contained, ev.weight);
                    if (contained) hSecTrueVsRecoKEContained[secSpecies(trackPDG)]->Fill(1000 * trackKE, recoKE, ev.weight);
                    else           hSecTrueVsRecoKEExiting[secSpecies(trackPDG)]->Fill(1000 * trackKE, recoKE, ev.weight);

                    hSecMeanDEDX[0][cat]->Fill(secondaryMeanDEDX, ev.weight);
                    if (tagPionChi2)   hSecMeanDEDX[1][cat]->Fill(secondaryMeanDEDX, ev.weight);
                    if (tagProtonChi2) hSecMeanDEDX[2][cat]->Fill(secondaryMeanDEDX, ev.weight);
                    if (tagByDEDX)     hSecMeanDEDX[3][cat]->Fill(secondaryMeanDEDX, ev.weight);

                    // dE/dx vs residual range, ordered as in the chi^2 fit
                    std::vector<double> orderedDEDX = secondaryDEDX;
                    if (secondaryReversed) std::reverse(orderedDEDX.begin(), orderedDEDX.end());
                    for (size_t iPt = 0; iPt < std::min(orderedDEDX.size(), secondaryResR.size()); ++iPt) {
                        hSecDEDXvsResR[secSpecies(trackPDG)]->Fill(secondaryResR[iPt], orderedDEDX[iPt], ev.weight);
                    }
                    if (tagProtonChi2) hSecRecoKEProtonChi2[cat]->Fill(recoKE, ev.weight);
                    if (tagProtonDEDX) hSecRecoKEProtonDEDX[cat]->Fill(recoKE, ev.weight);
                    if (tagPionChi2)   hSecRecoKEPionChi2[cat]->Fill(recoKE, ev.weight);
                    if (tagPionDEDX)   hSecRecoKEPionDEDX[cat]->Fill(recoKE, ev.weight);
                    if (tagProtonChi2) hSecLengthProtonChi2[cat]->Fill(thisTrackLength, ev.weight);
                    if (tagProtonDEDX) hSecLengthProtonDEDX[cat]->Fill(thisTrackLength, ev.weight);
                    if (tagPionChi2)   hSecLengthPionChi2[cat]->Fill(thisTrackLength, ev.weight);
                    if (tagPionDEDX)   hSecLengthPionDEDX[cat]->Fill(thisTrackLength, ev.weight);
                    if (tagProtonChi2 || tagProtonDEDX) {
                        hSecCosZProtonTag[cat]->Fill(cosZ, ev.weight);
                        if (recoKE > secLeadProtonKE) { secLeadProtonKE = recoKE; secLeadProtonCos = cosZ; secLeadProtonCat = cat; }
                    }

                    TString tagLabel = tagPionChi2 ? "pi(chi2)" : tagProtonChi2 ? "p(chi2)" : tagPionDEDX ? "pi(dEdx)" : "p(dEdx)";
                    secTrackSummary += Form(
                        "trk %zu: L=%.1f cm, KEreco=%.0f MeV, cosZ=%.2f, chi2p=%.2f, chi2pi=%.2f, <dEdx>=%.2f, contained=%d, tag=%s, true pdg=%d KE=%.0f MeV\n",
                        trk_idx, thisTrackLength, recoKE, cosZ, protonChi2, pionChi2, secondaryMeanDEDX, contained ? 1 : 0, tagLabel.Data(), trackPDG, 1000 * trackKE
                    );

                    auto& tags = secMatchedTags[trkg4id[trk_idx]];
                    tags[0] = true;
                    tags[1] = tags[1] || tagPionChi2;
                    tags[2] = tags[2] || tagPionChi2 || tagPionDEDX;
                    tags[3] = tags[3] || tagProtonChi2;
                    tags[4] = tags[4] || tagProtonChi2 || tagProtonDEDX;
                }

                // First, try classifying track using chi^2 fits
                if ((pionChi2 < PION_CHI2_PION_VALUE) && (protonChi2 > PROTON_CHI2_PION_VALUE)) {
                    // Tagged as pion
                    secondaryTaggedPion++;
                } else if ((pionChi2 > PION_CHI2_PROTON_VALUE) && (protonChi2 < PROTON_CHI2_PROTON_VALUE)) {
                    // Tagged as proton
                    secondaryTaggedProton++;
                } else {
                    // Not tagged with chi^2, use mean dE/dx
                    secondaryTaggedOther++;
                    if (secondaryMeanDEDX <= MEAN_DEDX_THRESHOLD) {
                        otherTaggedPion++;
                    } else {
                        // Same as DataClassify.cc and the systematics macros: anything not pion-like is counted as a
                        // proton, including secondaries with no calorimetry points (mean dE/dx undefined)
                        otherTaggedProton++;
                    }

                    hMeandEdxSecondaryTracks->Fill(secondaryMeanDEDX, ev.weight);
                    if (trackPDG == -211 && trackKE > PION_SCATTERING_ENERGY_THRESHOLD) {
                        hMeandEdxSecondaryPions->Fill(secondaryMeanDEDX, ev.weight);
                    } else if (trackPDG == 2212 && trackKE > PROTON_ENERGY_LOWER_BOUND && trackKE < PROTON_ENERGY_UPPER_BOUND) {
                        hMeandEdxSecondaryProton->Fill(secondaryMeanDEDX, ev.weight);
                    } else {
                        hMeandEdxSecondaryOther->Fill(secondaryMeanDEDX, ev.weight);
                    }

                }
            }
        }

        // For particles where we stitched, we also need to analyze the second part of the primary track
        // If the new secondary track looks like a pion, the stitching is non-sensical, and we should revert
        bool newSecondaryPion = false;
        int stitchedTag = 0; // 0 = not stitched, 1 = pi(chi2), 2 = p(chi2), 3 = pi(dEdx), 4 = p(dEdx)
        if (minChi2 == minStitchedChi2) {
            std::vector<double> newSecondaryResR(ev.wcMatchResR.begin(), ev.wcMatchResR.begin() + bestBreakPoint);
            std::vector<double> newSecondaryDEDX(ev.wcMatchDEDX.begin(), ev.wcMatchDEDX.begin() + bestBreakPoint);

            double newPionChi2   = computeReducedChi2(gPion, newSecondaryResR, newSecondaryDEDX, false, newSecondaryDEDX.size(), nRemoveOutliers, nRemoveEnds);
            double newProtonChi2 = computeReducedChi2(gProton, newSecondaryResR, newSecondaryDEDX, false, newSecondaryDEDX.size(), nRemoveOutliers, nRemoveEnds);
            double newMeanDEDX   = meanDEDX(newSecondaryDEDX, false, MEAN_DEDX_NUM_TRAJ_POINTS);

            if ((newPionChi2 < PION_CHI2_PION_VALUE) && (newProtonChi2 > PROTON_CHI2_PION_VALUE)) {
                // Tagged as pion
                newSecondaryPion = true;
                secondaryTaggedPion++;
                stitchedTag = 1;
            } else if ((newPionChi2 > PION_CHI2_PROTON_VALUE) && (newProtonChi2 < PROTON_CHI2_PROTON_VALUE)) {
                // Tagged as proton
                secondaryTaggedProton++;
                stitchedTag = 2;
            } else {
                // Not tagged with chi^2, use mean dE/dx
                secondaryTaggedOther++;
                if (newMeanDEDX <= MEAN_DEDX_THRESHOLD) {
                    newSecondaryPion = true;
                    otherTaggedPion++;
                    stitchedTag = 3;
                } else {
                    otherTaggedProton++;
                    stitchedTag = 4;
                }
            }

            // Secondary studies: describe the stitched segment (part of the primary track past the break point)
            const char* stitchedLabels[] = {"", "pi(chi2)", "p(chi2)", "pi(dEdx)", "p(dEdx)"};
            secTrackSummary += Form(
                "stitched primary segment: %zu pts, chi2p=%.2f, chi2pi=%.2f, <dEdx>=%.2f, tag=%s\n",
                newSecondaryDEDX.size(), newProtonChi2, newPionChi2, newMeanDEDX, stitchedLabels[stitchedTag]
            );
        }

        int totalTaggedPions   = secondaryTaggedPion + otherTaggedPion;
        int totalTaggedProtons = secondaryTaggedProton + otherTaggedProton;

        // Secondary studies: event-level information
        {
            hSecStudyNumEvents->Fill(0.5, ev.weight);
            hSecNumProtonTagged->Fill(std::min(totalTaggedProtons, 4), ev.weight);
        hSecStitched->Fill(stitchedTag, ev.weight);

            // Length vs opening angle of secondaries near a vertex, incident direction = primary start -> vertex
            auto fillLengthAngle = [&](double vx, double vy, double vz, int iVtx) {
                double incX = vx - ev.WC2TPCPrimaryBeginX, incY = vy - ev.WC2TPCPrimaryBeginY, incZ = vz - ev.WC2TPCPrimaryBeginZ;
                for (size_t trk_idx = 0; trk_idx < ev.recoBeginX.size(); ++trk_idx) {
                    if (trkWCtoTPCMatch[trk_idx]) continue;
                    double dStart = distance(ev.recoBeginX.at(trk_idx), vx, ev.recoBeginY.at(trk_idx), vy, ev.recoBeginZ.at(trk_idx), vz);
                    double dEnd   = distance(ev.recoEndX.at(trk_idx), vx, ev.recoEndY.at(trk_idx), vy, ev.recoEndZ.at(trk_idx), vz);
                    if (dStart >= VERTEX_RADIUS && dEnd >= VERTEX_RADIUS) continue;

                    double dirX = ev.recoEndX.at(trk_idx) - ev.recoBeginX.at(trk_idx);
                    double dirY = ev.recoEndY.at(trk_idx) - ev.recoBeginY.at(trk_idx);
                    double dirZ = ev.recoEndZ.at(trk_idx) - ev.recoBeginZ.at(trk_idx);
                    if (dEnd < dStart) { dirX = -dirX; dirY = -dirY; dirZ = -dirZ; }
                    double length = std::sqrt(dirX * dirX + dirY * dirY + dirZ * dirZ);

                    int trackPDG = 0; double trackKE = 0.0;
                    for (size_t true_idx = 0; true_idx < geant_list_size; ++true_idx) {
                        if (trkg4id[trk_idx] == TrackId[true_idx]) {
                            trackPDG = pdg[true_idx];
                            trackKE  = Eng[true_idx] - Mass[true_idx];
                            break;
                        }
                    }
                    hSecLenAngle[iVtx][secTrueCategory(trackPDG, trackKE)]->Fill(openingAngleDeg(incX, incY, incZ, dirX, dirY, dirZ), length, ev.weight);
                }
            };
            fillLengthAngle(ev.WC2TPCPrimaryEndX, ev.WC2TPCPrimaryEndY, ev.WC2TPCPrimaryEndZ, 0);
            fillLengthAngle(breakPointX, breakPointY, breakPointZ, 1);
            if (stitchedTag != 0) {
                fillLengthAngle(ev.WC2TPCPrimaryEndX, ev.WC2TPCPrimaryEndY, ev.WC2TPCPrimaryEndZ, 2);
                fillLengthAngle(breakPointX, breakPointY, breakPointZ, 3);

                // The stitched segment (break point -> end of primary track) is also a secondary after stitching
                double segX = ev.WC2TPCPrimaryEndX - breakPointX, segY = ev.WC2TPCPrimaryEndY - breakPointY, segZ = ev.WC2TPCPrimaryEndZ - breakPointZ;
                double segAngle  = openingAngleDeg(breakPointX - ev.WC2TPCPrimaryBeginX, breakPointY - ev.WC2TPCPrimaryBeginY, breakPointZ - ev.WC2TPCPrimaryBeginZ, segX, segY, segZ);
                double segLength = std::sqrt(segX * segX + segY * segY + segZ * segZ);
                hSecLenAngle[1].back()->Fill(segAngle, segLength, ev.weight);
                hSecLenAngle[3].back()->Fill(segAngle, segLength, ev.weight);
            }

            // Reco outcome (0p candidate is before the cluster cut)
            int outcome;
            if (totalTaggedPions > 0) outcome = (totalTaggedPions > 1 || newSecondaryPion) ? 4 : 1;
            else if (totalTaggedProtons > 0) outcome = (secondaryTaggedProton == 0 && otherTaggedProton > 0) ? 4 : 2;
            else outcome = 3;

            if (decidingPionKE >= 0) {
                hDecidingPionKE[0]->Fill(decidingPionKE * 1000, ev.weight);
                hDecidingPionKE[outcome]->Fill(decidingPionKE * 1000, ev.weight);
            }

            if (secLeadProtonCat >= 0) {
                hSecLeadProtonCosZ[secLeadProtonCat]->Fill(secLeadProtonCos, ev.weight);
                hSecLeadProtonRecoKE[secLeadProtonCat]->Fill(secLeadProtonKE, ev.weight);
            }

            // True absorption: reco outcome vs leading true proton (daughter of the primary)
            if (ev.backgroundType == 0 || ev.backgroundType == 1) {
                double leadKE = -1, leadCos = -2;
                for (size_t true_idx = 0; true_idx < geant_list_size; ++true_idx) {
                    if (Mother[true_idx] != primaryTrackID || pdg[true_idx] != 2212) continue;
                    double ke = 1000 * (Eng[true_idx] - Mass[true_idx]);
                    double p  = std::sqrt(Px[true_idx] * Px[true_idx] + Py[true_idx] * Py[true_idx] + Pz[true_idx] * Pz[true_idx]);
                    if (ke > leadKE) { leadKE = ke; leadCos = (p > 0) ? Pz[true_idx] / p : 1.0; }
                }
                double fillKE = (leadKE < 0) ? -5 : leadKE;
                hLeadingProtonKE[0]->Fill(fillKE, ev.weight);
                hLeadingProtonKE[outcome]->Fill(fillKE, ev.weight);
                if (leadKE >= 1000 * PROTON_ENERGY_LOWER_BOUND) {
                    hLeadingProtonCos[0]->Fill(leadCos, ev.weight);
                    hLeadingProtonCos[outcome]->Fill(leadCos, ev.weight);
                }
            }

            // Efficiencies for true daughters of the primary pion
            if (ev.truthPrimaryPDG == -211) {
                for (size_t true_idx = 0; true_idx < geant_list_size; ++true_idx) {
                    if (Mother[true_idx] != primaryTrackID) continue;
                    double trueKE = 1000 * (Eng[true_idx] - Mass[true_idx]);

                    std::array<bool, 5> tags = {false, false, false, false, false};
                    auto it = secMatchedTags.find(TrackId[true_idx]);
                    if (it != secMatchedTags.end()) tags = it->second;

                    if (pdg[true_idx] == 2212) {
                        hEffProtonAll->Fill(trueKE, ev.weight);
                        if (tags[0]) hEffProtonReco->Fill(trueKE, ev.weight);
                        if (tags[3]) hEffProtonTagChi2->Fill(trueKE, ev.weight);
                        if (tags[4]) hEffProtonTagAny->Fill(trueKE, ev.weight);

                        if (trueKE >= 1000 * PROTON_ENERGY_LOWER_BOUND) {
                            double p    = std::sqrt(Px[true_idx] * Px[true_idx] + Py[true_idx] * Py[true_idx] + Pz[true_idx] * Pz[true_idx]);
                            double cosZ = (p > 0) ? Pz[true_idx] / p : 1.0;
                            hEffProtonCosAll->Fill(cosZ, ev.weight);
                            if (tags[0]) hEffProtonCosReco->Fill(cosZ, ev.weight);
                            if (tags[3]) hEffProtonCosTagChi2->Fill(cosZ, ev.weight);
                            if (tags[4]) hEffProtonCosTagAny->Fill(cosZ, ev.weight);
                        }
                    } else if (pdg[true_idx] == -211) {
                        hEffPionAll->Fill(trueKE, ev.weight);
                        if (tags[0]) hEffPionReco->Fill(trueKE, ev.weight);
                        if (tags[1]) hEffPionTagChi2->Fill(trueKE, ev.weight);
                        if (tags[2]) hEffPionTagAny->Fill(trueKE, ev.weight);
                    }
                }
            }
        }

        // Secondary studies: save selected events for event displays
        auto fillSelected = [&](int category) {
            saveEvent(tSelected, category, 0, breakPointX, breakPointY, breakPointZ, energyAtVertex, secTrackSummary, stitchedTag);
            hSelNumEvents->Fill(category, ev.weight);
            for (const SecTrackInfo& t : secTracksNearVertex) {
                int anyTag = (t.tag <= 2) ? 3 : 6; // ProtonAny / PionAny
                for (int tag : {0, t.tag, anyTag})
                    for (int cont : {0, t.contained ? 1 : 2})
                        hSelSecRecoKE[category][tag][cont][t.trueCat]->Fill(t.recoKE, ev.weight);
            }
        };

        if (totalTaggedPions > 0) {
            if (totalTaggedPions > 1 || newSecondaryPion) {
                // reject events with > 1 tagged pion
                if (ev.backgroundType == 0) {
                    hTrueAbs0pKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                    hTrueAbs0pKERejManyPions->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                } else if (ev.backgroundType == 1) {
                    hTrueAbsNpKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                    hTrueAbsNpKERejManyPions->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
                    hTrueScatterKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                    hTrueScatterKERejManyPions->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                } else if (ev.backgroundType == 7) {
                    hTrueChExchKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                }
                saveRejected(5, breakPointX, breakPointY, breakPointZ, energyAtVertex, secTrackSummary, stitchedTag);
                continue;
            }

            // Select as scatter
            hPionScatter->Fill(ev.backgroundType, ev.weight);
            fillSelected(2);

            hPionScatterKE->Fill(energyAtVertex, ev.weight);
            if (ev.backgroundType == 0) {
                hPionScatterKEAbs0p->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 1) {
                hPionScatterKEAbsNp->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
                hPionScatterKETrue->Fill(energyAtVertex, ev.weight);
                outFileEvents << "True scatter as scatter: " << run << " " << subrun << " " << event << std::endl;
            } else if (ev.backgroundType == 2) {
                hPionScatterKEMuon->Fill(energyAtVertex, ev.weight);

                if (muonType == 0) {
                    hPionScatterKEMuonTG->Fill(energyAtVertex, ev.weight);
                } else if (muonType == 1) {
                    hPionScatterKEMuonDecay->Fill(energyAtVertex, ev.weight);
                } else if (muonType == 2) {
                    hPionScatterKEMuonCAR->Fill(energyAtVertex, ev.weight);
                }
            } else if (ev.backgroundType == 3) {
                hPionScatterKEElectron->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 7) {
                hPionScatterKEChExch->Fill(energyAtVertex, ev.weight);
            } else {
                hPionScatterKEOther->Fill(energyAtVertex, ev.weight);
            }

            if (ev.backgroundType == 0) {
                hTrueAbs0pKEAsScatter->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                if (TrueEnergyBin != -1) TrueAbs0pAsByBin.at(TrueEnergyBin).at(2)->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 1) {
                hTrueAbsNpKEAsScatter->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                if (TrueEnergyBin != -1) TrueAbsNpAsByBin.at(TrueEnergyBin).at(2)->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
                hTrueScatterKEAsScatter->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                if (TrueEnergyBin != -1) TrueScatterAsByBin.at(TrueEnergyBin).at(2)->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 7) {
                hTrueChExchKEAsScatter->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            }
            continue;
        }
        hNotScatter->Fill(ev.backgroundType, ev.weight);

        if (totalTaggedProtons > 0) {
            if (secondaryTaggedProton == 0 && otherTaggedProton > 0) {
                // Reject protons tagged only by mean dE/dx, as these are not very reliable
                if (ev.backgroundType == 0) {
                    hTrueAbs0pKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                    hTrueAbs0pKERejProtonDEDX->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                } else if (ev.backgroundType == 1) {
                    hTrueAbsNpKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                    hTrueAbsNpKERejProtonDEDX->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
                    hTrueScatterKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                    hTrueScatterKERejProtonDEDX->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                } else if (ev.backgroundType == 7) {
                    hTrueChExchKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                }
                saveRejected(6, breakPointX, breakPointY, breakPointZ, energyAtVertex, secTrackSummary, stitchedTag);
                continue;
            }

            // Select as Np absorption
            hPionAbsNp->Fill(ev.backgroundType, ev.weight);
            fillSelected(1);
            hSecStitchedNp->Fill(stitchedTag, ev.weight);

            hPionAbsNpKE->Fill(energyAtVertex, ev.weight);
            if (ev.backgroundType == 0) {
                hPionAbsNpKEAbs0p->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 1) {
                hPionAbsNpKETrue->Fill(energyAtVertex, ev.weight);
                outFileEvents << "True abs np as abs np: " << run << " " << subrun << " " << event << std::endl;
            } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
                hPionAbsNpKEScatter->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 2) {
                hPionAbsNpKEMuon->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 3) {
                hPionAbsNpKEElectron->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 7) {
                hPionAbsNpKEChExch->Fill(energyAtVertex, ev.weight);
            } else {
                hPionAbsNpKEOther->Fill(energyAtVertex, ev.weight);
            }

            if (ev.backgroundType == 0) {
                hTrueAbs0pKEAsAbsNp->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                if (TrueEnergyBin != -1) TrueAbs0pAsByBin.at(TrueEnergyBin).at(1)->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 1) {
                hTrueAbsNpKEAsAbsNp->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                if (TrueEnergyBin != -1) TrueAbsNpAsByBin.at(TrueEnergyBin).at(1)->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
                hTrueScatterKEAsAbsNp->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                if (TrueEnergyBin != -1) TrueScatterAsByBin.at(TrueEnergyBin).at(1)->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 7) {
                hTrueChExchKEAsAbsNp->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            }

            continue;
        }
        hNotPionAbsNp->Fill(ev.backgroundType, ev.weight);

        ////////////////////////////////////////
        // Cluster non-reconstructed hits cut //
        ////////////////////////////////////////

        // Get data for cut
        int numLargeClustersInduction  = 0;
        int numLargeClustersCollection = 0;

        int numClustersInduction  = 0;
        int numClustersCollection = 0;

        double largestClusterSizeInduction  = 0;
        double largestClusterSizeCollection = 0;

        for (int i = 0; i < hitClusters.size(); ++i) {
            double clusterSize = hitClusters[i].clusterSize;

            if (hitClusters[i].plane == 0) {
                if (clusterSize > largestClusterSizeInduction) largestClusterSizeInduction = clusterSize;
                numClustersInduction++;
            }
            else if (hitClusters[i].plane == 1) {
                if (clusterSize > largestClusterSizeCollection) largestClusterSizeCollection = clusterSize;
                numClustersCollection++;
            }

            if (clusterSize > LARGE_CLUSTER_THRESHOLD) {
                if (hitClusters[i].plane == 0) numLargeClustersInduction++;
                else if (hitClusters[i].plane == 1) numLargeClustersCollection++;
            }

            if (ev.backgroundType == 0) {
                if (hitClusters[i].plane == 0) hHitClusterInductionSizesAbs0p->Fill(clusterSize, ev.weight);
                else if (hitClusters[i].plane == 1) hHitClusterCollectionSizesAbs0p->Fill(clusterSize, ev.weight);
            } else if (ev.backgroundType == 1) {
                if (hitClusters[i].plane == 0) hHitClusterInductionSizesAbsNp->Fill(clusterSize, ev.weight);
                else if (hitClusters[i].plane == 1) hHitClusterCollectionSizesAbsNp->Fill(clusterSize, ev.weight);
            } else if (ev.backgroundType == 2) {
                if (hitClusters[i].plane == 0) hHitClusterInductionSizesMuon->Fill(clusterSize, ev.weight);
                else if (hitClusters[i].plane == 1) hHitClusterCollectionSizesMuon->Fill(clusterSize, ev.weight);
            } else if (ev.backgroundType == 3) {
                if (hitClusters[i].plane == 0) hHitClusterInductionSizesElectron->Fill(clusterSize, ev.weight);
                else if (hitClusters[i].plane == 1) hHitClusterCollectionSizesElectron->Fill(clusterSize, ev.weight);
            } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
                if (hitClusters[i].plane == 0) hHitClusterInductionSizesScatter->Fill(clusterSize, ev.weight);
                else if (hitClusters[i].plane == 1) hHitClusterCollectionSizesScatter->Fill(clusterSize, ev.weight);
            } else if (ev.backgroundType == 7) {
                if (hitClusters[i].plane == 0) hHitClusterInductionSizesChExch->Fill(clusterSize, ev.weight);
                else if (hitClusters[i].plane == 1) hHitClusterCollectionSizesChExch->Fill(clusterSize, ev.weight);
            } else {
                if (hitClusters[i].plane == 0) hHitClusterInductionSizesOther->Fill(clusterSize, ev.weight);
                else if (hitClusters[i].plane == 1) hHitClusterCollectionSizesOther->Fill(clusterSize, ev.weight);
            }
        }

        if (ev.backgroundType == 0) {
            hLargeHitClusterInductionAbs0p->Fill(numLargeClustersInduction, ev.weight);
            hLargestHitClusterInductionAbs0p->Fill(largestClusterSizeInduction, ev.weight);
            hNumClustersInductionAbs0p->Fill(numClustersInduction, ev.weight);

            hLargeHitClusterCollectionAbs0p->Fill(numLargeClustersCollection, ev.weight);
            hLargestHitClusterCollectionAbs0p->Fill(largestClusterSizeCollection, ev.weight);
            hNumClustersCollectionAbs0p->Fill(numClustersCollection, ev.weight);
        } else if (ev.backgroundType == 1) {
            hLargeHitClusterInductionAbsNp->Fill(numLargeClustersInduction, ev.weight);
            hLargestHitClusterInductionAbsNp->Fill(largestClusterSizeInduction, ev.weight);
            hNumClustersInductionAbsNp->Fill(numClustersInduction, ev.weight);

            hLargeHitClusterCollectionAbsNp->Fill(numLargeClustersCollection, ev.weight);
            hLargestHitClusterCollectionAbsNp->Fill(largestClusterSizeCollection, ev.weight);
            hNumClustersCollectionAbsNp->Fill(numClustersCollection, ev.weight);
        } else if (ev.backgroundType == 7) {
            hLargeHitClusterInductionChExch->Fill(numLargeClustersInduction, ev.weight);
            hLargestHitClusterInductionChExch->Fill(largestClusterSizeInduction, ev.weight);
            hNumClustersInductionChExch->Fill(numClustersInduction, ev.weight);

            hLargeHitClusterCollectionChExch->Fill(numLargeClustersCollection, ev.weight);
            hLargestHitClusterCollectionChExch->Fill(largestClusterSizeCollection, ev.weight);
            hNumClustersCollectionChExch->Fill(numClustersCollection, ev.weight);
        } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
            hLargeHitClusterInductionScatter->Fill(numLargeClustersInduction, ev.weight);
            hLargestHitClusterInductionScatter->Fill(largestClusterSizeInduction, ev.weight);
            hNumClustersInductionScatter->Fill(numClustersInduction, ev.weight);

            hLargeHitClusterCollectionScatter->Fill(numLargeClustersCollection, ev.weight);
            hLargestHitClusterCollectionScatter->Fill(largestClusterSizeCollection, ev.weight);
            hNumClustersCollectionScatter->Fill(numClustersCollection, ev.weight);
        } else if (ev.backgroundType == 2) {
            hLargeHitClusterInductionMuon->Fill(numLargeClustersInduction, ev.weight);
            hLargestHitClusterInductionMuon->Fill(largestClusterSizeInduction, ev.weight);
            hNumClustersInductionMuon->Fill(numClustersInduction, ev.weight);

            hLargeHitClusterCollectionMuon->Fill(numLargeClustersCollection, ev.weight);
            hLargestHitClusterCollectionMuon->Fill(largestClusterSizeCollection, ev.weight);
            hNumClustersCollectionMuon->Fill(numClustersCollection, ev.weight);
        } else if (ev.backgroundType == 3) {
            hLargeHitClusterInductionElectron->Fill(numLargeClustersInduction, ev.weight);
            hLargestHitClusterInductionElectron->Fill(largestClusterSizeInduction, ev.weight);
            hNumClustersInductionElectron->Fill(numClustersInduction, ev.weight);

            hLargeHitClusterCollectionElectron->Fill(numLargeClustersCollection, ev.weight);
            hLargestHitClusterCollectionElectron->Fill(largestClusterSizeCollection, ev.weight);
            hNumClustersCollectionElectron->Fill(numClustersCollection, ev.weight);
        } else {
            hLargeHitClusterInductionOther->Fill(numLargeClustersInduction, ev.weight);
            hLargestHitClusterInductionOther->Fill(largestClusterSizeInduction, ev.weight);
            hNumClustersInductionOther->Fill(numClustersInduction, ev.weight);

            hLargeHitClusterCollectionOther->Fill(numLargeClustersCollection, ev.weight);
            hLargestHitClusterCollectionOther->Fill(largestClusterSizeCollection, ev.weight);
            hNumClustersCollectionOther->Fill(numClustersCollection, ev.weight);
        }

        if (
            // numClustersInduction < MAX_NUM_CLUSTERS_INDUCTION
            // numLargeClustersCollection < MAX_NUM_LARGE_CLUSTERS_COLLECTION
            numLargeClustersInduction < MAX_NUM_LARGE_CLUSTERS_INDUCTION
        ) {
            hPionAbs0p->Fill(ev.backgroundType, ev.weight);
            fillSelected(0);

            hPionAbs0pKE->Fill(energyAtVertex, ev.weight);
            if (ev.backgroundType == 0) {
                hPionAbs0pKETrue->Fill(energyAtVertex, ev.weight);
                outFileEvents << "True abs 0p as abs 0p: " << run << " " << subrun << " " << event << std::endl;
            } else if (ev.backgroundType == 1) {
                hPionAbs0pKEAbsNp->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 7) {
                hPionAbs0pKEChExch->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
                hPionAbs0pKEScatter->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 2) {
                hPionAbs0pKEMuon->Fill(energyAtVertex, ev.weight);
                if (muonType == 0) {
                    hPionAbs0pKEMuonTG->Fill(energyAtVertex, ev.weight);
                } else if (muonType == 1) {
                    hPionAbs0pKEMuonDecay->Fill(energyAtVertex, ev.weight);
                } else if (muonType == 2) {
                    hPionAbs0pKEMuonCAR->Fill(energyAtVertex, ev.weight);
                }
            } else if (ev.backgroundType == 3) {
                hPionAbs0pKEElectron->Fill(energyAtVertex, ev.weight);
            } else {
                hPionAbs0pKEOther->Fill(energyAtVertex, ev.weight);
            }

            if (ev.backgroundType == 0) {
                hTrueAbs0pKEAsAbs0p->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                if (TrueEnergyBin != -1) TrueAbs0pAsByBin.at(TrueEnergyBin).at(0)->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 1) {
                hTrueAbsNpKEAsAbs0p->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                if (TrueEnergyBin != -1) TrueAbsNpAsByBin.at(TrueEnergyBin).at(0)->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
                hTrueScatterKEAsAbs0p->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
                if (TrueEnergyBin != -1) TrueScatterAsByBin.at(TrueEnergyBin).at(0)->Fill(energyAtVertex, ev.weight);
            } else if (ev.backgroundType == 7) {
                hTrueChExchKEAsAbs0p->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            }

            continue;
        }
        hNotPionAbs0p->Fill(ev.backgroundType, ev.weight);

        if (ev.backgroundType == 0) {
            hUnRecoHitsInductionAbs0p->Fill(numUnRecoHitsNearPrimaryInduction, ev.weight);
            hUnRecoHitsCollectionAbs0p->Fill(numUnRecoHitsNearPrimaryCollection, ev.weight);
        } else if (ev.backgroundType == 1) {
            hUnRecoHitsInductionAbsNp->Fill(numUnRecoHitsNearPrimaryInduction, ev.weight);
            hUnRecoHitsCollectionAbsNp->Fill(numUnRecoHitsNearPrimaryCollection, ev.weight);
        } else if (ev.backgroundType == 2) {
            hUnRecoHitsInductionMuon->Fill(numUnRecoHitsNearPrimaryInduction, ev.weight);
            hUnRecoHitsCollectionMuon->Fill(numUnRecoHitsNearPrimaryCollection, ev.weight);
        } else if (ev.backgroundType == 3) {
            hUnRecoHitsInductionElectron->Fill(numUnRecoHitsNearPrimaryInduction, ev.weight);
            hUnRecoHitsCollectionElectron->Fill(numUnRecoHitsNearPrimaryCollection, ev.weight);
        } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
            hUnRecoHitsInductionScatter->Fill(numUnRecoHitsNearPrimaryInduction, ev.weight);
            hUnRecoHitsCollectionScatter->Fill(numUnRecoHitsNearPrimaryCollection, ev.weight);
        } else if (ev.backgroundType == 7) {
            hUnRecoHitsInductionChExch->Fill(numUnRecoHitsNearPrimaryInduction, ev.weight);
            hUnRecoHitsCollectionChExch->Fill(numUnRecoHitsNearPrimaryCollection, ev.weight);
        } else {
            hUnRecoHitsInductionOther->Fill(numUnRecoHitsNearPrimaryInduction, ev.weight);
            hUnRecoHitsCollectionOther->Fill(numUnRecoHitsNearPrimaryCollection, ev.weight);
        }

        // Anything left here is rejected
        if (ev.backgroundType == 0) {
            hTrueAbs0pKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            hTrueAbs0pKERejClusters->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
        } else if (ev.backgroundType == 1) {
            hTrueAbsNpKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            hTrueAbsNpKERejClusters->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
        } else if (ev.backgroundType == 6 || ev.backgroundType == 12) {
            hTrueScatterKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
            hTrueScatterKERejClusters->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
        } else if (ev.backgroundType == 7) {
            hTrueChExchKERejected->Fill(ev.truthPrimaryVertexKE * 1000, ev.weight);
        }
        saveRejected(7, breakPointX, breakPointY, breakPointZ, energyAtVertex, secTrackSummary, stitchedTag);
    }//end of event loop

    std::cout << std::endl;
    std::cout << "Events with reconstructed primary track: " << numEventsPrimaryReco << std::endl;
    std::cout << "Events with no primary hits in induction: " << numEventsNoInduction << std::endl;
    std::cout << "Events with no primary hits in collection: " << numEventsNoCollection << std::endl;
    std::cout << "Events with no primary hits in either: " << numEventsNoEither << std::endl;

    std::cout << std::endl;
    std::cout << "Events with primary reconstructed with negative time hits: " << numEventsPrimaryHitNegativeTime << std::endl;

    std::cout << std::endl;
    std::cout << "Original sample composition: " << std::endl;
    printBackgroundInfo(hTotalEvents, std::cout);

    std::cout << std::endl;
    std::cout << "Original muon event composition: " << std::endl;
    std::cout << "  Total muon events: " << hTrueMuonTypes->Integral() << std::endl;
    std::cout << "  Through-going:     " << hTrueMuonTypes->GetBinContent(1) << std::endl;
    std::cout << "  Decay:             " << hTrueMuonTypes->GetBinContent(2) << std::endl;
    std::cout << "  Capture at rest:   " << hTrueMuonTypes->GetBinContent(3) << std::endl;
    std::cout << "  Other:             " << hTrueMuonTypes->GetBinContent(4) << std::endl;

    std::cout << std::endl;
    std::cout << "Number of scattering events modified: " << scatteringsModified << std::endl;

    std::cout << std::endl;
    std::cout << "Number of events with at most 0 TG tracks: " << eventCount0TG << std::endl;
    std::cout << "Number of events with at most 1 TG tracks: " << eventCount1TG << std::endl;
    std::cout << "Number of events with at most 2 TG tracks: " << eventCount2TG << std::endl;

    ////////////////////////////////////////////
    // Efficiency / Purity plot for each step //
    ////////////////////////////////////////////

	auto signalContent = [](TH1D* h, int signalType) -> double {

	    if (signalType == 0) {
		// True Abs 0p: backgroundType == 0
		return h->GetBinContent(1);
	    }

	    if (signalType == 1) {
		// True Abs Np: backgroundType == 1
		return h->GetBinContent(2);
	    }

	    // True scatter: backgroundType == 6 or 12
	    return h->GetBinContent(7) + h->GetBinContent(13);
	};

	std::vector<TH1D*> commonSelectionStages = {
	    hTotalEvents,
	    hDataProdsAndWC2TPC,
	    hNotManyTGTracks,
	    hNotAnElectron,
	    hPrimaryInRedVol,
	    hPrimaryPID
	};

	std::vector<TString> selectionStageLabels = {
	    "All",
	    "WC-TPC",
	    "TG tracks",
	    "Shower veto",
	    "Red. volume",
	    "#pi PID",
	    "Final"
	};

	std::vector<TH1D*> finalSelectionHistos = {
	    hPionAbs0p,
	    hPionAbsNp,
	    hPionScatter
	};

	std::vector<TString> signalNames = {
	    "Abs0p",
	    "AbsNp",
	    "Scatter"
	};

	std::vector<TH1D*> hSelectionEfficiency(3, nullptr);
	std::vector<TH1D*> hSelectionPurity(3, nullptr);

	for (int iSignal = 0; iSignal < 3; ++iSignal) {

	    const int nStages = selectionStageLabels.size();

	    hSelectionEfficiency[iSignal] = new TH1D(
		Form("h%sSelectionEfficiency", signalNames[iSignal].Data()),
		"",
		nStages, 0, nStages
	    );

	    hSelectionPurity[iSignal] = new TH1D(
		Form("h%sSelectionPurity", signalNames[iSignal].Data()),
		"",
		nStages, 0, nStages
	    );

	    const double initialSignal =
		signalContent(hTotalEvents, iSignal);

	    for (int iStage = 0; iStage < nStages; ++iStage) {

		TH1D* hStage =
		    (iStage < (int)commonSelectionStages.size())
		    ? commonSelectionStages[iStage]
		    : finalSelectionHistos[iSignal];

		const double nSignal =
		    signalContent(hStage, iSignal);

		const double nTotal =
		    hStage->Integral();

		// Use percentages directly for plotting
		const double efficiency =
		    (initialSignal > 0.)
		    ? 100. * nSignal / initialSignal
		    : 0.;

		const double purity =
		    (nTotal > 0.)
		    ? 100. * nSignal / nTotal
		    : 0.;

		hSelectionEfficiency[iSignal]
		    ->SetBinContent(iStage + 1, efficiency);

		hSelectionPurity[iSignal]
		    ->SetBinContent(iStage + 1, purity);

		hSelectionEfficiency[iSignal]
		    ->GetXaxis()->SetBinLabel(
			iStage + 1,
			selectionStageLabels[iStage]
		    );

		hSelectionPurity[iSignal]
		    ->GetXaxis()->SetBinLabel(
			iStage + 1,
			selectionStageLabels[iStage]
		    );
	    }
	}

    //////////////////////////////////
    // Breakdown of rejected events //
    //////////////////////////////////

    std::cout << std::endl;
    std::cout << "=======================================================" << std::endl;
    std::cout << "Rejection breakdown" << std::endl;
    std::cout << "=======================================================" << std::endl;

    std::cout << std::endl;
    std::cout << "Events with sufficiency data products and WC to TPC match: " << std::endl;
    printBackgroundInfo(hDataProdsAndWC2TPC, std::cout);

    std::cout << std::endl;
    std::cout << "Events with number of TG tracks below threshold: " << std::endl;
    printBackgroundInfo(hNotManyTGTracks, std::cout);

    std::cout << std::endl;
    std::cout << "Events not classified as electron (with cylinder small tracks): " << std::endl;
    printBackgroundInfo(hNotAnElectron, std::cout);

    std::cout << std::endl;
    std::cout << "Events with vertex identified inside reduced volume: " << std::endl;
    printBackgroundInfo(hPrimaryInRedVol, std::cout);

    std::cout << std::endl;
    std::cout << "Events with primary matched to a negative pion: " << std::endl;
    printBackgroundInfo(hPrimaryPID, std::cout);

    std::cout << std::endl;
    std::cout << "Events not classified as scatter (no secondary pion): " << std::endl;
    printBackgroundInfo(hNotScatter, std::cout);

    std::cout << std::endl;
    std::cout << "Events not classified as pion Np absorption (no secondary particles): " << std::endl;
    printBackgroundInfo(hNotPionAbsNp, std::cout);

    std::cout << std::endl;
    std::cout << "Events not classified as pion 0p absorption (too many non-reconstructed hit clusters): " << std::endl;
    printBackgroundInfo(hNotPionAbs0p, std::cout);

    ///////////////////////////////////////////
    // Information about events at each step //
    ///////////////////////////////////////////

    std::cout << std::endl;
    std::cout << "=======================================================" << std::endl;
    std::cout << "Final classification breakdown" << std::endl;
    std::cout << "=======================================================" << std::endl;

    std::cout << std::endl;
    std::cout << "Pion abs 0p total reco " <<  hPionAbs0p->Integral() << " with composition: " << std::endl;
    printBackgroundInfo(hPionAbs0p, std::cout);
    std::cout << "Purity: " << hPionAbs0p->GetBinContent(1) / hPionAbs0p->Integral() << std::endl;
    std::cout << "Efficiency: " << hPionAbs0p->GetBinContent(1) / hTotalEvents->GetBinContent(1) << std::endl;

    std::cout << std::endl;
    std::cout << "Pion abs Np total reco " <<  hPionAbsNp->Integral() << " with composition: " << std::endl;
    printBackgroundInfo(hPionAbsNp, std::cout);
    std::cout << "Purity: " << hPionAbsNp->GetBinContent(2) / hPionAbsNp->Integral() << std::endl;
    std::cout << "Efficiency: " << hPionAbsNp->GetBinContent(2) / hTotalEvents->GetBinContent(2) << std::endl;

    std::cout << std::endl;
    std::cout << "Pion scattering total reco " << hPionScatter->Integral() << " with composition: " << std::endl;
    printBackgroundInfo(hPionScatter, std::cout);
    std::cout << "Purity: " << (hPionScatter->GetBinContent(7) + hPionScatter->GetBinContent(13)) / hPionScatter->Integral() << std::endl;
    std::cout << "Efficiency: " << (hPionScatter->GetBinContent(7) + hPionScatter->GetBinContent(13)) / (hTotalEvents->GetBinContent(7) + hTotalEvents->GetBinContent(13)) << std::endl;

    ////////////////////////////////
    // Save comparison histograms //
    ////////////////////////////////

    comparisonsFile->cd();

    hMCValidFrontFaceKE->Write("", TObject::kOverwrite);
    hMCValidFrontFaceKEPion->Write("", TObject::kOverwrite);
    hMCValidFrontFaceKEMuon->Write("", TObject::kOverwrite);
    hMCValidFrontFaceKEElectron->Write("", TObject::kOverwrite);

    hMCTracksNearVertex->Write("", TObject::kOverwrite);
    hMCTrackLengthsNearVertex->Write("", TObject::kOverwrite);

    hMCNumTGTracks->Write("", TObject::kOverwrite);
    hMCSmallVsTGTracks->Write("", TObject::kOverwrite);
    hMCTGTrackLengths->Write("", TObject::kOverwrite);
    hMCTGNumSmallTracksVsThresh->Write("", TObject::kOverwrite);
    hMCNumWC2TPCMatch->Write("", TObject::kOverwrite);
    hMCPrimaryTrackPosition->Write("", TObject::kOverwrite);

    hMCTGSmallTracks->Write("", TObject::kOverwrite);
    hMCTGSmallTracks0TG->Write("", TObject::kOverwrite);
    hMCTGSmallTracks1TG->Write("", TObject::kOverwrite);
    hMCTGSmallTracks2TG->Write("", TObject::kOverwrite);
    hMCTGSmallTracksNTG->Write("", TObject::kOverwrite);

    hMCNumTracksInCylinder->Write("", TObject::kOverwrite);
    hMCNumTracksInCylinder0TG->Write("", TObject::kOverwrite);
    hMCNumTracksInCylinder1TG->Write("", TObject::kOverwrite);
    hMCNumTracksInCylinder2TG->Write("", TObject::kOverwrite);
    hMCNumTracksInCylinderNTG->Write("", TObject::kOverwrite);

    hMCNumSmallTracksInCylinder->Write("", TObject::kOverwrite);
    hMCNumSmallTracksInCylinder0TG->Write("", TObject::kOverwrite);
    hMCNumSmallTracksInCylinder1TG->Write("", TObject::kOverwrite);
    hMCNumSmallTracksInCylinder2TG->Write("", TObject::kOverwrite);
    hMCNumSmallTracksInCylinderNTG->Write("", TObject::kOverwrite);

    hMCTGUnreconstructedHitsInduction->Write("", TObject::kOverwrite);
    hMCTGUnreconstructedHitsInduction0TG->Write("", TObject::kOverwrite);
    hMCTGUnreconstructedHitsInduction1TG->Write("", TObject::kOverwrite);
    hMCTGUnreconstructedHitsInduction2TG->Write("", TObject::kOverwrite);
    hMCTGUnreconstructedHitsInductionNTG->Write("", TObject::kOverwrite);

    hMCTGUnreconstructedHitsCollection->Write("", TObject::kOverwrite);
    hMCTGUnreconstructedHitsCollection0TG->Write("", TObject::kOverwrite);
    hMCTGUnreconstructedHitsCollection1TG->Write("", TObject::kOverwrite);
    hMCTGUnreconstructedHitsCollection2TG->Write("", TObject::kOverwrite);
    hMCTGUnreconstructedHitsCollectionNTG->Write("", TObject::kOverwrite);

    hMCTGNumClustersInduction->Write("", TObject::kOverwrite);
    hMCTGNumClustersInduction0TG->Write("", TObject::kOverwrite);
    hMCTGNumClustersInduction1TG->Write("", TObject::kOverwrite);
    hMCTGNumClustersInduction2TG->Write("", TObject::kOverwrite);
    hMCTGNumClustersInductionNTG->Write("", TObject::kOverwrite);

    hMCTGNumClustersCollection->Write("", TObject::kOverwrite);
    hMCTGNumClustersCollection0TG->Write("", TObject::kOverwrite);
    hMCTGNumClustersCollection1TG->Write("", TObject::kOverwrite);
    hMCTGNumClustersCollection2TG->Write("", TObject::kOverwrite);
    hMCTGNumClustersCollectionNTG->Write("", TObject::kOverwrite);
    
    hMCTGClusterSizesInduction->Write("", TObject::kOverwrite);
    hMCTGClusterSizesInduction0TG->Write("", TObject::kOverwrite);
    hMCTGClusterSizesInduction1TG->Write("", TObject::kOverwrite);
    hMCTGClusterSizesInduction2TG->Write("", TObject::kOverwrite);
    hMCTGClusterSizesInductionNTG->Write("", TObject::kOverwrite);

    hMCTGClusterSizesCollection->Write("", TObject::kOverwrite);
    hMCTGClusterSizesCollection0TG->Write("", TObject::kOverwrite);
    hMCTGClusterSizesCollection1TG->Write("", TObject::kOverwrite);
    hMCTGClusterSizesCollection2TG->Write("", TObject::kOverwrite);
    hMCTGClusterSizesCollectionNTG->Write("", TObject::kOverwrite);

    hMCTGLargestClusterInduction->Write("", TObject::kOverwrite);
    hMCTGLargestClusterInduction0TG->Write("", TObject::kOverwrite);
    hMCTGLargestClusterInduction1TG->Write("", TObject::kOverwrite);
    hMCTGLargestClusterInduction2TG->Write("", TObject::kOverwrite);
    hMCTGLargestClusterInductionNTG->Write("", TObject::kOverwrite);

    hMCTGLargestClusterCollection->Write("", TObject::kOverwrite);
    hMCTGLargestClusterCollection0TG->Write("", TObject::kOverwrite);
    hMCTGLargestClusterCollection1TG->Write("", TObject::kOverwrite);
    hMCTGLargestClusterCollection2TG->Write("", TObject::kOverwrite);
    hMCTGLargestClusterCollectionNTG->Write("", TObject::kOverwrite);

    hMCTGNumLargeClustersInduction->Write("", TObject::kOverwrite);
    hMCTGNumLargeClustersInduction0TG->Write("", TObject::kOverwrite);
    hMCTGNumLargeClustersInduction1TG->Write("", TObject::kOverwrite);
    hMCTGNumLargeClustersInduction2TG->Write("", TObject::kOverwrite);
    hMCTGNumLargeClustersInductionNTG->Write("", TObject::kOverwrite);

    hMCTGNumLargeClustersCollection->Write("", TObject::kOverwrite);
    hMCTGNumLargeClustersCollection0TG->Write("", TObject::kOverwrite);
    hMCTGNumLargeClustersCollection1TG->Write("", TObject::kOverwrite);
    hMCTGNumLargeClustersCollection2TG->Write("", TObject::kOverwrite);
    hMCTGNumLargeClustersCollectionNTG->Write("", TObject::kOverwrite);

    hMCNumCandidateProtons->Write("", TObject::kOverwrite);
    hMCLengthCandidateProtons->Write("", TObject::kOverwrite);

    comparisonsFile->Close();


    // Save stopping-pion candidates
    {
        gSystem->mkdir(gSystem->DirName(STOPPING_PION_TREE_MC), true);
        TFile spFile(STOPPING_PION_TREE_MC, "RECREATE");
        tStopPion->Write();
        spFile.Close();
    }
    // Save muon fraction fit inputs
    {
        TFile muFitFile(MUON_FIT_INPUTS_MC, "RECREATE");
        for (TH1D* h : hMuFitVertexZ) h->Write("", TObject::kOverwrite);
        for (TH1D* h : hMuFitSlices)  h->Write("", TObject::kOverwrite);
        for (TH1D* h : hHoIntLen)     h->Write("", TObject::kOverwrite);
        for (TH1D* h : hHoNonIntLen)  h->Write("", TObject::kOverwrite);
        muFitFile.Close();
    }

    // Secondary studies output
    TFile* secStudiesFile = new TFile("/exp/lariat/app/users/epelaez/analysis_matt/files/SecondaryStudies_MC.root", "RECREATE");
    secStudiesFile->cd();
    hSecStudyNumEvents->Write("", TObject::kOverwrite);
    hSecNumProtonTagged->Write("", TObject::kOverwrite);
    for (TH1D* h : {hEffProtonAll, hEffProtonReco, hEffProtonTagChi2, hEffProtonTagAny, hEffPionAll, hEffPionReco, hEffPionTagChi2, hEffPionTagAny}) h->Write("", TObject::kOverwrite);
    for (TH1D* h : {hEffProtonCosAll, hEffProtonCosReco, hEffProtonCosTagChi2, hEffProtonCosTagAny}) h->Write("", TObject::kOverwrite);
    for (auto* hs : {
        &hSecRecoKE, &hSecRecoKEProtonChi2, &hSecRecoKEProtonDEDX, &hSecProtonChi2Value, &hSecLength, &hDecidingPionKE,
        &hSecCosZ, &hSecCosZProtonTag, &hSecLeadProtonCosZ, &hSecLeadProtonRecoKE, &hLeadingProtonKE, &hLeadingProtonCos,
        &hSecRecoKEPionChi2, &hSecRecoKEPionDEDX, &hSecLengthProtonChi2, &hSecLengthProtonDEDX, &hSecLengthPionChi2, &hSecLengthPionDEDX
    }) {
        for (TH1D* h : *hs) h->Write("", TObject::kOverwrite);
    }
    for (TH2D* h : hSecTrueVsRecoKE) h->Write("", TObject::kOverwrite);
    for (TH2D* h : hSecDEDXvsResR) h->Write("", TObject::kOverwrite);
    for (TH2D* h : hSecTrueVsRecoKEContained) h->Write("", TObject::kOverwrite);
    for (TH2D* h : hSecTrueVsRecoKEExiting) h->Write("", TObject::kOverwrite);
    for (auto& hs : hSecContained) for (TH1D* h : hs) h->Write("", TObject::kOverwrite);
    for (int cat = 0; cat < 3; ++cat) for (int tag = 0; tag < 7; ++tag) for (int cont = 0; cont < 3; ++cont)
        for (TH1D* h : hSelSecRecoKE[cat][tag][cont]) h->Write("", TObject::kOverwrite);
    hSelNumEvents->Write("", TObject::kOverwrite);
    for (auto& hs : hSecMeanDEDX) for (TH1D* h : hs) h->Write("", TObject::kOverwrite);
    for (auto& hs : hSecLenAngle) for (TH2D* h : hs) h->Write("", TObject::kOverwrite);
    hSecStitched->Write("", TObject::kOverwrite);
    hSecStitchedNp->Write("", TObject::kOverwrite);
    tSelected->Write("", TObject::kOverwrite);
    tRejected->Write("", TObject::kOverwrite);
    secStudiesFile->Close();

    ///////////////////////////////////
    // Corrections for incident flux //
    ///////////////////////////////////

    // Set errors to original incident KE histogram
    for (int iBin = 1; iBin <= hIncidentKE->GetNbinsX(); ++iBin) {
        double entries = hIncidentKE->GetBinContent(iBin);
        hIncidentKE->SetBinError(iBin, std::sqrt(entries)); // stat error
    }

    // Compute corrections for use when computing cross-section
    TH1D* hPsiInc = (TH1D*) hIncidentKEPion->Clone("hPsiInc");
    hPsiInc->Divide(hTrueIncidentKE);

    TH1D* hCInc = (TH1D*) hIncidentKEPion->Clone("hCInc");
    hCInc->Divide(hIncidentKE);

    // Get corrected incident KE
    TH1D* hIncidentKECorrected = (TH1D*) hIncidentKE->Clone("hIncidentKECorrected");

    // Set errors to corrected incident KE histogram
    for (int iBin = 1; iBin <= hIncidentKECorrected->GetNbinsX(); ++iBin) {
        double entries = hIncidentKECorrected->GetBinContent(iBin);
        hIncidentKECorrected->SetBinError(iBin, std::sqrt(entries));
    }

    // Apply corrections
    hIncidentKECorrected->Divide(hPsiInc);
    hIncidentKECorrected->Multiply(hCInc);

    //////////////////////////////////////////////
    // Perform unfolding for interacting slices //
    //////////////////////////////////////////////

    // Response matrix with components: 
    //    R[(i, \alpha), (j, \beta)] = P(reco signal \beta in reco energy bin j | true signal \alpha in true energy bin i)
    TH2D* hResponseMatrix = new TH2D(
        "hResponseMatrix", "Response;Reco (j, #beta);True (i, #alpha)",
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE,
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE
    );

    // Construct response matrix
    GetResponseMatrix(
        NUM_SIGNAL_TYPES, NUM_BINS_KE,
        TotalEventsHistos,
        TrueRecoAsByBin,
        hIncidentKE,
        hTrueIncidentKE,
        hResponseMatrix
    );

    // Construct large background vector
    TVectorD Background(NUM_SIGNAL_TYPES * NUM_BINS_KE);
    for (int iSignal = 0; iSignal < NUM_SIGNAL_TYPES; ++iSignal) {
        for (int iBin = 0; iBin < NUM_BINS_KE; ++iBin) {
            double reco = RecoSignals[iSignal]->GetBinContent(iBin + 1);
            double inc  = hIncidentKE->GetBinContent(iBin + 1);
            double bkg  = 0;
            for (int iBkg = 0; iBkg < RecoSignalBackgrounds[iSignal].size(); ++iBkg) {
                bkg += RecoSignalBackgrounds[iSignal][iBkg]->GetBinContent(iBin + 1);
            }
            int index = flattenIndex(iSignal, iBin, NUM_BINS_KE);
            Background(index) = XSEC_UNITS * (bkg / inc);
        }
    }

    // Construct large measured vector
    TVectorD Measure(NUM_SIGNAL_TYPES * NUM_BINS_KE);
    for (int iSignal = 0; iSignal < NUM_SIGNAL_TYPES; ++iSignal) {
        for (int iBin = 0; iBin < NUM_BINS_KE; ++iBin) {
            int index      = flattenIndex(iSignal, iBin, NUM_BINS_KE);
            Measure(index) = XSEC_UNITS * (RecoSignals[iSignal]->GetBinContent(iBin + 1) / hIncidentKE->GetBinContent(iBin + 1));
        }
    }

    // Construct large signal vector
    TVectorD Signal(NUM_SIGNAL_TYPES * NUM_BINS_KE);
    for (int iSignal = 0; iSignal < NUM_SIGNAL_TYPES; ++iSignal) {
        for (int iBin = 0; iBin < NUM_BINS_KE; ++iBin) {
            int index     = flattenIndex(iSignal, iBin, NUM_BINS_KE);
            Signal(index) = XSEC_UNITS * (TotalEventsHistos[iSignal]->GetBinContent(iBin + 1) / hTrueIncidentKE->GetBinContent(iBin + 1));
        }
    }

    // Save nominal measure and signal
    TH1D* hSignalVectorNominal = new TH1D(
        "hSignalVectorNominal", "hSignalVectorNominal;;", 
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE
    ); V2H(Signal, hSignalVectorNominal);
    TH1D* hMeasureVectorNominal = new TH1D(
        "hMeasureVectorNominal", "hMeasureVectorNominal;;", 
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE
    ); V2H(Measure, hMeasureVectorNominal);
    TH1D* hBackgroundVectorNominal = new TH1D(
        "hBackgroundVectorNominal", "hBackgroundVectorNominal;;", 
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE
    ); V2H(Background, hBackgroundVectorNominal);

    // Subtract background from measured
    TVectorD MeasureMinusBackground = Measure - Background;

    // Construct statistical covariance matrix
    TMatrixD StatCovariance(NUM_SIGNAL_TYPES * NUM_BINS_KE, NUM_SIGNAL_TYPES * NUM_BINS_KE); StatCovariance.Zero();
    for (int iSignal = 0; iSignal < NUM_SIGNAL_TYPES; ++iSignal) {
        for (int iBin = 0; iBin < NUM_BINS_KE; ++iBin) {
            int index   = flattenIndex(iSignal, iBin, NUM_BINS_KE);
            double Ninc = hIncidentKE->GetBinContent(iBin + 1);
            double N    = Measure(index) * Ninc / XSEC_UNITS;

            // Scale to data to estimate stat systematics
            Ninc = Ninc * MC_SCALING;
            N    = N * MC_SCALING;

            double numSigma = (Ninc>0.0 && N>0.0 ? std::sqrt(N*(1.0 - N/Ninc)) : 0.0);
            double denSigma = (Ninc>0.0 ? std::sqrt(Ninc) : 0.0);

            double xs       = (N / Ninc) * XSEC_UNITS;
            double relVarXS = (N>0.0 && Ninc>0.0 ? std::pow(numSigma/N + denSigma/Ninc, 2) : 0.0);

            StatCovariance(index, index) = xs * xs * relVarXS;
        }
    }

    // Add all covariances (in this script, only care about MC stat)
    TMatrixD Covariance(NUM_SIGNAL_TYPES * NUM_BINS_KE, NUM_SIGNAL_TYPES * NUM_BINS_KE); Covariance.Zero();
    Covariance += StatCovariance;

    // Convert response histogram to matrix
    TMatrixD Response(NUM_SIGNAL_TYPES * NUM_BINS_KE, NUM_SIGNAL_TYPES * NUM_BINS_KE); 
    H2M(static_cast<const TH2D*>(hResponseMatrix), Response, kTRUE);

    // Objects to store stuff
    TMatrixD AddSmear(NUM_SIGNAL_TYPES * NUM_BINS_KE, NUM_SIGNAL_TYPES * NUM_BINS_KE);
    TMatrixD AddSmearInverse(NUM_SIGNAL_TYPES * NUM_BINS_KE, NUM_SIGNAL_TYPES * NUM_BINS_KE);
    TVectorD WF(NUM_SIGNAL_TYPES * NUM_BINS_KE);
    TMatrixD UnfoldCov(NUM_SIGNAL_TYPES * NUM_BINS_KE, NUM_SIGNAL_TYPES * NUM_BINS_KE);
    TMatrixD CovRotation(NUM_SIGNAL_TYPES * NUM_BINS_KE, NUM_SIGNAL_TYPES * NUM_BINS_KE);

    // Invert response matrix with Wiener-SVD w/o regularization
    TVectorD UnfoldedReco = WienerSVD(
        Response,
        Signal,
        MeasureMinusBackground,
        Covariance,
        0, // 0: unit, 2: second derivative
        0, // smoothing parameter
        AddSmear,
        WF,
        UnfoldCov,
        CovRotation,
        AddSmearInverse
    );
    TH1D* hUnfReco = new TH1D("hUnfReco", "Unfolded Reco;;", NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE);
    V2H(UnfoldedReco, hUnfReco);

    // Sanity check: CovRotation = RInv?
    TDecompSVD svd(Response); svd.SetTol(1e-8);
    TMatrixD Rinv = svd.Invert();
    if (!EqualApprox(CovRotation, Rinv, 1e-8, 1e-8)) {
        std::cerr << "Warning: CovRotation matrix does not match the inverse of the response matrix within tolerance." << std::endl;
    }

    // Organize results
    std::vector<TH1*> UnfoldedRecoHistos;
    for (int iBin = 0; iBin < NUM_SIGNAL_TYPES; ++iBin) {
        TH1D* unfoldedHist = new TH1D(Form("hUnfoldedRecoVec_%d", iBin), Form("Unfolded Reco Vec %d", iBin), NUM_BINS_KE, ARRAY_KE_BINS.data());
        UnfoldedRecoHistos.push_back(unfoldedHist);
    }

    for (int iFlatIndex = 0; iFlatIndex < NUM_SIGNAL_TYPES * NUM_BINS_KE; ++iFlatIndex) {
        auto [signalBin, energyBin] = unflattenIndex(iFlatIndex, NUM_BINS_KE);

        // Get error for unfolded reco histogram from unfolded covariance
        double err = std::sqrt(UnfoldCov[iFlatIndex][iFlatIndex]);
        UnfoldedRecoHistos[signalBin]->SetBinContent(energyBin + 1, UnfoldedReco(iFlatIndex));
        UnfoldedRecoHistos[signalBin]->SetBinError(energyBin + 1, err);
    }

    // Copy covariance and inverse response matrices into histos
    TH2D* hCovariance = new TH2D(
        "Covariance", "Covariance Matrix;(i, #alpha);(j, #beta)",
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE, 
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE 
    ); M2H(Covariance, hCovariance);
    TH2D* hUnfCovariance = new TH2D(
        "Unfolded Covariance", "Unfolded Covariance Matrix;(i, #alpha);(j, #beta)",
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE, 
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE 
    ); M2H(UnfoldCov, hUnfCovariance);
    TH2D* hResponseInvMatrix = new TH2D("Response Inverse", "Response Inverse;Reco (j, #beta);True (i, #alpha)",
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE,
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE
    ); M2H(CovRotation, hResponseInvMatrix);

    TH2D* hStatCovariance = new TH2D(
        "hStatCovariance", "Statistical Covariance Matrix;(i, #alpha);(j, #beta)",
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE, 
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE 
    ); M2H(StatCovariance, hStatCovariance);

    // Save stuff to nominal file
    nominalFile->cd();
    hMeasureVectorNominal->Write("", TObject::kOverwrite);
    hBackgroundVectorNominal->Write("", TObject::kOverwrite);
    hSignalVectorNominal->Write("", TObject::kOverwrite);
    hResponseMatrix->Write("", TObject::kOverwrite);
    hStatCovariance->Write("", TObject::kOverwrite);
    nominalFile->Close();

    ///////////////////////////////////////////////
    // Get cross-section using corrrected fluxes //
    ///////////////////////////////////////////////

    TH1D* hPionAbs0pCrossSection     = new TH1D("hPionAbs0pCrossSection", "hPionAbs0pCrossSection;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTruePionAbs0pCrossSection = new TH1D("hTruePionAbs0pCrossSection", "hTruePionAbs0pCrossSection;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    TH1D* hPionAbsNpCrossSection     = new TH1D("hPionAbsNpCrossSection", "hPionAbsNpCrossSection;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTruePionAbsNpCrossSection = new TH1D("hTruePionAbsNpCrossSection", "hTruePionAbsNpCrossSection;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    TH1D* hPionScatterCrossSection     = new TH1D("hPionScatterCrossSection", "hPionScatterCrossSection;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTruePionScatterCrossSection = new TH1D("hTruePionScatterCrossSection", "hTruePionScatterCrossSection;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    TH1D* hTruePionChExchCrossSection = new TH1D("hTruePionChExchCrossSection", "hTruePionChExchCrossSection;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTruePionOtherCrossSection  = new TH1D("hTruePionOtherCrossSection", "hTruePionOtherCrossSection;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTrueTotalCrossSection      = new TH1D("hTrueTotalCrossSection", "hTrueTotalCrossSection;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    // TODO: some sort of check with the total?

    TH1D* hTruePionAbs0pNoThinCrossSection   = new TH1D("hTruePionAbs0pNoThinCrossSection", "hTruePionAbs0pNoThinCrossSection;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTruePionAbsNpNoThinCrossSection   = new TH1D("hTruePionAbsNpNoThinCrossSection", "hTruePionAbsNpNoThinCrossSection;;", NUM_BINS_KE, ARRAY_KE_BINS.data());
    TH1D* hTruePionScatterNoThinCrossSection = new TH1D("hTruePionScatterNoThinCrossSection", "hTruePionScatterNoThinCrossSection;;", NUM_BINS_KE, ARRAY_KE_BINS.data());

    std::vector<TH1D*> UnfoldedCrossSections = {
        hPionAbs0pCrossSection,
        hPionAbsNpCrossSection,
        hPionScatterCrossSection
    };

    std::vector<TH1D*> TrueCrossSections = {
        hTruePionAbs0pCrossSection,
        hTruePionAbsNpCrossSection,
        hTruePionScatterCrossSection
    };

    std::vector<TH1D*> TrueNoThinCrossSections = {
        hTruePionAbs0pNoThinCrossSection,
        hTruePionAbsNpNoThinCrossSection,
        hTruePionScatterNoThinCrossSection
    };

    for (int i = 0; i < UnfoldedCrossSections.size(); ++i) {
        TH1D* unfXSec  = UnfoldedCrossSections[i];
        TH1D* trueXSec = TrueCrossSections[i];
        TH1D* trueNoThinXSec = TrueNoThinCrossSections[i];

        for (int iBin = 1; iBin <= NUM_BINS_KE; ++iBin) {
            double xsecErr     = UnfoldedRecoHistos[i]->GetBinError(iBin);
            double xsecContent = UnfoldedRecoHistos[i]->GetBinContent(iBin);

            unfXSec->SetBinContent(iBin, xsecContent);
            unfXSec->SetBinError(iBin, xsecErr);

            // True cross-section, no error bars
            trueXSec->SetBinContent(iBin, XSEC_UNITS * (TotalEventsHistos[i]->GetBinContent(iBin) / hTrueIncidentKE->GetBinContent(iBin)));
            trueNoThinXSec->SetBinContent(iBin, XSEC_UNITS * (-std::log(1 - (TotalEventsHistos[i]->GetBinContent(iBin) / hTrueIncidentKE->GetBinContent(iBin)))));
        }

        // Make contents per 100 MeV
        reweightOneDHisto(unfXSec, 100.);
        reweightOneDHisto(trueXSec, 100.);
        reweightOneDHisto(trueNoThinXSec, 100.);
    }

    // True "other" cross-section
    for (int iBin = 1; iBin <= NUM_BINS_KE; ++iBin) {
        hTruePionOtherCrossSection->SetBinContent(iBin, XSEC_UNITS * (hTrueOtherKE->GetBinContent(iBin) / hTrueIncidentKE->GetBinContent(iBin)));
        hTruePionChExchCrossSection->SetBinContent(iBin, XSEC_UNITS * (hTrueChExchKE->GetBinContent(iBin) / hTrueIncidentKE->GetBinContent(iBin)));
    }
    reweightOneDHisto(hTruePionOtherCrossSection, 100.); reweightOneDHisto(hTruePionChExchCrossSection, 100.);

    ///////////////////////////
    // Make plots per 50 MeV //
    ///////////////////////////

    // TODO: create function that scales histogram bins per 50 MeV,
    //       this is already done above for cross-sections, but have to do 
    //       it for everything

    ///////////////////////////////////
    // Save histograms to text files //
    ///////////////////////////////////

    //histoToText(hTrueAllKE, "/exp/lariat/app/users/epelaez/analysis/files/Flux/InteractingFlux.txt");
    //histoToText(hTrueIncidentKE, "/exp/lariat/app/users/epelaez/analysis/files/Flux/IncidentFlux.txt");

    histoToText(hTrueAllKE, "/exp/lariat/app/users/mking/abs4/analysis/LArIATCode/files/Flux/InteractingFlux.txt");
    histoToText(hTrueIncidentKE, "/exp/lariat/app/users/mking/abs4/analysis/LArIATCode/files/Flux/IncidentFlux.txt");


    //////////////////
    // Create plots //
    //////////////////

    std::vector<std::vector<TH1*>> PlotGroups = {
        // Incident KE
        {hIncidentKE, hIncidentKEPion, hIncidentKEMuon, hIncidentKEElectron},
        {hIncidentKEFine, hIncidentKEPionFine, hIncidentKEMuonFine, hIncidentKEElectronFine},
        {hIncidentKECorrected, hTrueIncidentKE},
        {hFrontFaceKE, hFrontFaceKEPion, hFrontFaceKEMuon, hFrontFaceKEElectron},
        {hFrontFaceKENoWeight, hFrontFaceKEPionNoWeight, hFrontFaceKEMuonNoWeight, hFrontFaceKEElectronNoWeight},
        {hFrontFaceKENoWeightPre, hFrontFaceKEPionNoWeightPre, hFrontFaceKEMuonNoWeightPre, hFrontFaceKEElectronNoWeightPre},
        {hFrontFacePionKE, hFrontFacePionKEPion, hFrontFacePionKEElectron, hFrontFacePionKEMuon},
        {hWCKE, hWCKEPion, hWCKEMuon, hWCKEElectron},

        // Interacting KE
        {hPionAbs0pKE, hPionAbs0pKETrue, hPionAbs0pKEAbsNp, hPionAbs0pKEScatter, hPionAbs0pKEChExch, hPionAbs0pKEMuon, hPionAbs0pKEElectron, hPionAbs0pKEOther},
        {hPionAbs0pKE, hPionAbs0pKETrue, hPionAbs0pKEAbsNp, hPionAbs0pKEScatter, hPionAbs0pKEChExch, hPionAbs0pKEMuonTG, hPionAbs0pKEMuonDecay, hPionAbs0pKEMuonCAR, hPionAbs0pKEElectron, hPionAbs0pKEOther},
        {hPionAbsNpKE, hPionAbsNpKETrue, hPionAbsNpKEAbs0p, hPionAbsNpKEScatter, hPionAbsNpKEChExch, hPionAbsNpKEMuon, hPionAbsNpKEElectron, hPionAbsNpKEOther},
        {hPionScatterKE, hPionScatterKETrue, hPionScatterKEAbs0p, hPionScatterKEAbsNp, hPionScatterKEChExch, hPionScatterKEMuon, hPionScatterKEElectron, hPionScatterKEOther},
        {hPionScatterKE, hPionScatterKETrue, hPionScatterKEAbs0p, hPionScatterKEAbsNp, hPionScatterKEChExch, hPionScatterKEMuonTG, hPionScatterKEMuonDecay, hPionScatterKEMuonCAR, hPionScatterKEElectron, hPionScatterKEOther},

        // True interacting KE
        {hTrueAllKE},
        {hTrueAbs0pKE, hTrueAbsNpKE, hTrueScatterKE, hTrueChExchKE, hTrueOtherKE},

        // True events classified breakdown
        {hTrueAbs0pKEAsAbs0p, hTrueAbs0pKEAsAbsNp, hTrueAbs0pKEAsScatter, hTrueAbs0pKERejected},
        {hTrueAbsNpKEAsAbs0p, hTrueAbsNpKEAsAbsNp, hTrueAbsNpKEAsScatter, hTrueAbsNpKERejected},
        {hTrueScatterKEAsAbs0p, hTrueScatterKEAsAbsNp, hTrueScatterKEAsScatter, hTrueScatterKERejected},
        {hTrueChExchKEAsAbs0p, hTrueChExchKEAsAbsNp, hTrueChExchKEAsScatter, hTrueChExchKERejected},

        // Rejected events
        {hTrueAbs0pKERejDataProds, hTrueAbs0pKERejElectron, hTrueAbs0pKERejRedVol, hTrueAbs0pKERejPID, hTrueAbs0pKERejManyPions, hTrueAbs0pKERejProtonDEDX, hTrueAbs0pKERejClusters},
        {hTrueAbsNpKERejDataProds, hTrueAbsNpKERejElectron, hTrueAbsNpKERejRedVol, hTrueAbsNpKERejPID, hTrueAbsNpKERejManyPions, hTrueAbsNpKERejProtonDEDX, hTrueAbsNpKERejClusters},
        {hTrueScatterKERejDataProds, hTrueScatterKERejElectron, hTrueScatterKERejRedVol, hTrueScatterKERejPID, hTrueScatterKERejManyPions, hTrueScatterKERejProtonDEDX, hTrueScatterKERejClusters},

        // Cross-sections (unfolded)
        {hTruePionAbs0pCrossSection, hPionAbs0pCrossSection},
        {hTruePionAbsNpCrossSection, hPionAbsNpCrossSection},
        {hTruePionScatterCrossSection, hPionScatterCrossSection},

        // Total true-cross section
        {hTruePionAbs0pCrossSection, hTruePionAbsNpCrossSection, hTruePionScatterCrossSection, hTruePionChExchCrossSection, hTruePionOtherCrossSection},

        // Total true-cross section with no thin-slice approximation
        {hTruePionAbs0pCrossSection, hTruePionAbs0pNoThinCrossSection},
        {hTruePionAbsNpCrossSection, hTruePionAbsNpNoThinCrossSection},
        {hTruePionScatterCrossSection, hTruePionScatterNoThinCrossSection},

        // Unreconstructed hits
        {hHitClusterInductionSizesAbs0p, hHitClusterInductionSizesAbsNp, hHitClusterInductionSizesMuon, hHitClusterInductionSizesElectron, hHitClusterInductionSizesScatter, hHitClusterInductionSizesChExch, hHitClusterInductionSizesOther},
        {hLargeHitClusterInductionAbs0p, hLargeHitClusterInductionAbsNp, hLargeHitClusterInductionMuon, hLargeHitClusterInductionElectron, hLargeHitClusterInductionScatter, hLargeHitClusterInductionChExch, hLargeHitClusterInductionOther},
        {hLargestHitClusterInductionAbs0p, hLargestHitClusterInductionAbsNp, hLargestHitClusterInductionMuon, hLargestHitClusterInductionElectron, hLargestHitClusterInductionScatter, hLargestHitClusterInductionChExch, hLargestHitClusterInductionOther},
        {hNumClustersInductionAbs0p, hNumClustersInductionAbsNp, hNumClustersInductionMuon, hNumClustersInductionElectron, hNumClustersInductionScatter, hNumClustersInductionChExch, hNumClustersInductionOther},
        {hUnRecoHitsInductionAbs0p, hUnRecoHitsInductionAbsNp, hUnRecoHitsInductionMuon, hUnRecoHitsInductionElectron, hUnRecoHitsInductionScatter, hUnRecoHitsInductionChExch, hUnRecoHitsInductionOther},

        {hHitClusterCollectionSizesAbs0p, hHitClusterCollectionSizesAbsNp, hHitClusterCollectionSizesMuon, hHitClusterCollectionSizesElectron, hHitClusterCollectionSizesScatter, hHitClusterCollectionSizesChExch, hHitClusterCollectionSizesOther},
        {hLargeHitClusterCollectionAbs0p, hLargeHitClusterCollectionAbsNp, hLargeHitClusterCollectionMuon, hLargeHitClusterCollectionElectron, hLargeHitClusterCollectionScatter, hLargeHitClusterCollectionChExch, hLargeHitClusterCollectionOther},
        {hLargestHitClusterCollectionAbs0p, hLargestHitClusterCollectionAbsNp, hLargestHitClusterCollectionMuon, hLargestHitClusterCollectionElectron, hLargestHitClusterCollectionScatter, hLargestHitClusterCollectionChExch, hLargestHitClusterCollectionOther},
        {hNumClustersCollectionAbs0p, hNumClustersCollectionAbsNp, hNumClustersCollectionMuon, hNumClustersCollectionElectron, hNumClustersCollectionScatter, hNumClustersCollectionChExch, hNumClustersCollectionOther},
        {hUnRecoHitsCollectionAbs0p, hUnRecoHitsCollectionAbsNp, hUnRecoHitsCollectionMuon, hUnRecoHitsCollectionElectron, hUnRecoHitsCollectionScatter, hUnRecoHitsCollectionChExch, hUnRecoHitsCollectionOther},

        {hNegativeTimePrimaryHits},
        {hTimePrimaryHits},

        // Through-going tracks
        {hNumTGTracksAbs0p, hNumTGTracksAbsNp, hNumTGTracksMuon, hNumTGTracksElectron, hNumTGTracksScatter, hNumTGTracksChExch, hNumTGTracksOther},
        {hNumTGTracksPrimaryMuon, hNumTGTracksPrimaryPion, hNumTGTracksPrimaryElectron},

        // Small tracks
        {hSmallTrksInCylinder},
        {hSmallTrksInCylinderPions, hSmallTrksInCylinderMuons, hSmallTrksInCylinderElectrons},

        // Secondary tracks
        {hMeandEdxSecondaryTracks},
        {hMeandEdxSecondaryPions, hMeandEdxSecondaryProton, hMeandEdxSecondaryOther},

        // Primary calorimetry
        {hTrackPitch},
        {hTrackPitchPion, hTrackPitchMuon, hTrackPitchElectron},
        {hTrackdEdx},
        {hTrackdEdxPion, hTrackdEdxMuon, hTrackdEdxElectron},

        // Reconstruction efficiency
        {hAllSecondaryPions, hRecoSecondaryPions},
        {hAllSecondaryProtons, hRecoSecondaryProtons}
    };

    std::vector<std::vector<TString>> PlotLabelGroups = {
        // Incident KE
        {"All", "Pions", "Muons", "Electrons"},
        {"All", "Pions", "Muons", "Electrons"},
        {"Corrected", "True"},
        {"All", "Pions", "Muons", "Electrons"},
        {"All", "Pions", "Muons", "Electrons"},
        {"All", "Pions", "Muons", "Electrons"},
        {"All", "Pions", "Muons", "Electrons"},
        {"All", "Pions", "Muons", "Electrons"},

        // Interacting KE
        {"All", "True", "Abs Np", "Scatter", "Ch. exch.", "Muon", "Electron", "Other"},
        {"All", "True", "Abs Np", "Scatter", "Ch. exch.", "Muon TG", "Muon decay", "Muon CAR", "Electron", "Other"},
        {"All", "True", "Abs 0p", "Scatter", "Ch. exch.", "Muon", "Electron", "Other"},
        {"All", "True", "Abs 0p", "Abs Np", "Ch. exch.", "Muon", "Electron", "Other"},
        {"All", "True", "Abs 0p", "Abs Np", "Ch. exch.", "Muon TG", "Muon decay", "Muon CAR", "Electron", "Other"},

        // True interacting KE
        {"All"},
        {"Abs 0p", "Abs Np", "Scatter", "Ch. exch.", "Other"},

        // True events classified breakdown
        {"Abs 0p", "Abs Np", "Scatter", "Rejected"},
        {"Abs 0p", "Abs Np", "Scatter", "Rejected"},
        {"Abs 0p", "Abs Np", "Scatter", "Rejected"},
        {"Abs 0p", "Abs Np", "Scatter", "Rejected"},

        // Rejected events
        {"Data-prods", "Shower-like", "Red. vol.", "PID reject", "> 1 pion", "Proton dE/dx", "Hit clusters"},
        {"Data-prods", "Shower-like", "Red. vol.", "PID reject", "> 1 pion", "Proton dE/dx", "Hit clusters"},
        {"Data-prods", "Shower-like", "Red. vol.", "PID reject", "> 1 pion", "Proton dE/dx", "Hit clusters"},

        // Cross-sections (unfolded)
        {"True", "Unf."},
        {"True", "Unf."},
        {"True", "Unf."},

        // Total true-cross section
        {"Abs 0p", "Abs Np", "Scatter", "Ch. exch.", "Other"},

        // Total true-cross section with no thin-slice approximation
        {"Thin-slice", "Log."},
        {"Thin-slice", "Log."},
        {"Thin-slice", "Log."},

        // Unreconstructed hits
        {"Abs 0p", "Abs Np", "Muon", "Electron", "Scatter", "Ch. exch.", "Other"},
        {"Abs 0p", "Abs Np", "Muon", "Electron", "Scatter", "Ch. exch.", "Other"},
        {"Abs 0p", "Abs Np", "Muon", "Electron", "Scatter", "Ch. exch.", "Other"},
        {"Abs 0p", "Abs Np", "Muon", "Electron", "Scatter", "Ch. exch.", "Other"},
        {"Abs 0p", "Abs Np", "Muon", "Electron", "Scatter", "Ch. exch.", "Other"},
        {"Abs 0p", "Abs Np", "Muon", "Electron", "Scatter", "Ch. exch.", "Other"},
        {"Abs 0p", "Abs Np", "Muon", "Electron", "Scatter", "Ch. exch.", "Other"},
        {"Abs 0p", "Abs Np", "Muon", "Electron", "Scatter", "Ch. exch.", "Other"},
        {"Abs 0p", "Abs Np", "Muon", "Electron", "Scatter", "Ch. exch.", "Other"},
        {"Abs 0p", "Abs Np", "Muon", "Electron", "Scatter", "Ch. exch.", "Other"},
        {"Negative time hits"},
        {"All time hits"},

        // Through-going tracks
        {"Abs 0p", "Abs Np", "Muon", "Electron", "Scatter", "Ch. exch.", "Other"},
        {"Muon", "Pion", "Electron"},

        // Small tracks
        {"All"},
        {"Pions", "Muons", "Electrons"},

        // Secondary tracks
        {"All"},
        {"Pions", "Protons", "Other"},

        // Primary calorimetry
        {"All"},
        {"Pions", "Muons", "Electrons"},
        {"All"},
        {"Pions", "Muons", "Electrons"},

        // Reconstruction efficiency
        {"All", "Reco"},
        {"All", "Reco"}
    };

    std::vector<TString> PlotTitles = {
        // Incident KE
        "Incident/IncidentKE",
        "Incident/IncidentKEFine",
        "Incident/IncidentKECorrected",
        "Incident/FrontFaceKE",
        "Incident/FrontFaceKENoWeight",
        "Incident/FrontFaceKENoWeightPre",
        "Incident/FrontFacePionCutKE",
        "Incident/WireChamberKE",

        // Interacting KE
        "RecoInteracting/Abs0pInteractingKE",
        "RecoInteracting/Abs0pInteractingKEDetailed",
        "RecoInteracting/AbsNpInteractingKE",
        "RecoInteracting/ScatterInteractingKE",
        "RecoInteracting/ScatterInteractingKEDetailed",

        // True interacting KE
        "TrueInteracting/AllInteracting",
        "TrueInteracting/AllInteractingBreakdown",

        // True events classified breakdown
        "TrueInteracting/TrueAbs0pBreakdown",
        "TrueInteracting/TrueAbsNpBreakdown",
        "TrueInteracting/TrueScatterBreakdown",
        "TrueInteracting/TrueChExchBreakdown",

        // Rejected events
        "Rejected/TrueAbs0pRej",
        "Rejected/TrueAbsNpRej",
        "Rejected/TrueScatterRej",

        // True cross-section (unfolded)
        "CrossSection/PionAbs0pCrossSection",
        "CrossSection/PionAbsNpCrossSection",
        "CrossSection/PionScatterCrossSection",

        // Total true-cross section
        "CrossSection/TotalTrueCrossSection",

        // Total true-cross section with no thin-slice approximation
        "CrossSection/Abs0pLogComp",
        "CrossSection/AbsNpLogComp",
        "CrossSection/ScatterLogComp",

        // Unreconstructed hits
        "Hits/ClusterSizesInduction",
        "Hits/NumLargeClustersInduction",
        "Hits/LargestClusterInduction",
        "Hits/NumClustersInduction",
        "Hits/UnReconstructedInduction",
        "Hits/ClusterSizesCollection",
        "Hits/NumLargeClustersCollection",
        "Hits/LargestClusterCollection",
        "Hits/NumClustersCollection",
        "Hits/UnReconstructedCollection",
        "Hits/PrimaryNegativeTimeHits",
        "Hits/PrimaryTimeHits",

        // Through-going tracks
        "TGTracks/NumTGTracks",
        "TGTracks/NumTGTracksPrimary",

        // Small tracks
        "Cylinder/SmallTrksInCylinder",
        "Cylinder/SmallTrksInCylinderBreakdown",

        // Secondary tracks
        "Secondary/MeandEdx",
        "Secondary/MeandEdxBreakdown",

        // Primary calorimetry
        "Calorimetry/TrackPitch",
        "Calorimetry/TrackPitchBreakdown",
        "Calorimetry/TrackdEdx",
        "Calorimetry/TrackdEdxBreakdown",

        // Reconstruction efficiency
        "Efficiency/SecondaryPions",
        "Efficiency/SecondaryProtons"        
    };

    std::vector<TString> XLabels = {
        // Incident KE
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",

        // Interacting KE
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",

        // True interacting KE
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",

        // True events classified breakdown
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",

        // Rejected events
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",

        // Cross-sections (unfolded)
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",

        // Total true-cross section
        "Kinetic energy [MeV]",

        // Total true-cross section with no thin-slice approximation
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]",

        // Unreconstructed hits
        "Cluster size [cm]",
        "Number of large clusters",
        "Cluster size [cm]",
        "# of clusters",
        "Unreconstructed hits",
        "Cluster size [cm]",
        "Number of large clusters",
        "Cluster size [cm]",
        "# of clusters",
        "Unreconstructed hits",
        "Hit time [us]",
        "Hit time [us]",

        // Through-going tracks
        "# of TG tracks",
        "# of TG tracks",

        // Small tracks
        "# of small tracks",
        "# of small tracks",

        // Secondary tracks
        "Mean dE/dx [MeV/cm]",
        "Mean dE/dx [MeV/cm]",

        // Primary calorimetry
        "Pitch [cm]",
        "Pitch [cm]",
        "dE/dx [MeV/cm]",
        "dE/dx [MeV/cm]",

        // Reconstruction efficiency
        "Kinetic energy [MeV]",
        "Kinetic energy [MeV]"
    };

    std::vector<TString> YLabels = {
        // Incident KE
        "Counts",
        "Counts",
        "Counts",
        "Counts",
        "Counts",
        "Counts",
        "Counts",
        "Counts",

        // Interacting KE
        "Counts",
        "Counts",
        "Counts",
        "Counts",
        "Counts",

        // True interacting KE
        "Counts",
        "Counts",

        // True events classified breakdown
        "Counts",
        "Counts",
        "Counts",
        "Counts",

        // Rejected events
        "Counts",
        "Counts",
        "Counts",

        // Cross-sections (unfolded)
        "Cross section [barn] per 100 MeV",
        "Cross section [barn] per 100 MeV",
        "Cross section [barn] per 100 MeV",

        // Total true-cross section
        "Cross section [barn] per 100 MeV",

        // Total true-cross section with no thin-slice approximation
        "Cross section [barn] per 100 MeV",
        "Cross section [barn] per 100 MeV",
        "Cross section [barn] per 100 MeV",

        // Unreconstructed hits
        "Counts",
        "Counts",
        "Counts",
        "Counts",
        "Counts",
        "Counts",
        "Counts",
        "Counts",
        "Counts",
        "Counts",
        "Counts",
        "Counts",

        // Through-going tracks
        "Counts",
        "Counts",

        // Small tracks
        "Counts",
        "Counts",

        // Secondary tracks
        "Counts",
        "Counts",

        // Primary calorimetry
        "Counts",
        "Counts",
        "Counts",
        "Counts",

        // Reconstruction efficiency
        "Counts",
        "Counts"
    };

    std::vector<bool> PlotStacked = {
        // Incident KE
        true,
        true,
        false,
        true,
        true,
        true,
        true,
        true,

        // Interacting KE
        true,
        true,
        true,
        true,
        true,

        // True interacting KE
        true,
        true,

        // True events classified breakdown
        true,
        true,
        true,
        true,

        // Rejected events
        true,
        true,
        true,

        // Cross-sections (unfolded)
        false,
        false,
        false,

        // Total true-cross section
        true,

        // Total true-cross section with no thin-slice approximation
        false,
        false,
        false,

        // Unreconstructed hits
        true,
        true,
        true,
        true,
        true,
        true,
        true,
        true,
        true,
        true,
        true,
        true,

        // Through-going tracks
        true,
        true,

        // Small tracks
        true,
        true,

        // Secondary tracks
        true,
        true,

        // Primary calorimetry
        true,
        true,
        true,
        true,

        // Reconstruction efficiency
        false,
        false
    };

    std::vector<std::vector<bool>> PlotsAsPoints = {
        // Incident KE
        {true, false, false, false},
        {true, false, false, false},
        {true, false},
        {true, false, false, false},
        {true, false, false, false},
        {true, false, false, false},
        {true, false, false, false},
        {true, false, false, false},

        // Interacting KE
        {true, false, false, false, false, false, false, false},
        {true, false, false, false, false, false, false, false, false, false},
        {true, false, false, false, false, false, false, false},
        {true, false, false, false, false, false, false, false},
        {true, false, false, false, false, false, false, false, false, false},

        // True interacting KE
        {false},
        {false, false, false, false, false},

        // True events classified breakdown
        {false, false, false, false, false},
        {false, false, false, false, false},
        {false, false, false, false, false},
        {false, false, false, false, false},

        // Rejected events
        {false, false, false, false, false, false, false},
        {false, false, false, false, false, false, false},
        {false, false, false, false, false, false, false},

        // Cross-sections (unfolded)
        {false, true},
        {false, true},
        {false, true},

        // Total true-cross section
        {false, false, false, false, false},

        // Total true-cross section with no thin-slice approximation
        {false, false},
        {false, false},
        {false, false},

        // Unreconstructed hits
        {false, false, false, false, false, false, false},
        {false, false, false, false, false, false, false},
        {false, false, false, false, false, false, false},
        {false, false, false, false, false, false, false},
        {false, false, false, false, false, false, false},
        {false, false, false, false, false, false, false},
        {false, false, false, false, false, false, false},
        {false, false, false, false, false, false, false},
        {false, false, false, false, false, false, false},
        {false, false, false, false, false, false, false},
        {false},
        {false},

        // Through-going tracks
        {false, false, false, false, false, false, false},
        {false, false, false},

        // Small tracks
        {false},
        {false, false, false},

        // Secondary tracks
        {false},
        {false, false, false},

        // Primary calorimetry
        {false},
        {false, false, false},
        {false},
        {false, false, false},

        // Reconstruction efficiency
        {false, true},
        {false, true}
    };

    ///////////////////////////////////////
    // Add efficiency / purity plots     //
    ///////////////////////////////////////

	for (int iSignal = 0; iSignal < 3; ++iSignal) {

	    // Histograms to draw together
	    PlotGroups.push_back({
		hSelectionEfficiency[iSignal],
		hSelectionPurity[iSignal]
	    });

	    PlotLabelGroups.push_back({
		"Efficiency",
		"Purity"
	    });

	    PlotTitles.push_back(
		Form(
		    "RecoInteracting/%sEfficiencyPurity",
		    signalNames[iSignal].Data()
		)
	    );

	    XLabels.push_back("Selection step");
	    YLabels.push_back("Efficiency / purity [%]");

	    // Do not stack efficiency and purity
	    PlotStacked.push_back(false);

	    // Draw both as points
	    PlotsAsPoints.push_back({
		true,
		true
	    });
	}

    printOneDPlots(
        SaveDir, FontStyle, TextSize,
        PlotGroups,
        Colors,
        PlotLabelGroups,
        PlotTitles,
        XLabels,
        YLabels,
        PlotStacked,
        PlotsAsPoints
    );

    ////////////////////////////////////////////////
    // Get universes for statistical fluctuations //
    ////////////////////////////////////////////////

    TH1D* hMeasure1 = new TH1D(Form("hMeasure_Univ%d", 1), Form("Measured Vector for Universe %d", 1), NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE);
    TH1D* hMeasure2 = new TH1D(Form("hMeasure_Univ%d", 2), Form("Measured Vector for Universe %d", 2), NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE);
    for (int i = 1; i <= NUM_SIGNAL_TYPES * NUM_BINS_KE; ++i) {
        double xsec  = hMeasureVectorNominal->GetBinContent(i);
        double sigma = std::sqrt(hCovariance->GetBinContent(i, i));
        hMeasure1->SetBinContent(i, xsec + sigma);
        hMeasure2->SetBinContent(i, xsec - sigma);
    }
    std::vector<TH1D*> MeasureVectorUnivs = {hMeasure1, hMeasure2};

    DrawHistosWithErrorBands(
        hMeasureVectorNominal,
        MeasureVectorUnivs,
        SaveDir,
        "Covariance",
        "Measure",
        TextSize,
        FontStyle,
        "Measured Cross Section",
        "Bin number",
        "Cross Section [barn]"
    );

    ///////////////////////////
    // Two-dimensional plots //
    ///////////////////////////

    // Get extra matrices
    TH2D* hFracCovMatrix = new TH2D(
        "Fractional Covariance", "Fractional Covariance;Reco (j, #beta);True (i, #alpha)",
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE,
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE
    );
    TH2D* hCorrMatrix = new TH2D(
        "Correlation", "Correlation;Reco (j, #beta);True (i, #alpha)",
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE,
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE
    );
    GetFracCovAndCorrMatrix(hMeasureVectorNominal, hCovariance, hFracCovMatrix, hCorrMatrix);

    TH2D* hUnfFracCovMatrix = new TH2D(
        "Unfolded Fractional Covariance", "Unfolded Fractional Covariance;Reco (j, #beta);True (i, #alpha)",
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE,
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE
    );
    TH2D* hUnfCorrMatrix = new TH2D(
        "Unfolded Correlation", "Unfolded Correlation;Reco (j, #beta);True (i, #alpha)",
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE,
        NUM_SIGNAL_TYPES * NUM_BINS_KE, 0, NUM_SIGNAL_TYPES * NUM_BINS_KE
    );
    GetFracCovAndCorrMatrix(hUnfReco, hUnfCovariance, hUnfFracCovMatrix, hUnfCorrMatrix);

    std::vector<TH2*> TwoDPlots = {
        hResponseMatrix,
        hResponseInvMatrix,
        hCovariance,
        hFracCovMatrix,
        hCorrMatrix,
        hUnfCovariance,
        hUnfFracCovMatrix,
        hUnfCorrMatrix
    };

    std::vector<TString> TwoDTitles = {
        // Response
        "Response/ResponseMatrix",
        "Response/ResponseInverseMatrix",

        // Covariances
        "Covariance/Covariance",
        "Covariance/FracCovariance",
        "Covariance/Correlation",
        "Covariance/UnfoldedCovariance",
        "Covariance/UnfoldedFracCovariance",
        "Covariance/UnfoldedCorrelation"
    };

    std::vector<std::pair<double,double>> TwoDRanges = {
        // Response
        {0, 0},
        {0, 0},

        // Covariances
        {0, 0},
        {0, 0},
        {-1, -1},
        {0, 0},
        {0, 0},
        {-1, -1}
    };

    std::vector<bool> TwoDDisplayNumbers = {
        // Response
        false,
        false,

        // Covariances
        false,
        false,
        false,
        false,
        false,
        false
    };

    printTwoDPlots(SaveDir, TwoDPlots, TwoDTitles, TwoDRanges, TwoDDisplayNumbers);

    ////////////////////////////////////
    // Save everything from later use //
    ////////////////////////////////////

    //TString outPath = "/exp/lariat/app/users/epelaez/histos/nominal/RecoClassify3Cat_AllHists.root";
    TString outPath = "/exp/lariat/app/users/mking/abs4/analysis/LArIATCode/histos/RecoClassify3Cat_AllHists.root";
    TFile outAll(outPath, "RECREATE");
    outAll.cd();

    std::unordered_set<std::string> written;

    // Helper lambda: write once by name
    auto writeOnce = [&](TObject* obj) {
        if (!obj) return;
        const std::string name = obj->GetName();
        if (name.empty()) return;
        if (written.insert(name).second) {
            obj->Write(name.c_str(), TObject::kOverwrite);
        }
    };

    // 1D groups
    for (auto& group : PlotGroups) {
        for (auto* h : group) writeOnce(h);
    }

    // 2D plots
    for (auto* h2 : TwoDPlots) writeOnce(h2);

    // Other important hist collections
    for (auto* h : UnfoldedRecoHistos) writeOnce(h);

    writeOnce(hUnfReco);
    writeOnce(hResponseMatrix);
    writeOnce(hResponseInvMatrix);
    writeOnce(hCovariance);
    writeOnce(hUnfCovariance);
    writeOnce(hFracCovMatrix);
    writeOnce(hCorrMatrix);
    writeOnce(hUnfFracCovMatrix);
    writeOnce(hUnfCorrMatrix);

    outAll.Write();
    outAll.Close();

    std::cout << "\nWrote " << written.size() << " objects to " << outPath << std::endl;
}
