// Fake-data unfolding test for one analysis configuration: unfold each fake-data sample (FakeData.cc) with that
// configuration's response, background and systematic covariances, and compare with the fake-data truth.
// Same unfolding as UnfoldFD.cc (Wiener-SVD, statistical covariance built from the fake-data counts).
//   root -l -b -q 'FakeDataTest.C("<config out dir>/histos/", "<label>")'
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include <iostream>
#include <fstream>
#include <vector>

#include "Helpers.cc"

void FakeDataTest(TString histDir, TString label) {
    TH1::AddDirectory(false);
    int N = NUM_SIGNAL_TYPES * NUM_BINS_KE;
    std::unique_ptr<TFile> fNom(TFile::Open(histDir + "nominal/Reco.root"));
    TH1D* TrueNominal = (TH1D*) fNom->Get("hSignalVectorNominal");
    TH2D* ResponseNominal = (TH2D*) fNom->Get("hResponseMatrix");
    TH1D* BackgroundNominal = (TH1D*) fNom->Get("hBackgroundVectorNominal");
    std::vector<TString> covNames = {"mcstat", "generator", "energyreco", "beamlinemu", "beamlineel"};
    TMatrixD TotalCovariance(N, N); TotalCovariance.Zero();
    for (auto& c : covNames) {
        std::unique_ptr<TFile> f(TFile::Open(histDir + c + "/Measure.root"));
        TMatrixD m(N, N); H2M((TH2D*) f->Get("hMeasureCovMatrix"), m, kTRUE); TotalCovariance += m;
    }
    TVectorD Background(N); H2V(BackgroundNominal, Background);
    TMatrixD Response(N, N); H2M(ResponseNominal, Response, kTRUE);
    TVectorD TrueNominalVec(N); H2V(TrueNominal, TrueNominalVec);

    const char* SIG[] = {"Abs0p", "AbsNp", "Scatter"};
    TFile out(histDir + "fake_data/FakeDataTest.root", "RECREATE");
    std::ofstream txt((histDir + "fake_data/FakeDataTest.txt").Data());
    for (int s = 1; s <= 10; ++s) {
        std::unique_ptr<TFile> fFD(TFile::Open(histDir + Form("fake_data/FD%d.root", s)));
        if (!fFD || fFD->IsZombie()) continue;
        TH1D* FDTrue = (TH1D*) fFD->Get("hSignal"); TH1D* FDReco = (TH1D*) fFD->Get("hMeasure"); TH1D* FDInc = (TH1D*) fFD->Get("hPionIncidentKE");
        TVectorD Measure(N); H2V(FDReco, Measure);
        TVectorD MeasureMinusBackground = Measure - Background;
        TMatrixD Stat(N, N); Stat.Zero();
        for (int iSignal = 0; iSignal < NUM_SIGNAL_TYPES; ++iSignal)
            for (int iBin = 0; iBin < NUM_BINS_KE; ++iBin) {
                int idx = flattenIndex(iSignal, iBin, NUM_BINS_KE);
                double Ninc = FDInc->GetBinContent(iBin + 1), Nint = Measure(idx) * Ninc / XSEC_UNITS;
                double numS = (Ninc > 0 && Nint > 0) ? std::sqrt(Nint * (1 - Nint / Ninc)) : 0, denS = Ninc > 0 ? std::sqrt(Ninc) : 0;
                double xs = Ninc > 0 ? Nint / Ninc * XSEC_UNITS : 0, rel = (Nint > 0 && Ninc > 0) ? std::pow(numS / Nint + denS / Ninc, 2) : 0;
                Stat(idx, idx) = xs * xs * rel;
            }
        TMatrixD Cov = TotalCovariance + Stat;
        TMatrixD AddSmear(N, N), AddSmearInverse(N, N), UnfoldCov(N, N), CovRotation(N, N); TVectorD WF(N);
        TVectorD Unf = WienerSVD(Response, TrueNominalVec, MeasureMinusBackground, Cov, 0, 0, AddSmear, WF, UnfoldCov, CovRotation, AddSmearInverse);
        // Compare with the truth smeared by the Wiener-SVD additional smearing (the proper comparison) and raw truth
        TVectorD True(N); H2V(FDTrue, True);
        TVectorD TrueSm = AddSmear * True;
        TH1D* hUnf = new TH1D(Form("hUnf_FD%d", s), "", N, 0, N); V2H(Unf, hUnf);
        TH1D* hTrue = new TH1D(Form("hTrue_FD%d", s), "", N, 0, N); V2H(True, hTrue);
        TH1D* hTrueSm = new TH1D(Form("hTrueSm_FD%d", s), "", N, 0, N); V2H(TrueSm, hTrueSm);
        TH2D* hCov = new TH2D(Form("hUnfCov_FD%d", s), "", N, 0, N, N, 0, N); M2H(UnfoldCov, hCov);
        double chi, pval, sig; int ndof;
        CalcChiSquared(hTrueSm, hUnf, hCov, chi, ndof, pval, sig);
        txt << label << " FD" << s << "  chi2/ndof (vs smeared truth) = " << chi << "/" << ndof << "\n";
        txt << "   bin            unfolded   truth(sm)  ratio   pull\n";
        for (int i = 0; i < N; ++i) {
            auto [sb, eb] = unflattenIndex(i, NUM_BINS_KE);
            double sigma = std::sqrt(std::max(0.0, UnfoldCov(i, i)));
            txt << Form("   %-8s %d   %9.4f  %9.4f  %6.3f  %+5.2f\n", SIG[sb], eb, Unf(i), TrueSm(i), TrueSm(i) != 0 ? Unf(i) / TrueSm(i) : 0, sigma > 0 ? (Unf(i) - TrueSm(i)) / sigma : 0);
        }
        out.cd(); hUnf->Write(); hTrue->Write(); hTrueSm->Write(); hCov->Write();
    }
    txt.close(); out.Close();
    std::cout << "Wrote " << histDir << "fake_data/FakeDataTest.{root,txt}" << std::endl;
}
