// Pion-interaction uncertainty of the beam-composition fits, propagated with the generator (G4Reweight) universes
// already used for the generator systematic (Weights20: each pi- channel varied with sigma = 20%, 100 universes).
// For every universe the pion templates are re-weighted (GeneratorCov.cc -> GENERATOR_MUFIT_FILE) and both fits are
// redone against the same data:
//   - vertex-z fit (BeamlineMuFit.cc): r = N_mu / (N_pi + N_mu) after the small-track cut, electron fraction fixed
//   - Ho-style fit (BeamlineMuFitHo.C): C_pi, C_mu, C_e from interacting / non-interacting length, translated to r
// The spread of r over the universes replaces the ad-hoc +-10% variation of the pion interaction probability.
//   root -l -b -q BeamlineMuFitGenUnivs.C+
#include "TFile.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TColor.h"
#include "TSystem.h"
#include "TMath.h"
#include <vector>
#include <iostream>
#include <algorithm>
#include <cmath>

#include "Helpers.h"

namespace {
std::vector<double> Vec(TH1* a, TH1* b = nullptr) {
    std::vector<double> v;
    for (TH1* h : {a, b}) if (h) for (int i = 1; i <= h->GetNbinsX(); ++i) v.push_back(h->GetBinContent(i));
    return v;
}
double Sum(const std::vector<double>& v) { double s = 0; for (double x : v) s += x; return s; }

// Ho-style: -2lnL for fractions (cpi, cmu, ce) with area-normalised templates
double NLL(const std::vector<double>& x, double N, const std::vector<double>& f, double nf, const std::vector<double>& g, double ng,
           const std::vector<double>& h, double nh, double cpi, double cmu, double ce) {
    double nll = 0;
    for (size_t k = 0; k < x.size(); ++k) {
        double lam = N * (cpi * f[k] / nf + cmu * g[k] / ng + ce * h[k] / nh);
        if (lam <= 0) { if (x[k] > 0) nll += 1e6; continue; }
        nll += 2 * (lam - x[k] * std::log(lam));
    }
    return nll;
}
void FitHo(const std::vector<double>& x, const std::vector<double>& f, const std::vector<double>& g, const std::vector<double>& h,
           double& cpi, double& cmu, double& ce) {
    double N = Sum(x), nf = Sum(f), ng = Sum(g), nh = Sum(h);
    double best = 1e300, bm = 0, be = 0;
    auto scan = [&](double m0, double m1, double e0, double e1, double st) {
        for (double m = std::max(0.0, m0); m <= m1 + 1e-12; m += st)
            for (double e = std::max(0.0, e0); e <= e1 + 1e-12; e += st) {
                if (m + e > 1) continue;
                double v = NLL(x, N, f, nf, g, ng, h, nh, 1 - m - e, m, e);
                if (v < best) { best = v; bm = m; be = e; }
            }
    };
    scan(0, 0.6, 0, 0.6, 0.005);
    scan(bm - 0.01, bm + 0.01, be - 0.01, be + 0.01, 0.0005);
    cmu = bm; ce = be; cpi = 1 - bm - be;
}

// Vertex-z: chi2 (data + MC stat ignored for speed; same r as BeamlineMuFit.cc to < 0.002) for r with fixed electron fraction
double FitVertexZ(TH1* data, TH1* pi, TH1* mu, TH1* el) {
    double N = data->Integral(0, data->GetNbinsX() + 1);
    double nP = pi->Integral(0, pi->GetNbinsX() + 1), nM = mu->Integral(0, mu->GetNbinsX() + 1), nE = el->Integral(0, el->GetNbinsX() + 1);
    double fe = nE / (nP + nM + nE), best = 1e300, rb = 0;
    for (double r = 0; r <= 0.8; r += 0.0005) {
        double c = 0;
        for (int i = 0; i <= data->GetNbinsX() + 1; ++i) {
            double mu_i = N * ((1 - fe) * ((1 - r) * pi->GetBinContent(i) / nP + r * mu->GetBinContent(i) / nM) + fe * el->GetBinContent(i) / nE);
            double var = mu_i > 0 ? mu_i : data->GetBinContent(i);
            if (var > 0) c += std::pow(data->GetBinContent(i) - mu_i, 2) / var;
        }
        if (c < best) { best = c; rb = r; }
    }
    return rb;
}

void Quantiles(std::vector<double> v, double& med, double& lo, double& hi, double& rms) {
    std::sort(v.begin(), v.end());
    auto q = [&](double p) { return v[std::min(v.size() - 1, (size_t) (p * (v.size() - 1) + 0.5))]; };
    med = q(0.5); lo = q(0.16); hi = q(0.84);
    double m = 0; for (double x : v) m += x; m /= v.size();
    rms = 0; for (double x : v) rms += (x - m) * (x - m); rms = std::sqrt(rms / v.size());
}
}

void BeamlineMuFitGenUnivs(TString dataFile = "/exp/lariat/app/users/epelaez/studies/muon_cv_rerun_20261130/ho_style_fit/MuonFitInputs_Data.root",
                           TString outDir = "/exp/lariat/app/users/epelaez/studies/muon_cv_rerun_20261130/generator_universes/") {
    gStyle->SetOptStat(0);
    TH1::AddDirectory(false);
    gSystem->mkdir(outDir, true);
    TFile* fG = TFile::Open(GENERATOR_MUFIT_FILE); TFile* fD = TFile::Open(dataFile);
    if (!fG || !fD) { std::cerr << "missing inputs" << std::endl; return; }
    auto G = [&](const char* n) { TH1* h = (TH1*) fG->Get(n); if (!h) std::cerr << "missing " << n << std::endl; return h; };

    TH1* dI = (TH1*) fD->Get("hHoIntLenData"); TH1* dN = (TH1*) fD->Get("hHoNonIntLenData"); TH1* dZ = (TH1*) fD->Get("hMuFitVertexZData");
    std::vector<double> x = Vec(dI, dN);
    std::vector<double> g = Vec(G("hHoIntLenMuon"), G("hHoNonIntLenMuon")), h = Vec(G("hHoIntLenElectron"), G("hHoNonIntLenElectron"));
    TH1* zMu = G("hMuFitVertexZMuon"); TH1* zEl = G("hMuFitVertexZElectron");
    double nMuST = zMu->Integral(0, zMu->GetNbinsX() + 1);

    // Translate Ho-style fractions to r after the small-track cut
    auto toR = [&](const std::vector<double>& f, TH1* zPi, double cpi, double cmu) {
        double nMC = Sum(f) + Sum(g) + Sum(h);
        double wpi = cpi / (Sum(f) / nMC), wmu = cmu / (Sum(g) / nMC);
        double nPiST = zPi->Integral(0, zPi->GetNbinsX() + 1);
        return wmu * nMuST / (wpi * nPiST + wmu * nMuST);
    };

    // Nominal
    std::vector<double> f0 = Vec(G("hHoIntLenPion"), G("hHoNonIntLenPion"));
    double cpi, cmu, ce;
    FitHo(x, f0, g, h, cpi, cmu, ce);
    double rHo0 = toR(f0, G("hMuFitVertexZPion"), cpi, cmu);
    double rZ0 = FitVertexZ(dZ, G("hMuFitVertexZPion"), zMu, zEl);
    printf("\nNominal templates (from GeneratorCov.cc selection): Ho-style C_pi %.3f C_mu %.3f C_e %.3f -> r = %.3f;  vertex-z r = %.3f\n", cpi, cmu, ce, rHo0, rZ0);

    // Fraction of pions whose track ends inside the fiducial box, nominal and per universe: shows what pion-interaction
    // variation the generator universes correspond to (compare with the ad-hoc +-10% used before)
    auto intFrac = [](TH1* i, TH1* n) { double a = i->Integral(), b = n->Integral(); return a / (a + b); };
    double fInt0 = intFrac(G("hHoIntLenPion"), G("hHoNonIntLenPion"));
    std::vector<double> dEq;
    std::vector<double> rHo, rZ;
    TH1D* hHo = new TH1D("hRHo", ";r = N_{#mu} / (N_{#pi} + N_{#mu});Universes", 50, 0, 0.3);
    TH1D* hZ  = new TH1D("hRZ", ";r = N_{#mu} / (N_{#pi} + N_{#mu});Universes", 50, 0, 0.3);
    for (int u = 0; u < 1000; ++u) {
        TH1* pI = (TH1*) fG->Get(Form("hHoIntLenPion_Univ%d", u));
        if (!pI) break;
        TH1* pN = (TH1*) fG->Get(Form("hHoNonIntLenPion_Univ%d", u)); TH1* pZ = (TH1*) fG->Get(Form("hMuFitVertexZPion_Univ%d", u));
        std::vector<double> f = Vec(pI, pN);
        dEq.push_back(intFrac(pI, pN) / fInt0 - 1);
        FitHo(x, f, g, h, cpi, cmu, ce);
        double r1 = toR(f, pZ, cpi, cmu), r2 = FitVertexZ(dZ, pZ, zMu, zEl);
        rHo.push_back(r1); rZ.push_back(r2); hHo->Fill(r1); hZ->Fill(r2);
    }
    double med, lo, hi, rms;
    Quantiles(rHo, med, lo, hi, rms);
    printf("Ho-style over %zu universes: median %.3f, 68%% [%.3f, %.3f], RMS %.3f  -> r = %.3f +%.3f -%.3f (generator)\n", rHo.size(), med, lo, hi, rms, rHo0, hi - med, med - lo);
    double medZ, loZ, hiZ, rmsZ;
    Quantiles(rZ, medZ, loZ, hiZ, rmsZ);
    printf("Vertex-z over %zu universes:  median %.3f, 68%% [%.3f, %.3f], RMS %.3f  -> r = %.3f +%.3f -%.3f (generator)\n", rZ.size(), medZ, loZ, hiZ, rmsZ, rZ0, hiZ - medZ, medZ - loZ);

    double medD, loD, hiD, rmsD;
    Quantiles(dEq, medD, loD, hiD, rmsD);
    printf("Pion 'ends inside' fraction (nominal %.3f) changes across universes by RMS %.1f%%, 68%% [%+.1f%%, %+.1f%%]\n", fInt0, 100 * rmsD, 100 * loD, 100 * hiD);

    TCanvas c("c", "c", 900, 650); c.SetLeftMargin(0.12); c.SetBottomMargin(0.12);
    hHo->SetLineColor(TColor::GetColor("#257de0")); hHo->SetLineWidth(3);
    hZ->SetLineColor(TColor::GetColor("#f47230")); hZ->SetLineWidth(3); hZ->SetLineStyle(2);
    hHo->SetMaximum(1.3 * std::max(hHo->GetMaximum(), hZ->GetMaximum()));
    hHo->SetTitle("Muon fraction in 100 generator (G4Reweight) universes");
    hHo->Draw("HIST"); hZ->Draw("HIST SAME");
    TLegend leg(0.55, 0.75, 0.88, 0.88); leg.SetBorderSize(0); leg.SetFillStyle(0);
    leg.AddEntry(hHo, "Ho-style fit", "l"); leg.AddEntry(hZ, "Vertex-z fit", "l"); leg.Draw();
    c.SaveAs(outDir + "MuonFractionGeneratorUniverses.png");
    TFile out(outDir + "MuonFractionGeneratorUniverses.root", "RECREATE"); hHo->Write(); hZ->Write(); out.Close();
}
