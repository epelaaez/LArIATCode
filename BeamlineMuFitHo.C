// Beam-composition template fit following J. Ho, PhD thesis (Chicago, 2020), FERMILAB-THESIS-2020-30, Sec. 5.1.2:
//   - observables: interacting length (WC-matched track ends inside the fiducial box) and non-interacting length
//     (track leaves it), 1 cm bins, filled right after the WC/TPC match (electrons still present)
//   - model: lambda_k = N_data * (C_pi f_k + C_mu g_k + C_e h_k), templates area-normalised over both histograms
//   - binned Poisson likelihood, C_pi + C_mu + C_e = 1 (the thesis quotes < 1% difference without the constraint)
//   - re-weighting factors w_x = C_x / (N_x^MC / N_tot^MC)
// Additions here: profile-likelihood intervals, a pion interaction-probability variation (+-10% on the pion
// interacting fraction, keeping the pion normalisation), and the implied muon fraction r = N_mu / (N_pi + N_mu)
// after the small-track cut, for direct comparison with BeamlineMuFit.cc.
//
//   root -l -b -q BeamlineMuFitHo.C
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "THStack.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TColor.h"
#include "TSystem.h"
#include <iostream>
#include <iomanip>
#include <vector>
#include <cmath>

#include "Helpers.h"

namespace {
struct Tmpl { std::vector<double> v, e2; double n = 0; };

// Concatenate interacting and non-interacting histograms into one vector (bins 1..N each)
Tmpl Concat(TH1* hi, TH1* hn) {
    Tmpl t;
    for (TH1* h : {hi, hn}) for (int b = 1; b <= h->GetNbinsX(); ++b) { t.v.push_back(h->GetBinContent(b)); t.e2.push_back(std::pow(h->GetBinError(b), 2)); }
    for (double x : t.v) t.n += x;
    return t;
}

// Pion template with the interacting part scaled by (1 + d), normalisation preserved
Tmpl VaryPion(const Tmpl& p, int nInt, double d) {
    Tmpl q = p; double sInt = 0, sNon = 0;
    for (int i = 0; i < (int) p.v.size(); ++i) (i < nInt ? sInt : sNon) += p.v[i];
    double cNon = (sNon - d * sInt) / sNon;
    for (int i = 0; i < (int) p.v.size(); ++i) { double s = i < nInt ? 1 + d : cNon; q.v[i] *= s; q.e2[i] *= s * s; }
    return q;
}

// -2 ln L (Poisson, up to a constant); optional MC statistical variance through a Gaussian term (Barlow-Beeston lite)
double NLL(const std::vector<double>& x, double N, const Tmpl& f, const Tmpl& g, const Tmpl& h, double cpi, double cmu, double ce, bool mcStat) {
    double nll = 0;
    for (size_t k = 0; k < x.size(); ++k) {
        double lam = N * (cpi * f.v[k] / f.n + cmu * g.v[k] / g.n + ce * h.v[k] / h.n);
        if (mcStat) {
            double var = lam + N * N * (cpi * cpi * f.e2[k] / (f.n * f.n) + cmu * cmu * g.e2[k] / (g.n * g.n) + ce * ce * h.e2[k] / (h.n * h.n));
            if (var > 0) nll += std::pow(x[k] - lam, 2) / var;
        } else {
            if (lam <= 0) { if (x[k] > 0) nll += 1e6; continue; }
            nll += 2 * (lam - x[k] * std::log(lam));
        }
    }
    return nll;
}

struct Fit { double cpi, cmu, ce, nllMin, muLo, muHi, eLo, eHi; };

Fit DoFit(const std::vector<double>& x, double N, const Tmpl& f, const Tmpl& g, const Tmpl& h, bool mcStat) {
    const double step = 0.001;
    Fit r{0, 0, 0, 1e300, 0, 0, 0, 0};
    std::vector<std::vector<double>> grid;
    std::vector<double> mus, es;
    for (double cmu = 0; cmu <= 0.6 + 1e-9; cmu += step) mus.push_back(cmu);
    for (double ce = 0; ce <= 0.6 + 1e-9; ce += step) es.push_back(ce);
    grid.assign(mus.size(), std::vector<double>(es.size(), 1e300));
    for (size_t i = 0; i < mus.size(); ++i)
        for (size_t j = 0; j < es.size(); ++j) {
            double cpi = 1 - mus[i] - es[j];
            if (cpi < 0) continue;
            double v = NLL(x, N, f, g, h, cpi, mus[i], es[j], mcStat);
            grid[i][j] = v;
            if (v < r.nllMin) { r.nllMin = v; r.cmu = mus[i]; r.ce = es[j]; r.cpi = cpi; }
        }
    // profile intervals (Delta(-2lnL) = 1)
    r.muLo = r.muHi = r.cmu; r.eLo = r.eHi = r.ce;
    for (size_t i = 0; i < mus.size(); ++i) { double m = 1e300; for (size_t j = 0; j < es.size(); ++j) m = std::min(m, grid[i][j]); if (m - r.nllMin <= 1) { r.muLo = std::min(r.muLo, mus[i]); r.muHi = std::max(r.muHi, mus[i]); } }
    for (size_t j = 0; j < es.size(); ++j) { double m = 1e300; for (size_t i = 0; i < mus.size(); ++i) m = std::min(m, grid[i][j]); if (m - r.nllMin <= 1) { r.eLo = std::min(r.eLo, es[j]); r.eHi = std::max(r.eHi, es[j]); } }
    return r;
}

void DrawStack(TH1* data, TH1* pi, TH1* mu, TH1* el, double N, double nTot, const Fit& fit, bool fitted, const TString& title, const TString& file) {
    double sPi = fitted ? N * fit.cpi / nTot : N / nTot, sMu = fitted ? N * fit.cmu / nTot : N / nTot, sE = fitted ? N * fit.ce / nTot : N / nTot;
    // nTot here is the per-species normalisation (pion/muon/electron totals) handled by the caller through the scale args
    TH1D* hp = (TH1D*) pi->Clone(); hp->Scale(sPi); TH1D* hm = (TH1D*) mu->Clone(); hm->Scale(sMu); TH1D* he = (TH1D*) el->Clone(); he->Scale(sE);
    hp->SetFillColor(TColor::GetColor("#257de0")); hp->SetLineColor(TColor::GetColor("#257de0"));
    hm->SetFillColor(TColor::GetColor("#f47230")); hm->SetLineColor(TColor::GetColor("#f47230"));
    he->SetFillColor(TColor::GetColor("#00b894")); he->SetLineColor(TColor::GetColor("#00b894"));
    THStack st("st", title + ";" + TString(data->GetXaxis()->GetTitle()) + ";Events / cm");
    st.Add(he); st.Add(hm); st.Add(hp);
    TCanvas c("c", "c", 900, 650); c.SetLeftMargin(0.12);
    st.SetMaximum(1.3 * std::max(st.GetMaximum(), data->GetMaximum()));
    st.Draw("HIST");
    TH1* d = (TH1*) data->Clone(); d->SetMarkerStyle(20); d->SetMarkerSize(0.8); d->SetLineColor(kBlack); d->Draw("E1 SAME");
    TLegend leg(0.55, 0.70, 0.88, 0.88); leg.SetBorderSize(0); leg.SetFillStyle(0);
    leg.AddEntry(d, "Data", "lep"); leg.AddEntry(hp, "MC #pi^{-}", "f"); leg.AddEntry(hm, "MC #mu^{-}", "f"); leg.AddEntry(he, "MC e^{-}", "f");
    leg.Draw();
    c.SaveAs(file);
}
}

void BeamlineMuFitHo() {
    gStyle->SetOptStat(0);
    TH1::AddDirectory(false);
    TString SaveDir = "/exp/lariat/app/users/epelaez/analysis_matt/figs/Systematics/BeamlineMuFitHo/";
    gSystem->mkdir(SaveDir, true);
    TFile* fMC = TFile::Open(MUON_FIT_INPUTS_MC); TFile* fD = TFile::Open(MUON_FIT_INPUTS_DATA);
    if (!fMC || !fD) { std::cerr << "missing inputs" << std::endl; return; }
    TH1* piI = (TH1*) fMC->Get("hHoIntLenPion"); TH1* piN = (TH1*) fMC->Get("hHoNonIntLenPion");
    TH1* muI = (TH1*) fMC->Get("hHoIntLenMuon"); TH1* muN = (TH1*) fMC->Get("hHoNonIntLenMuon");
    TH1* eI  = (TH1*) fMC->Get("hHoIntLenElectron"); TH1* eN = (TH1*) fMC->Get("hHoNonIntLenElectron");
    TH1* dI  = (TH1*) fD->Get("hHoIntLenData"); TH1* dN = (TH1*) fD->Get("hHoNonIntLenData");
    if (!piI || !dI) { std::cerr << "Ho-style histograms not found; rerun RecoClassify3Cat.cc and DataClassify.cc" << std::endl; return; }

    Tmpl f = Concat(piI, piN), g = Concat(muI, muN), h = Concat(eI, eN), xd = Concat(dI, dN);
    double N = xd.n, nMC = f.n + g.n + h.n;
    int nInt = piI->GetNbinsX();
    double fpiMC = f.n / nMC, fmuMC = g.n / nMC, feMC = h.n / nMC;

    // Small-track-stage counts for translating to r (from the BeamlineMuFit.cc templates)
    TH1* stPi = (TH1*) fMC->Get("hMuFitVertexZPion"); TH1* stMu = (TH1*) fMC->Get("hMuFitVertexZMuon");
    double nPiST = stPi->Integral(0, stPi->GetNbinsX() + 1), nMuST = stMu->Integral(0, stMu->GetNbinsX() + 1);
    auto rST = [&](double wpi, double wmu) { return wmu * nMuST / (wpi * nPiST + wmu * nMuST); };

    std::cout << std::fixed << std::setprecision(4)
              << "\n=== Ho-style beam composition fit (after WC/TPC match) ===\n"
              << "  Data events: " << N << "   MC (weighted): pi " << f.n << " mu " << g.n << " e " << h.n << "\n"
              << "  MC fractions:  C_pi " << fpiMC << "  C_mu " << fmuMC << "  C_e " << feMC
              << "   -> r after small-track cut = " << rST(1, 1) << "\n\n";

    struct Var { TString name; Tmpl pion; bool mcStat; };
    std::vector<Var> vars = {{"Nominal (Poisson, as in thesis)", f, false}, {"With MC statistical variance", f, true},
                             {"Pion interacting fraction -10%", VaryPion(f, nInt, -0.10), false}, {"Pion interacting fraction +10%", VaryPion(f, nInt, +0.10), false}};
    Fit nominal{};
    std::cout << "  " << std::left << std::setw(36) << "Fit" << "   C_pi     C_mu [68% int]          C_e [68% int]           w_pi    w_mu    w_e    | r(ST)   -2lnL\n";
    for (auto& v : vars) {
        Fit r = DoFit(xd.v, N, v.pion, g, h, v.mcStat);
        if (&v == &vars[0]) nominal = r;
        double wpi = r.cpi / fpiMC, wmu = r.cmu / fmuMC, we = r.ce / feMC;
        std::cout << "  " << std::left << std::setw(36) << v.name << std::right
                  << "  " << r.cpi << "  " << r.cmu << " [" << r.muLo << "," << r.muHi << "]  " << r.ce << " [" << r.eLo << "," << r.eHi << "]  "
                  << std::setprecision(3) << wpi << "  " << wmu << "  " << we << "  | " << rST(wpi, wmu) << "  " << std::setprecision(1) << r.nllMin << std::setprecision(4) << "\n";
    }
    double nllMC = NLL(xd.v, N, f, g, h, fpiMC, fmuMC, feMC, false);
    std::cout << "\n  -2lnL at the MC composition: " << std::setprecision(1) << nllMC << "  (Delta = " << nllMC - nominal.nllMin << ")\n"
              << "  For reference, Ho (-60A, his DDMC): C_pi 0.777, C_mu 0.004, C_e 0.219; w_pi 1.327, w_mu 0.017, w_e 1.081\n"
              << "  (his C_mu is the G4beamline muon at WC4; muons from pion decay / halo pile-up sit in his pion category)\n";

    // Plots: before and after
    auto drawPair = [&](bool fitted, const TString& tag) {
        // per-species scale: before = MC normalised to data; after = fitted fractions
        auto sc = [&](double c, double nSp) { return fitted ? N * c / nSp : N / nMC; };
        for (int k = 0; k < 2; ++k) {
            TH1* d = k ? dN : dI; TH1* p = k ? piN : piI; TH1* m = k ? muN : muI; TH1* e = k ? eN : eI;
            TH1D* hp = (TH1D*) p->Clone(); hp->Scale(sc(nominal.cpi, f.n)); TH1D* hm = (TH1D*) m->Clone(); hm->Scale(sc(nominal.cmu, g.n));
            TH1D* he = (TH1D*) e->Clone(); he->Scale(sc(nominal.ce, h.n));
            Fit unity{1, 1, 1}; // scales already applied
            DrawStack(d, hp, hm, he, 1, 1, unity, false, (k ? "Non-interacting length" : "Interacting length") + TString(fitted ? " (fit)" : " (MC composition)"),
                      SaveDir + (k ? "NonInteracting_" : "Interacting_") + tag + ".png");
        }
    };
    drawPair(false, "MC"); drawPair(true, "Fit");
}
