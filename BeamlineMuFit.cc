#include "TFile.h"
#include "TH1D.h"
#include "THStack.h"
#include "TGraph.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TColor.h"
#include "TSystem.h"
#include "TVectorD.h"

#include <iostream>
#include <iomanip>
#include <vector>
#include <memory>
#include <cmath>

#include "Helpers.h"

// Data-driven fit of the beamline muon fraction r = N_mu / (N_pi + N_mu), defined at the same stage as
// MUON_FRAC_MC / MUON_FRAC_CV in Helpers.h (after the TG and small-track cuts, front-face KE weights applied).
// This vertex-z fit is the cross-check of the main composition fit (BeamlineMuFitHo.C); the pion-interaction
// uncertainty quoted for both comes from the generator universes (BeamlineMuFitGenUnivs.C), the +-PION_INT_VAR
// variation below is only an illustration of the degeneracy.
//
// Inputs are made by RecoClassify3Cat.cc (MC, split by true primary) and DataClassify.cc (data):
//   hMuFitVertexZ*: primary vertex (break point) z, or end z of the WC-matched track if no break point
//   hMuFitSlices*:  number of incident-flux entries the event adds in the reduced volume
// MC templates: Pion, Muon, Electron, and the pion template split into PionInt (true primary ends inside
// the TPC: interacts or stops) and PionNoInt (leaves the TPC).
//
// Model (shape-only, total normalised to data):
//   mu_i(r, d) = N_data * [ (1 - f_e) * ((1 - r) * p_i(d) + r * m_i) + f_e * e_i ]
//   p(d)       = (1 + d) * PionInt + c(d) * PionNoInt, c(d) keeps the pion normalisation fixed
// d is a nuisance on the probability that a pion interacts / stops inside the TPC, constrained by a Gaussian
// penalty (d / PION_INT_VAR)^2. It is degenerate with r (both move events between "ends inside" and "exits"),
// so the quoted interval on r is from the chi^2 profiled over d. The chi^2 includes data and MC statistics.
//
// Additional checks refit with the electron fraction at 0x and 2x nominal (ELECTRON_COMP_UNC = 100%) and,
// for vertex z, with the fit restricted to z > 30 cm. Asimov closure tests are run first.

namespace {

const double PION_INT_VAR = 0.10;   // 1 sigma on the pion in-TPC interaction probability (~15% on the XS)
const double Z_EXIT       = 84.0;   // vertex z above this = primary leaves through the downstream TPC face

const double R_MIN = 0.0, R_MAX = 0.8, R_STEP = 0.001;
const double D_MIN = -0.4, D_MAX = 0.4, D_STEP = 0.005;

double FullIntegral(const TH1* h) { return h->Integral(0, h->GetNbinsX() + 1); }

struct Templates {
    const TH1D* pionInt; const TH1D* pionNoInt; const TH1D* muon; const TH1D* electron;
    double nInt, nNoInt, nM, nE;
    void Init() {
        nInt = FullIntegral(pionInt); nNoInt = FullIntegral(pionNoInt);
        nM = FullIntegral(muon); nE = FullIntegral(electron);
    }
};

struct FitResult {
    double rBest = -1, dBest = 0, rLow = -1, rHigh = -1, chi2Min = 0, chi2Nom = 0;
    int ndf = 0;
    TGraph* scan = nullptr; // profiled delta chi^2 vs r
};

// Prediction for bin i (content, MC variance) given muon fraction r and pion nuisance d
void Predict(const Templates& T, double fe, double N, double r, double d, int i, double& mu, double& var) {
    double nP = T.nInt + T.nNoInt;
    double c  = T.nNoInt > 0 ? (T.nNoInt - d * T.nInt) / T.nNoInt : 1;
    double p  = ((1 + d) * T.pionInt->GetBinContent(i) + c * T.pionNoInt->GetBinContent(i)) / nP;
    double sp2 = (std::pow((1 + d) * T.pionInt->GetBinError(i), 2) + std::pow(c * T.pionNoInt->GetBinError(i), 2)) / (nP * nP);
    double m  = T.nM > 0 ? T.muon->GetBinContent(i) / T.nM : 0;
    double e  = T.nE > 0 ? T.electron->GetBinContent(i) / T.nE : 0;
    double sm = T.nM > 0 ? T.muon->GetBinError(i) / T.nM : 0;
    double se = T.nE > 0 ? T.electron->GetBinError(i) / T.nE : 0;

    mu  = N * ((1 - fe) * ((1 - r) * p + r * m) + fe * e);
    var = N * N * (std::pow((1 - fe) * (1 - r), 2) * sp2 + std::pow((1 - fe) * r * sm, 2) + std::pow(fe * se, 2));
}

bool UseBin(const TH1D* h, int i, double xMin) {
    if (xMin <= h->GetXaxis()->GetXmin()) return true;
    if (i == 0) return false;
    if (i > h->GetNbinsX()) return true;
    return h->GetXaxis()->GetBinLowEdge(i) >= xMin;
}

// chi^2 without the nuisance penalty
double Chi2(const Templates& T, double fe, const TH1D* data, double r, double d, double xMin, int& nBins) {
    double N = FullIntegral(data);
    double chi2 = 0; nBins = 0;
    for (int i = 0; i <= data->GetNbinsX() + 1; ++i) {
        if (!UseBin(data, i, xMin)) continue;
        double mu, var;
        Predict(T, fe, N, r, d, i, mu, var);
        double obs = data->GetBinContent(i);
        double dataVar = mu > 0 ? mu : obs; // Pearson; fall back to observed if prediction vanishes
        if (dataVar + var <= 0) continue;
        chi2 += std::pow(obs - mu, 2) / (dataVar + var);
        nBins++;
    }
    return chi2;
}

// Fit r with d profiled. constrained = true adds (d / PION_INT_VAR)^2, false lets d float freely,
// fixD = true pins d = 0 (stat-only fit)
FitResult Fit(const Templates& T, double fe, const TH1D* data, double rNom, double xMin = -1e9,
              bool constrained = true, bool fixD = false, double dFix = 0.0) {
    FitResult res;
    res.scan = new TGraph();
    std::vector<std::pair<double, double>> profile;
    double best = 1e30;
    int nBins = 0;
    for (double r = R_MIN; r <= R_MAX + 1e-9; r += R_STEP) {
        double bestHere = 1e30, dHere = 0;
        for (double d = (fixD ? dFix : D_MIN); d <= (fixD ? dFix : D_MAX) + 1e-9; d += D_STEP) {
            double c = Chi2(T, fe, data, r, d, xMin, nBins);
            if (constrained) c += std::pow(d / PION_INT_VAR, 2);
            if (c < bestHere) { bestHere = c; dHere = d; }
        }
        profile.push_back({r, bestHere});
        if (bestHere < best) { best = bestHere; res.rBest = r; res.dBest = dHere; }
    }
    res.chi2Min = best;
    res.ndf = nBins - 1 - ((fixD || constrained) ? 0 : 1);
    for (auto& p : profile) res.scan->SetPoint(res.scan->GetN(), p.first, p.second - best);
    res.rLow = R_MIN; res.rHigh = R_MAX;
    for (auto& p : profile) if (p.first <= res.rBest && p.second - best > 1) res.rLow = p.first;
    for (auto it = profile.rbegin(); it != profile.rend(); ++it) if (it->first >= res.rBest && it->second - best > 1) res.rHigh = it->first;
    for (auto& p : profile) if (std::fabs(p.first - rNom) < R_STEP / 2) res.chi2Nom = p.second;
    return res;
}

// Asimov fake data from the templates at (r, d)
TH1D* Asimov(const Templates& T, double fe, double N, double r, double d, const TString& name) {
    TH1D* h = (TH1D*) T.muon->Clone(name);
    h->SetDirectory(nullptr);
    h->Reset();
    for (int i = 0; i <= h->GetNbinsX() + 1; ++i) {
        double mu, var;
        Predict(T, fe, N, r, d, i, mu, var);
        h->SetBinContent(i, mu);
        h->SetBinError(i, std::sqrt(mu));
    }
    return h;
}

void PrintResult(const TString& label, const FitResult& f, double rNom) {
    std::cout << std::fixed << std::setprecision(3)
              << "  " << std::left << std::setw(46) << label
              << " r = " << f.rBest << " +" << (f.rHigh - f.rBest) << " -" << (f.rBest - f.rLow)
              << "  d = " << std::showpos << f.dBest << std::noshowpos
              << "  chi2 = " << std::setprecision(1) << f.chi2Min << " (ndf " << f.ndf << ")"
              << "  dchi2(r_nom) = " << f.chi2Nom
              << std::setprecision(3) << "  r/r_nom = " << f.rBest / rNom << std::endl;
}

void DrawComparison(const Templates& T, double fe, const TH1D* data, double r, double d,
                    const TString& title, const TString& file) {
    double N  = FullIntegral(data);
    double nP = T.nInt + T.nNoInt;
    double c  = (T.nNoInt - d * T.nInt) / T.nNoInt;

    TH1D* hP = (TH1D*) T.pionInt->Clone();  hP->SetDirectory(nullptr); hP->Scale(1 + d);
    hP->Add(T.pionNoInt, c);                hP->Scale(N * (1 - fe) * (1 - r) / nP);
    TH1D* hM = (TH1D*) T.muon->Clone();     hM->SetDirectory(nullptr); hM->Scale(N * (1 - fe) * r / T.nM);
    TH1D* hE = (TH1D*) T.electron->Clone(); hE->SetDirectory(nullptr); hE->Scale(N * fe / T.nE);
    hP->SetFillColor(kAzure + 1);  hP->SetLineColor(kAzure + 1);
    hM->SetFillColor(kOrange + 1); hM->SetLineColor(kOrange + 1);
    hE->SetFillColor(kGray + 1);   hE->SetLineColor(kGray + 1);

    THStack* stack = new THStack("stack", title + ";" + TString(T.muon->GetXaxis()->GetTitle()) + ";Events");
    stack->Add(hE); stack->Add(hM); stack->Add(hP);

    TCanvas* cv = new TCanvas("cv", "cv", 800, 600);
    cv->SetLeftMargin(0.13);
    TH1D* dh = (TH1D*) data->Clone(); dh->SetDirectory(nullptr);
    dh->SetMarkerStyle(20); dh->SetLineColor(kBlack);
    stack->SetMaximum(1.35 * std::max(stack->GetMaximum(), dh->GetMaximum() + dh->GetBinError(dh->GetMaximumBin())));
    stack->Draw("HIST");
    dh->Draw("E1 SAME");

    TLegend* leg = new TLegend(0.15, 0.62, 0.6, 0.88);
    leg->SetBorderSize(0); leg->SetFillStyle(0);
    leg->AddEntry(dh, Form("Data (%.0f events)", N), "lep");
    leg->AddEntry(hP, Form("MC #pi (%.1f%%), pion int. %+.0f%%", 100 * (1 - fe) * (1 - r), 100 * d), "f");
    leg->AddEntry(hM, Form("MC #mu (%.1f%%), r = %.3f", 100 * (1 - fe) * r, r), "f");
    leg->AddEntry(hE, Form("MC e (%.1f%%)", 100 * fe), "f");
    leg->Draw();
    cv->SaveAs(file);
    delete cv;
}

} // namespace

void BeamlineMuFit() {
    gStyle->SetOptStat(0);
    TH1::AddDirectory(false);
    TH1D::SetDefaultSumw2();

    TString SaveDir = "/exp/lariat/app/users/epelaez/analysis/figs/Systematics/BeamlineMuFit/";
    TString OutFile = "/exp/lariat/app/users/epelaez/histos/beamlinemu/MuonFitResults.root";
    gSystem->mkdir(SaveDir, true);

    std::unique_ptr<TFile> fMC(TFile::Open(MUON_FIT_INPUTS_MC, "READ"));
    std::unique_ptr<TFile> fData(TFile::Open(MUON_FIT_INPUTS_DATA, "READ"));
    if (!fMC || fMC->IsZombie() || !fData || fData->IsZombie()) {
        std::cerr << "Could not open fit inputs. Run RecoClassify3Cat.cc and DataClassify.cc first:\n  "
                  << MUON_FIT_INPUTS_MC << "\n  " << MUON_FIT_INPUTS_DATA << std::endl;
        return;
    }
    std::unique_ptr<TFile> fOut(TFile::Open(OutFile, "RECREATE"));

    struct Observable { TString name; TString title; double restrictMin; };
    std::vector<Observable> observables = {
        {"VertexZ", "Primary vertex / end z",          30.0},
        {"Slices",  "Incident-flux entries per event", -1e9},
    };

    std::cout << "\n==================================================================\n";
    std::cout << " Beamline muon fraction fit, r = N_mu / (N_pi + N_mu)\n";
    std::cout << " After TG + small-track cuts (same stage as MUON_FRAC_CV)\n";
    std::cout << " Pion in-TPC interaction nuisance d, constraint +/-" << 100 * PION_INT_VAR << "%\n";
    std::cout << "==================================================================\n";

    for (const Observable& obs : observables) {
        Templates T;
        TH1D* pion   = (TH1D*) fMC->Get("hMuFit" + obs.name + "Pion");
        T.pionInt    = (TH1D*) fMC->Get("hMuFit" + obs.name + "PionInt");
        T.pionNoInt  = (TH1D*) fMC->Get("hMuFit" + obs.name + "PionNoInt");
        T.muon       = (TH1D*) fMC->Get("hMuFit" + obs.name + "Muon");
        T.electron   = (TH1D*) fMC->Get("hMuFit" + obs.name + "Electron");
        TH1D* data   = (TH1D*) fData->Get("hMuFit" + obs.name + "Data");
        if (!pion || !T.pionInt || !T.pionNoInt || !T.muon || !T.electron || !data) {
            std::cerr << "Missing histograms for " << obs.name << std::endl;
            continue;
        }
        T.Init();

        double nP    = FullIntegral(pion);
        double rNom  = T.nM / (nP + T.nM);
        double feNom = T.nE / (nP + T.nM + T.nE);
        double N     = FullIntegral(data);

        std::cout << "\n--- Observable: " << obs.title << " ---\n" << std::fixed << std::setprecision(1)
                  << "  MC (weighted): pion " << nP << " (ends in TPC " << T.nInt << ", exits " << T.nNoInt << ")"
                  << ", muon " << T.nM << ", electron " << T.nE << "\n"
                  << "  Data events: " << N << "\n" << std::setprecision(4)
                  << "  MC nominal r = " << rNom << " (Helpers.h: MC " << MUON_FRAC_MC << ", CV " << MUON_FRAC_CV << ")"
                  << ", electron fraction = " << feNom << "\n"
                  << "  Current +/-" << 100 * MUON_COMP_UNC << "% band on nominal: [" << rNom * (1 - MUON_COMP_UNC)
                  << ", " << rNom * (1 + MUON_COMP_UNC) << "]\n\n";

        // Closure tests
        for (double rTrue : {rNom, 0.10, 0.20}) {
            TH1D* fake = Asimov(T, feNom, N, rTrue, 0.0, Form("hAsimov%s_%.2f", obs.name.Data(), rTrue));
            PrintResult(Form("Closure Asimov r=%.3f d=0", rTrue), Fit(T, feNom, fake, rNom), rNom);
        }
        TH1D* fakeD = Asimov(T, feNom, N, 0.20, 0.10, "hAsimovD" + obs.name);
        PrintResult("Closure Asimov r=0.200 d=+0.10", Fit(T, feNom, fakeD, rNom), rNom);
        std::cout << std::endl;

        // Fits to data
        // Fraction of events whose primary ends at the downstream TPC face (through-going). This is what the data
        // actually constrains: muons and non-interacting pions both populate it, so r is degenerate with the pion
        // interaction probability
        if (obs.name == "VertexZ") {
            auto exitFrac = [](const TH1* h) -> double {
                return h->Integral(h->GetXaxis()->FindFixBin(Z_EXIT + 1e-3), h->GetNbinsX() + 1) / FullIntegral(h);
            };
            double exitMC = (exitFrac(pion) * nP + exitFrac(T.muon) * T.nM + exitFrac(T.electron) * T.nE) / (nP + T.nM + T.nE);
            std::cout << std::setprecision(3) << "  Fraction with vertex z > " << Z_EXIT << " cm (exits TPC): data "
                      << exitFrac(data) << ", MC " << exitMC << " (pion " << exitFrac(pion) << ", muon "
                      << exitFrac(T.muon) << ", electron " << exitFrac(T.electron) << ")\n\n";
        }

        // MAIN: pion interaction probability fixed to the Geant4 prediction (d = 0)
        FitResult nominal     = Fit(T, feNom, data, rNom, -1e9, false, true, 0.0);
        FitResult constrained = Fit(T, feNom, data, rNom);
        FitResult freeD       = Fit(T, feNom, data, rNom, -1e9, false, false);
        FitResult statOnly    = constrained; // second curve on the scan plot
        PrintResult("Data, pion int. fixed to G4 [MAIN]", nominal, rNom);
        PrintResult("Data, pion nuisance constrained (info)", constrained, rNom);
        PrintResult("Data, pion nuisance free (info)", freeD, rNom);

        // Degeneracy with the pion interaction probability: refit at fixed d
        std::cout << "\n  r vs fixed pion in-TPC interaction probability scale (1 + d):\n";
        for (double d : {-0.20, -0.10, -0.05, 0.05, 0.10, 0.20}) {
            PrintResult(Form("    d = %+.2f", d), Fit(T, feNom, data, rNom, -1e9, false, true, d), rNom);
        }
        std::cout << std::endl;

        std::vector<std::pair<TString, FitResult>> checks;
        checks.push_back({Form("Pion int. prob. %+.0f%%", -100 * PION_INT_VAR), Fit(T, feNom, data, rNom, -1e9, false, true, -PION_INT_VAR)});
        checks.push_back({Form("Pion int. prob. %+.0f%%", +100 * PION_INT_VAR), Fit(T, feNom, data, rNom, -1e9, false, true, +PION_INT_VAR)});
        checks.push_back({"Electron fraction x0", Fit(T, 0.0, data, rNom, -1e9, false, true, 0.0)});
        checks.push_back({"Electron fraction x2", Fit(T, 2 * feNom, data, rNom, -1e9, false, true, 0.0)});
        if (obs.restrictMin > -1e8) checks.push_back({Form("Fit range x > %.0f", obs.restrictMin), Fit(T, feNom, data, rNom, obs.restrictMin, false, true, 0.0)});

        double up2 = 0, down2 = 0;
        for (auto& c : checks) {
            PrintResult("  " + c.first, c.second, rNom);
            double shift = c.second.rBest - nominal.rBest;
            if (shift > 0) up2 += shift * shift; else down2 += shift * shift;
        }

        double fitUp = nominal.rHigh - nominal.rBest, fitDown = nominal.rBest - nominal.rLow;
        double totUp = std::sqrt(fitUp * fitUp + up2), totDown = std::sqrt(fitDown * fitDown + down2);
        double pull  = (rNom - nominal.rBest) / (rNom > nominal.rBest ? totUp : totDown);
        bool covered = nominal.rBest >= rNom * (1 - MUON_COMP_UNC) && nominal.rBest <= rNom * (1 + MUON_COMP_UNC);

        std::cout << std::setprecision(3)
                  << "\n  RESULT: r = " << nominal.rBest
                  << " +" << fitUp << " -" << fitDown << " (stat)"
                  << " +" << std::sqrt(up2) << " -" << std::sqrt(down2) << " (pion int. / electron / range)\n"
                  << "          total +" << totUp << " -" << totDown
                  << "  ->  relative +" << std::setprecision(0) << 100 * totUp / nominal.rBest
                  << "% -" << 100 * totDown / nominal.rBest << "%\n" << std::setprecision(3)
                  << "  Muon scale wrt MC (r_fit / r_nom) = " << nominal.rBest / rNom << "\n"
                  << "  MC nominal r is " << std::setprecision(1) << std::fabs(pull) << " sigma "
                  << (pull > 0 ? "above" : "below") << " the fit; the current +/-" << std::setprecision(0)
                  << 100 * MUON_COMP_UNC << "% band " << (covered ? "covers" : "does NOT cover") << " the fitted value\n";

        // Plots
        DrawComparison(T, feNom, data, rNom, 0.0, obs.title + " (MC nominal)", SaveDir + obs.name + "_Nominal.png");
        DrawComparison(T, feNom, data, nominal.rBest, nominal.dBest, obs.title + " (best fit)", SaveDir + obs.name + "_BestFit.png");

        TCanvas* cs = new TCanvas("cScan", "cScan", 800, 600);
        double yMax = std::min(60.0, std::max(10.0, nominal.chi2Nom + 5));
        // Validated categorical colours (blue / orange) + distinct line styles so the curves separate in grayscale too
        const int cMain = TColor::GetColor("#257de0"), cProf = TColor::GetColor("#f47230");
        nominal.scan->SetLineColor(cMain); nominal.scan->SetLineStyle(1); nominal.scan->SetLineWidth(3);
        statOnly.scan->SetLineColor(cProf); statOnly.scan->SetLineStyle(2); statOnly.scan->SetLineWidth(3);
        nominal.scan->SetTitle(obs.title + ";r = N_{#mu} / (N_{#pi} + N_{#mu});#Delta#chi^{2}");
        nominal.scan->Draw("AL");
        nominal.scan->GetYaxis()->SetRangeUser(0, yMax);
        statOnly.scan->Draw("L SAME");
        TLine* l1 = new TLine(R_MIN, 1, R_MAX, 1); l1->SetLineColor(kGray + 1); l1->SetLineStyle(3); l1->SetLineWidth(2); l1->Draw();
        TLine* lNom = new TLine(rNom, 0, rNom, yMax); lNom->SetLineColor(kBlack); lNom->SetLineStyle(9); lNom->SetLineWidth(2); lNom->Draw();
        TLegend* leg = new TLegend(0.48, 0.66, 0.88, 0.88);
        leg->SetBorderSize(0); leg->SetFillStyle(0);
        leg->AddEntry(nominal.scan, "Pion int. fixed to G4", "l");
        leg->AddEntry(statOnly.scan, Form("Pion int. profiled (#pm%.0f%%)", 100 * PION_INT_VAR), "l");
        leg->AddEntry(lNom, Form("MC nominal r = %.3f", rNom), "l");
        leg->AddEntry(l1, "#Delta#chi^{2} = 1", "l");
        leg->Draw();
        cs->SaveAs(SaveDir + obs.name + "_Chi2Scan.png");
        delete cs;

        fOut->cd();
        nominal.scan->Write("gChi2Scan" + obs.name);
        statOnly.scan->Write("gChi2ScanStatOnly" + obs.name);
        TVectorD summary(9);
        summary[0] = rNom; summary[1] = nominal.rBest; summary[2] = fitUp; summary[3] = fitDown;
        summary[4] = totUp; summary[5] = totDown; summary[6] = nominal.chi2Min; summary[7] = nominal.ndf;
        summary[8] = nominal.dBest;
        summary.Write("vSummary" + obs.name); // rNom, rFit, fitUp, fitDown, totUp, totDown, chi2, ndf, dFit
    }

    std::cout << "\nVertex z is the primary result. The slices fit uses the same events and is a cross-check,\n"
              << "so the two should not be combined as independent measurements.\n";
    fOut->Close();
}
