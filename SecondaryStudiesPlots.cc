#include "TFile.h"
#include "TString.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TPad.h"
#include "THStack.h"
#include "TGraphAsymmErrors.h"
#include "TTree.h"
#include "TObjString.h"
#include "TH2D.h"
#include "TProfile.h"
#include "TPRegexp.h"
#include "TSystem.h"

#include <vector>

#include "Helpers.cc"

// Draws several ratio curves (efficiencies / fractions) on one plot with a vertical line at a threshold
void DrawFractionCurves(
    const TString& SaveDir,
    const TString& Name,
    const std::vector<TH1D*>& numerators,
    TH1D* denominator,
    const std::vector<TString>& labels,
    const std::vector<int>& colors,
    double threshold,
    const TString& thresholdLabel,
    const TString& PlotTitle,
    const TString& XTitle,
    const TString& YTitle,
    int FontStyle,
    double TextSize,
    int Rebin = 1
) {
    TCanvas* c = new TCanvas("c_" + Name, "", 1300, 900);
    c->SetLeftMargin(0.13); c->SetRightMargin(0.05);
    c->SetBottomMargin(0.14); c->SetTopMargin(0.08);
    c->SetGridy();

    TLegend* leg = new TLegend(0.15, 0.73, 0.93, 0.90);
    leg->SetNColumns(2);
    leg->SetTextFont(FontStyle);
    leg->SetTextSize(TextSize * 0.75);
    leg->SetBorderSize(0);
    leg->SetFillStyle(1001);
    leg->SetFillColor(kWhite);

    TH1D* den = (TH1D*) denominator->Clone(Name + "_den");
    den->Rebin(Rebin);

    std::vector<TH1D*> ratios;
    for (size_t i = 0; i < numerators.size(); ++i) {
        TH1D* num = (TH1D*) numerators[i]->Clone(Name + Form("_num%zu", i));
        num->Rebin(Rebin);
        TH1D* r = (TH1D*) num->Clone(Name + Form("_ratio%zu", i));
        r->Divide(num, den, 1.0, 1.0, "B");
        r->SetLineColor(colors[i]);
        r->SetMarkerColor(colors[i]);
        r->SetMarkerStyle(20);
        r->SetMarkerSize(1.0);
        r->SetLineWidth(2);
        ratios.push_back(r);
    }

    TH1D* frame = ratios[0];
    frame->SetTitle(PlotTitle);
    frame->GetYaxis()->SetRangeUser(0.0, 1.45);
    frame->GetXaxis()->SetTitle(XTitle);
    frame->GetYaxis()->SetTitle(YTitle);
    for (TAxis* ax : {frame->GetXaxis(), frame->GetYaxis()}) {
        ax->SetTitleFont(FontStyle); ax->SetLabelFont(FontStyle);
        ax->SetTitleSize(TextSize);  ax->SetLabelSize(TextSize);
        ax->CenterTitle();
    }
    frame->GetXaxis()->SetTitleOffset(1.0);
    frame->GetYaxis()->SetTitleOffset(1.0);

    frame->Draw("E1P");
    for (size_t i = 1; i < ratios.size(); ++i) ratios[i]->Draw("E1P SAME");
    for (size_t i = 0; i < ratios.size(); ++i) leg->AddEntry(ratios[i], labels[i], "lep");

    if (threshold > frame->GetXaxis()->GetXmin()) {
        TLine* line = new TLine(threshold, 0.0, threshold, 1.2);
        line->SetLineStyle(2); line->SetLineWidth(2); line->SetLineColor(kGray + 2);
        line->Draw();
        leg->AddEntry(line, thresholdLabel, "l");
    }
    leg->Draw();

    c->SaveAs(SaveDir + Name + ".png");
    delete c;
}

// Draws one data / MC comparison (MC stacked by true particle, data with Poisson errors, data/MC ratio) inside an
// existing pad, as one panel of a multi-panel canvas. Mirrors PrintDataVsMCContribPlot (Helpers.cc) without the
// legend (drawn once per canvas by the caller) and with text lines in the top-left of the panel describing the
// slice. Everything drawn is appended to `keep`, to be deleted by the caller once the canvas has been printed.
void DrawDataVsMCContribOnPad(
    TPad* pad,
    TH1* hData,
    const std::vector<TH1*>& mcHists,
    const std::vector<int>& mcColors,
    const TString& PanelTitle,
    const std::vector<TString>& textLines,
    const TString& XTitle,
    const TString& YTitle,
    int FontStyle,
    double TextSize,
    std::vector<TObject*>& keep
) {
    static int uid = 0; ++uid;
    const double botFrac = 0.32, rScale = (1.0 - botFrac) / botFrac;
    const int nb = hData->GetNbinsX();

    pad->cd();
    TPad* pTop = new TPad(Form("pTopSlice_%d", uid), "", 0, botFrac, 1, 1);
    TPad* pBot = new TPad(Form("pBotSlice_%d", uid), "", 0, 0, 1, botFrac);
    pTop->SetLeftMargin(0.17); pTop->SetRightMargin(0.04); pTop->SetBottomMargin(0.02); pTop->SetTopMargin(0.12);
    pBot->SetLeftMargin(0.17); pBot->SetRightMargin(0.04); pBot->SetBottomMargin(0.40); pBot->SetTopMargin(0.04);
    for (TPad* p : {pTop, pBot}) { p->SetTicks(1, 1); p->SetGridx(1); p->SetGridy(1); p->Draw(); }

    // MC stack and total
    TH1* hMCTotal = (TH1*) mcHists[0]->Clone(Form("hMCTotalSlice_%d", uid));
    hMCTotal->Reset("ICESM");
    THStack* st = new THStack(Form("stSlice_%d", uid), "");
    for (size_t i = 0; i < mcHists.size(); ++i) {
        TH1* h = (TH1*) mcHists[i]->Clone(Form("mcSlice_%d_%zu", uid, i));
        h->SetFillColorAlpha(mcColors[i], 0.85);
        h->SetLineColor(kBlack);
        h->SetLineWidth(1);
        st->Add(h, "HIST");
        hMCTotal->Add(h);
        keep.push_back(h);
    }
    TGraphAsymmErrors* gData = MakeDataGraphPoisson(hData);
    gData->SetMarkerSize(0.9);
    keep.push_back(hMCTotal); keep.push_back(st); keep.push_back(gData);

    // Top pad: frame, MC stack, data
    pTop->cd();
    TH1* hFrame = (TH1*) hData->Clone(Form("hFrameSlice_%d", uid));
    hFrame->Reset("ICESM");
    hFrame->SetTitle(PanelTitle);
    keep.push_back(hFrame);
    for (TAxis* ax : {hFrame->GetXaxis(), hFrame->GetYaxis()}) {
        ax->CenterTitle(true); ax->SetTitleFont(FontStyle); ax->SetLabelFont(FontStyle);
        ax->SetTitleSize(TextSize); ax->SetLabelSize(TextSize * 0.85);
    }
    hFrame->GetXaxis()->SetLabelSize(0.0); hFrame->GetXaxis()->SetTitleSize(0.0);
    hFrame->GetYaxis()->SetTitle(YTitle);
    hFrame->GetYaxis()->SetTitleOffset(1.15);
    hFrame->GetYaxis()->SetNdivisions(506);

    double ymax = 0.0;
    for (int i = 1; i <= nb; ++i) {
        double n = hData->GetBinContent(i);
        double hi = n + (n > 0 ? gData->GetErrorYhigh(i - 1) : 0.0);
        ymax = std::max({ymax, hi, hMCTotal->GetBinContent(i)});
    }
    hFrame->SetMaximum(ymax > 0 ? 1.7 * ymax : 1.0);
    hFrame->SetMinimum(0.0);
    hFrame->Draw("HIST");
    st->Draw("HIST SAME NOCLEAR");
    gData->Draw("P SAME");

    for (size_t i = 0; i < textLines.size(); ++i) {
        TLatex* txt = new TLatex(0.21, 0.80 - 0.075 * i, textLines[i]);
        txt->SetNDC(); txt->SetTextFont(FontStyle); txt->SetTextSize(TextSize * 0.9); txt->SetTextAlign(13);
        txt->Draw();
        keep.push_back(txt);
    }

    // Bottom pad: data / MC
    pBot->cd();
    TGraphAsymmErrors* gRatio = new TGraphAsymmErrors(nb);
    for (int i = 1; i <= nb; ++i) {
        double x = hData->GetXaxis()->GetBinCenter(i), ex = 0.5 * hData->GetXaxis()->GetBinWidth(i);
        double d = std::max(0.0, hData->GetBinContent(i)), mc = hMCTotal->GetBinContent(i);
        if (mc > 0.0) {
            gRatio->SetPoint(i - 1, x, d / mc);
            gRatio->SetPointError(i - 1, ex, ex, gData->GetErrorYlow(i - 1) / mc, gData->GetErrorYhigh(i - 1) / mc);
        } else {
            gRatio->SetPoint(i - 1, x, -10.0); // off scale
            gRatio->SetPointError(i - 1, 0, 0, 0, 0);
        }
    }
    gRatio->SetMarkerStyle(20); gRatio->SetMarkerSize(0.9);
    gRatio->SetLineColor(kBlack); gRatio->SetMarkerColor(kBlack);
    keep.push_back(gRatio);

    TH1* hR = (TH1*) hData->Clone(Form("hRatioFrameSlice_%d", uid));
    hR->Reset("ICESM");
    hR->SetTitle("");
    keep.push_back(hR);
    for (TAxis* ax : {hR->GetXaxis(), hR->GetYaxis()}) {
        ax->CenterTitle(true); ax->SetTitleFont(FontStyle); ax->SetLabelFont(FontStyle);
        ax->SetTitleSize(TextSize * rScale); ax->SetLabelSize(TextSize * 0.85 * rScale);
        ax->SetTickLength(0.02 * rScale);
    }
    hR->GetXaxis()->SetTitle(XTitle);
    hR->GetXaxis()->SetTitleOffset(1.1);
    hR->GetXaxis()->SetNdivisions(505);
    hR->GetYaxis()->SetTitle("Data/MC");
    hR->GetYaxis()->SetTitleOffset(0.5);
    hR->GetYaxis()->SetNdivisions(503);
    hR->SetMinimum(0.0);
    hR->SetMaximum(2.5);
    hR->Draw("HIST");
    gRatio->Draw("P SAME");

    TLine* l1 = new TLine(hData->GetXaxis()->GetXmin(), 1.0, hData->GetXaxis()->GetXmax(), 1.0);
    l1->SetLineStyle(2); l1->SetLineWidth(2);
    l1->Draw("SAME");
    keep.push_back(l1);
}

void SecondaryStudiesPlots(
    TString MCPath   = "/exp/lariat/app/users/epelaez/analysis_matt/files/SecondaryStudies_MC.root",
    TString DataPath = "/exp/lariat/app/users/epelaez/analysis_matt/files/SecondaryStudies_Data.root",
    TString SaveDir  = "/exp/lariat/app/users/epelaez/analysis_matt/figs/SecondaryStudies/"
) {
    gStyle->SetOptStat(0);
    TH1::AddDirectory(false);

    int FontStyle = 132;
    double TextSize = 0.05;

    std::unique_ptr<TFile> fMC(TFile::Open(MCPath, "READ"));
    std::unique_ptr<TFile> fData(TFile::Open(DataPath, "READ"));
    auto getMC   = [&](const TString& name) { return (TH1D*) fMC->Get(name); };
    auto getData = [&](const TString& name) { return (TH1D*) fData->Get(name); };

    // Data / MC comparisons are drawn with coarser bins than they are filled with (data statistics are small)
    auto rebinned = [&](TH1* h, int n) {
        if (!h) return h;
        TH1* r = (TH1*) h->Clone(TString(h->GetName()) + Form("_rebin%d", n));
        r->Rebin(n);
        return r;
    };

    const int colBlue   = TColor::GetColor(0,   114, 178);
    const int colOrange = TColor::GetColor(213, 94,  0);
    const int colGreen  = TColor::GetColor(0,   158, 115);
    const int colGray   = TColor::GetColor(64,  64,  64);

    ////////////////////////////////
    // Fine-binned efficiencies   //
    ////////////////////////////////

    DrawFractionCurves(
        SaveDir, "ProtonEfficiency",
        {getMC("hEffProtonReco"), getMC("hEffProtonTagChi2"), getMC("hEffProtonTagAny")},
        getMC("hEffProtonAll"),
        {"Reconstructed near vertex", "Tagged proton (#chi^{2})", "Tagged proton (#chi^{2} or mean dE/dx)"},
        {colGray, colBlue, colOrange},
        1000 * PROTON_ENERGY_LOWER_BOUND, Form("Signal threshold (%.0f MeV)", 1000 * PROTON_ENERGY_LOWER_BOUND),
        "Secondary proton efficiency (MC)", "True proton KE [MeV]", "Efficiency",
        FontStyle, TextSize, 3
    );

    DrawFractionCurves(
        SaveDir, "PionEfficiency",
        {getMC("hEffPionReco"), getMC("hEffPionTagChi2"), getMC("hEffPionTagAny")},
        getMC("hEffPionAll"),
        {"Reconstructed near vertex", "Tagged pion (#chi^{2})", "Tagged pion (#chi^{2} or mean dE/dx)"},
        {colGray, colBlue, colOrange},
        1000 * PION_SCATTERING_ENERGY_THRESHOLD, Form("Signal threshold (%.0f MeV)", 1000 * PION_SCATTERING_ENERGY_THRESHOLD),
        "Secondary #pi^{-} efficiency (MC, inelastic daughters)", "True #pi^{-} KE [MeV]", "Efficiency",
        FontStyle, TextSize, 2
    );

    ////////////////////////////////////////
    // Pion threshold: reco outcome vs KE //
    ////////////////////////////////////////

    DrawFractionCurves(
        SaveDir, "PionThresholdOutcome",
        {getMC("hDecidingPionKERecoScatter"), getMC("hDecidingPionKERecoNp"), getMC("hDecidingPionKEReco0pCandidate"), getMC("hDecidingPionKERejected")},
        getMC("hDecidingPionKEAll"),
        {"Reco scatter", "Reco abs Np", "Reco abs 0p (before cluster cut)", "Rejected"},
        {colBlue, colOrange, colGreen, colGray},
        1000 * PION_SCATTERING_ENERGY_THRESHOLD, Form("Signal threshold (%.0f MeV)", 1000 * PION_SCATTERING_ENERGY_THRESHOLD),
        "True scatter candidates by reco outcome (MC)", "True outgoing #pi^{-} KE [MeV]", "Fraction",
        FontStyle, TextSize, 2
    );

    // Print the outcome fractions as a table
    {
        TH1D* hAll = getMC("hDecidingPionKEAll");
        std::cout << std::endl << "=== Reco outcome vs true outgoing pion KE ===" << std::endl;
        std::cout << Form("%-12s %10s %8s %8s %8s %8s", "KE [MeV]", "N", "Scat", "Np", "0p", "Rej") << std::endl;
        for (int b = 1; b <= hAll->GetNbinsX(); ++b) {
            double n = hAll->GetBinContent(b);
            if (n <= 0) continue;
            std::cout << Form("[%3.0f, %3.0f]  %10.1f %8.3f %8.3f %8.3f %8.3f",
                hAll->GetXaxis()->GetBinLowEdge(b), hAll->GetXaxis()->GetBinUpEdge(b), n,
                getMC("hDecidingPionKERecoScatter")->GetBinContent(b) / n,
                getMC("hDecidingPionKERecoNp")->GetBinContent(b) / n,
                getMC("hDecidingPionKEReco0pCandidate")->GetBinContent(b) / n,
                getMC("hDecidingPionKERejected")->GetBinContent(b) / n) << std::endl;
        }
    }

    ////////////////////////////////////////////////////
    // Data vs MC for secondaries near the vertex     //
    ////////////////////////////////////////////////////

    // Normalize MC to the number of data events reaching the secondary PID stage
    double scale = getData("hSecStudyNumEvents")->Integral() / getMC("hSecStudyNumEvents")->Integral();
    std::cout << std::endl << "Events at secondary PID: data = " << getData("hSecStudyNumEvents")->Integral()
              << ", MC (weighted) = " << getMC("hSecStudyNumEvents")->Integral() << ", scale = " << scale << std::endl;

    // True protons / pions split by whether they are above or below the signal threshold
    std::vector<TString> trueNames  = {"ProtonAbove", "ProtonBelow", "PionAbove", "PionBelow", "Muon", "EM", "Other"};
    std::vector<TString> trueLabels = {
        Form("True p, KE #geq %.0f MeV", 1000 * PROTON_ENERGY_LOWER_BOUND), Form("True p, KE < %.0f MeV", 1000 * PROTON_ENERGY_LOWER_BOUND),
        Form("True #pi^{#pm}, KE #geq %.0f MeV", 1000 * PION_SCATTERING_ENERGY_THRESHOLD), Form("True #pi^{#pm}, KE < %.0f MeV", 1000 * PION_SCATTERING_ENERGY_THRESHOLD),
        "True #mu", "True e/#gamma", "Other / unmatched"
    };
    std::vector<int> mcColors = {
        colBlue, TColor::GetColor(140, 200, 240), colOrange, TColor::GetColor(245, 180, 130),
        colGreen, TColor::GetColor(200, 185, 0), TColor::GetColor(204, 121, 167)
    };

    // shapeOnly: normalize the MC stack to the data integral (shape comparison)
    auto getMCSplit = [&](const TString& base, bool shapeOnly = false, int rebin = 1) {
        std::vector<TH1*> hs;
        double total = 0;
        for (const TString& name : trueNames) {
            TH1* h = rebinned(getMC(base + name), rebin);
            total += h->Integral();
            hs.push_back(h);
        }
        double s = shapeOnly ? getData(base)->Integral() / total : scale;
        for (TH1* h : hs) h->Scale(s);
        return hs;
    };

    // Rebin factors: KE 10 MeV -> 40 MeV, length 1 cm -> 5 cm, chi^2 0.2 -> 1, cos 0.1 -> 0.4, mean dE/dx 0.25 -> 1 MeV/cm
    const int rebinKE = 4, rebinLength = 5, rebinChi2 = 5, rebinCos = 4, rebinMeanDEDX = 4;

    struct Comparison { TString base, name, title, xlabel; int rebin; };
    std::vector<Comparison> comparisons = {
        {"hSecRecoKE",           "RecoKEAllSecondaries",     "Secondary tracks near vertex",                       "Reco calorimetric KE [MeV]", rebinKE},
        {"hSecRecoKEProtonChi2", "RecoKEProtonTaggedChi2",   "Secondary tracks tagged proton (#chi^{2})",          "Reco calorimetric KE [MeV]", rebinKE},
        {"hSecRecoKEProtonDEDX", "RecoKEProtonTaggedDEDX",   "Secondary tracks tagged proton (mean dE/dx only)",   "Reco calorimetric KE [MeV]", rebinKE},
        {"hSecRecoKEPionChi2",   "RecoKEPionTaggedChi2",     "Secondary tracks tagged pion (#chi^{2})",            "Reco calorimetric KE [MeV]", rebinKE},
        {"hSecRecoKEPionDEDX",   "RecoKEPionTaggedDEDX",     "Secondary tracks tagged pion (mean dE/dx only)",     "Reco calorimetric KE [MeV]", rebinKE},
        {"hSecProtonChi2Value",  "ProtonChi2AllSecondaries", "Secondary tracks near vertex",                       "Proton #chi^{2}",            rebinChi2},
        {"hSecLength",           "LengthAllSecondaries",     "Secondary tracks near vertex",                       "Track length [cm]",          rebinLength},
        {"hSecLengthProtonChi2", "LengthProtonTaggedChi2",   "Secondary tracks tagged proton (#chi^{2})",          "Track length [cm]",          rebinLength},
        {"hSecLengthProtonDEDX", "LengthProtonTaggedDEDX",   "Secondary tracks tagged proton (mean dE/dx only)",   "Track length [cm]",          rebinLength},
        {"hSecLengthPionChi2",   "LengthPionTaggedChi2",     "Secondary tracks tagged pion (#chi^{2})",            "Track length [cm]",          rebinLength},
        {"hSecLengthPionDEDX",   "LengthPionTaggedDEDX",     "Secondary tracks tagged pion (mean dE/dx only)",     "Track length [cm]",          rebinLength},
        {"hSecMeanDEDX",           "MeanDEDXAllSecondaries",  "Secondary tracks near vertex",                         "Mean dE/dx [MeV/cm]", rebinMeanDEDX},
        {"hSecMeanDEDXPionChi2",   "MeanDEDXPionTaggedChi2",  "Secondary tracks tagged pion (#chi^{2})",              "Mean dE/dx [MeV/cm]", rebinMeanDEDX},
        {"hSecMeanDEDXProtonChi2", "MeanDEDXProtonTaggedChi2","Secondary tracks tagged proton (#chi^{2})",            "Mean dE/dx [MeV/cm]", rebinMeanDEDX},
        {"hSecMeanDEDXNoChi2",     "MeanDEDXNoChi2Tag",       "Secondary tracks not tagged by #chi^{2} (mean dE/dx PID)", "Mean dE/dx [MeV/cm]", rebinMeanDEDX},
    };

    // Each comparison twice: MC normalized to the number of events at secondary PID (total), and to the data integral (shape)
    std::cout << std::endl << "=== Tracks per event at secondary PID (data / MC) ===" << std::endl;
    for (const auto& comp : comparisons) {
        if (!getData(comp.base) || !getMC(comp.base + trueNames[0])) continue;

        PrintDataVsMCContribPlot(
            SaveDir, comp.name,
            rebinned(getData(comp.base), comp.rebin),
            getMCSplit(comp.base, false, comp.rebin),
            trueLabels, mcColors,
            comp.title + " (normalized to events)", comp.xlabel, "Tracks",
            FontStyle, TextSize, true, nullptr, true
        );
        PrintDataVsMCContribPlot(
            SaveDir, comp.name + "_Shape",
            rebinned(getData(comp.base), comp.rebin),
            getMCSplit(comp.base, true, comp.rebin),
            trueLabels, mcColors,
            comp.title + " (area normalized)", comp.xlabel, "Tracks",
            FontStyle, TextSize, true, nullptr, true
        );

        double nData = getData(comp.base)->Integral(), nMC = 0;
        for (TH1* h : getMCSplit(comp.base)) nMC += h->Integral();
        std::cout << Form("%-28s data %6.0f (%.3f/evt)   MC %8.1f (%.3f/evt)   data/MC %.2f",
            comp.name.Data(), nData, nData / getData("hSecStudyNumEvents")->Integral(), nMC, nMC / getData("hSecStudyNumEvents")->Integral(), nData / nMC) << std::endl;
    }

    // Angle relative to the z axis, MC normalized to the data integral (shape comparison)
    std::vector<Comparison> shapeComparisons = {
        {"hSecCosZ",             "CosZAllSecondaries",     "Secondary tracks near vertex (area normalized)",       "cos#theta_{z}",              rebinCos},
        {"hSecCosZProtonTag",    "CosZProtonTagged",       "Proton-tagged secondaries (area normalized)",          "cos#theta_{z}",              rebinCos},
        {"hSecLeadProtonCosZ",   "CosZLeadingProton",      "Leading proton-tagged secondary (area normalized)",    "cos#theta_{z}",              rebinCos},
        {"hSecLeadProtonRecoKE", "RecoKELeadingProton",    "Leading proton-tagged secondary (area normalized)",    "Reco calorimetric KE [MeV]", rebinKE},
    };
    for (const auto& comp : shapeComparisons) {
        PrintDataVsMCContribPlot(
            SaveDir, comp.name,
            rebinned(getData(comp.base), comp.rebin),
            getMCSplit(comp.base, true, comp.rebin),
            trueLabels, mcColors,
            comp.title, comp.xlabel, "Tracks",
            FontStyle, TextSize, true, nullptr, true
        );
    }

    //////////////////////////////////////////////////////////////////////////////
    // Reco KE of secondaries in selected events: category x PID tag x containment //
    //////////////////////////////////////////////////////////////////////////////
    // Two normalizations per slice: MC scaled to the number of data events at the secondary PID stage ("per event"),
    // and MC scaled to the data integral of the slice ("shape"). The bin width adapts to the data statistics, and
    // slices with fewer than SEL_KE_MIN_DATA data tracks are listed but not drawn.
    if (getData(secSelKEName(0, 0, 0)) && getMC(secSelKEName(0, 0, 0) + trueNames[0])) {
        const double SEL_KE_MIN_DATA = 20, SEL_KE_FINE_DATA = 300; // tracks: below -> skip; above -> 40 MeV bins, else 80 MeV bins
        TString selDir = SaveDir + "SelectedKE/";
        gSystem->mkdir(selDir, true);
        std::vector<TString> catLabels  = {"abs 0p", "abs Np", "scatter"};
        // Plot titles spell out the selection rule: abs Np needs at least one chi^2-tagged proton (mean dE/dx protons alone
        // are rejected), scatter takes a pion tagged either way
        std::vector<TString> catTitles  = {"abs 0p", "abs Np (#geq 1 #chi^{2}-tagged p)", "scatter (any #pi tag)"};
        std::vector<TString> tagLabels  = {"all secondaries", "p (#chi^{2})", "p (mean dE/dx)", "p (any tag)", "#pi (#chi^{2})", "#pi (mean dE/dx)", "#pi (any tag)"};
        std::vector<TString> contLabels = {"", ", contained", ", exiting"};

        std::cout << std::endl << "Selected events (data / MC scaled): ";
        for (int cat = 0; cat < 3; ++cat)
            std::cout << Form("%s %.0f / %.1f   ", catLabels[cat].Data(), getData("hSelNumEvents")->GetBinContent(cat + 1), scale * getMC("hSelNumEvents")->GetBinContent(cat + 1));
        std::cout << std::endl << "Reco KE of secondaries in selected events (data tracks, MC tracks scaled per event, data/MC):" << std::endl;
        // abs 0p is skipped: by construction those events have no tagged secondary near the vertex
        for (int cat = 1; cat < 3; ++cat) for (int tag = 0; tag < 7; ++tag) for (int cont = 0; cont < 3; ++cont) {
            if (cat == 1 && tag == 3) continue; // abs Np: every secondary is proton-tagged, so p (any tag) = all secondaries
            TString base = secSelKEName(cat, tag, cont);
            TH1D* hData  = getData(base);
            if (!hData) continue;
            double nData = hData->Integral(), nMC = 0;
            for (TH1* h : getMCSplit(base)) nMC += h->Integral();
            TString title = Form("Selected %s: %s%s", catTitles[cat].Data(), tagLabels[tag].Data(), contLabels[cont].Data());
            bool drawn = nData >= SEL_KE_MIN_DATA;
            std::cout << Form("  %-48s %6.0f %8.1f %6.2f%s", base.Data(), nData, nMC, nMC > 0 ? nData / nMC : 0.0, drawn ? "" : "   (too few data tracks, not drawn)") << std::endl;
            if (!drawn) continue;
            int rebin = nData >= SEL_KE_FINE_DATA ? rebinKE : 2 * rebinKE;
            TString name = base; name.ReplaceAll("hSelSecRecoKE_", "");
            PrintDataVsMCContribPlot(
                selDir, name,
                rebinned(hData, rebin), getMCSplit(base, false, rebin), trueLabels, mcColors,
                title + " (normalized to events)", "Reco calorimetric KE [MeV]", "Tracks",
                FontStyle, TextSize, true, nullptr, true
            );
            PrintDataVsMCContribPlot(
                selDir, name + "_Shape",
                rebinned(hData, rebin), getMCSplit(base, true, rebin), trueLabels, mcColors,
                title + " (area normalized)", "Reco calorimetric KE [MeV]", "Tracks",
                FontStyle, TextSize, true, nullptr, true
            );
        }
    } else {
        std::cout << "No hSelSecRecoKE histograms in the input files (rerun the classifiers) - skipping the selected-event KE plots" << std::endl;
    }

    //////////////////////////////////////////////////////////////////////////////////////////////
    // Reco KE of secondaries in selected events, sliced by the incident pion KE at the vertex   //
    //////////////////////////////////////////////////////////////////////////////////////////////
    // Same category x PID tag x containment slices as above, but split by the reco KE of the incident pion at the
    // interaction vertex (energyAtVertex, the analysis KE bins ARRAY_KE_BINS). One multi-panel figure per slice:
    // inclusive panel, one panel per incident KE bin, and a legend panel with the per-bin data / MC counts.
    // Built from the SelectedEvents trees so that the incident KE bins can be changed without rerunning the
    // classifiers. The containment split needs the "contained=" field in the per-track summary (written by
    // classifiers run after 2026-11-06); trees without it only fill the "All" containment slice.
    {
        const std::vector<double>& sliceEdges = ARRAY_KE_BINS;
        const int nSlices = (int) sliceEdges.size() - 1;
        const int inclusive = nSlices; // index of the "all incident KE" slice
        const double SLICE_MIN_DATA = 20; // inclusive data tracks below which the figure is skipped
        TString sliceDir = SaveDir + "SelectedKE/IncidentKE/";
        gSystem->mkdir(sliceDir, true);
        std::vector<TString> catLabels  = {"abs 0p", "abs Np", "scatter"};
        // Plot titles spell out the selection rule: abs Np needs at least one chi^2-tagged proton (mean dE/dx protons alone
        // are rejected), scatter takes a pion tagged either way
        std::vector<TString> catTitles  = {"abs 0p", "abs Np (#geq 1 #chi^{2}-tagged p)", "scatter (any #pi tag)"};
        std::vector<TString> tagLabels  = {"all secondaries", "p (#chi^{2})", "p (mean dE/dx)", "p (any tag)", "#pi (#chi^{2})", "#pi (mean dE/dx)", "#pi (any tag)"};
        std::vector<TString> contLabels = {"", ", contained", ", exiting"};
        std::vector<TString> sliceLabels, sliceLabelsPlain;
        for (int s = 0; s < nSlices; ++s) {
            sliceLabels.push_back(Form("#pi KE at vertex %.0f#minus%.0f MeV", sliceEdges[s], sliceEdges[s + 1]));
            sliceLabelsPlain.push_back(Form("[%3.0f, %3.0f] MeV", sliceEdges[s], sliceEdges[s + 1]));
        }
        sliceLabels.push_back("All incident #pi KE");
        sliceLabelsPlain.push_back("inclusive");

        // [category][tag][containment][slice] -> data histogram and MC histograms split by true particle
        const int nCat = 3, nTag = 7, nCont = 3;
        auto idx = [&](int cat, int tag, int cont, int slice) { return ((cat * nTag + tag) * nCont + cont) * (nSlices + 1) + slice; };
        std::vector<TH1D*> hSliceData(nCat * nTag * nCont * (nSlices + 1), nullptr);
        std::vector<std::vector<TH1*>> hSliceMC(hSliceData.size());
        for (int cat = 0; cat < nCat; ++cat) for (int tag = 0; tag < nTag; ++tag) for (int cont = 0; cont < nCont; ++cont) for (int s = 0; s <= nSlices; ++s) {
            TString base = secSelKEName(cat, tag, cont) + Form("_IncKE%d", s);
            hSliceData[idx(cat, tag, cont, s)] = new TH1D(base + "_Data", ";Reco KE [MeV];", 40, 0, 400);
            for (const TString& name : trueNames) hSliceMC[idx(cat, tag, cont, s)].push_back(new TH1D(base + "_MC" + name, ";Reco KE [MeV];", 40, 0, 400));
        }

        bool haveContainment[2] = {false, false};
        TPRegexp keRegex("KEreco=([-0-9.]+) MeV");
        TPRegexp truthRegex("true pdg=(-?\\d+) KE=([-0-9.]+) MeV");
        auto fillSlices = [&](TFile* f, bool isMC) {
            TTree* t = (TTree*) f->Get("SelectedEvents");
            int category; double weight, keVertex; std::string* tracks = nullptr;
            t->SetBranchAddress("category", &category);
            t->SetBranchAddress("weight", &weight);
            t->SetBranchAddress("energyAtVertex", &keVertex);
            t->SetBranchAddress("tracks", &tracks);
            double nOutside = 0;
            for (Long64_t i = 0; i < t->GetEntries(); ++i) {
                t->GetEntry(i);
                if (category < 1 || category > 2) continue; // abs 0p: no tagged secondary near the vertex by construction
                int slice = -1;
                for (int s = 0; s < nSlices; ++s) if (keVertex >= sliceEdges[s] && keVertex < sliceEdges[s + 1]) slice = s;
                if (slice < 0) { nOutside += isMC ? weight : 1.0; continue; }

                TObjArray* lines = TString(tracks->c_str()).Tokenize("\n");
                for (int j = 0; j < lines->GetEntries(); ++j) {
                    TString line = ((TObjString*) lines->At(j))->GetString();
                    if (!line.BeginsWith("trk ")) continue; // the stitched primary segment has no separate reco track
                    TObjArray* m = keRegex.MatchS(line);
                    double recoKE = (m->GetEntries() >= 2) ? ((TObjString*) m->At(1))->GetString().Atof() : -1;
                    delete m;
                    if (recoKE < 0) continue;
                    int tag = line.Contains("tag=p(chi2)") ? 1 : line.Contains("tag=p(dEdx)") ? 2 : line.Contains("tag=pi(chi2)") ? 4 : line.Contains("tag=pi(dEdx)") ? 5 : -1;
                    if (tag < 0) continue;
                    int cont = line.Contains("contained=1") ? 1 : line.Contains("contained=0") ? 2 : -1;
                    if (cont > 0) haveContainment[isMC] = true;
                    int trueCat = 0;
                    if (isMC) {
                        TObjArray* mt = truthRegex.MatchS(line);
                        int pdgCode = (mt->GetEntries() >= 3) ? ((TObjString*) mt->At(1))->GetString().Atoi() : 0;
                        double ke   = (mt->GetEntries() >= 3) ? ((TObjString*) mt->At(2))->GetString().Atof() / 1000. : 0;
                        delete mt;
                        if (pdgCode == 2212)                               trueCat = (ke >= PROTON_ENERGY_LOWER_BOUND) ? 0 : 1;
                        else if (std::abs(pdgCode) == 211)                 trueCat = (ke >= PION_SCATTERING_ENERGY_THRESHOLD) ? 2 : 3;
                        else if (std::abs(pdgCode) == 13)                  trueCat = 4;
                        else if (std::abs(pdgCode) == 11 || pdgCode == 22) trueCat = 5;
                        else                                               trueCat = 6;
                    }
                    int anyTag = (tag <= 2) ? 3 : 6; // ProtonAny / PionAny
                    for (int tg : {0, tag, anyTag}) for (int ct : {0, cont}) for (int sl : {slice, inclusive}) {
                        if (ct < 0) continue;
                        if (isMC) hSliceMC[idx(category, tg, ct, sl)][trueCat]->Fill(recoKE, weight);
                        else      hSliceData[idx(category, tg, ct, sl)]->Fill(recoKE);
                    }
                }
                delete lines;
            }
            t->ResetBranchAddresses();
            std::cout << (isMC ? "MC" : "Data") << " selected abs Np / scatter events outside the incident KE slices: " << nOutside << std::endl;
        };
        std::cout << std::endl << "=== Secondary reco KE sliced by incident pion KE at the vertex ===" << std::endl;
        fillSlices(fData.get(), false);
        fillSlices(fMC.get(), true);
        for (int i = 0; i < 2; ++i) if (!haveContainment[i])
            std::cout << "  " << (i ? "MC" : "Data") << " tree has no containment information per track (classifier older than the contained= field): only the 'All' containment slices are filled" << std::endl;

        // The inclusive slice must reproduce the hSelSecRecoKE histograms filled directly by the classifiers
        for (int cat = 1; cat < 3; ++cat) for (int tag = 0; tag < nTag; ++tag) {
            TH1D* hRef = getData(secSelKEName(cat, tag, 0));
            double nTree = hSliceData[idx(cat, tag, 0, inclusive)]->Integral(0, -1);
            if (hRef && std::abs(hRef->Integral(0, -1) - nTree) > 0.5)
                std::cout << "  WARNING: " << secSelKEName(cat, tag, 0) << " from the data tree (" << nTree << ") differs from the classifier histogram (" << hRef->Integral(0, -1) << ")" << std::endl;
        }

        // Legend entries (drawn once per canvas, in the last panel)
        std::vector<TH1*> legendHists;
        for (size_t i = 0; i < trueNames.size(); ++i) {
            TH1D* h = new TH1D("hSliceLegend" + trueNames[i], "", 1, 0, 1);
            h->SetFillColorAlpha(mcColors[i], 0.85); h->SetLineColor(kBlack); h->SetLineWidth(1);
            legendHists.push_back(h);
        }
        TH1D* hLegendData = new TH1D("hSliceLegendData", "", 1, 0, 1);
        hLegendData->SetMarkerStyle(20); hLegendData->SetMarkerSize(0.9); hLegendData->SetLineColor(kBlack);

        const int nCols = 3, nRows = 2;
        const double titleFrac = 0.045, panelTextSize = 0.062;
        std::cout << "Figures: " << sliceDir << std::endl;
        for (int cat = 1; cat < 3; ++cat) for (int tag = 0; tag < nTag; ++tag) for (int cont = 0; cont < nCont; ++cont) {
            if (cat == 1 && tag == 3) continue; // abs Np: every secondary is proton-tagged, so p (any tag) = all secondaries
            double nDataAll = hSliceData[idx(cat, tag, cont, inclusive)]->Integral();
            TString name = secSelKEName(cat, tag, cont); name.ReplaceAll("hSelSecRecoKE_", "");
            if (nDataAll < SLICE_MIN_DATA) {
                if (nDataAll > 0 || cont == 0) std::cout << Form("  %-28s %4.0f data tracks, too few: not drawn", name.Data(), nDataAll) << std::endl;
                continue;
            }
            TString title = Form("Selected %s: %s%s", catTitles[cat].Data(), tagLabels[tag].Data(), contLabels[cont].Data());

            for (bool shape : {false, true}) {
                std::vector<TObject*> keep;
                TCanvas* c = new TCanvas("c_slices_" + name + (shape ? "_Shape" : ""), "", 2100, 1450);
                c->SetTicks(1, 1);

                TPad* pTitle = new TPad("pTitle_" + name, "", 0, 1 - titleFrac, 1, 1);
                pTitle->Draw(); pTitle->cd();
                TLatex* canvasTitle = new TLatex(0.5, 0.5, title + (shape ? " (MC area normalized to data in each panel)" : " (MC normalized to events)"));
                canvasTitle->SetNDC(); canvasTitle->SetTextFont(FontStyle); canvasTitle->SetTextSize(0.6); canvasTitle->SetTextAlign(22);
                canvasTitle->Draw();
                keep.push_back(canvasTitle);

                std::vector<TString> tableLines;
                for (int panel = 0; panel <= nSlices; ++panel) {
                    int s = (panel == 0) ? inclusive : panel - 1; // inclusive first, then the incident KE bins in order
                    int col = panel % nCols, row = panel / nCols;
                    c->cd();
                    TPad* pad = new TPad(Form("pPanel_%s_%d", name.Data(), panel), "", col / (double) nCols, (1 - titleFrac) * (1 - (row + 1) / (double) nRows), (col + 1) / (double) nCols, (1 - titleFrac) * (1 - row / (double) nRows));
                    pad->Draw();

                    TH1D* hD = hSliceData[idx(cat, tag, cont, s)];
                    double nData = hD->Integral(), nMC = 0;
                    for (TH1* h : hSliceMC[idx(cat, tag, cont, s)]) nMC += h->Integral();
                    double nMCScaled = scale * nMC;
                    // Bin width adapts to the data statistics in the panel: 40 MeV above 300 tracks, 80 MeV above 40, else 100 MeV
                    int rebin = nData >= 300 ? rebinKE : nData >= 40 ? 2 * rebinKE : 10;
                    TH1* hDataPanel = rebinned(hD, rebin);
                    std::vector<TH1*> mcPanel;
                    double mcScale = (shape && nData > 0 && nMC > 0) ? nData / nMC : scale;
                    for (TH1* h : hSliceMC[idx(cat, tag, cont, s)]) { TH1* r = rebinned(h, rebin); r->Scale(mcScale); mcPanel.push_back(r); keep.push_back(r); }
                    keep.push_back(hDataPanel);

                    std::vector<TString> textLines = {Form("Data: %.0f tracks", nData)};
                    if (shape) textLines.push_back(nData > 0 ? Form("MC: %.1f tracks scaled to data", nMCScaled) : "MC: no data, normalized to events");
                    else       textLines.push_back(Form("MC: %.1f tracks (data/MC = %.2f)", nMCScaled, nMCScaled > 0 ? nData / nMCScaled : 0.0));
                    DrawDataVsMCContribOnPad(
                        pad, hDataPanel, mcPanel, mcColors, sliceLabels[s], textLines,
                        "Reco calorimetric KE [MeV]", "Tracks", FontStyle, panelTextSize, keep
                    );
                    if (s != inclusive) tableLines.push_back(Form("%s: %.0f / %.1f = %.2f", sliceLabelsPlain[s].Data(), nData, nMCScaled, nMCScaled > 0 ? nData / nMCScaled : 0.0));
                    if (!shape) std::cout << Form("  %-28s %-14s data %5.0f   MC %7.1f   data/MC %5.2f", name.Data(), sliceLabelsPlain[s].Data(), nData, nMCScaled, nMCScaled > 0 ? nData / nMCScaled : 0.0) << std::endl;
                }

                // Legend and per-slice summary in the last panel
                c->cd();
                int panel = nSlices + 1, col = panel % nCols, row = panel / nCols;
                TPad* pLeg = new TPad("pLegend_" + name, "", col / (double) nCols, (1 - titleFrac) * (1 - (row + 1) / (double) nRows), (col + 1) / (double) nCols, (1 - titleFrac) * (1 - row / (double) nRows));
                pLeg->Draw(); pLeg->cd();
                TLegend* leg = new TLegend(0.08, 0.50, 0.95, 0.95);
                leg->SetBorderSize(0); leg->SetFillStyle(0);
                leg->SetTextFont(FontStyle); leg->SetTextSize(panelTextSize * 0.85);
                leg->AddEntry(hLegendData, "Data", "p");
                for (size_t i = 0; i < legendHists.size(); ++i) leg->AddEntry(legendHists[i], trueLabels[i], "f");
                leg->Draw();
                TLatex* tableTitle = new TLatex(0.08, 0.42, "Data / MC per incident #pi KE bin (normalized to events):");
                tableTitle->SetNDC(); tableTitle->SetTextFont(FontStyle); tableTitle->SetTextSize(panelTextSize * 0.72); tableTitle->SetTextAlign(13);
                tableTitle->Draw();
                keep.push_back(leg); keep.push_back(tableTitle);
                for (size_t i = 0; i < tableLines.size(); ++i) {
                    TLatex* txt = new TLatex(0.12, 0.34 - 0.07 * i, tableLines[i]);
                    txt->SetNDC(); txt->SetTextFont(FontStyle); txt->SetTextSize(panelTextSize * 0.85); txt->SetTextAlign(13);
                    txt->Draw();
                    keep.push_back(txt);
                }

                c->Update();
                c->Print(sliceDir + name + "_vsIncidentKE" + (shape ? "_Shape" : "") + ".png");
                for (TObject* o : keep) delete o; // drawn objects first (they remove themselves from the pads), then the canvas with its pads
                delete c;
            }
        }
    }

    // Angle of secondaries near the vertex, separately for events selected as scatter and as abs Np.
    // Built from the per-track summaries in the SelectedEvents trees (stitched primary segments not included).
    {
        TPRegexp cosZRegex("cosZ=([-0-9.]+).*?(?:true pdg=(-?\\d+) KE=([-0-9.]+) MeV)?$");
        TPRegexp dedxRegex("<dEdx>=([-0-9.]+).*?(?:true pdg=(-?\\d+) KE=([-0-9.]+) MeV)?$");
        auto fillFromTree = [&](TFile* f, int selCategory, bool isMC, TH1D* hData, std::vector<TH1*>& hMC, bool protonsOnly = false, TPRegexp* trackRegex = nullptr) {
            if (!trackRegex) trackRegex = &cosZRegex;
            TTree* t = (TTree*) f->Get("SelectedEvents");
            int category; double weight; std::string* tracks = nullptr;
            t->SetBranchAddress("category", &category);
            t->SetBranchAddress("weight", &weight);
            t->SetBranchAddress("tracks", &tracks);
            for (Long64_t i = 0; i < t->GetEntries(); ++i) {
                t->GetEntry(i);
                if (category != selCategory) continue;
                TObjArray* lines = TString(tracks->c_str()).Tokenize("\n");
                for (int j = 0; j < lines->GetEntries(); ++j) {
                    TString line = ((TObjString*) lines->At(j))->GetString();
                    if (!line.BeginsWith("trk ")) continue;
                    if (protonsOnly && !line.Contains("tag=p(")) continue;
                    TObjArray* m = trackRegex->MatchS(line);
                    if (m->GetEntries() >= 2) {
                        double value = ((TObjString*) m->At(1))->GetString().Atof();
                        if (!isMC) hData->Fill(value);
                        else {
                            int pdgCode = (m->GetEntries() >= 4) ? ((TObjString*) m->At(2))->GetString().Atoi() : 0;
                            double ke   = (m->GetEntries() >= 4) ? ((TObjString*) m->At(3))->GetString().Atof() / 1000. : 0;
                            int cat;
                            if (pdgCode == 2212)                              cat = (ke >= PROTON_ENERGY_LOWER_BOUND) ? 0 : 1;
                            else if (std::abs(pdgCode) == 211)                cat = (ke >= PION_SCATTERING_ENERGY_THRESHOLD) ? 2 : 3;
                            else if (std::abs(pdgCode) == 13)                 cat = 4;
                            else if (std::abs(pdgCode) == 11 || pdgCode == 22) cat = 5;
                            else                                              cat = 6;
                            hMC[cat]->Fill(value, weight);
                        }
                    }
                    delete m;
                }
                delete lines;
            }
            t->ResetBranchAddresses();
        };

        std::vector<std::pair<int, TString>> selections = {{2, "Scatter"}, {1, "AbsNp"}};
        std::vector<TString> selectionLabels = {"selected as scatter", "selected as abs Np"};
        for (size_t s = 0; s < selections.size(); ++s) {
            TString tag = selections[s].second;
            TH1D* hData = new TH1D("hCosZData" + tag, ";cos#theta_{z};", 5, -1, 1);
            std::vector<TH1*> hMC;
            for (const TString& name : trueNames) hMC.push_back(new TH1D("hCosZMC" + tag + name, ";cos#theta_{z};", 5, -1, 1));
            fillFromTree(fData.get(), selections[s].first, false, hData, hMC);
            fillFromTree(fMC.get(), selections[s].first, true, hData, hMC);

            double mcTotal = 0;
            for (TH1* h : hMC) mcTotal += h->Integral();
            for (TH1* h : hMC) h->Scale(hData->Integral() / mcTotal);
            std::cout << "CosZ secondaries, " << selectionLabels[s] << ": data tracks = " << hData->Integral() << std::endl;

            PrintDataVsMCContribPlot(
                SaveDir, "CosZAllSecondaries" + tag,
                hData, hMC, trueLabels, mcColors,
                "Secondary tracks near vertex, " + selectionLabels[s] + " (area normalized)", "cos#theta_{z}", "Tracks",
                FontStyle, TextSize, true, nullptr, true
            );
        }

        // Same, but only proton-tagged tracks (chi^2 or mean dE/dx) in the selected events
        for (size_t s = 0; s < selections.size(); ++s) {
            TString tag = selections[s].second;
            TH1D* hData = new TH1D("hCosZProtonsData" + tag, ";cos#theta_{z};", 5, -1, 1);
            std::vector<TH1*> hMC;
            for (const TString& name : trueNames) hMC.push_back(new TH1D("hCosZProtonsMC" + tag + name, ";cos#theta_{z};", 5, -1, 1));
            fillFromTree(fData.get(), selections[s].first, false, hData, hMC, true);
            fillFromTree(fMC.get(), selections[s].first, true, hData, hMC, true);

            double mcTotal = 0;
            for (TH1* h : hMC) mcTotal += h->Integral();
            for (TH1* h : hMC) h->Scale(hData->Integral() / mcTotal);
            std::cout << "CosZ proton-tagged secondaries, " << selectionLabels[s] << ": data tracks = " << hData->Integral()
                      << ", MC true p >= threshold fraction = " << hMC[0]->Integral() / hData->Integral() << std::endl;

            PrintDataVsMCContribPlot(
                SaveDir, "CosZSelectedProtons" + tag,
                hData, hMC, trueLabels, mcColors,
                "Proton-tagged tracks, " + selectionLabels[s] + " (area normalized)", "cos#theta_{z}", "Tracks",
                FontStyle, TextSize, true, nullptr, true
            );
        }

        // Mean dE/dx of secondaries near the vertex, separately for events selected as scatter and as abs Np
        for (size_t s = 0; s < selections.size(); ++s) {
            TString tag = selections[s].second;
            TH1D* hData = new TH1D("hMeanDEDXData" + tag, ";Mean dE/dx [MeV/cm];", 10, 0, 10);
            std::vector<TH1*> hMC;
            for (const TString& name : trueNames) hMC.push_back(new TH1D("hMeanDEDXMC" + tag + name, ";Mean dE/dx [MeV/cm];", 10, 0, 10));
            fillFromTree(fData.get(), selections[s].first, false, hData, hMC, false, &dedxRegex);
            fillFromTree(fMC.get(), selections[s].first, true, hData, hMC, false, &dedxRegex);

            double mcTotal = 0;
            for (TH1* h : hMC) mcTotal += h->Integral();
            for (TH1* h : hMC) h->Scale(hData->Integral() / mcTotal);

            PrintDataVsMCContribPlot(
                SaveDir, "MeanDEDXSecondaries" + tag,
                hData, hMC, trueLabels, mcColors,
                "Secondary tracks near vertex, " + selectionLabels[s] + " (area normalized)", "Mean dE/dx [MeV/cm]", "Tracks",
                FontStyle, TextSize, true, nullptr, true
            );
        }
    }

    ////////////////////////////////////////////////
    // Proton threshold: reco outcome vs true KE  //
    ////////////////////////////////////////////////

    DrawFractionCurves(
        SaveDir, "ProtonThresholdOutcome",
        {getMC("hLeadingProtonKERecoScatter"), getMC("hLeadingProtonKERecoNp"), getMC("hLeadingProtonKEReco0pCandidate"), getMC("hLeadingProtonKERejected")},
        getMC("hLeadingProtonKEAll"),
        {"Reco scatter", "Reco abs Np", "Reco abs 0p (before cluster cut)", "Rejected"},
        {colBlue, colOrange, colGreen, colGray},
        1000 * PROTON_ENERGY_LOWER_BOUND, Form("Signal threshold (%.0f MeV)", 1000 * PROTON_ENERGY_LOWER_BOUND),
        "True absorption by reco outcome (MC, [-10, 0) = no proton)", "True leading proton KE [MeV]", "Fraction",
        FontStyle, TextSize
    );

    DrawFractionCurves(
        SaveDir, "ProtonAngleOutcome",
        {getMC("hLeadingProtonCosRecoScatter"), getMC("hLeadingProtonCosRecoNp"), getMC("hLeadingProtonCosReco0pCandidate"), getMC("hLeadingProtonCosRejected")},
        getMC("hLeadingProtonCosAll"),
        {"Reco scatter", "Reco abs Np", "Reco abs 0p (before cluster cut)", "Rejected"},
        {colBlue, colOrange, colGreen, colGray},
        -2, "",
        Form("True absorption, leading p KE #geq %.0f MeV, by reco outcome (MC)", 1000 * PROTON_ENERGY_LOWER_BOUND), "True leading proton cos#theta_{z}", "Fraction",
        FontStyle, TextSize, 2
    );

    DrawFractionCurves(
        SaveDir, "ProtonEfficiencyVsAngle",
        {getMC("hEffProtonCosReco"), getMC("hEffProtonCosTagChi2"), getMC("hEffProtonCosTagAny")},
        getMC("hEffProtonCosAll"),
        {"Reconstructed near vertex", "Tagged proton (#chi^{2})", "Tagged proton (#chi^{2} or mean dE/dx)"},
        {colGray, colBlue, colOrange},
        -2, "",
        Form("Secondary proton efficiency (MC, KE #geq %.0f MeV)", 1000 * PROTON_ENERGY_LOWER_BOUND), "True cos#theta_{z}", "Efficiency",
        FontStyle, TextSize, 2
    );

    // Print the proton outcome fractions as a table
    {
        TH1D* hAll = getMC("hLeadingProtonKEAll");
        std::cout << std::endl << "=== Reco outcome vs true leading proton KE (true absorption) ===" << std::endl;
        std::cout << Form("%-12s %10s %8s %8s %8s %8s", "KE [MeV]", "N", "Scat", "Np", "0p", "Rej") << std::endl;
        for (int b = 1; b <= hAll->GetNbinsX(); ++b) {
            double n = hAll->GetBinContent(b);
            if (n <= 0) continue;
            std::cout << Form("[%3.0f, %3.0f]  %10.1f %8.3f %8.3f %8.3f %8.3f",
                hAll->GetXaxis()->GetBinLowEdge(b), hAll->GetXaxis()->GetBinUpEdge(b), n,
                getMC("hLeadingProtonKERecoScatter")->GetBinContent(b) / n,
                getMC("hLeadingProtonKERecoNp")->GetBinContent(b) / n,
                getMC("hLeadingProtonKEReco0pCandidate")->GetBinContent(b) / n,
                getMC("hLeadingProtonKERejected")->GetBinContent(b) / n) << std::endl;
        }
    }

    ///////////////////////////////////////
    // True vs reco KE for each species  //
    ///////////////////////////////////////

    // Also split by whether the far end of the track is contained in the TPC
    std::vector<TString> speciesNames  = {"Proton", "Pion", "Muon", "EM", "Other"};
    std::vector<TString> speciesLabels = {"True p", "True #pi^{#pm}", "True #mu", "True e/#gamma", "Other / unmatched"};
    std::vector<std::pair<TString, TString>> containmentSplits = {{"", ""}, {"Contained", ", contained"}, {"Exiting", ", exiting"}};
    for (const auto& split : containmentSplits)
    for (size_t i = 0; i < speciesNames.size(); ++i) {
        TH2D* h = (TH2D*) fMC->Get("hSecTrueVsRecoKE" + split.first + speciesNames[i]);
        if (!h) continue;
        h->Rebin2D(2, 2);
        TCanvas* c = new TCanvas("c2d_" + split.first + speciesNames[i], "", 1200, 1000);
        c->SetLeftMargin(0.14); c->SetRightMargin(0.15); c->SetBottomMargin(0.13); c->SetLogz();
        h->SetTitle("Secondary tracks near vertex" + split.second + ": " + speciesLabels[i] + " (MC)");
        for (TAxis* ax : {h->GetXaxis(), h->GetYaxis(), h->GetZaxis()}) {
            ax->SetTitleFont(FontStyle); ax->SetLabelFont(FontStyle);
            ax->SetTitleSize(TextSize * 0.9); ax->SetLabelSize(TextSize * 0.8);
        }
        h->GetXaxis()->CenterTitle(); h->GetYaxis()->CenterTitle();
        h->GetYaxis()->SetTitleOffset(1.2);
        h->Draw("COLZ");
        TLine* diag = new TLine(0, 0, 400, 400);
        diag->SetLineStyle(2); diag->SetLineWidth(2); diag->Draw();
        c->SaveAs(SaveDir + "TrueVsRecoKE" + split.first + speciesNames[i] + ".png");
        delete c;
    }

    //////////////////////////////////////////////////////////
    // dE/dx vs residual range of secondaries, with templates //
    //////////////////////////////////////////////////////////

    TGraph* gProton = new TGraph(); initializeProtonPoints(gProton);
    TGraph* gPion   = new TGraph(); initializePionPoints(gPion);
    gProton->SetLineColor(kRed);  gProton->SetLineWidth(3);
    gPion->SetLineColor(kBlack);  gPion->SetLineWidth(3); gPion->SetLineStyle(2);

    std::vector<std::pair<TH2D*, TString>> dedxPlots = {{(TH2D*) fData->Get("hSecDEDXvsResR"), "Data"}};
    for (size_t i = 0; i < speciesNames.size(); ++i) {
        dedxPlots.push_back({(TH2D*) fMC->Get("hSecDEDXvsResR" + speciesNames[i]), "MC " + speciesLabels[i]});
    }
    TH2D* hMCAll = nullptr;
    for (size_t i = 1; i < dedxPlots.size(); ++i) {
        if (!dedxPlots[i].first) continue;
        if (!hMCAll) hMCAll = (TH2D*) dedxPlots[i].first->Clone("hSecDEDXvsResRMCAll");
        else hMCAll->Add(dedxPlots[i].first);
    }
    dedxPlots.push_back({hMCAll, "MC all"});

    for (size_t i = 0; i < dedxPlots.size(); ++i) {
        TH2D* h = dedxPlots[i].first;
        if (!h) continue;
        TString name = dedxPlots[i].second; name.ReplaceAll(" ", ""); name.ReplaceAll("#", ""); name.ReplaceAll("{", ""); name.ReplaceAll("}", ""); name.ReplaceAll("/", ""); name.ReplaceAll("^", ""); name.ReplaceAll("pm", "");
        TCanvas* c = new TCanvas("cdedx_" + name, "", 1200, 1000);
        c->SetLeftMargin(0.14); c->SetRightMargin(0.15); c->SetBottomMargin(0.13); c->SetLogz();
        h->SetTitle("Secondary tracks near vertex: " + dedxPlots[i].second);
        for (TAxis* ax : {h->GetXaxis(), h->GetYaxis(), h->GetZaxis()}) {
            ax->SetTitleFont(FontStyle); ax->SetLabelFont(FontStyle);
            ax->SetTitleSize(TextSize * 0.9); ax->SetLabelSize(TextSize * 0.8);
        }
        h->GetXaxis()->CenterTitle(); h->GetYaxis()->CenterTitle();
        h->Draw("COLZ");
        gProton->Draw("L SAME");
        gPion->Draw("L SAME");
        TLegend* leg = new TLegend(0.55, 0.75, 0.83, 0.88);
        leg->SetTextFont(FontStyle); leg->SetTextSize(TextSize * 0.7);
        leg->AddEntry(gProton, "Proton template", "l");
        leg->AddEntry(gPion, "Pion template", "l");
        leg->Draw();
        c->SaveAs(SaveDir + "DEDXvsResR_" + name + ".png");
        delete c;
    }

    // Profile comparison: mean dE/dx vs residual range for data and MC (all secondaries)
    if (fData->Get("hSecDEDXvsResR") && hMCAll) {
        TProfile* pData = ((TH2D*) fData->Get("hSecDEDXvsResR"))->ProfileX("pDEDXData");
        TProfile* pMC   = hMCAll->ProfileX("pDEDXMC");
        TProfile* pMCp  = ((TH2D*) fMC->Get("hSecDEDXvsResRProton"))->ProfileX("pDEDXMCProton");
        TCanvas* c = new TCanvas("cdedxprof", "", 1300, 900);
        c->SetLeftMargin(0.13); c->SetBottomMargin(0.14); c->SetGridy();
        pMC->SetLineColor(colBlue); pMC->SetMarkerColor(colBlue); pMC->SetMarkerStyle(21);
        pMCp->SetLineColor(colOrange); pMCp->SetMarkerColor(colOrange); pMCp->SetMarkerStyle(22);
        pData->SetLineColor(kBlack); pData->SetMarkerColor(kBlack); pData->SetMarkerStyle(20);
        pMC->SetTitle("Mean dE/dx of secondaries near vertex;Residual range [cm];Mean dE/dx [MeV/cm]");
        pMC->GetYaxis()->SetRangeUser(0, 25);
        for (TAxis* ax : {pMC->GetXaxis(), pMC->GetYaxis()}) {
            ax->SetTitleFont(FontStyle); ax->SetLabelFont(FontStyle);
            ax->SetTitleSize(TextSize); ax->SetLabelSize(TextSize * 0.9); ax->CenterTitle();
        }
        pMC->Draw("E1P");
        pMCp->Draw("E1P SAME");
        pData->Draw("E1P SAME");
        gProton->Draw("L SAME");
        gPion->Draw("L SAME");
        TLegend* leg = new TLegend(0.50, 0.62, 0.93, 0.90);
        leg->SetTextFont(FontStyle); leg->SetTextSize(TextSize * 0.75); leg->SetBorderSize(0);
        leg->AddEntry(pData, "Data (all secondaries)", "lep");
        leg->AddEntry(pMC, "MC (all secondaries)", "lep");
        leg->AddEntry(pMCp, "MC (true protons)", "lep");
        leg->AddEntry(gProton, "Proton template", "l");
        leg->AddEntry(gPion, "Pion template", "l");
        leg->Draw();
        c->SaveAs(SaveDir + "DEDXvsResRProfile.png");
        delete c;
    }

    ////////////////////////////////////////////////////////////////////////
    // Coarse-binned dE/dx vs residual range: data / MC shape comparison   //
    ////////////////////////////////////////////////////////////////////////
    // The fine (0.5 cm x 0.5 MeV/cm) maps are dominated by data statistics; here both samples are rebinned to
    // DEDX_RR_REBIN_X x DEDX_RR_REBIN_Y bins, normalized, and drawn side by side on the same z scale:
    //   - area normalized (fraction of all hits per bin)
    //   - column normalized (each residual-range column sums to 1, i.e. the dE/dx shape at that range)
    // plus 1D dE/dx distributions in residual-range slices, data vs MC split by true species (area normalized).
    TH2D* hDataDEDX = (TH2D*) fData->Get("hSecDEDXvsResR");
    if (hDataDEDX && hMCAll) {
        const int DEDX_RR_REBIN_X = 4, DEDX_RR_REBIN_Y = 2; // 0.5 cm -> 2 cm in r.r., 0.5 -> 1 MeV/cm in dE/dx

        auto coarse = [&](TH2D* h, const TString& name, bool columnNorm) {
            TH2D* r = (TH2D*) h->Clone(name);
            r->Rebin2D(DEDX_RR_REBIN_X, DEDX_RR_REBIN_Y);
            if (columnNorm) {
                for (int bx = 1; bx <= r->GetNbinsX(); ++bx) {
                    double col = 0;
                    for (int by = 1; by <= r->GetNbinsY(); ++by) col += r->GetBinContent(bx, by);
                    if (col <= 0) continue;
                    for (int by = 1; by <= r->GetNbinsY(); ++by) {
                        r->SetBinContent(bx, by, r->GetBinContent(bx, by) / col);
                        r->SetBinError(bx, by, r->GetBinError(bx, by) / col);
                    }
                }
            } else if (r->Integral() > 0) {
                r->Scale(1.0 / r->Integral());
            }
            return r;
        };

        for (bool columnNorm : {false, true}) {
            TString suffix = columnNorm ? "ColumnNorm" : "AreaNorm";
            TH2D* hD = coarse(hDataDEDX, "hDEDXCoarseData" + suffix, columnNorm);
            TH2D* hM = coarse(hMCAll,    "hDEDXCoarseMC" + suffix,   columnNorm);
            double zmax = std::max(hD->GetMaximum(), hM->GetMaximum());
            double zmin = zmax * 1e-3;

            TCanvas* c = new TCanvas("cdedxcoarse" + suffix, "", 2400, 1000);
            c->Divide(2, 1);
            std::vector<std::pair<TH2D*, TString>> panels = {{hD, "Data"}, {hM, "MC (all secondaries)"}};
            for (size_t i = 0; i < panels.size(); ++i) {
                c->cd(i + 1);
                gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.16); gPad->SetBottomMargin(0.13); gPad->SetLogz();
                TH2D* h = panels[i].first;
                h->SetTitle(Form("Secondaries near vertex, %s, %s (%.0f cm x %.0f MeV/cm bins)", panels[i].second.Data(),
                    columnNorm ? "column normalized" : "area normalized", hD->GetXaxis()->GetBinWidth(1), hD->GetYaxis()->GetBinWidth(1)));
                h->GetZaxis()->SetTitle(columnNorm ? "Fraction of hits at this residual range" : "Fraction of all hits");
                for (TAxis* ax : {h->GetXaxis(), h->GetYaxis(), h->GetZaxis()}) {
                    ax->SetTitleFont(FontStyle); ax->SetLabelFont(FontStyle);
                    ax->SetTitleSize(TextSize * 0.9); ax->SetLabelSize(TextSize * 0.8);
                }
                h->GetXaxis()->CenterTitle(); h->GetYaxis()->CenterTitle();
                h->GetZaxis()->SetTitleOffset(1.1);
                h->SetMinimum(zmin); h->SetMaximum(zmax);
                h->Draw("COLZ");
                gProton->Draw("L SAME");
                gPion->Draw("L SAME");
                if (i == 0) {
                    TLegend* leg = new TLegend(0.50, 0.75, 0.82, 0.88);
                    leg->SetTextFont(FontStyle); leg->SetTextSize(TextSize * 0.7);
                    leg->AddEntry(gProton, "Proton template", "l");
                    leg->AddEntry(gPion, "Pion template", "l");
                    leg->Draw();
                }
            }
            c->SaveAs(SaveDir + "DEDXvsResR_Coarse_" + suffix + ".png");
            delete c;
        }

        // dE/dx in residual-range slices, data vs MC by true species
        std::vector<int> speciesColors = {colOrange, colBlue, colGreen, TColor::GetColor(200, 185, 0), TColor::GetColor(204, 121, 167)};
        std::vector<std::pair<double, double>> rrSlices = {{0, 2}, {2, 5}, {5, 10}, {10, 20}, {20, 30}};
        const int DEDX_SLICE_REBIN = 2; // 0.5 -> 1 MeV/cm
        for (const auto& slice : rrSlices) {
            int b1 = hDataDEDX->GetXaxis()->FindBin(slice.first + 1e-6), b2 = hDataDEDX->GetXaxis()->FindBin(slice.second - 1e-6);
            TString tag = Form("rr%.0fto%.0f", slice.first, slice.second);
            TH1D* hD = hDataDEDX->ProjectionY("hDEDXSliceData" + tag, b1, b2);
            hD->Rebin(DEDX_SLICE_REBIN);
            std::vector<TH1*> hMs; double mcTotal = 0;
            for (size_t i = 0; i < speciesNames.size(); ++i) {
                TH2D* h2 = (TH2D*) fMC->Get("hSecDEDXvsResR" + speciesNames[i]);
                TH1D* h = h2 ? h2->ProjectionY("hDEDXSliceMC" + speciesNames[i] + tag, b1, b2) : new TH1D("hDEDXSliceMC" + speciesNames[i] + tag, "", hD->GetNbinsX() * DEDX_SLICE_REBIN, 0, 30);
                h->Rebin(DEDX_SLICE_REBIN);
                mcTotal += h->Integral();
                hMs.push_back(h);
            }
            if (mcTotal > 0) for (TH1* h : hMs) h->Scale(hD->Integral() / mcTotal);
            PrintDataVsMCContribPlot(
                SaveDir, "DEDXSlice_" + tag, hD, hMs, speciesLabels, speciesColors,
                Form("Secondaries near vertex, %.0f < residual range < %.0f cm (area normalized)", slice.first, slice.second),
                "dE/dx [MeV/cm]", "Hits", FontStyle, TextSize, true, nullptr, true
            );
            std::cout << Form("dE/dx slice %-8s  data hits %6.0f   MC hits %8.1f", tag.Data(), hD->Integral(), mcTotal) << std::endl;
        }
    }

    TH1* hMCNumProtons = (TH1*) getMC("hSecNumProtonTagged")->Clone("hMCNumProtonsScaled");
    hMCNumProtons->Scale(scale);
    PrintDataVsMCContribPlot(
        SaveDir, "NumProtonTagged",
        getData("hSecNumProtonTagged"),
        {hMCNumProtons}, {"MC"}, {colBlue},
        "Proton-tagged secondaries per event", "Number of proton-tagged tracks (4 = 4+)", "Events",
        FontStyle, TextSize, true, nullptr, true
    );

    ////////////////////////////////////////////
    // Containment of secondaries near vertex //
    ////////////////////////////////////////////

    // Far end of the track inside the TPC (CONTAINMENT_MARGIN from the x/y walls), MC area normalized to data
    std::vector<std::pair<TString, TString>> containmentTags = {
        {"", "Secondary tracks near vertex"}, {"ProtonTag", "Proton-tagged secondaries"}, {"PionTag", "Pion-tagged secondaries"}
    };
    std::cout << std::endl << "=== Contained fraction of secondaries near the vertex ===" << std::endl;
    for (const auto& tag : containmentTags) {
        TH1D* hData = (TH1D*) getData("hSecContained" + tag.first);
        if (!hData) continue;
        hData = (TH1D*) hData->Clone("hContainedData" + tag.first);
        hData->GetXaxis()->SetBinLabel(1, "Exiting");
        hData->GetXaxis()->SetBinLabel(2, "Contained");
        std::vector<TH1*> hMC = getMCSplit("hSecContained" + tag.first, true);

        PrintDataVsMCContribPlot(
            SaveDir, "Containment" + tag.first,
            hData, hMC, trueLabels, mcColors,
            tag.second + " (area normalized)", "", "Tracks",
            FontStyle, TextSize, true, nullptr, true
        );

        double nData = hData->Integral(), fData = hData->GetBinContent(2) / nData;
        double nMC = 0, nMCContained = 0;
        for (TH1* h : hMC) { nMC += h->Integral(); nMCContained += h->GetBinContent(2); }
        std::cout << Form("%-28s data %.3f +- %.3f (%4.0f tracks)   MC %.3f",
            tag.second.Data(), fData, std::sqrt(fData * (1 - fData) / nData), nData, nMCContained / nMC) << std::endl;
    }

    //////////////////////////////////////////////////////////////////
    // Length vs opening angle, before and after primary stitching  //
    //////////////////////////////////////////////////////////////////

    // Before = vertex at the end of the primary track; After = vertex at the stitching break point, with the stitched segment as a secondary
    std::vector<std::pair<TString, TString>> lenAngleSets = {
        {"Before",         "before stitching"},
        {"After",          "after stitching"},
        {"BeforeStitched", "before stitching, stitched events only"},
        {"AfterStitched",  "after stitching, stitched events only"}
    };
    std::vector<TString> lenAngleCats = trueNames; lenAngleCats.push_back("StitchedSegment");
    std::vector<TString> lenAngleLabels = trueLabels; lenAngleLabels.push_back("Stitched segment");
    std::vector<int> lenAngleColors = mcColors; lenAngleColors.push_back(kGray + 1);
    const int rebinAngle = 4; // 5 deg -> 20 deg

    for (const auto& set : lenAngleSets) {
        TH2D* hData2D = (TH2D*) fData->Get("hSecLenAngle" + set.first);
        if (!hData2D) continue;
        hData2D = (TH2D*) hData2D->Clone("hLenAngleData" + set.first);
        hData2D->Rebin2D(rebinAngle, rebinLength);

        std::vector<TH2D*> hMC2D;
        TH2D* hMCTotal2D = nullptr;
        for (const TString& cat : lenAngleCats) {
            TH2D* h = (TH2D*) ((TH2D*) fMC->Get("hSecLenAngle" + set.first + cat))->Clone("hLenAngleMC" + set.first + cat);
            h->Rebin2D(rebinAngle, rebinLength);
            hMC2D.push_back(h);
            if (!hMCTotal2D) hMCTotal2D = (TH2D*) h->Clone("hLenAngleMCTotal" + set.first);
            else hMCTotal2D->Add(h);
        }
        double nData = hData2D->Integral(), nMC = hMCTotal2D->Integral();
        std::cout << "Length vs angle " << set.second << ": data tracks = " << nData << ", MC (weighted) = " << nMC << std::endl;
        if (nData <= 0 || nMC <= 0) continue;

        // 2D: data and MC side by side, both normalized to unit area with a common z scale
        TH2D* hDataNorm = (TH2D*) hData2D->Clone("hLenAngleDataNorm" + set.first);
        TH2D* hMCNorm   = (TH2D*) hMCTotal2D->Clone("hLenAngleMCNorm" + set.first);
        hDataNorm->Scale(1. / nData);
        hMCNorm->Scale(1. / nMC);
        double zMax = std::max(hDataNorm->GetMaximum(), hMCNorm->GetMaximum());

        TCanvas* c = new TCanvas("cLenAngle" + set.first, "", 2200, 1000);
        c->Divide(2, 1);
        std::vector<std::pair<TH2D*, TString>> panels = {{hDataNorm, "Data"}, {hMCNorm, "MC"}};
        for (size_t iPanel = 0; iPanel < panels.size(); ++iPanel) {
            c->cd(iPanel + 1);
            gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.16); gPad->SetBottomMargin(0.13);
            TH2D* h = panels[iPanel].first;
            h->SetTitle(panels[iPanel].second + ": secondaries near vertex, " + set.second + " (area normalized)");
            for (TAxis* ax : {h->GetXaxis(), h->GetYaxis(), h->GetZaxis()}) {
                ax->SetTitleFont(FontStyle); ax->SetLabelFont(FontStyle);
                ax->SetTitleSize(TextSize * 0.9); ax->SetLabelSize(TextSize * 0.8);
            }
            h->GetXaxis()->CenterTitle(); h->GetYaxis()->CenterTitle();
            h->GetZaxis()->SetTitle("Fraction of tracks");
            h->SetMinimum(0); h->SetMaximum(zMax);
            h->Draw("COLZ");
        }
        c->SaveAs(SaveDir + "LengthVsAngle" + set.first + ".png");
        delete c;

        // 1D projections, MC stacked by true particle and area normalized to data
        for (int axis = 0; axis < 2; ++axis) {
            TString proj = (axis == 0) ? "Angle" : "Length";
            TH1D* hDataProj = (axis == 0) ? hData2D->ProjectionX("hLenAngleDataProj" + proj + set.first) : hData2D->ProjectionY("hLenAngleDataProj" + proj + set.first);
            std::vector<TH1*> hMCProj;
            for (size_t iCat = 0; iCat < hMC2D.size(); ++iCat) {
                TString name = "hLenAngleMCProj" + proj + set.first + lenAngleCats[iCat];
                TH1D* h = (axis == 0) ? hMC2D[iCat]->ProjectionX(name) : hMC2D[iCat]->ProjectionY(name);
                h->Scale(nData / nMC);
                hMCProj.push_back(h);
            }
            PrintDataVsMCContribPlot(
                SaveDir, proj + set.first,
                hDataProj, hMCProj, lenAngleLabels, lenAngleColors,
                "Secondaries near vertex, " + set.second + " (area normalized)",
                (axis == 0) ? "Opening angle w.r.t. incident track [deg]" : "Track length [cm]", "Tracks",
                FontStyle, TextSize, true, nullptr, true
            );
        }
    }
}
