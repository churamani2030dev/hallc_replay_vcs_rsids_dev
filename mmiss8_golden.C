
// mmiss8_golden.C
// Hall-C COIN: SHMS = e', HMS = p'
// Produces:
//
//   1) <base>_mmiss2_3pages.pdf   : Mmiss^2 (no cut), (coin), (coin+W)
//   2) <base>_mmiss_3pages.pdf    : Mmiss   (no cut), (coin), (coin+W)
//   3) <base>_ctime.png           : coincidence-time spectrum + window
//   4) <base>_W.png               : W spectrum (no cut vs coin) + W window
//   5) <base>_mmiss2_zoom.png     : Mmiss^2 zoom (no cut vs coin+W)
//   6) <base>_mmiss_zoom.png      : Mmiss   zoom (no cut vs coin+W)
//
// Run:
//   root -l -b -q 'mmiss8_golden.C("ndelta_100k.root",4.55,2.0,1.18,1.30)'
// or just:
//   root -l -b -q 'mmiss8_golden.C("ndelta_100k.root",4.55)'

#include <TFile.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

#include <TH1D.h>
#include <TCanvas.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <TLorentzVector.h>
#include <TVector3.h>
#include <TMath.h>

#include <string>
#include <algorithm>
#include <cmath>

// ---------- helpers ----------
static bool HasBranch(TTree* T, const char* name){
  if(!T || !name) return false;
  return (T->GetBranch(name) != nullptr) || (T->GetLeaf(name) != nullptr);
}

static std::string BaseNameNoExt(const char* path){
  std::string s = path ? path : "out.root";
  auto slash = s.find_last_of("/\\");
  if(slash != std::string::npos) s = s.substr(slash+1);
  auto dot = s.find_last_of('.');
  if(dot != std::string::npos) s = s.substr(0, dot);
  return s;
}

static void Stamp(TCanvas* c, const char* line1, const char* line2="", const char* line3=""){
  if(!c) return;
  TLatex tx;
  tx.SetNDC(true);
  tx.SetTextSize(0.035);
  tx.DrawLatex(0.12, 0.92, line1 ? line1 : "");
  tx.SetTextSize(0.028);
  if(line2 && *line2) tx.DrawLatex(0.12, 0.875, line2);
  if(line3 && *line3) tx.DrawLatex(0.12, 0.84,  line3);
}

static void DrawLines_mm2(double mpi0sq){
  auto l0 = new TLine(0.0, gPad->GetUymin(), 0.0, gPad->GetUymax());
  l0->SetLineStyle(2); l0->SetLineWidth(2); l0->Draw("same");

  auto lpi0 = new TLine(mpi0sq, gPad->GetUymin(), mpi0sq, gPad->GetUymax());
  lpi0->SetLineStyle(2); lpi0->SetLineWidth(2); lpi0->Draw("same");

  TLatex tx;
  tx.SetNDC(true);
  tx.SetTextSize(0.028);
  tx.DrawLatex(0.64, 0.88, "dashed: 0 and m_{#pi^{0}}^{2}");
}

static void DrawLines_mm(double mpi0){
  auto l0 = new TLine(0.0, gPad->GetUymin(), 0.0, gPad->GetUymax());
  l0->SetLineStyle(2); l0->SetLineWidth(2); l0->Draw("same");

  auto lpi0 = new TLine(mpi0, gPad->GetUymin(), mpi0, gPad->GetUymax());
  lpi0->SetLineStyle(2); lpi0->SetLineWidth(2); lpi0->Draw("same");

  TLatex tx;
  tx.SetNDC(true);
  tx.SetTextSize(0.028);
  tx.DrawLatex(0.64, 0.88, "dashed: 0 and m_{#pi^{0}}");
}

// In fallback mode only: derive an approximate Mmiss distribution from Mmiss^2
// NOTE: this changes variable (bin-width Jacobian not preserved). It is only a quick-look plot.
static TH1D* DeriveMM_from_MM2(const TH1* hmm2, const char* name, int nb=260, double xmin=-0.05, double xmax=0.30){
  if(!hmm2) return nullptr;
  TH1D* hmm = new TH1D(name, ";M_{miss} [GeV];Counts (approx)", nb, xmin, xmax);
  for(int ib=1; ib<=hmm2->GetNbinsX(); ib++){
    double x  = hmm2->GetXaxis()->GetBinCenter(ib);
    double c  = hmm2->GetBinContent(ib);
    double mm = (x >= 0.0) ? std::sqrt(x) : -std::sqrt(-x); // signed mass
    hmm->Fill(mm, c);
  }
  return hmm;
}

// ---------- main ----------
void mmiss8_golden(const char* infile="ndelta_100k.root",
                   double Ebeam=4.55,
                   double dCT=2.0,
                   double Wmin=1.18,
                   double Wmax=1.30)
{
  gStyle->SetOptStat(0);

  TFile* f = TFile::Open(infile, "READ");
  if(!f || f->IsZombie()){
    Error("mmiss8_golden","Cannot open file: %s", infile);
    return;
  }

  TTree* T = (TTree*)f->Get("T");
  if(!T){
    Error("mmiss8_golden","Tree 'T' not found in file.");
    f->ls();
    return;
  }

  // --- required leaves (golden track pxyz) ---
  const char* e_px = "P.gtr.px";
  const char* e_py = "P.gtr.py";
  const char* e_pz = "P.gtr.pz";
  const char* p_px = "H.gtr.px";
  const char* p_py = "H.gtr.py";
  const char* p_pz = "H.gtr.pz";

  // track quality leaves (use if present)
  const char* e_idx = "P.gtr.index";
  const char* p_idx = "H.gtr.index";

  // coincidence time leaf
  const char* ctLeaf = "CTime.epCoinTime_ROC2";
  if(!HasBranch(T, ctLeaf)){
    if(HasBranch(T,"CTime.ePiCoinTime_ROC2")) ctLeaf="CTime.ePiCoinTime_ROC2";
    else if(HasBranch(T,"CTime.epCoinTime"))  ctLeaf="CTime.epCoinTime";
    else if(HasBranch(T,"CTime.coinTime"))    ctLeaf="CTime.coinTime";
  }

  // W leaf if present (else computed)
  const char* WLeaf = nullptr;
  if(HasBranch(T,"P.kin.primary.W"))        WLeaf = "P.kin.primary.W";
  else if(HasBranch(T,"P.kin.primary.W2"))  WLeaf = "P.kin.primary.W2";
  else if(HasBranch(T,"H.kin.primary.W"))   WLeaf = "H.kin.primary.W";
  else if(HasBranch(T,"H.kin.primary.W2"))  WLeaf = "H.kin.primary.W2";

  const bool have_pxyz =
      HasBranch(T,e_px) && HasBranch(T,e_py) && HasBranch(T,e_pz) &&
      HasBranch(T,p_px) && HasBranch(T,p_py) && HasBranch(T,p_pz);

  std::string base = BaseNameNoExt(infile);
  std::string pdf2 = base + "_mmiss2_3pages.pdf";
  std::string pdfM = base + "_mmiss_3pages.pdf";
  std::string pngCT = base + "_ctime.png";
  std::string pngW  = base + "_W.png";
  std::string pngZ2 = base + "_mmiss2_zoom.png";
  std::string pngZM = base + "_mmiss_zoom.png";

  const double me = 0.00051099895; // GeV
  const double mp = 0.9382720813;  // GeV
  const double mpi0 = 0.1349768;
  const double mpi0sq = mpi0*mpi0;

  // ---- fallback mode (no pxyz): plot saved mmiss^2 + approximate mmiss ----
  if(!have_pxyz){
    Warning("mmiss8_golden",
            "Missing one or more of %s/%s/%s and/or %s/%s/%s.\n"
            "Falling back to existing histograms stored in the ROOT file.",
            e_px,e_py,e_pz,p_px,p_py,p_pz);

    TH1* h0  = (TH1*)f->Get("hkin_mmiss");
    TH1* hC  = (TH1*)f->Get("hkin_mmiss_coincut");
    TH1* hEP = (TH1*)f->Get("hkin_mmiss_coincut_ep");

    if(!h0 || !hC){
      Error("mmiss8_golden","Fallback histograms not found (need at least hkin_mmiss and hkin_mmiss_coincut).");
      return;
    }

    // Derive approximate Mmiss from Mmiss^2 histograms
    TH1D* m0  = DeriveMM_from_MM2(h0, "h_mm_fb_nocut");
    TH1D* mC  = DeriveMM_from_MM2(hC, "h_mm_fb_coin");
    TH1D* mEP = hEP ? DeriveMM_from_MM2(hEP, "h_mm_fb_coinpid") : nullptr;

    TCanvas* c = new TCanvas("c_fb","c_fb",1100,850);
    c->SetLeftMargin(0.12);
    c->SetBottomMargin(0.12);

    // ---- PDF for Mmiss^2 ----
    c->Print((pdf2+"[").c_str());

    h0->SetLineWidth(2);
    h0->SetTitle(";M_{miss}^{2} [GeV^{2}];Counts");
    h0->Draw("hist");
    DrawLines_mm2(mpi0sq);
    Stamp(c, Form("File: %s   E_{beam}=%.3f GeV", base.c_str(), Ebeam),
             "Page 1: no-cut (saved hist hkin_mmiss)");
    c->Print(pdf2.c_str());

    hC->SetLineWidth(2);
    hC->SetTitle(";M_{miss}^{2} [GeV^{2}];Counts");
    hC->Draw("hist");
    DrawLines_mm2(mpi0sq);
    Stamp(c, Form("File: %s   E_{beam}=%.3f GeV", base.c_str(), Ebeam),
             "Page 2: coin-cut (saved hist hkin_mmiss_coincut)");
    c->Print(pdf2.c_str());

    if(hEP){
      hEP->SetLineWidth(2);
      hEP->SetTitle(";M_{miss}^{2} [GeV^{2}];Counts");
      hEP->Draw("hist");
      DrawLines_mm2(mpi0sq);
      Stamp(c, Form("File: %s   E_{beam}=%.3f GeV", base.c_str(), Ebeam),
               "Page 3: coin+PID (saved hist hkin_mmiss_coincut_ep)");
      c->Print(pdf2.c_str());
    } else {
      Stamp(c, "Page 3: (no saved coin+PID hist found)");
      c->Print(pdf2.c_str());
    }

    c->Print((pdf2+"]").c_str());
    printf("Saved: %s\n", pdf2.c_str());

    // ---- PDF for Mmiss (approx) ----
    c->Print((pdfM+"[").c_str());

    if(m0){
      m0->SetLineWidth(2);
      m0->Draw("hist");
      DrawLines_mm(mpi0);
      Stamp(c, Form("File: %s   E_{beam}=%.3f GeV", base.c_str(), Ebeam),
               "Page 1: M_{miss} (approx from M_{miss}^{2} no-cut)");
      c->Print(pdfM.c_str());
    }

    if(mC){
      mC->SetLineWidth(2);
      mC->Draw("hist");
      DrawLines_mm(mpi0);
      Stamp(c, Form("File: %s   E_{beam}=%.3f GeV", base.c_str(), Ebeam),
               "Page 2: M_{miss} (approx from M_{miss}^{2} coin-cut)");
      c->Print(pdfM.c_str());
    }

    if(mEP){
      mEP->SetLineWidth(2);
      mEP->Draw("hist");
      DrawLines_mm(mpi0);
      Stamp(c, Form("File: %s   E_{beam}=%.3f GeV", base.c_str(), Ebeam),
               "Page 3: M_{miss} (approx from M_{miss}^{2} coin+PID)");
      c->Print(pdfM.c_str());
    } else {
      Stamp(c, "Page 3: (no saved coin+PID hist to derive Mmiss)");
      c->Print(pdfM.c_str());
    }

    c->Print((pdfM+"]").c_str());
    printf("Saved: %s\n", pdfM.c_str());

    delete c;
    f->Close();
    return;
  }

  // ---------------------------
  // Expert mode: compute from 4-vectors
  // p_miss = beam + target - e' - p'
  // ---------------------------

  const bool have_idx = HasBranch(T,e_idx) && HasBranch(T,p_idx);

  // 1) PASS-1: find CT peak
  double CTpeak = 0.0;
  int nCT = 0;

  TH1D* h_ct = new TH1D("h_ct",";Coincidence time [ns];Counts",600,-120,120);

  bool haveCT = HasBranch(T,ctLeaf);
  if(!haveCT){
    Warning("mmiss8_golden","Coincidence time leaf not found. coin cut will be skipped (treated as always true).");
  } else {
    TTreeReader r1(T);
    TTreeReaderValue<double> CT(r1, ctLeaf);

    TTreeReaderValue<int>* iE = nullptr;
    TTreeReaderValue<int>* iP = nullptr;
    if(have_idx){
      iE = new TTreeReaderValue<int>(r1, e_idx);
      iP = new TTreeReaderValue<int>(r1, p_idx);
    }

    while(r1.Next()){
      if(have_idx){
        if((**iE) < 0 || (**iP) < 0) continue;
      }
      h_ct->Fill(*CT);
      nCT++;
    }
    int ib = h_ct->GetMaximumBin();
    CTpeak = h_ct->GetXaxis()->GetBinCenter(ib);
  }

  // 2) PASS-2: fill W, Mmiss^2 and Mmiss
  TH1D* h_W      = new TH1D("h_W",      ";W [GeV];Counts", 250, 0.8, 2.5);
  TH1D* h_W_coin = new TH1D("h_W_coin", ";W [GeV];Counts", 250, 0.8, 2.5);

  TH1D* h_mm2_nocut  = new TH1D("h_mm2_nocut",  ";M_{miss}^{2} [GeV^{2}];Counts", 260, -0.05, 0.08);
  TH1D* h_mm2_coin   = new TH1D("h_mm2_coin",   ";M_{miss}^{2} [GeV^{2}];Counts", 260, -0.05, 0.08);
  TH1D* h_mm2_coinW  = new TH1D("h_mm2_coinW",  ";M_{miss}^{2} [GeV^{2}];Counts", 260, -0.05, 0.08);

  TH1D* h_mm2z_nocut = new TH1D("h_mm2z_nocut", ";M_{miss}^{2} [GeV^{2}];Counts", 200, -0.005, 0.035);
  TH1D* h_mm2z_coin  = new TH1D("h_mm2z_coin",  ";M_{miss}^{2} [GeV^{2}];Counts", 200, -0.005, 0.035);
  TH1D* h_mm2z_coinW = new TH1D("h_mm2z_coinW", ";M_{miss}^{2} [GeV^{2}];Counts", 200, -0.005, 0.035);

  // Mmiss (signed mass to keep mm2<0 events visible as small negative values)
  TH1D* h_mm_nocut  = new TH1D("h_mm_nocut",  ";M_{miss} [GeV];Counts", 260, -0.05, 0.30);
  TH1D* h_mm_coin   = new TH1D("h_mm_coin",   ";M_{miss} [GeV];Counts", 260, -0.05, 0.30);
  TH1D* h_mm_coinW  = new TH1D("h_mm_coinW",  ";M_{miss} [GeV];Counts", 260, -0.05, 0.30);

  TH1D* h_mmz_nocut = new TH1D("h_mmz_nocut", ";M_{miss} [GeV];Counts", 240, -0.01, 0.22);
  TH1D* h_mmz_coin  = new TH1D("h_mmz_coin",  ";M_{miss} [GeV];Counts", 240, -0.01, 0.22);
  TH1D* h_mmz_coinW = new TH1D("h_mmz_coinW", ";M_{miss} [GeV];Counts", 240, -0.01, 0.22);

  Long64_t Ntot=0, Ntrk=0, Ncoin=0, NW=0, NcoinW=0;

  // quick counters in your earlier windows (mm2)
  Long64_t z_gamma_nocut=0, z_pi0_nocut=0, z_gamma_coinW=0, z_pi0_coinW=0;

  TTreeReader r2(T);

  TTreeReaderValue<double> ePX(r2, e_px);
  TTreeReaderValue<double> ePY(r2, e_py);
  TTreeReaderValue<double> ePZ(r2, e_pz);
  TTreeReaderValue<double> pPX(r2, p_px);
  TTreeReaderValue<double> pPY(r2, p_py);
  TTreeReaderValue<double> pPZ(r2, p_pz);

  TTreeReaderValue<double>* CT2 = nullptr;
  if(haveCT) CT2 = new TTreeReaderValue<double>(r2, ctLeaf);

  TTreeReaderValue<int>* iE2 = nullptr;
  TTreeReaderValue<int>* iP2 = nullptr;
  if(have_idx){
    iE2 = new TTreeReaderValue<int>(r2, e_idx);
    iP2 = new TTreeReaderValue<int>(r2, p_idx);
  }

  TTreeReaderValue<double>* Wread = nullptr;
  bool W_is_W2 = false;
  if(WLeaf){
    Wread = new TTreeReaderValue<double>(r2, WLeaf);
    std::string wname = WLeaf;
    if(wname.size()>=2 && wname.substr(wname.size()-2)=="W2") W_is_W2 = true;
  }

  TLorentzVector beam(0,0,Ebeam,Ebeam);
  TLorentzVector target(0,0,0,mp);

  while(r2.Next()){
    Ntot++;

    bool oktrk = true;
    if(have_idx){
      if((**iE2) < 0 || (**iP2) < 0) oktrk = false;
    }
    if(!oktrk) continue;
    Ntrk++;

    TVector3 pe3(*ePX, *ePY, *ePZ);
    TVector3 pp3(*pPX, *pPY, *pPZ);

    TLorentzVector e4(pe3, std::sqrt(pe3.Mag2() + me*me));
    TLorentzVector p4(pp3, std::sqrt(pp3.Mag2() + mp*mp));

    TLorentzVector miss = beam + target - e4 - p4;
    double mm2 = miss.M2();
    double mm  = (mm2 >= 0.0) ? std::sqrt(mm2) : -std::sqrt(-mm2); // signed mass

    // W: prefer leaf, else compute
    double W = -999.0;
    if(Wread){
      W = **Wread;
      if(W_is_W2) W = (W>0) ? std::sqrt(W) : -999.0;
    } else {
      TLorentzVector q = beam - e4;
      double W2 = (target + q).M2();
      W = (W2>0) ? std::sqrt(W2) : -999.0;
    }

    bool isCoin = true; // if no CT leaf, treat as always true
    if(CT2){
      double ct = **CT2;
      isCoin = (std::fabs(ct - CTpeak) < dCT);
    }

    bool isW = (W>0 && W>Wmin && W<Wmax);

    // Fill no-cut
    h_mm2_nocut->Fill(mm2);
    h_mm2z_nocut->Fill(mm2);
    h_mm_nocut->Fill(mm);
    h_mmz_nocut->Fill(mm);

    if(std::fabs(mm2) < 0.004) z_gamma_nocut++;
    if(mm2 > 0.014 && mm2 < 0.022) z_pi0_nocut++;

    if(W>0) h_W->Fill(W);

    // Coin
    if(isCoin){
      Ncoin++;
      h_mm2_coin->Fill(mm2);
      h_mm2z_coin->Fill(mm2);
      h_mm_coin->Fill(mm);
      h_mmz_coin->Fill(mm);
      if(W>0) h_W_coin->Fill(W);

      // Coin + W
      if(isW){
        NcoinW++;
        h_mm2_coinW->Fill(mm2);
        h_mm2z_coinW->Fill(mm2);
        h_mm_coinW->Fill(mm);
        h_mmz_coinW->Fill(mm);

        if(std::fabs(mm2) < 0.004) z_gamma_coinW++;
        if(mm2 > 0.014 && mm2 < 0.022) z_pi0_coinW++;
      }
    }
    if(isW) NW++;
  }

  // ---- prints ----
  printf("File   = %s\n", infile);
  printf("Ebeam  = %.3f GeV\n", Ebeam);
  if(haveCT){
    printf("CTpeak = %.3f ns\n", CTpeak);
    printf("Coin cut: |CT - (%.3f)| < %.3f ns   (leaf: %s)\n", CTpeak, dCT, ctLeaf);
  } else {
    printf("Coin cut: (skipped; no CT leaf found)\n");
  }
  printf("W cut: %.3f < W < %.3f GeV\n", Wmin, Wmax);
  printf("Entries total = %lld\n", (long long)Ntot);
  printf("Entries trk   = %lld\n", (long long)Ntrk);
  printf("Entries coin  = %lld\n", (long long)Ncoin);
  printf("Entries W     = %lld\n", (long long)NW);
  printf("Entries coin+W= %lld\n", (long long)NcoinW);
  printf("Lines at: 0 and mpi0^2 = %.7f GeV^2 (mpi0=%.6f GeV)\n", mpi0sq, mpi0);
  printf("Zoom counts near gamma (|mm2|<0.004): %lld   (Coin+W: %lld)\n",
         (long long)z_gamma_nocut, (long long)z_gamma_coinW);
  printf("Zoom counts near pi0  (0.014<mm2<0.022): %lld   (Coin+W: %lld)\n",
         (long long)z_pi0_nocut, (long long)z_pi0_coinW);

  // ---- CT png ----
  if(haveCT){
    TCanvas* c1 = new TCanvas("c_ct","c_ct",1100,850);
    c1->SetLeftMargin(0.12);
    c1->SetBottomMargin(0.12);

    h_ct->SetLineWidth(2);
    h_ct->Draw("hist");

    double y1 = gPad->GetUymin();
    double y2 = gPad->GetUymax();
    auto lpk = new TLine(CTpeak, y1, CTpeak, y2); lpk->SetLineStyle(2); lpk->SetLineWidth(2); lpk->Draw("same");
    auto lL  = new TLine(CTpeak-dCT, y1, CTpeak-dCT, y2); lL->SetLineStyle(3); lL->SetLineWidth(2); lL->Draw("same");
    auto lR  = new TLine(CTpeak+dCT, y1, CTpeak+dCT, y2); lR->SetLineStyle(3); lR->SetLineWidth(2); lR->Draw("same");

    Stamp(c1, Form("File: %s   E_{beam}=%.3f GeV", base.c_str(), Ebeam),
              Form("CT leaf: %s   peak=%.3f ns   window=%.2f ns", ctLeaf, CTpeak, dCT),
              Form("Tracks used: %d", nCT));

    c1->Print(pngCT.c_str());
    printf("Saved: %s\n", pngCT.c_str());
    delete c1;
  }

  // ---- W png ----
  {
    TCanvas* c2 = new TCanvas("c_W","c_W",1100,850);
    c2->SetLeftMargin(0.12);
    c2->SetBottomMargin(0.12);

    h_W->SetLineWidth(2);
    h_W->Draw("hist");

    h_W_coin->SetLineWidth(2);
    h_W_coin->SetLineStyle(2);
    h_W_coin->Draw("hist same");

    double y1 = gPad->GetUymin();
    double y2 = gPad->GetUymax();
    auto lW1 = new TLine(Wmin, y1, Wmin, y2); lW1->SetLineStyle(3); lW1->SetLineWidth(2); lW1->Draw("same");
    auto lW2 = new TLine(Wmax, y1, Wmax, y2); lW2->SetLineStyle(3); lW2->SetLineWidth(2); lW2->Draw("same");

    Stamp(c2, Form("File: %s   E_{beam}=%.3f GeV", base.c_str(), Ebeam),
             Form("W source: %s", WLeaf ? WLeaf : "computed from e' (beam-target-e')"),
             "Solid: no-cut  |  dashed: coin-only  |  dotted lines: W window");

    c2->Print(pngW.c_str());
    printf("Saved: %s\n", pngW.c_str());
    delete c2;
  }

  // ---- 3-page PDF: Mmiss^2 ----
  {
    TCanvas* c = new TCanvas("c_mm2","c_mm2",1100,850);
    c->SetLeftMargin(0.12);
    c->SetBottomMargin(0.12);

    c->Print((pdf2+"[").c_str());

    h_mm2_nocut->SetLineWidth(2);
    h_mm2_nocut->Draw("hist");
    DrawLines_mm2(mpi0sq);
    Stamp(c, Form("File: %s   E_{beam}=%.3f GeV", base.c_str(), Ebeam),
             "Page 1: M_{miss}^{2} (no cut)",
             Form("N(trk)=%lld", (long long)Ntrk));
    c->Print(pdf2.c_str());

    h_mm2_coin->SetLineWidth(2);
    h_mm2_coin->Draw("hist");
    DrawLines_mm2(mpi0sq);
    Stamp(c, Form("File: %s   E_{beam}=%.3f GeV", base.c_str(), Ebeam),
             haveCT ? Form("Page 2: M_{miss}^{2} (coin)  |CT-%.3f|<%.2f ns", CTpeak, dCT)
                    : "Page 2: M_{miss}^{2} (coin)  (CT leaf missing -> coin treated as always true)",
             Form("N(coin)=%lld", (long long)Ncoin));
    c->Print(pdf2.c_str());

    h_mm2_coinW->SetLineWidth(2);
    h_mm2_coinW->Draw("hist");
    DrawLines_mm2(mpi0sq);
    Stamp(c, Form("File: %s   E_{beam}=%.3f GeV", base.c_str(), Ebeam),
             Form("Page 3: M_{miss}^{2} (coin+W)  %.2f<W<%.2f", Wmin, Wmax),
             Form("N(coin+W)=%lld", (long long)NcoinW));
    c->Print(pdf2.c_str());

    c->Print((pdf2+"]").c_str());
    printf("Saved: %s\n", pdf2.c_str());

    delete c;
  }

  // ---- 3-page PDF: Mmiss ----
  {
    TCanvas* cM = new TCanvas("c_mm","c_mm",1100,850);
    cM->SetLeftMargin(0.12);
    cM->SetBottomMargin(0.12);

    cM->Print((pdfM+"[").c_str());

    h_mm_nocut->SetLineWidth(2);
    h_mm_nocut->Draw("hist");
    DrawLines_mm(mpi0);
    Stamp(cM, Form("File: %s   E_{beam}=%.3f GeV", base.c_str(), Ebeam),
              "Page 1: M_{miss} (no cut)",
              Form("N(trk)=%lld", (long long)Ntrk));
    cM->Print(pdfM.c_str());

    h_mm_coin->SetLineWidth(2);
    h_mm_coin->Draw("hist");
    DrawLines_mm(mpi0);
    Stamp(cM, Form("File: %s   E_{beam}=%.3f GeV", base.c_str(), Ebeam),
              haveCT ? Form("Page 2: M_{miss} (coin)  |CT-%.3f|<%.2f ns", CTpeak, dCT)
                     : "Page 2: M_{miss} (coin)  (CT leaf missing -> coin treated as always true)",
              Form("N(coin)=%lld", (long long)Ncoin));
    cM->Print(pdfM.c_str());

    h_mm_coinW->SetLineWidth(2);
    h_mm_coinW->Draw("hist");
    DrawLines_mm(mpi0);
    Stamp(cM, Form("File: %s   E_{beam}=%.3f GeV", base.c_str(), Ebeam),
              Form("Page 3: M_{miss} (coin+W)  %.2f<W<%.2f", Wmin, Wmax),
              Form("N(coin+W)=%lld", (long long)NcoinW));
    cM->Print(pdfM.c_str());

    cM->Print((pdfM+"]").c_str());
    printf("Saved: %s\n", pdfM.c_str());

    delete cM;
  }

  // ---- zoom PNG: Mmiss^2 ----
  {
    TCanvas* cz2 = new TCanvas("cz2","cz2",1100,850);
    cz2->SetLeftMargin(0.12);
    cz2->SetBottomMargin(0.12);

    h_mm2z_nocut->SetLineWidth(2);
    h_mm2z_nocut->Draw("hist");
    h_mm2z_coinW->SetLineWidth(2);
    h_mm2z_coinW->SetLineStyle(2);
    h_mm2z_coinW->Draw("hist same");

    DrawLines_mm2(mpi0sq);
    Stamp(cz2, Form("File: %s   E_{beam}=%.3f GeV", base.c_str(), Ebeam),
               "Zoom: solid=no-cut, dashed=coin+W (same axes)",
               "pi0 should sit near m_{#pi^{0}}^{2} #approx 0.0182 GeV^{2}");

    cz2->Print(pngZ2.c_str());
    printf("Saved: %s\n", pngZ2.c_str());
    delete cz2;
  }

  // ---- zoom PNG: Mmiss ----
  {
    TCanvas* czM = new TCanvas("czM","czM",1100,850);
    czM->SetLeftMargin(0.12);
    czM->SetBottomMargin(0.12);

    h_mmz_nocut->SetLineWidth(2);
    h_mmz_nocut->Draw("hist");
    h_mmz_coinW->SetLineWidth(2);
    h_mmz_coinW->SetLineStyle(2);
    h_mmz_coinW->Draw("hist same");

    DrawLines_mm(mpi0);
    Stamp(czM, Form("File: %s   E_{beam}=%.3f GeV", base.c_str(), Ebeam),
              "Zoom: solid=no-cut, dashed=coin+W (same axes)",
              "pi0 should sit near m_{#pi^{0}} #approx 0.135 GeV");

    czM->Print(pngZM.c_str());
    printf("Saved: %s\n", pngZM.c_str());
    delete czM;
  }

  printf("\nTo list leaves/branches in ROOT:\n");
  printf("  T->Print();\n");
  printf("  T->GetListOfBranches()->Print();\n\n");

  //  f->Close();
}
