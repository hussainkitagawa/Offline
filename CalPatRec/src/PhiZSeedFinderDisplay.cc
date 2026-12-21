//-----------------------------------------------------------------------------
// Interactive event display for PhiZSeedFinder, see PhiZSeedFinderDisplay.hh
//-----------------------------------------------------------------------------
#include "Offline/CalPatRec/inc/PhiZSeedFinderDisplay.hh"

#include "TApplication.h"
#include "TButton.h"
#include "TCanvas.h"
#include "TDirectory.h"
#include "TEllipse.h"
#include "TEnv.h"
#include "TGraph.h"
#include "TH1F.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TList.h"
#include "TPad.h"
#include "TAxis.h"
#include "TROOT.h"
#include "TRint.h"
#include "TStyle.h"
#include "TSystem.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>

namespace {
  // z positions of the 18 tracker stations [mm] (same as the PhiZSeedFinder plots)
  const double kStationZ[18] = {-1518.320, -1344.320, -1170.320, -996.320, -822.320, -648.320,
                                -474.320,  -300.320,  -126.320,  47.680,   221.680,  395.680,
                                569.680,   743.680,   917.680,   1091.680, 1265.680, 1439.680};
  const double kZmin = -1700.;
  const double kZmax =  1700.;
  const double kRin  =   360.;   // inner circle [mm], same as plot_XVsY
  const double kRout =   680.;   // outer circle [mm], same as plot_XVsY
  const int    kHitColor   = kRed;
  const int    kHelixColor = kBlue;

  const char kNameXY  [] = "PhiZSeedFinderDisplayXY";
  const char kNamePhiZ[] = "PhiZSeedFinderDisplayPhiZ";
  const char kNameTrk [] = "PhiZSeedFinderDisplayTrackerPhi";

  // gEnv key used by the buttons to tell the display what to do after "continue"
  const char kActionKey[] = "PhiZSeedFinderDisplay.Action";
  enum { kActNext = 0, kActSkipEvent = 1, kActOff = 2, kActPrev = 3 };
  // step windows: action = kActStepBase + 4*window + (0: previous, 1: next segment,
  //                                                    2: previous, 3: next picture);
  // their [Next event] / [Display off] buttons use kActSkipEvent / kActOff directly
  const int  kActStepBase = 100;
  // history window: kActHistBase + 0: previous segment, 1: next segment, 2: previous page, 3: next page
  const int  kActHistBase = 300;
  const int  kHistCols    = 4;
  const int  kHistRows    = 3;

  // segment-search steps of PhiZSeedFinderAlg::findSegments, in the order they are done
  struct StepInfo { const char* name; const char* title; };
  const StepInfo kSteps[] = {
    { "step00" , "step00 : segment candidates of the triplet search"                   },
    { "step01" , "step01 : duplicate candidates removed, phi-z slope fitted"        },
    { "step02" , "step02 : hits of the 3 stations added (one per face)"             },
    { "step03" , "step03 : extended to stations n-3 and n+1 (with earlier segments)"},
    { "step04" , "step04 : segments after the station loop"                        },
    { "step05" , "step05 : hits shared by segments resolved"                       },
    { "step06" , "step06 : duplicate / overlapping segments removed"                },
    { "cleanup", "cleanup : redundant segments removed (removeRedundantSegments)"   },
    { "minHits", "minHits : segments with less than 5 hits removed"                 },
    { "merge"  , "merge : segments merged (one merge per pass)"                     },
    { "final"  , "final : segments after merging (input of the helix fit)"          },
  };
  const int kNSteps = sizeof(kSteps)/sizeof(kSteps[0]);

  // buttons of one canvas; they live as long as the canvas and are redrawn for every helix
  struct Buttons { TButton* prev = nullptr; TButton* next = nullptr; TButton* skip = nullptr; TButton* off = nullptr;
                   void draw() const { for (TButton* b : {prev, next, skip, off}) b->Draw(); } };
  Buttons gButtonsXY, gButtonsPhiZ, gButtonsTrk;

  Buttons makeButtons() {
    Buttons b;
    b.prev = new TButton("Prev",
                         Form("gEnv->SetValue(\"%s\",%d); gApplication->Terminate(0);", kActionKey, kActPrev),
                         0.51, 0.935, 0.61, 0.99);
    b.next = new TButton("Next",
                         Form("gEnv->SetValue(\"%s\",%d); gApplication->Terminate(0);", kActionKey, kActNext),
                         0.62, 0.935, 0.73, 0.99);
    b.skip = new TButton("Skip event",
                         Form("gEnv->SetValue(\"%s\",%d); gApplication->Terminate(0);", kActionKey, kActSkipEvent),
                         0.74, 0.935, 0.865, 0.99);
    b.off  = new TButton("Display off",
                         Form("gEnv->SetValue(\"%s\",%d); gApplication->Terminate(0);", kActionKey, kActOff),
                         0.875, 0.935, 0.995, 0.99);
    b.prev->SetFillColor(kAzure-9);
    b.next->SetFillColor(kGreen-9);
    b.skip->SetFillColor(kYellow-9);
    b.off ->SetFillColor(kRed-9);
    for (TButton* x : {b.prev, b.next, b.skip, b.off}) x->SetTextSize(0.36);
    return b;
  }

  // [Next event] and [Display off] of the step and history windows
  TButton* makeEventButton(bool off, double x1, double y1, double x2, double y2, float textSize) {
    TButton* b = new TButton(off ? "Display off" : "Next event",
                             Form("gEnv->SetValue(\"%s\",%d); gApplication->Terminate(0);", kActionKey,
                                  off ? kActOff : kActSkipEvent),
                             x1, y1, x2, y2);
    b->SetFillColor(off ? kRed-9 : kYellow-9);
    b->SetTextSize(textSize);
    return b;
  }

  // index of the time cluster (TZClusterFinder collection) whose ComboHits were used for the helix
  std::string tcLabel(const mu2e::HelixSeed& helix, const mu2e::TimeClusterCollection* clusters) {
    return helix.timeCluster().isNonnull() ? std::to_string(helix.timeCluster().key() + 1) + "/" + (clusters ? std::to_string(clusters->size()) : "?") : std::string("?");
  }

  bool canvasAlive(TCanvas* c) {
    return c && gROOT->GetListOfCanvases()->FindObject(c);
  }
}

namespace mu2e {

//-----------------------------------------------------------------------------
PhiZSeedFinderDisplay::PhiZSeedFinderDisplay(bool enable, const std::string& saveDir,
                                             const std::vector<std::string>& steps, bool trackerOnly, const std::string& label) :
  _enabled(enable), _showSteps(false), _showHistory(false), _trackerOnly(trackerOnly), _label(label), _showHelices(steps.empty()), _showCandidates(false), _interactive(true), _skipEvent(false), _saveDir(saveDir),
  _run(-1), _subrun(-1), _event(-1),
  _application(nullptr), _cXY(nullptr), _cPhiZ(nullptr), _cTrkPhi(nullptr),
  _steps(nullptr), _chcol(nullptr), _tccol(nullptr), _histCurrent(0), _histPage(0), _cHist(nullptr)
{
  for (int k = 0; k < kNSteps; k++) { StepView v; v.name = kSteps[k].name; _stepViews.push_back(v); }
  // steps to show (fcl displaySteps)
  for (const auto& name : steps) {
    if      (name == "all"    ) { for (auto& v : _stepViews) v.selected = true; }
    else if (name == "history") { _showHistory = true; }
    else if (name == "helix"  ) { _showHelices = true; }
    else if (name == "candidates") { _showHelices = true; _showCandidates = true; }
    else if (name == "track"  ) { }                     // drawn by the PhiZTrackDisplay module
    else {
      bool found = false;
      for (auto& v : _stepViews) if (v.name == name) { v.selected = true; found = true; }
      if (! found) {
        std::cout << "PhiZSeedFinderDisplay: unknown step \"" << name << "\" in displaySteps, known:";
        for (auto& v : _stepViews) std::cout << " " << v.name;
        std::cout << " all history helix candidates track" << std::endl;
      }
    }
  }
  for (auto& v : _stepViews) if (v.selected) _showSteps = true;
  if (! _enabled) return;
  if (gROOT->IsBatch() || std::getenv("DISPLAY") == nullptr) {
    _interactive = false;
    if (_saveDir.empty()) {
      std::cout << "PhiZSeedFinderDisplay: batch mode or no X DISPLAY, the display is switched off" << std::endl;
      _enabled = false;
      return;
    }
    std::cout << "PhiZSeedFinderDisplay: batch mode or no X DISPLAY, pictures are only saved to "
              << _saveDir << std::endl;
    gROOT->SetBatch(kTRUE);
  }
  if (! _saveDir.empty()) gSystem->mkdir(_saveDir.c_str(), kTRUE);
  if (! _interactive) return;
  // create the ROOT prompt now, before any TCanvas creates a plain TApplication,
  // so that ".q" can be typed at the prompt as an alternative to the buttons
  if (! gApplication) {
    int    argc(0);
    char** argv(nullptr);
    _application = new TRint("PhiZSeedFinderDisplay", &argc, argv, nullptr, 0, kTRUE);
    gApplication = _application;
  }
  else _application = gApplication;
}

//-----------------------------------------------------------------------------
PhiZSeedFinderDisplay::~PhiZSeedFinderDisplay() {
  for (auto o : _objects) delete o;
  _objects.clear();
  for (auto& v : _stepViews) { for (auto o : v.objects) delete o; v.objects.clear(); }
  for (auto o : _histObjects) delete o;
  _histObjects.clear();
}

//-----------------------------------------------------------------------------
bool PhiZSeedFinderDisplay::active() const {
  return _enabled && (! _skipEvent);
}

//-----------------------------------------------------------------------------
// two separate windows; created on the first helix, and again if the user closed them
//-----------------------------------------------------------------------------
void PhiZSeedFinderDisplay::initGraphics() {
  if (! _application) _application = gApplication;
  gStyle->SetOptStat(0);
  if (! _showHelices) return;
  if (! canvasAlive(_cXY)) {
    _cXY = new TCanvas(kNameXY, (_label + " : XY view").c_str(), 820, 900);
    _cXY->SetMargin(0.13, 0.04, 0.09, 0.17);
    _cXY->SetTicks(1, 1);
    gButtonsXY = makeButtons();
  }
  if (! _trackerOnly && ! canvasAlive(_cPhiZ)) {
    _cPhiZ = new TCanvas(kNamePhiZ, "PhiZSeedFinder : Phi-Z view", 1100, 750);
    _cPhiZ->SetMargin(0.09, 0.03, 0.10, 0.17);
    _cPhiZ->SetTicks(1, 1);
    gButtonsPhiZ = makeButtons();
  }
  if (! canvasAlive(_cTrkPhi)) {
    _cTrkPhi = new TCanvas(kNameTrk, (_label + " : tracker phi vs Z").c_str(), 1100, 750);
    _cTrkPhi->SetMargin(0.09, 0.03, 0.10, 0.17);
    _cTrkPhi->SetTicks(1, 1);
    gButtonsTrk = makeButtons();
  }
}

//-----------------------------------------------------------------------------
// remove the previous helix: the primitive lists only reference the objects,
// which are owned (and deleted) here; the buttons are kept
//-----------------------------------------------------------------------------
void PhiZSeedFinderDisplay::clear() {
  initGraphics();
  if (_showHelices) {
    _cXY  ->GetListOfPrimitives()->Clear("nodelete");
    if (_cPhiZ) _cPhiZ->GetListOfPrimitives()->Clear("nodelete");
    _cTrkPhi->GetListOfPrimitives()->Clear("nodelete");
  }
  for (auto o : _objects) delete o;
  _objects.clear();
}

//-----------------------------------------------------------------------------
// three lines of text at the top of the current canvas: event, line2, line3
//-----------------------------------------------------------------------------
void PhiZSeedFinderDisplay::drawInfo(double y0, const std::string& line2, const std::string& line3) {
  TLatex* t = keep(new TLatex());
  t->SetNDC();
  t->SetTextFont(42);
  t->SetTextSize(0.030);
  t->DrawLatex(0.02, y0       , Form("run %d  subRun %d  event %d", _run, _subrun, _event));
  t->DrawLatex(0.02, y0 - 0.045, line2.c_str());
  t->DrawLatex(0.02, y0 - 0.090, line3.c_str());
}

//-----------------------------------------------------------------------------
// XY view: helix circle, hits with error bars along (wireRes) and across
// (transRes) the wire, the same way the AgnosticHelixFinder display draws them
//-----------------------------------------------------------------------------
void PhiZSeedFinderDisplay::drawXY(const HelixSeed& helix, int index, int nhelices) {
  _cXY->cd();
  TH1F* frame = nullptr;
  {
    TDirectory::TContext noDir(nullptr);    // keep the frame out of the TFileService file
    frame = keep(new TH1F(Form("%s_frame", kNameXY), "", 100, -800., 800.));
  }
  frame->SetDirectory(nullptr);
  frame->SetMinimum(-800.);
  frame->SetMaximum( 800.);
  frame->GetXaxis()->SetTitle("X [mm]");
  frame->GetYaxis()->SetTitle("Y [mm]");
  frame->GetYaxis()->SetTitleOffset(1.6);
  frame->Draw("AXIS");

  for (double r : {kRin, kRout}) {
    TEllipse* e = keep(new TEllipse(0., 0., r, r));
    e->SetFillStyle(0);
    e->SetLineColor(kGray+1);
    e->SetLineStyle(2);
    e->Draw();
  }

  // short blue cross (+-50 mm) at the detector center (0, 0), same as plot_XVsY
  for (int dir = 0; dir < 2; dir++) {
    TLine* l = dir == 0 ? keep(new TLine(-50., 0., 50., 0.)) : keep(new TLine(0., -50., 0., 50.));
    l->SetLineColor(kBlue);
    l->Draw();
  }

  // other ComboHits of the time cluster (not used by this helix), grey
  if (_showCandidates && _chcol && helix.timeCluster().isNonnull()) {
    TGraph* gtc = keep(new TGraph());
    for (auto ih : helix.timeCluster()->_strawHitIdxs) {
      if (ih >= _chcol->size()) continue;
      const ComboHit& ch = _chcol->at(ih);
      bool used = false;
      for (const auto& hh : helix.hits()) {
        if (std::fabs(hh.pos().x() - ch.pos().x()) < 1e-3 && std::fabs(hh.pos().y() - ch.pos().y()) < 1e-3 &&
            std::fabs(hh.pos().z() - ch.pos().z()) < 1e-3) { used = true; break; }
      }
      if (! used) gtc->AddPoint(ch.pos().x(), ch.pos().y());
    }
    gtc->SetMarkerStyle(24);
    gtc->SetMarkerSize(0.6);
    gtc->SetMarkerColor(kGray+1);
    if (gtc->GetN() > 0) gtc->Draw("P");
  }

  const RobustHelix& rh = helix.helix();
  const double xc = rh.centerx();
  const double yc = rh.centery();
  TEllipse* circle = keep(new TEllipse(xc, yc, rh.radius(), rh.radius()));
  circle->SetFillStyle(0);
  circle->SetLineColor(kHelixColor);
  circle->SetLineWidth(2);
  circle->Draw();

  const ComboHitCollection& hits = helix.hits();
  TGraph* g = keep(new TGraph());
  int nsh = 0;
  for (size_t i = 0; i < hits.size(); i++) {
    const ComboHit& h = hits[i];
    const double x  = h.pos().x();
    const double y  = h.pos().y();
    const double ux = h.uDir().x();           // wire direction
    const double uy = h.uDir().y();
    const double sw = h.wireRes();
    const double st = h.transRes();
    TLine* lw = keep(new TLine(x - ux*sw, y - uy*sw, x + ux*sw, y + uy*sw));
    TLine* lt = keep(new TLine(x - uy*st, y + ux*st, x + uy*st, y - ux*st));
    for (TLine* l : {lw, lt}) { l->SetLineColor(kHitColor); l->Draw(); }
    g->AddPoint(x, y);
    nsh += h.nStrawHits();
  }
  g->SetMarkerStyle(20);
  g->SetMarkerSize(0.7);
  g->SetMarkerColor(kHitColor);
  if (g->GetN() > 0) g->Draw("P");

  drawInfo(0.955,
           Form(_showCandidates ? "TimeCluster (%s)   CANDIDATE %d / %d : %zu ComboHits (%d StrawHits)" : "TimeCluster (%s)   HELIX %d / %d : %zu ComboHits (%d StrawHits)", tcLabel(helix, _tccol).c_str(), index + 1, nhelices, hits.size(), nsh),
           Form("#chi^{2}_{XY}/dof = %.3f   R = %.0f  centre (%.0f, %.0f)  #lambda = %.0f   %s", rh.chi2dXY(), rh.radius(),
                rh.centerx(), rh.centery(), rh.lambda(), _curLabel.c_str()));
  gButtonsXY.draw();
}

//-----------------------------------------------------------------------------
// Phi-Z view: helix phi of the hits vs z, no fit line and no error bars
//-----------------------------------------------------------------------------
void PhiZSeedFinderDisplay::drawPhiZ(const HelixSeed& helix, int index, int nhelices) {
  _cPhiZ->cd();
  const ComboHitCollection& hits = helix.hits();
  double ymin = 1e9, ymax = -1e9;
  int nsh = 0;
  TGraph* g = keep(new TGraph());
  for (size_t i = 0; i < hits.size(); i++) {
    const double phi = hits[i].helixPhi();
    g->AddPoint(hits[i].pos().z(), phi);
    ymin = std::min(ymin, phi);
    ymax = std::max(ymax, phi);
    nsh += hits[i].nStrawHits();
  }
  if (ymin > ymax) { ymin = -M_PI; ymax = M_PI; }
  const double margin = std::max(0.5, 0.15*(ymax - ymin));

  TH1F* frame = nullptr;
  {
    TDirectory::TContext noDir(nullptr);    // keep the frame out of the TFileService file
    frame = keep(new TH1F(Form("%s_frame", kNamePhiZ), "", 100, kZmin, kZmax));
  }
  frame->SetDirectory(nullptr);
  frame->SetMinimum(ymin - margin);
  frame->SetMaximum(ymax + margin);
  frame->GetXaxis()->SetTitle("Z [mm]");
  frame->GetYaxis()->SetTitle("helix #phi [rad]");
  frame->GetYaxis()->SetTitleOffset(1.0);
  frame->Draw("AXIS");

  for (double z : kStationZ) {              // tracker stations
    TLine* l = keep(new TLine(z, ymin - margin, z, ymax + margin));
    l->SetLineColor(kGray);
    l->SetLineStyle(3);
    l->Draw();
  }

  g->SetMarkerStyle(20);
  g->SetMarkerSize(0.9);
  g->SetMarkerColor(kHitColor);
  if (g->GetN() > 0) g->Draw("P");

  drawInfo(0.955,
           Form(_showCandidates ? "TimeCluster (%s)   CANDIDATE %d / %d : %zu ComboHits (%d StrawHits)" : "TimeCluster (%s)   HELIX %d / %d : %zu ComboHits (%d StrawHits)", tcLabel(helix, _tccol).c_str(), index + 1, nhelices, hits.size(), nsh),
           Form("#chi^{2}_{Z#phi}/dof = %.3f   %s", helix.helix().chi2dZPhi(), _curLabel.c_str()));
  gButtonsPhiZ.draw();
}

//-----------------------------------------------------------------------------
// Tracker phi view: original azimuth of the ComboHits in the tracker frame
// (the tracker center is at x = y = 0), not the phi wrt the helix center
//-----------------------------------------------------------------------------
void PhiZSeedFinderDisplay::drawTrackerPhi(const HelixSeed& helix, int index, int nhelices) {
  _cTrkPhi->cd();
  const ComboHitCollection& hits = helix.hits();
  TGraph* g = keep(new TGraph());
  int nsh = 0;
  for (size_t i = 0; i < hits.size(); i++) {
    g->AddPoint(hits[i].pos().z(), hits[i].pos().phi());
    nsh += hits[i].nStrawHits();
  }

  TH1F* frame = nullptr;
  {
    TDirectory::TContext noDir(nullptr);    // keep the frame out of the TFileService file
    frame = keep(new TH1F(Form("%s_frame", kNameTrk), "", 100, kZmin, kZmax));
  }
  frame->SetDirectory(nullptr);
  frame->SetMinimum(-M_PI - 0.3);
  frame->SetMaximum( M_PI + 0.3);
  frame->GetXaxis()->SetTitle("Z [mm]");
  frame->GetYaxis()->SetTitle("Tracker #phi [rad]");
  frame->GetYaxis()->SetTitleOffset(1.0);
  frame->Draw("AXIS");

  for (double z : kStationZ) {              // tracker stations
    TLine* l = keep(new TLine(z, -M_PI - 0.3, z, M_PI + 0.3));
    l->SetLineColor(kGray);
    l->SetLineStyle(3);
    l->Draw();
  }
  for (double y : {-M_PI, M_PI}) {          // phi = -pi, +pi
    TLine* l = keep(new TLine(kZmin, y, kZmax, y));
    l->SetLineColor(kGray+1);
    l->SetLineStyle(2);
    l->Draw();
  }

  g->SetMarkerStyle(20);
  g->SetMarkerSize(0.9);
  g->SetMarkerColor(kHitColor);
  if (g->GetN() > 0) g->Draw("P");

  drawInfo(0.955,
           Form(_showCandidates ? "TimeCluster (%s)   CANDIDATE %d / %d : %zu ComboHits (%d StrawHits)" : "TimeCluster (%s)   HELIX %d / %d : %zu ComboHits (%d StrawHits)", tcLabel(helix, _tccol).c_str(), index + 1, nhelices, hits.size(), nsh),
           _curLabel.c_str());
  gButtonsTrk.draw();
}

//-----------------------------------------------------------------------------
int PhiZSeedFinderDisplay::wait(int index) {
  if (_showHelices) for (TCanvas* c : {_cXY, _cPhiZ, _cTrkPhi}) { if (c) { c->Modified(); c->Update(); } }
  if ((! _saveDir.empty()) && (index >= 0) && _showHelices) {
    _cXY  ->SaveAs(Form("%s/phiz_display_%d_%d_%06d_%s%02d_XY.png", _saveDir.c_str(), _run, _subrun, _event, _showCandidates ? "cand" : "helix", index));
    if (_cPhiZ) _cPhiZ->SaveAs(Form("%s/phiz_display_%d_%d_%06d_%s%02d_PhiZ.png", _saveDir.c_str(), _run, _subrun, _event, _showCandidates ? "cand" : "helix", index));
    _cTrkPhi->SaveAs(Form("%s/phiz_display_%d_%d_%06d_%s%02d_TrackerPhi.png", _saveDir.c_str(), _run, _subrun, _event, _showCandidates ? "cand" : "helix", index));
  }
  if (! _interactive) return kActNext;

  std::cout << "PhiZSeedFinderDisplay: click [Prev] / [Next] / [Skip event] / [Display off],"
            << " or type \".q\" at the ROOT prompt to continue" << std::endl;
  int action = kActNext;
  while (true) {
    gEnv->SetValue(kActionKey, kActNext);
    _application->Run(kTRUE);
    action = gEnv->GetValue(kActionKey, kActNext);
    if (action < kActStepBase) break;
    if (action >= kActHistBase) {
      // a history window button: redraw only that window
      const int nroot = _hist.size();
      const int b     = action - kActHistBase;
      if (nroot > 0) {
        if (b == 0 || b == 1) {
          _histCurrent = (_histCurrent + (b == 0 ? -1 : 1) + nroot) % nroot;
          _histPage    = 0;
        }
        else {
          const int npage = std::max(1, (int) ((_hist[_histCurrent].chain.size() + kHistCols*kHistRows - 1)/(kHistCols*kHistRows)));
          _histPage = (_histPage + (b == 2 ? -1 : 1) + npage) % npage;
        }
      }
      drawHistory();
      continue;
    }
    // a step window button: redraw only that window, the helices are not touched
    const int k = (action - kActStepBase) / 4;
    if (k >= 0 && k < (int) _stepViews.size()) {
      moveStep(k, (action - kActStepBase) % 4);
      drawStep(k);
    }
  }
  std::cout << std::endl;
  if      (action == kActSkipEvent) _skipEvent = true;
  else if (action == kActOff) {
    _enabled = false;
    std::cout << "PhiZSeedFinderDisplay: display switched off for the rest of the job" << std::endl;
  }
  return action;
}

//-----------------------------------------------------------------------------
void PhiZSeedFinderDisplay::showEvent(int run, int subrun, int event,
                                      const std::vector<const HelixSeed*>& helices,
                                      const std::vector<PhiZSeedFinderTypes::PhiZStepSnapshot>& steps,
                                      const ComboHitCollection* chcol, const TimeClusterCollection* tccol) {
  _run       = run;
  _subrun    = subrun;
  _event     = event;
  _skipEvent = false;
  _steps     = &steps;
  _chcol     = chcol;
  _tccol     = tccol;
  if (! _enabled) return;
  if (_showSteps) {
    initStepViews();
    for (int k = 0; k < (int) _stepViews.size(); k++) {
      if (! _stepViews[k].selected) continue;
      if (_interactive) drawStep(k);
    }
    if (! _saveDir.empty()) saveSteps();
  }
  if (_showHistory) {
    buildHistory();
    if (_interactive) drawHistory();
    if (! _saveDir.empty()) saveHistory();
  }
  const std::vector<const HelixSeed*>& hlist = _showCandidates ? _candidates : helices;
  const int n = hlist.size();
  if ((n == 0) || (! _showHelices)) {
    // no helix (or no helix windows): stop anyway, so that the empty helix
    // windows ("no helix found") and the step windows of this event can be looked at
    if (! (_showHelices || _showSteps || _showHistory)) return;
    if (! _interactive && ! (_showHelices && n == 0 && ! _saveDir.empty())) return;
    clear();
    if (_showHelices) {
      drawNoHelix();
      if (! _saveDir.empty()) {
        for (TCanvas* c : {_cXY, _cPhiZ, _cTrkPhi}) { if (c) { c->Modified(); c->Update(); } }
        _cXY  ->SaveAs(Form("%s/phiz_display_%d_%d_%06d_nohelix_XY.png"  , _saveDir.c_str(), _run, _subrun, _event));
        if (_cPhiZ) _cPhiZ->SaveAs(Form("%s/phiz_display_%d_%d_%06d_nohelix_PhiZ.png", _saveDir.c_str(), _run, _subrun, _event));
        _cTrkPhi->SaveAs(Form("%s/phiz_display_%d_%d_%06d_nohelix_TrackerPhi.png", _saveDir.c_str(), _run, _subrun, _event));
      }
    }
    wait(-1);
    return;
  }
  int i = 0;
  while (i < n && active()) {
    clear();
    _curLabel = (_showCandidates && i < (int) _candLabels.size()) ? _candLabels[i] : std::string();
    drawXY  (*hlist[i], i, n);
    if (! _trackerOnly) drawPhiZ(*hlist[i], i, n);
    drawTrackerPhi(*hlist[i], i, n);
    const int action = wait(i);
    if (action == kActPrev) i = std::max(0, i - 1);   // [Prev] at the first helix redraws it
    else                    i++;
  }
}


//-----------------------------------------------------------------------------
// empty helix windows of an event without output helix (the step windows can still be used)
//-----------------------------------------------------------------------------
void PhiZSeedFinderDisplay::drawNoHelix() {
  for (TCanvas* c : {_cXY, _cPhiZ, _cTrkPhi}) {
    if (! c) continue;
    c->cd();
    TLatex* t = keep(new TLatex());
    t->SetNDC();
    t->SetTextFont(42);
    t->SetTextSize(0.035);
    t->DrawLatex(0.02, 0.955, Form("run %d  subRun %d  event %d", _run, _subrun, _event));
    t->SetTextSize(0.045);
    t->DrawLatex(0.30, 0.50 , _showCandidates ? "no helix candidate found" : "no helix found");
    Buttons& b = (c == _cXY) ? gButtonsXY : ((c == _cPhiZ) ? gButtonsPhiZ : gButtonsTrk);
    b.draw();
  }
}

//-----------------------------------------------------------------------------
// sort the step pictures of the event into the step windows
//-----------------------------------------------------------------------------
// step name without the "p2_" prefix of the second pass (secondPassNStations), and the pass
static std::string baseStepName(const std::string& s) { return (s.rfind("p2_", 0) == 0) ? s.substr(3) : s; }
static int         stepPass    (const std::string& s) { return (s.rfind("p2_", 0) == 0) ? 1 : 0; }

void PhiZSeedFinderDisplay::initStepViews() {
  for (auto& v : _stepViews) { v.snaps.clear(); v.items.clear(); v.current = 0; }
  if (! _steps) return;
  for (int i = 0; i < (int) _steps->size(); i++) {
    const std::string name = baseStepName((*_steps)[i].step);   // second pass pictures go to the same window
    if ((*_steps)[i].segments.empty()) continue;      // nothing to show
    for (auto& v : _stepViews) {
      if (v.name != name) continue;
      for (int is = 0; is < (int) (*_steps)[i].segments.size(); is++) v.items.push_back({(int) v.snaps.size(), is});
      v.snaps.push_back(i);
      break;
    }
  }
}

//-----------------------------------------------------------------------------
// step window k: button 0/1 previous / next segment, 2/3 first segment of the
// previous / next picture (cyclic)
//-----------------------------------------------------------------------------
void PhiZSeedFinderDisplay::moveStep(int k, int button) {
  StepView& v = _stepViews[k];
  const int n = v.items.size();
  if (n == 0) return;
  if (button == 0 || button == 1) {
    v.current = (v.current + (button == 0 ? -1 : 1) + n) % n;
    return;
  }
  const int np  = v.snaps.size();
  const int pic = (v.items[v.current].first + (button == 2 ? -1 : 1) + np) % np;
  for (int i = 0; i < n; i++) if (v.items[i].first == pic) { v.current = i; break; }
}

//-----------------------------------------------------------------------------
// tracker phi vs z of the current picture of step window k: hits of the time
// cluster in grey, the segments after the step in colour
//-----------------------------------------------------------------------------
void PhiZSeedFinderDisplay::drawStep(int k) {
  StepView& v = _stepViews[k];
  if (! canvasAlive(v.canvas)) {
    v.canvas = new TCanvas(Form("PhiZSeedFinderDisplayStep_%s", v.name.c_str()),
                           Form("PhiZSeedFinder step : %s", v.name.c_str()), 1000, 680);
    v.canvas->SetMargin(0.08, 0.03, 0.10, 0.19);
    v.canvas->SetTicks(1, 1);
    const char* label[4] = { "Prev seg", "Next seg", "Prev pic", "Next pic" };
    const double x1[6]   = { 0.40, 0.50, 0.60, 0.70, 0.80, 0.90 };
    for (int b = 0; b < 4; b++) {
      v.buttons[b] = new TButton(label[b], Form("gEnv->SetValue(\"%s\",%d); gApplication->Terminate(0);", kActionKey,
                                                kActStepBase + 4*k + b),
                                 x1[b], 0.935, x1[b] + 0.095, 0.99);
      v.buttons[b]->SetFillColor(b < 2 ? kCyan-9 : kSpring-9);
      v.buttons[b]->SetTextSize(0.40);
    }
    v.buttons[4] = makeEventButton(false, x1[4], 0.935, x1[4] + 0.095, 0.99, 0.40);
    v.buttons[5] = makeEventButton(true , x1[5], 0.935, x1[5] + 0.095, 0.99, 0.40);
  }
  v.canvas->cd();
  v.canvas->GetListOfPrimitives()->Clear("nodelete");
  for (auto o : v.objects) delete o;
  v.objects.clear();
  auto own = [&](TObject* o) { v.objects.push_back(o); return o; };

  TH1F* frame = nullptr;
  {
    TDirectory::TContext noDir(nullptr);    // keep the frame out of the TFileService file
    frame = (TH1F*) own(new TH1F(Form("PhiZSeedFinderDisplayStep_%s_frame", v.name.c_str()), "", 100, kZmin, kZmax));
  }
  frame->SetDirectory(nullptr);
  frame->SetStats(kFALSE);
  frame->SetMinimum(-M_PI - 0.3);
  frame->SetMaximum( M_PI + 0.3);
  frame->GetXaxis()->SetTitle("Z [mm]");
  frame->GetYaxis()->SetTitle("Tracker #phi [rad]");
  frame->GetYaxis()->SetTitleOffset(0.9);
  frame->Draw("AXIS");
  for (double z : kStationZ) {
    TLine* l = (TLine*) own(new TLine(z, -M_PI - 0.3, z, M_PI + 0.3));
    l->SetLineColor(kGray);
    l->SetLineStyle(3);
    l->Draw();
  }
  for (double y : {-M_PI, M_PI}) {
    TLine* l = (TLine*) own(new TLine(kZmin, y, kZmax, y));
    l->SetLineColor(kGray+1);
    l->SetLineStyle(2);
    l->Draw();
  }

  TLatex* t = (TLatex*) own(new TLatex());
  t->SetNDC();
  t->SetTextFont(42);
  t->SetTextSize(0.030);
  t->DrawLatex(0.02, 0.955, Form("run %d  subRun %d  event %d", _run, _subrun, _event));
  t->DrawLatex(0.02, 0.910, kSteps[k].title);

  const int nsnap = v.snaps.size();
  if (v.items.empty() || ! _chcol) {
    t->SetTextSize(0.045);
    t->DrawLatex(0.35, 0.50, "no segments found");
  }
  else {
    const int   pic  = v.items[v.current].first;
    const int   is   = v.items[v.current].second;
    const auto& snap = (*_steps)[v.snaps[pic]];
    std::string where;
    if      (snap.pass      >= 0) where = Form("merge pass %d", snap.pass);
    else if (snap.iteration >= 0) where = Form("iteration n = %d (stations %d, %d, %d)", snap.iteration,
                                               snap.iteration, snap.iteration-1, snap.iteration-2);
    else                          where = "after the station loop";
    t->DrawLatex(0.02, 0.865, Form("TimeCluster (%d/%zu)  |  %s  |  picture %d / %d of this step  |  segment %d / %zu : %zu hits",
                                   snap.tc + 1, _tccol ? _tccol->size() : 0, where.c_str(), pic + 1, nsnap, is, snap.segments.size(),
                                   snap.segments[is].size()));
    // all hits of the time cluster, grey
    if (_tccol && snap.tc >= 0 && snap.tc < (int) _tccol->size()) {
      TGraph* g = (TGraph*) own(new TGraph());
      for (auto ih : _tccol->at(snap.tc)._strawHitIdxs) {
        if (ih >= _chcol->size()) continue;
        const ComboHit& h = _chcol->at(ih);
        g->AddPoint(h.pos().z(), h.pos().phi());
      }
      g->SetMarkerStyle(24);
      g->SetMarkerSize(0.8);
      g->SetMarkerColor(kGray+1);
      if (g->GetN() > 0) g->Draw("P");
    }
    // the current segment only
    TGraph* g = (TGraph*) own(new TGraph());
    for (int ih : snap.segments[is]) {
      if (ih < 0 || ih >= (int) _chcol->size()) continue;
      const ComboHit& h = _chcol->at(ih);
      g->AddPoint(h.pos().z(), h.pos().phi());
    }
    g->SetMarkerStyle(20);
    g->SetMarkerSize(1.2);
    g->SetMarkerColor(kRed);
    if (g->GetN() > 0) g->Draw("P");
  }
  for (TButton* x : v.buttons) x->Draw();
  v.canvas->Modified();
  v.canvas->Update();
}

//-----------------------------------------------------------------------------
// save every picture of every step window of the event as PNG
//-----------------------------------------------------------------------------
void PhiZSeedFinderDisplay::saveSteps() {
  for (int k = 0; k < (int) _stepViews.size(); k++) {
    StepView& v = _stepViews[k];
    if (! v.selected) continue;
    if (v.items.empty()) {                    // "no segments found"
      drawStep(k);
      v.canvas->SaveAs(Form("%s/phiz_step_%d_%d_%06d_%02d_%s_none.png", _saveDir.c_str(), _run, _subrun, _event,
                            k, v.name.c_str()));
    }
    for (int i = 0; i < (int) v.items.size(); i++) {
      v.current = i;
      drawStep(k);
      v.canvas->SaveAs(Form("%s/phiz_step_%d_%d_%06d_%02d_%s_%03d_seg%02d.png", _saveDir.c_str(), _run, _subrun, _event,
                            k, v.name.c_str(), v.items[i].first, v.items[i].second));
    }
    v.current = 0;
    if (_interactive) drawStep(k);
  }
}


//-----------------------------------------------------------------------------
// follow every segment of the final step of each time cluster back through the
// steps (see PhiZSeedFinderDisplay.hh)
//-----------------------------------------------------------------------------
void PhiZSeedFinderDisplay::buildHistory() {
  _hist.clear();
  _histCurrent = 0;
  _histPage    = 0;
  if (! _steps) return;
  std::map<std::pair<int, int>, std::vector<int>> byTc;   // pictures of each (time cluster, pass), in time order
  for (int i = 0; i < (int) _steps->size(); i++) byTc[{(*_steps)[i].tc, stepPass((*_steps)[i].step)}].push_back(i);
  for (const auto& kv : byTc) {
    const std::vector<int>& idx = kv.second;
    int fin = -1;
    for (int j = (int) idx.size() - 1; j >= 0; j--) if (baseStepName((*_steps)[idx[j]].step) == "final") { fin = j; break; }
    if (fin < 0) continue;
    const auto& fs = (*_steps)[idx[fin]];
    for (int s = 0; s < (int) fs.segments.size(); s++) {
      // backward: in each earlier picture take the segment sharing most hits
      std::vector<std::pair<int, int>> back;
      back.push_back({idx[fin], s});
      std::set<int> cur(fs.segments[s].begin(), fs.segments[s].end());
      for (int j = fin - 1; j >= 0; j--) {
        const auto& sn = (*_steps)[idx[j]];
        int best = -1, nbest = 0;
        for (int k = 0; k < (int) sn.segments.size(); k++) {
          int c = 0;
          for (int h : sn.segments[k]) if (cur.count(h)) c++;
          const int nmin = std::min(cur.size(), sn.segments[k].size());
          if (c >= 2 && 2*c >= nmin && c > nbest) { best = k; nbest = c; }
        }
        if (best >= 0) {
          back.push_back({idx[j], best});
          cur = std::set<int>(sn.segments[best].begin(), sn.segments[best].end());
        }
      }
      std::reverse(back.begin(), back.end());
      // forward: keep the steps in which the segment changed, and the last one
      HistRoot r;
      r.tc        = kv.first.first;
      r.finalSeg  = s;
      r.nFinalSeg = fs.segments.size();
      r.pass      = kv.first.second;
      std::set<int> prev;
      int unchanged = 0;
      for (int k = 0; k < (int) back.size(); k++) {
        const auto& seg = (*_steps)[back[k].first].segments[back[k].second];
        std::set<int> h(seg.begin(), seg.end());
        const bool last = (k == (int) back.size() - 1);
        if (k > 0 && h == prev && ! last) { unchanged++; continue; }
        HistEntry e;
        e.snap             = back[k].first;
        e.seg              = back[k].second;
        e.nUnchangedBefore = unchanged;
        e.prevHits         = prev;
        r.chain.push_back(e);
        prev      = h;
        unchanged = 0;
      }
      _hist.push_back(r);
    }
  }
}

//-----------------------------------------------------------------------------
// one pad per step of the followed segment: kept hits blue, added red, removed black
//-----------------------------------------------------------------------------
void PhiZSeedFinderDisplay::drawHistory() {
  if (! canvasAlive(_cHist)) {
    _cHist = new TCanvas("PhiZSeedFinderDisplayHistory", "PhiZSeedFinder : segment history", 1500, 950);
    _histButtons.clear();
    const char* label[4] = { "Prev seg", "Next seg", "Prev page", "Next page" };
    for (int b = 0; b < 4; b++) {
      TButton* bt = new TButton(label[b], Form("gEnv->SetValue(\"%s\",%d); gApplication->Terminate(0);", kActionKey, kActHistBase + b),
                                0.40 + 0.10*b, 0.955, 0.495 + 0.10*b, 0.995);
      bt->SetFillColor(b < 2 ? kOrange-9 : kSpring-9);
      bt->SetTextSize(0.45);
      _histButtons.push_back(bt);
    }
    _histButtons.push_back(makeEventButton(false, 0.80, 0.955, 0.895, 0.995, 0.45));
    _histButtons.push_back(makeEventButton(true , 0.90, 0.955, 0.995, 0.995, 0.45));
  }
  _cHist->cd();
  _cHist->GetListOfPrimitives()->Clear("nodelete");
  for (auto o : _histObjects) delete o;
  _histObjects.clear();
  auto own = [&](TObject* o) { _histObjects.push_back(o); return o; };

  TLatex* t = (TLatex*) own(new TLatex());
  t->SetNDC();
  t->SetTextFont(42);
  t->SetTextSize(0.020);
  t->DrawLatex(0.01, 0.975, Form("run %d  subRun %d  event %d   -   segment history", _run, _subrun, _event));
  if (_hist.empty() || ! _chcol) {
    t->SetTextSize(0.035);
    t->DrawLatex(0.40, 0.50, "no segments found");
  }
  else {
    const HistRoot& r = _hist[_histCurrent];
    const int perPage = kHistCols*kHistRows;
    const int npage   = std::max(1, (int) ((r.chain.size() + perPage - 1)/perPage));
    const auto& fin   = (*_steps)[r.chain.back().snap].segments[r.chain.back().seg];
    t->DrawLatex(0.01, 0.950, Form("TimeCluster (%d/%zu)%s : final segment %d / %d (%zu hits)  |  followed segment %d / %zu of the event  |  "
                                   "%zu steps with a change  |  page %d / %d",
                                   r.tc + 1, _tccol ? _tccol->size() : 0, r.pass ? " pass 2" : "", r.finalSeg, r.nFinalSeg, fin.size(), _histCurrent + 1, _hist.size(),
                                   r.chain.size(), _histPage + 1, npage));
    TLatex* tl = (TLatex*) own(new TLatex());
    tl->SetNDC();
    tl->SetTextFont(42);
    tl->SetTextSize(0.020);
    tl->SetTextColor(kBlue);  tl->DrawLatex(0.01 , 0.925, "#bullet kept");
    tl->SetTextColor(kRed);   tl->DrawLatex(0.065, 0.925, "#bullet added in this step");
    tl->SetTextColor(kBlack); tl->DrawLatex(0.175, 0.925, "#times removed in this step");
    tl->SetTextColor(kGray+1);tl->DrawLatex(0.295, 0.925, "#circ hits of the time cluster");
    // grid filling the window: as few rows and columns as the pads of this page need
    const int npad = std::min(perPage, (int) r.chain.size() - _histPage*perPage);
    int ncol = 1, nrow = 1;
    while (ncol*nrow < npad) {
      if (ncol <= nrow && ncol < kHistCols) ncol++;
      else                                  nrow++;
    }
    const double w = 0.99/ncol, hgt = 0.91/nrow;
    for (int ip = 0; ip < npad; ip++) {
      const int ie = _histPage*perPage + ip;
      const HistEntry& e = r.chain[ie];
      const auto& snap   = (*_steps)[e.snap];
      const auto& seg    = snap.segments[e.seg];
      const int col = ip % ncol, row = ip / ncol;
      const double x1 = 0.005 + col*w  , x2 = x1 + w;
      const double y2 = 0.915 - row*hgt, y1 = y2 - hgt;
      _cHist->cd();
      TPad* pad = (TPad*) own(new TPad(Form("PhiZSeedFinderDisplayHistory_pad%d", ip), "", x1, y1, x2, y2));
      pad->SetMargin(0.13, 0.03, 0.12, 0.17);
      pad->Draw();
      pad->cd();
      TH1F* frame = nullptr;
      {
        TDirectory::TContext noDir(nullptr);
        frame = (TH1F*) own(new TH1F(Form("PhiZSeedFinderDisplayHistory_frame%d", ip), "", 100, kZmin, kZmax));
      }
      frame->SetDirectory(nullptr);
      frame->SetStats(kFALSE);
      frame->SetMinimum(-M_PI - 0.3);
      frame->SetMaximum( M_PI + 0.3);
      frame->GetXaxis()->SetTitle("Z [mm]");
      frame->GetYaxis()->SetTitle("Tracker #phi [rad]");
      for (TAxis* a : {frame->GetXaxis(), frame->GetYaxis()}) { a->SetTitleSize(0.055); a->SetLabelSize(0.05); }
      frame->GetYaxis()->SetTitleOffset(1.1);
      frame->Draw("AXIS");
      // hits of the time cluster, grey
      if (_tccol && snap.tc >= 0 && snap.tc < (int) _tccol->size()) {
        TGraph* g = (TGraph*) own(new TGraph());
        for (auto ih : _tccol->at(snap.tc)._strawHitIdxs) {
          if (ih >= _chcol->size()) continue;
          g->AddPoint(_chcol->at(ih).pos().z(), _chcol->at(ih).pos().phi());
        }
        g->SetMarkerStyle(24);
        g->SetMarkerSize(0.5);
        g->SetMarkerColor(kGray);
        if (g->GetN() > 0) g->Draw("P");
      }
      std::set<int> now(seg.begin(), seg.end());
      TGraph* gKeep = (TGraph*) own(new TGraph());
      TGraph* gAdd  = (TGraph*) own(new TGraph());
      TGraph* gRem  = (TGraph*) own(new TGraph());
      int nadd = 0, nrem = 0;
      for (int ih : now) {
        if (ih < 0 || ih >= (int) _chcol->size()) continue;
        const ComboHit& h = _chcol->at(ih);
        if (ie == 0 || e.prevHits.count(ih)) gKeep->AddPoint(h.pos().z(), h.pos().phi());
        else                               { gAdd->AddPoint(h.pos().z(), h.pos().phi()); nadd++; }
      }
      for (int ih : e.prevHits) {
        if (now.count(ih) || ih < 0 || ih >= (int) _chcol->size()) continue;
        gRem->AddPoint(_chcol->at(ih).pos().z(), _chcol->at(ih).pos().phi());
        nrem++;
      }
      gKeep->SetMarkerStyle(20); gKeep->SetMarkerSize(0.8); gKeep->SetMarkerColor(kBlue);
      gAdd ->SetMarkerStyle(20); gAdd ->SetMarkerSize(0.9); gAdd ->SetMarkerColor(kRed);
      gRem ->SetMarkerStyle(5 ); gRem ->SetMarkerSize(1.2); gRem ->SetMarkerColor(kBlack);
      for (TGraph* g : {gKeep, gAdd, gRem}) if (g->GetN() > 0) g->Draw("P");
      std::string where;
      if      (snap.pass      >= 0) where = Form("pass %d", snap.pass);
      else if (snap.iteration >= 0) where = Form("n = %d", snap.iteration);
      TLatex* pt = (TLatex*) own(new TLatex());
      pt->SetNDC();
      pt->SetTextFont(42);
      pt->SetTextSize(0.060);
      pt->DrawLatex(0.13, 0.92, Form("%d. %s %s", ie + 1, snap.step.c_str(), where.c_str()));
      if (ie == 0) pt->DrawLatex(0.13, 0.85, Form("start : %zu hits", now.size()));
      else         pt->DrawLatex(0.13, 0.85, Form("+%d  -%d  #rightarrow %zu hits%s", nadd, nrem, now.size(),
                                                  e.nUnchangedBefore > 0 ? Form("  (unchanged: %d)", e.nUnchangedBefore) : ""));
    }
  }
  _cHist->cd();
  for (TButton* b : _histButtons) b->Draw();
  _cHist->Modified();
  _cHist->Update();
}

//-----------------------------------------------------------------------------
// save every page of every followed segment of the event as PNG
//-----------------------------------------------------------------------------
void PhiZSeedFinderDisplay::saveHistory() {
  const int perPage = kHistCols*kHistRows;
  if (_hist.empty()) {                        // "no segments found"
    drawHistory();
    _cHist->SaveAs(Form("%s/phiz_history_%d_%d_%06d_none.png", _saveDir.c_str(), _run, _subrun, _event));
  }
  for (int r = 0; r < (int) _hist.size(); r++) {
    _histCurrent = r;
    const int npage = std::max(1, (int) ((_hist[r].chain.size() + perPage - 1)/perPage));
    for (int p = 0; p < npage; p++) {
      _histPage = p;
      drawHistory();
      _cHist->SaveAs(Form("%s/phiz_history_%d_%d_%06d_tc%02d%s_seg%02d_page%d.png", _saveDir.c_str(), _run, _subrun, _event,
                          _hist[r].tc, _hist[r].pass ? "_p2" : "", _hist[r].finalSeg, p));
    }
  }
  _histCurrent = 0;
  _histPage    = 0;
  if (_interactive) drawHistory();
}

}
