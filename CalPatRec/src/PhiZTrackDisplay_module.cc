//-----------------------------------------------------------------------------
// Interactive XY display of the KinKal tracks (KalSeeds) fitted from the
// PhiZSeedFinder helices, one track at a time
//
// Companion of PhiZSeedFinderDisplay: the tracks are made by a later module
// (KKDmuPar) and cannot be shown by PhiZSeedFinder itself. Shown when display
// is 1 and "track" is in displaySteps (the same parameters as PhiZSeedFinder,
// see pbar2m/datasets/kitagawa/s5_reco_pbar_PhiZSeed_display.fcl).
//
// One XY window per track:
//   - track circle at t0 (center cx, cy, radius R), computed from the fitted
//     particle state (position, momentum, charge) and the nominal field of the
//     t0 segment (KinKal trajectory classes are not linked in CalPatRec),
//   - straw hits of the track with their error bars along (wireRes) and across
//     (transRes) the wire: active hits red, inactive hits grey (open),
//   - track parameters (fit status, chi2/ndof, fit consistency, helix
//     parameters at t0: R, lambda = dz/dphi, center, distance of closest
//     approach to the axis |Rcent - R|, charge; momentum px, py, pz, |p|, pT,
//     tan(dip)) and the MC
//     particle making most active hits of the track (SimID1, PDG1) with its
//     momentum at its first straw hit of the track.
// An event without track shows an empty window with "no track found".
// Buttons:
//   [Prev]        previous track of the event (stays at the first one)
//   [Next]        next track / event (or ".q" at the ROOT prompt)
//   [Skip event]  no more tracks of this event
//   [Display off] no more stops of this display until the end of the job
// Without an X display the pictures are saved to saveDir (if not empty) and
// the job does not stop.
//-----------------------------------------------------------------------------
#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"

#include "Offline/MCDataProducts/inc/StrawDigiMC.hh"
#include "Offline/RecoDataProducts/inc/StrawHit.hh"
#include "Offline/GlobalConstantsService/inc/GlobalConstantsHandle.hh"
#include "Offline/GlobalConstantsService/inc/ParticleDataList.hh"
#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/KalSeed.hh"
#include "Offline/RecoDataProducts/inc/TrkFitFlag.hh"

#include "TApplication.h"
#include "TButton.h"
#include "TCanvas.h"
#include "TDirectory.h"
#include "TEllipse.h"
#include "TEnv.h"
#include "TGraph.h"
#include "TH1F.h"
#include "TLatex.h"
#include "TLine.h"
#include "TList.h"
#include "TROOT.h"
#include "TRint.h"
#include "TStyle.h"
#include "TSystem.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <map>
#include <limits>
#include <string>
#include <vector>

namespace {
  const double kRin  = 360.;   // inner circle [mm], same as the PhiZSeedFinder XY view
  const double kRout = 680.;   // outer circle [mm]
  const char   kName[] = "PhiZTrackDisplayXY";

  // gEnv key used by the buttons to tell the display what to do after "continue"
  const char kActionKey[] = "PhiZTrackDisplay.Action";
  enum { kActNext = 0, kActSkipEvent = 1, kActOff = 2, kActPrev = 3 };

  bool canvasAlive(TCanvas* c) {
    return c && gROOT->GetListOfCanvases()->FindObject(c);
  }

  std::string pdgName(int pdg) {
    switch (pdg) {
    case    11: return "e^{-}";
    case   -11: return "e^{+}";
    case    13: return "#mu^{-}";
    case   -13: return "#mu^{+}";
    case   211: return "#pi^{+}";
    case  -211: return "#pi^{-}";
    case   321: return "K^{+}";
    case  -321: return "K^{-}";
    case  2212: return "p";
    case -2212: return "#bar{p}";
    }
    return std::to_string(pdg);
  }
}

namespace mu2e {

  class PhiZTrackDisplay : public art::EDAnalyzer {
  public:
    struct Config {
      using Name    = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::Atom<int>                display        {Name("display"       ), Comment("1: display on (with \"track\" in displaySteps)"), 0};
      fhicl::Sequence<std::string>    displaySteps   {Name("displaySteps"  ), Comment("windows of the PhiZSeedFinder display; the tracks are shown with \"track\""), std::vector<std::string>()};
      fhicl::Atom<std::string>        displaySaveDir {Name("displaySaveDir"), Comment("if not empty: also save each picture as PNG there"), ""};
      fhicl::Atom<art::InputTag>      kalSeedCollTag {Name("kalSeedCollTag"), Comment("KalSeed collection"), art::InputTag("KKDmuPar")};
      fhicl::Atom<art::InputTag>      chCollTag      {Name("chCollTag"     ), Comment("straw-level ComboHits the KalSeed hit indices point to"), art::InputTag("makeSH")};
      fhicl::Atom<art::InputTag>      sdmcCollTag    {Name("sdmcCollTag"   ), Comment("StrawDigiMC collection (empty: no MC)"), art::InputTag("compressDigiMCs")};
      fhicl::Atom<art::InputTag> simpCollTag {Name("simpCollTag"), Comment("MC SimParticles"), art::InputTag("compressDigiMCs")};
      fhicl::Atom<art::InputTag> shCollTag {Name("shCollTag"), Comment("StrawHits for the MC selection"), art::InputTag("makeSH")};
      fhicl::Atom<int> minNStrawHits {Name("minNStrawHits"), Comment("MC minimum straw hits"), 20};
      fhicl::Atom<double> minMomentum {Name("minMomentum"), Comment("MC minimum start momentum [MeV/c]"), 80.};
      fhicl::Atom<double> bField {Name("bField"), Comment("Nominal field for MC circles [T]"), 1.};
      fhicl::Atom<std::string> label {Name("label"), Comment("Algorithm label"), "PhiZSeedFinder"};
    };
    using Parameters = art::EDAnalyzer::Table<Config>;

    explicit PhiZTrackDisplay(const Parameters& conf);
    ~PhiZTrackDisplay();

    void analyze(const art::Event& event) override;

  private:
    struct Simp_t {
      int                id;          // SimID
      int                parent;      // index of the parent in the list, -1 if not found
      int                pdg;
      int                nhits;       // N(straw hits), as in InitSimpBlock
      const SimParticle* sim;
    };

    void selectParticles(std::vector<Simp_t>& simps, std::vector<const Simp_t*>& selected) const;
    void readMcCircles(const art::Event& event);
    void drawMcCircles();
    struct McCircle { int id, pdg; double x, y, r; };
    std::vector<McCircle> _mcCircles;
    art::InputTag _simpTag, _shTag;
    int _minNStrawHits;
    double _minMomentum, _bField;
    std::string _label;
    void initGraphics();
    void clear();
    void drawFrame();
    void drawTrack(const KalSeed& ks, int index, int ntracks);
    void drawNoTrack();
    int  wait(const std::string& tag);
    template <class T> T* keep(T* obj) { _objects.push_back((TObject*) obj); return obj; }

    art::InputTag _ksTag, _chTag, _sdmcTag;
    std::string   _saveDir;
    bool          _enabled;
    bool          _interactive;
    int           _run, _subrun, _event;
    const ComboHitCollection*    _chcol;
    const StrawDigiMCCollection* _sdmc;

    TApplication* _application;
    TCanvas*      _canvas;
    std::vector<TButton*> _buttons;
    std::vector<TObject*> _objects;
  };

//-----------------------------------------------------------------------------
  PhiZTrackDisplay::PhiZTrackDisplay(const Parameters& conf) :
    art::EDAnalyzer(conf),
    _simpTag(conf().simpCollTag()), _shTag(conf().shCollTag()),
    _minNStrawHits(conf().minNStrawHits()), _minMomentum(conf().minMomentum()),
    _bField(conf().bField()), _label(conf().label()),
    _ksTag  (conf().kalSeedCollTag()),
    _chTag  (conf().chCollTag()),
    _sdmcTag(conf().sdmcCollTag()),
    _saveDir(conf().displaySaveDir()),
    _enabled(false), _interactive(true),
    _run(-1), _subrun(-1), _event(-1), _chcol(nullptr), _sdmc(nullptr),
    _application(nullptr), _canvas(nullptr)
  {
    const auto steps = conf().displaySteps();
    _enabled = conf().display() != 0 && std::find(steps.begin(), steps.end(), "track") != steps.end();
    if (! _enabled) return;
    if (gROOT->IsBatch() || std::getenv("DISPLAY") == nullptr) {
      _interactive = false;
      if (_saveDir.empty()) {
        std::cout << "PhiZTrackDisplay: batch mode or no X DISPLAY, the display is switched off" << std::endl;
        _enabled = false;
        return;
      }
      std::cout << "PhiZTrackDisplay: batch mode or no X DISPLAY, pictures are only saved to " << _saveDir << std::endl;
      gROOT->SetBatch(kTRUE);
    }
    if (! _saveDir.empty()) gSystem->mkdir(_saveDir.c_str(), kTRUE);
    if (! _interactive) return;
    // ROOT prompt (shared with PhiZSeedFinderDisplay if it already exists)
    if (! gApplication) {
      int    argc(0);
      char** argv(nullptr);
      _application = new TRint("PhiZTrackDisplay", &argc, argv, nullptr, 0, kTRUE);
      gApplication = _application;
    }
    else _application = gApplication;
  }

//-----------------------------------------------------------------------------
  PhiZTrackDisplay::~PhiZTrackDisplay() {
    for (auto o : _objects) delete o;
  }

//-----------------------------------------------------------------------------
  void PhiZTrackDisplay::analyze(const art::Event& event) {
    if (! _enabled) return;
    _run    = event.run();
    _subrun = event.subRun();
    _event  = event.event();

    art::Handle<KalSeedCollection> ks_h;
    event.getByLabel(_ksTag, ks_h);
    art::Handle<ComboHitCollection> ch_h;
    _chcol = event.getByLabel(_chTag, ch_h) ? ch_h.product() : nullptr;
    _sdmc  = nullptr;
    if (! _sdmcTag.label().empty()) {
      art::Handle<StrawDigiMCCollection> sdmc_h;
      if (event.getByLabel(_sdmcTag, sdmc_h)) _sdmc = sdmc_h.product();
    }

    readMcCircles(event);
    const int n = ks_h.isValid() ? ks_h->size() : 0;
    if (n == 0) {
      clear();
      drawNoTrack();
      wait("notrack");
      return;
    }
    int i = 0;
    while (i < n && _enabled) {
      clear();
      drawTrack(ks_h->at(i), i, n);
      const int action = wait(Form("track%02d", i));
      if      (action == kActPrev)      i = std::max(0, i - 1);   // [Prev] at the first track redraws it
      else if (action == kActSkipEvent) break;
      else                              i++;
    }
  }

//-----------------------------------------------------------------------------
  void PhiZTrackDisplay::initGraphics() {
    if (! _application) _application = gApplication;
    gStyle->SetOptStat(0);
    if (canvasAlive(_canvas)) return;
    _canvas = new TCanvas(kName, (_label + " : track XY view").c_str(), 900, 1050);
    _canvas->SetMargin(0.12, 0.04, 0.08, 0.27);
    _canvas->SetTicks(1, 1);
    _buttons.clear();
    const char*  label[4] = { "Prev", "Next", "Skip event", "Display off" };
    const int    act  [4] = { kActPrev, kActNext, kActSkipEvent, kActOff };
    const int    color[4] = { kAzure-9, kGreen-9, kYellow-9, kRed-9 };
    const double x1   [4] = { 0.52, 0.64, 0.76, 0.88 };
    for (int b = 0; b < 4; b++) {
      TButton* bt = new TButton(label[b], Form("gEnv->SetValue(\"%s\",%d); gApplication->Terminate(0);", kActionKey, act[b]),
                                x1[b], 0.950, x1[b] + 0.11, 0.995);
      bt->SetFillColor(color[b]);
      bt->SetTextSize(0.36);
      _buttons.push_back(bt);
    }
  }

//-----------------------------------------------------------------------------
  void PhiZTrackDisplay::clear() {
    initGraphics();
    _canvas->GetListOfPrimitives()->Clear("nodelete");
    for (auto o : _objects) delete o;
    _objects.clear();
  }

//-----------------------------------------------------------------------------
// axes, tracker circles and the short blue cross at the detector center
//-----------------------------------------------------------------------------
  void PhiZTrackDisplay::drawFrame() {
    _canvas->cd();
    TH1F* frame = nullptr;
    {
      TDirectory::TContext noDir(nullptr);    // keep the frame out of the TFileService file
      frame = keep(new TH1F(Form("%s_frame", kName), "", 100, -800., 800.));
    }
    frame->SetDirectory(nullptr);
    frame->SetMinimum(-800.);
    frame->SetMaximum( 800.);
    frame->GetXaxis()->SetTitle("X [mm]");
    frame->GetYaxis()->SetTitle("Y [mm]");
    frame->GetYaxis()->SetTitleOffset(1.5);
    frame->Draw("AXIS");
    for (double r : {kRin, kRout}) {
      TEllipse* e = keep(new TEllipse(0., 0., r, r));
      e->SetFillStyle(0);
      e->SetLineColor(kGray+1);
      e->SetLineStyle(2);
      e->Draw();
    }
    for (int dir = 0; dir < 2; dir++) {
      TLine* l = dir == 0 ? keep(new TLine(-50., 0., 50., 0.)) : keep(new TLine(0., -50., 0., 50.));
      l->SetLineColor(kBlue);
      l->Draw();
    }
  }

//-----------------------------------------------------------------------------
  void PhiZTrackDisplay::drawTrack(const KalSeed& ks, int index, int ntracks) {
    drawFrame();
    drawMcCircles();

    // trajectory segment at t0 (z ~ 0)
    double t0 = 0;
    auto seg = ks.segments().end();
    if (! ks.segments().empty()) seg = ks.t0Segment(t0);
    const bool haveSeg = seg != ks.segments().end();

    // helix of the t0 segment: radius pT/(c B), center on the side of the force q v x B
    double rad(0), lam(0), xc(0), yc(0), pt(0);
    int    charge(0);
    if (haveSeg) {
      const auto pos = seg->position3();
      const auto mom = seg->momentum3();
      const double bz = seg->bnom().Z();
      charge = seg->state().charge();
      pt     = std::sqrt(mom.X()*mom.X() + mom.Y()*mom.Y());
      rad    = (bz != 0 && pt > 0) ? pt/(0.299792458*std::fabs(bz)) : 0.;   // [mm], pT [MeV/c], B [T]
      const double s = (charge*bz > 0) ? 1. : -1.;
      if (pt > 0) {
        xc = pos.X() + s*rad*mom.Y()/pt;
        yc = pos.Y() - s*rad*mom.X()/pt;
      }
      lam = (pt > 0) ? -s*rad*mom.Z()/pt : 0.;                             // dz/dphi around the center
      TEllipse* c = keep(new TEllipse(xc, yc, rad, rad));
      c->SetFillStyle(0);
      c->SetLineColor(kRed);
      c->SetLineWidth(2);
      c->Draw();
    }

    // straw hits: active red (filled), inactive grey (open); MC of the active hits
    TGraph* gAct = keep(new TGraph());
    TGraph* gIna = keep(new TGraph());
    std::map<int, int> nhSim;                       // SimID -> N(active hits)
    std::map<int, int> pdgSim;
    std::map<int, const StrawGasStep*> firstStep;   // SimID -> earliest step among the active hits
    for (const auto& h : ks.hits()) {
      const bool active = h.flag().hasAllProperties(StrawHitFlag::active);
      if (_chcol && h.index() < _chcol->size()) {
        const ComboHit& ch = _chcol->at(h.index());
        const double x  = ch.pos().x(), y = ch.pos().y();
        const double ux = ch.uDir().x(), uy = ch.uDir().y();
        const double sw = ch.wireRes(), st = ch.transRes();
        TLine* lw = keep(new TLine(x - ux*sw, y - uy*sw, x + ux*sw, y + uy*sw));
        TLine* lt = keep(new TLine(x - uy*st, y + ux*st, x + uy*st, y - ux*st));
        for (TLine* l : {lw, lt}) { l->SetLineColor(active ? kRed : kGray+1); l->Draw(); }
        (active ? gAct : gIna)->AddPoint(x, y);
      }
      if (active && _sdmc && h.index() < _sdmc->size()) {
        auto const& step = _sdmc->at(h.index()).earlyStrawGasStep();
        if (step.isNonnull()) {
          const int id = step->simParticle()->id().asInt();
          nhSim[id]++;
          pdgSim[id] = step->simParticle()->pdgId();
          if (! firstStep.count(id) || step->time() < firstStep[id]->time()) firstStep[id] = step.get();
        }
      }
    }
    gIna->SetMarkerStyle(24); gIna->SetMarkerSize(0.7); gIna->SetMarkerColor(kGray+1);
    gAct->SetMarkerStyle(20); gAct->SetMarkerSize(0.7); gAct->SetMarkerColor(kRed);
    for (TGraph* g : {gIna, gAct}) if (g->GetN() > 0) g->Draw("P");

    // information at the top
    TLatex* t = keep(new TLatex());
    t->SetNDC();
    t->SetTextFont(42);
    t->SetTextSize(0.024);
    const double dy = 0.034;
    double y = 0.965;
    t->DrawLatex(0.02, y, Form("run %d  subRun %d  event %d    track %d / %d", _run, _subrun, _event, index + 1, ntracks));
    t->SetTextSize(0.020);
    y -= dy + 0.005;
    const bool ok   = ks.status().hasAllProperties(TrkFitFlag::kalmanOK);
    const bool conv = ks.status().hasAllProperties(TrkFitFlag::kalmanConverged);
    t->DrawLatex(0.02, y, Form("FIT (PDG %d) : kalmanOK = %s  converged = %s   #chi^{2}/ndof = %.3f   fitcon = %.3g   N_{active}/N_{hits} = %u / %zu",
                               (int) ks.particle(), ok ? "yes" : "no", conv ? "yes" : "no", ks.nDOF() > 0 ? ks.chisquared()/ks.nDOF() : std::numeric_limits<double>::quiet_NaN(),
                               ks.fitConsistency(), ks.nHits(true), ks.hits().size()));
    y -= dy;
    if (haveSeg) {
      const auto mom = seg->momentum3();
      const double rcent = std::sqrt(xc*xc + yc*yc);
      t->DrawLatex(0.02, y, Form("HELIX (t_{0} = %.1f ns) : R = %.1f   #lambda = %.1f   c = (%.1f, %.1f)   |R_{c}#minusR| = %.1f mm   q = %+d",
                                 t0, rad, lam, xc, yc, std::fabs(rcent - rad), charge));
      y -= dy;
      t->DrawLatex(0.02, y, Form("RECO : p = (%.1f, %.1f, %.1f)   |p| = %.2f   p_{T} = %.2f MeV/c   tan#lambda_{dip} = %.3f",
                                 mom.X(), mom.Y(), mom.Z(), seg->mom(), pt, pt > 0 ? mom.Z()/pt : 0.));
    }
    else {
      t->DrawLatex(0.02, y, "no trajectory segment");
      y -= dy;
    }
    y -= dy;
    if (! nhSim.empty()) {
      int best = -1, nbest = 0;
      for (auto const& kv : nhSim) if (kv.second > nbest) { best = kv.first; nbest = kv.second; }
      const auto& m  = firstStep[best]->momentum();
      const double pt = std::sqrt(m.X()*m.X() + m.Y()*m.Y());
      t->DrawLatex(0.02, y, Form("MC : SimID1 = %d   PDG1 = %d (%s)   N_{hits}(SimID1) = %d / %u active hits", best,
                                 pdgSim[best], pdgName(pdgSim[best]).c_str(), nbest, ks.nHits(true)));
      y -= dy;
      t->DrawLatex(0.02, y, Form("MC : p = (%.1f, %.1f, %.1f)   |p| = %.2f   p_{T} = %.2f MeV/c   tan#lambda_{dip} = %.3f",
                                 m.X(), m.Y(), m.Z(), std::sqrt(m.Mag2()), pt, pt > 0 ? m.Z()/pt : 0.));
    }
    else t->DrawLatex(0.02, y, "MC : not available");

    _canvas->cd();
    for (TButton* b : _buttons) b->Draw();
  }

//-----------------------------------------------------------------------------
  void PhiZTrackDisplay::drawNoTrack() {
    drawFrame();
    drawMcCircles();
    TLatex* t = keep(new TLatex());
    t->SetNDC();
    t->SetTextFont(42);
    t->SetTextSize(0.024);
    t->DrawLatex(0.02, 0.965, Form("run %d  subRun %d  event %d", _run, _subrun, _event));
    t->SetTextSize(0.045);
    t->DrawLatex(0.35, 0.50, "no track found");
    _canvas->cd();
    for (TButton* b : _buttons) b->Draw();
  }

//-----------------------------------------------------------------------------
  int PhiZTrackDisplay::wait(const std::string& tag) {
    _canvas->Modified();
    _canvas->Update();
    if (! _saveDir.empty()) {
      _canvas->SaveAs(Form("%s/phiz_display_%d_%d_%06d_%s_XY.png", _saveDir.c_str(), _run, _subrun, _event, tag.c_str()));
    }
    if (! _interactive) return kActNext;

    std::cout << "PhiZTrackDisplay: click [Prev] / [Next] / [Skip event] / [Display off],"
              << " or type \".q\" at the ROOT prompt to continue" << std::endl;
    gEnv->SetValue(kActionKey, kActNext);
    _application->Run(kTRUE);
    std::cout << std::endl;
    const int action = gEnv->GetValue(kActionKey, kActNext);
    if (action == kActOff) {
      _enabled = false;
      std::cout << "PhiZTrackDisplay: display switched off for the rest of the job" << std::endl;
    }
    return action;
  }
}

namespace mu2e {
  void PhiZTrackDisplay::selectParticles(std::vector<Simp_t>& simps, std::vector<const Simp_t*>& selected) const {
    const double vertexTolerance = 1.0e-2;   // mm
    const double timeTolerance   = 1.0e-3;   // ns
    const int    n = simps.size();

    // Step 1: primary pbar
    int primaryPbarID = -1;
    const Simp_t* pbar = nullptr;
    for (const auto& s : simps) {
      if (s.pdg == -2212 && s.parent < 0) { primaryPbarID = s.id; pbar = &s; break; }
    }
    if (! pbar) {

      return;
    }
    const CLHEP::Hep3Vector pbarVtx  = pbar->sim->startPosition();
    const double            pbarTime = pbar->sim->startGlobalTime();

    // Step 2-5
    for (const auto& s : simps) {
      if (s.id == primaryPbarID)          continue;
      if (s.nhits < _minNStrawHits)       continue;
      if (s.sim->startMomentum().vect().mag() < _minMomentum) continue;

      bool fromPrimaryPbar = false, sameVertex = false;
      const Simp_t* cur = &s;
      for (int depth = 0; depth < 50000; ++depth) {
        if (cur->parent == primaryPbarID) {      // parent index compared to the SimID, as in THelixAnaModule
          fromPrimaryPbar = true;
          const double dR = (cur->sim->startPosition() - pbarVtx).mag();
          const double dT = cur->sim->startGlobalTime() - pbarTime;
          sameVertex = (dR < vertexTolerance && std::abs(dT) < timeTolerance);
          break;
        }
        const Simp_t* parent = nullptr;
        for (int j = 0; j < n; j++) {
          if (simps[j].id == cur->parent) { parent = &simps[j]; break; }
        }
        if (! parent) break;
        cur = parent;
      }
      if (! fromPrimaryPbar || ! sameVertex) continue;
      selected.push_back(&s);
    }
  }


  void PhiZTrackDisplay::readMcCircles(const art::Event& event) {
    _mcCircles.clear();
    if (!_sdmc) return;
    art::Handle<SimParticleCollection> simps_h;
    art::Handle<StrawHitCollection> sh_h;
    if (!event.getByLabel(_simpTag, simps_h) || !event.getByLabel(_shTag, sh_h)) return;
    const auto& sdmc = *_sdmc;
    const int nsh = std::min(sh_h->size(), sdmc.size());
    // number of straw hits per SimID: straw hit i <-> StrawDigiMC i (as in InitSimpBlock)
    std::map<int, int> nhits;
    for (int i = 0; i < nsh; i++) {
      auto const& step = sdmc[i].earlyStrawGasStep();
      if (step.isNull()) continue;
      nhits[(int) step->simParticle()->id().asInt()]++;
    }

    // emulated SimpBlock
    std::vector<Simp_t> simps;
    simps.reserve(simps_h->size());
    for (auto const& entry : *simps_h) {
      const SimParticle& sim = entry.second;
      Simp_t s;
      s.id     = (int) sim.id().asInt();
      s.pdg    = sim.pdgId();
      s.sim    = &sim;
      s.parent = -1;
      const SimParticle* parent = sim.parent().isNonnull() ? sim.parent().get() : nullptr;
      if (parent) {
        for (int i = simps.size() - 1; i >= 0; i--) {
          if (simps[i].sim == parent) { s.parent = i; break; }
        }
      }
      auto it  = nhits.find(s.id);
      s.nhits  = (it != nhits.end()) ? it->second : 0;
      simps.push_back(s);
    }

    std::vector<const Simp_t*> selected;
    selectParticles(simps, selected);

    GlobalConstantsHandle<ParticleDataList> pdt;
    for (auto s : selected) {
      for (int i = 0; i < nsh; ++i) {
        auto const& step = sdmc[i].earlyStrawGasStep();
        if (step.isNull() || static_cast<int>(step->simParticle()->id().asInt()) != s->id) continue;
        const double q = pdt->particle(s->pdg).charge();
        if (q != 0 && _bField != 0) {
          const double r = step->momentum().Rho()/2.9979*10/_bField;
          const double phi = step->momentum().Phi();
          _mcCircles.push_back({s->id, s->pdg, step->startPosition().x()+r*q*std::sin(phi),
                               step->startPosition().y()-r*q*std::cos(phi), std::abs(r)});
        }
        break;
      }
    }
  }

  void PhiZTrackDisplay::drawMcCircles() {
    double y = 0.69;
    for (const auto& mc : _mcCircles) {
      int color = kBlack;
      switch (mc.pdg) {
        case 11: color=kRed; break;
        case -11: color=kBlue; break;
        case 13: color=kGreen+2; break;
        case -13: color=kGreen-2; break;
        case 211: color=kOrange-3; break;
        case -211: color=kOrange+7; break;
        case 2212: color=kBlue+2; break;
      }
      auto circle = keep(new TEllipse(mc.x, mc.y, mc.r, mc.r));
      circle->SetFillStyle(0); circle->SetLineColor(color);
      circle->SetLineStyle(2); circle->SetLineWidth(2); circle->Draw();
      auto text = keep(new TLatex());
      text->SetNDC(); text->SetTextSize(0.018); text->SetTextColor(color);
      auto sample = keep(new TLine(0.14, y + 0.006, 0.19, y + 0.006));
      sample->SetNDC(); sample->SetLineColor(color); sample->SetLineStyle(2); sample->SetLineWidth(2); sample->Draw();
      text->DrawLatex(0.20, y, Form("MC (SimID %d, PDG %d (%s))", mc.id, mc.pdg, pdgName(mc.pdg).c_str()));
      y -= 0.026;
    }
  }
}

DEFINE_ART_MODULE(mu2e::PhiZTrackDisplay)
