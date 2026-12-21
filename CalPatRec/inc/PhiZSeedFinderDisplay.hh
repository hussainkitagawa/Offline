#ifndef CalPatRec_PhiZSeedFinderDisplay_hh
#define CalPatRec_PhiZSeedFinderDisplay_hh
//-----------------------------------------------------------------------------
// Interactive event display for PhiZSeedFinder
//
// Shows, in real time while the art job is running, the helices written by
// PhiZSeedFinder to its output HelixSeedCollection (the ones passed on to the
// next modules). Each helix is shown separately, in three windows:
//   - XY   : hits with their error bars (along and across the wire, as in the
//            AgnosticHelixFinder display) and the helix circle,
//   - PhiZ : helix phi of the hits vs z (no fit line, no error bars),
//   - Tracker phi : the original azimuth of the ComboHits in the tracker
//            frame (ComboHit position phi, not the phi wrt the helix center)
//            vs z.
// XY and PhiZ show the event number, the number of hits and the chi2/dof of
// the corresponding view; Tracker phi shows the event number and the number
// of hits only.
// After each helix the job stops and waits for the user:
//   [Prev]        button : previous helix of the event (stays at the first one)
//   [Next]        button (or ".q" at the ROOT prompt) : next helix / event
//   [Skip event]  button : no more helices of this event
//   [Display off] button : no more stops until the end of the job
// The helix windows are shown with "helix" in displaySteps (or with an empty
// displaySteps, the old default). An event without output helix shows empty
// helix windows with "no helix found" and stops as well.
//
// Segment-search steps (displaySteps : list of step names): one more window per step of the
// segment search of PhiZSeedFinderAlg::findSegments (step00, step01, step02,
// step03, step04, step05, step06, cleanup, minHits, merge, final). A window
// shows, in tracker phi vs z, all hits of the time cluster (grey) and one
// segment after that step (no overlay of segments), with the step name, the
// time cluster, the station-loop iteration (n: stations n, n-1, n-2) or the
// merge pass. Its own buttons go through that step in the current event:
// [Prev seg] / [Next seg] : previous / next segment (then the next picture),
// [Prev pic] / [Next pic] : first segment of the previous / next picture (one
// picture per time cluster and iteration / pass).
// The step windows and the helix windows are independent: the step buttons only
// redraw their own window, and the helix buttons ([Next], [Skip event],
// [Display off]) only act on the helices / events, as before. An event without
// helix stops as well. A step window without segment in the event, and the
// history window without final segment, are drawn empty with "no segments found".
// The step and history windows also have [Next event] (= [Skip event]) and
// [Display off], so that they can be used without the helix windows.
//
// Segment history ("history" in displaySteps): one window following one
// segment through the steps, without overlaying the steps. The segments of the
// last step (final) of each time cluster are followed back to the triplet
// candidate (step00) they come from: in every earlier step the segment sharing the
// most hits (at least 2 and half of the smaller segment) is taken as the same
// segment; at a merge the larger parent is followed. One pad per step in which
// the segment changed (steps without change are counted, not drawn): hits
// already there in blue, hits added in that step in red, hits removed in black.
// [Prev seg] / [Next seg] choose the segment, [Prev page] / [Next page] the pads.
// The pads are arranged in a grid filling the window (1x1 ... 4x3, depending on
// the number of pads of the page).
//
// The display only reads the output helices and a copy of the segment hits, so
// the reconstruction output is identical with or without the display.
//
// Helix candidates ("candidates" in displaySteps): the helix windows show every helix
// candidate of the event instead of the output helices, i.e. the circle + phi-z fit of
// every final segment, also the ones rejected by passHelixCuts. Each picture shows
// the time cluster, the segment index and PASS / FAIL (with the failed cut). In the XY
// window the other ComboHits of the time cluster are drawn in grey (hits not used by
// the candidate). Implies "helix".
//
// fcl (PhiZSeedFinder module parameters):
//   display        : 0/1  enable the display (default 0)
//   displaySteps   : windows to show (needs display: 1), e.g.
//                    [ "step00", "step03", "merge", "final", "history", "helix", "track" ];
//                    "all" : every step window; [] (default) : the helix windows only;
//                    "candidates" : helix windows with all helix candidates (see above)
//                    names: step00 step01 step02 step03 step04 step05 step06 cleanup
//                           minHits merge final, history, helix, and track (the track
//                           window is drawn by the PhiZTrackDisplay module, which reads
//                           the same list; it is only accepted here)
//   displaySaveDir : if not empty, every picture is also saved there as PNG
//                    (default: not saved). Without an X display (batch job)
//                    the pictures are only saved and the job does not stop.
//-----------------------------------------------------------------------------
#include "Offline/RecoDataProducts/inc/HelixSeed.hh"
#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/TimeCluster.hh"
#include "Offline/CalPatRec/inc/PhiZSeedFinder_types.hh"

#include <set>
#include <string>
#include <vector>

class TButton;
class TCanvas;
class TApplication;
class TObject;

namespace mu2e {

  class PhiZSeedFinderDisplay {
  public:
    PhiZSeedFinderDisplay(bool enable, const std::string& saveDir = "",
                          const std::vector<std::string>& steps = std::vector<std::string>(),
                          bool trackerOnly = false, const std::string& label = "PhiZSeedFinder");
    ~PhiZSeedFinderDisplay();

    // false if the display is off (not requested, batch mode or switched off)
    bool enabled() const { return _enabled; }
    // the segment-search steps are shown: PhiZSeedFinderAlg has to record them
    bool showsSteps() const { return _enabled && (_showSteps || _showHistory); }
    // false if the display is off or the rest of the current event is skipped
    bool active() const;
    // the helix windows show all helix candidates: the module has to collect them
    bool showsCandidates() const { return _enabled && _showCandidates; }
    // helix candidates of the event and one label per candidate (shown with "candidates"),
    // to be set before showEvent
    void setCandidates(const std::vector<const HelixSeed*>& cands, const std::vector<std::string>& labels) {
      _candidates = cands; _candLabels = labels;
    }

    // show one event: the segment-search steps (if requested) and the output
    // helices, one helix at a time
    void showEvent(int run, int subrun, int event, const std::vector<const HelixSeed*>& helices,
                   const std::vector<PhiZSeedFinderTypes::PhiZStepSnapshot>& steps,
                   const ComboHitCollection* chcol, const TimeClusterCollection* tccol);

  private:
    void initGraphics();
    void clear();
    void drawXY  (const HelixSeed& helix, int index, int nhelices);
    void drawPhiZ(const HelixSeed& helix, int index, int nhelices);
    void drawTrackerPhi(const HelixSeed& helix, int index, int nhelices);
    void drawInfo(double y0, const std::string& line2, const std::string& line3);
    void drawButtons();
    void drawNoHelix();
    // returns the action of the button which ended the wait (kActPrev, kActNext, ...)
    int  wait(int index);
    // segment-search steps
    struct StepView {
      std::string           name;
      TCanvas*              canvas = nullptr;
      TButton*              buttons[6] = {nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
      bool                  selected = false; // shown (fcl displaySteps)
      std::vector<int>      snaps;            // indices in *_steps of the pictures of this step
      std::vector<std::pair<int, int>> items; // (picture in snaps, segment) shown one at a time
      int                   current = 0;      // index in items
      std::vector<TObject*> objects;          // objects drawn in this window
    };
    void initStepViews();
    void drawStep(int k);
    void moveStep(int k, int button);
    void saveSteps();
    // segment history
    struct HistEntry {
      int           snap;                     // index in *_steps
      int           seg;                      // segment index in that picture
      int           nUnchangedBefore;         // steps without change before this one
      std::set<int> prevHits;                 // hits of the segment in the previous drawn step
    };
    struct HistRoot {
      int                    tc;
      int                    finalSeg;        // segment index in the final step
      int                    nFinalSeg;       // number of final segments of the time cluster
      int                    pass = 0;        // 0: first pass, 1: second pass (p2_ steps, secondPassNStations)
      std::vector<HistEntry> chain;           // drawn steps, in time order
    };
    void buildHistory();
    void drawHistory();
    void saveHistory();
    template <class T> T* keep(T* obj) { _objects.push_back((TObject*) obj); return obj; }

    bool          _enabled;
    bool          _showSteps;     // at least one step window is shown
    bool          _showHistory;   // the segment history window is shown
    bool          _trackerOnly;
    std::string   _label;
    bool          _showHelices;   // the helix windows (XY, Phi-Z, tracker phi) are shown
    bool          _showCandidates;// the helix windows show all helix candidates
    std::vector<const HelixSeed*> _candidates;
    std::vector<std::string>      _candLabels;
    std::string   _curLabel;      // label of the helix currently drawn (candidates only)
    bool          _interactive;   // X display available: stop and wait after each helix
    bool          _skipEvent;
    std::string   _saveDir;       // PNG output directory, empty: no PNG
    int           _run;
    int           _subrun;
    int           _event;

    TApplication* _application;
    TCanvas*      _cXY;
    TCanvas*      _cPhiZ;
    TCanvas*      _cTrkPhi;
    std::vector<TObject*> _objects;   // objects drawn for the current helix
    std::vector<StepView> _stepViews; // one window per step
    const std::vector<PhiZSeedFinderTypes::PhiZStepSnapshot>* _steps;
    const ComboHitCollection*    _chcol;
    const TimeClusterCollection* _tccol;
    std::vector<HistRoot>  _hist;     // segments followed in the current event
    int                    _histCurrent;
    int                    _histPage;
    TCanvas*               _cHist;
    std::vector<TButton*>  _histButtons;
    std::vector<TObject*>  _histObjects;
  };
}
#endif
