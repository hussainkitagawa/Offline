////////////////////////////////////////////////////////////////////////////
// P.Murat
//
// flag combo hits as 'delta'  - hits of identified low energy electrons
//                and 'proton' - hits of identified protons/deuterons
//
// always writes out a ComboHitCollection with correct flags,
// to be used by downstream modules
//
// WriteFilteredComboHits = 0: write out all hits
//                        = 1: write out only hits not flagged as 'delta' or 'proton'
//                             (to be used in trigger)
//
// parameter defaults: CalPatRec/fcl/prolog.fcl
//////////////////////////////////////////////////////////////////////////////
// C++ Standard Library
#include <array>
#include <algorithm>
#include <cmath>
#include <vector>
#include <numeric>    // for std::iota
#include <string>     // for std::string  (debug messages)
#include <sstream>    // for std::ostringstream (debug messages)
#include <iomanip>    // for std::setw / std::setprecision
#include <iostream>
#include <map>        // for std::map
#include <set>
#include <tuple>      // for std::tuple
#include <limits>     // for std::numeric_limits (turn-number scan in fitSegmentLineWithTurns)
// ROOT
#include "TH1F.h"
#include "TH2F.h"
#include "TH1D.h"
#include "TProfile.h"
#include "TEfficiency.h"
#include "TMath.h"
#include "TCanvas.h"
#include "TMultiGraph.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TROOT.h"
#include "TLine.h"
#include "TEllipse.h"
#include "TPaveText.h"
#include "TSystem.h"
#include "TLatex.h"
#include "TF1.h"
#include "TStyle.h"
#include "TLegend.h"
#include "TMarker.h"
// art Framework
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Utilities/make_tool.h"
#include "art_root_io/TFileService.h"
// fhiclcpp
#include "fhiclcpp/ParameterSet.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Table.h"
#include "fhiclcpp/types/Sequence.h"
// Offline - Config Tools
#include "Offline/ConfigTools/inc/ConfigFileLookupPolicy.hh"
// Offline - Geometry
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/GeometryService/inc/DetectorSystem.hh"
#include "Offline/CalorimeterGeom/inc/Calorimeter.hh"
#include "Offline/CalorimeterGeom/inc/DiskCalorimeter.hh"
#include "Offline/TrackerGeom/inc/Tracker.hh"
// Offline - Magnetic Field
#include "Offline/BFieldGeom/inc/BFieldManager.hh"
// Offline - Conditions
// Offline - Data Products
#include "Offline/DataProducts/inc/PDGCode.hh"
#include "Offline/DataProducts/inc/Helicity.hh"
// Offline - RecoDataProducts
#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/StrawHit.hh"
#include "Offline/RecoDataProducts/inc/StrawHitPosition.hh"
#include "Offline/RecoDataProducts/inc/StereoHit.hh"
#include "Offline/RecoDataProducts/inc/StrawHitFlag.hh"
#include "Offline/RecoDataProducts/inc/CaloCluster.hh"
#include "Offline/RecoDataProducts/inc/TimeCluster.hh"
#include "Offline/RecoDataProducts/inc/HelixSeed.hh"
#include "Offline/RecoDataProducts/inc/IntensityInfoTimeCluster.hh"
#include "Offline/RecoDataProducts/inc/TrkFitFlag.hh"
#include "Offline/RecoDataProducts/inc/RobustHelix.hh"
#include "Offline/RecoDataProducts/inc/HelixHit.hh"
#include "Offline/RecoDataProducts/inc/StrawHitIndex.hh"
// Offline - MCDataProducts
#include "Offline/MCDataProducts/inc/SimParticle.hh"
#include "Offline/MCDataProducts/inc/StrawDigiMC.hh"
// Offline - Global Constants
#include "Offline/GlobalConstantsService/inc/GlobalConstantsHandle.hh"
#include "Offline/GlobalConstantsService/inc/ParticleDataList.hh"
// Offline - CalPatRec
#include "Offline/CalPatRec/inc/ChannelID.hh"
#include "Offline/CalPatRec/inc/PhiZSeedFinder_types.hh"
#include "Offline/CalPatRec/inc/PhiZSeedFinderAlg.hh"
// Offline - Utilities
#include "Offline/Mu2eUtilities/inc/LsqSums2.hh"
#include "Offline/Mu2eUtilities/inc/LsqSums4.hh"
#include "Offline/Mu2eUtilities/inc/polyAtan2.hh"
#include "Offline/Mu2eUtilities/inc/McUtilsToolBase.hh"
#include "Offline/Mu2eUtilities/inc/ModuleHistToolBase.hh"
#include "Offline/CalPatRec/inc/PhiZSeedFinderDisplay.hh"
// CLHEP
#include "CLHEP/Units/PhysicalConstants.h"
using namespace std;
using CalPatRec::ChannelID;
namespace mu2e {
  using namespace PhiZSeedFinderTypes;
  class PhiZSeedFinder: public art::EDProducer {
  public:
    struct Config {
      using Name    = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::Atom<art::InputTag>   chCollTag              {Name("chCollTag"          )     , Comment("ComboHit collection tag"    ) };
      fhicl::Atom<art::InputTag>   tcCollTag              {Name("tcCollTag"          )     , Comment("time cluster collection tag") };
      fhicl::Atom<int>             debugLevel             {Name("debugLevel"         )     , Comment("debug level"                ) };
      fhicl::Atom<int>             testOrder              {Name("testOrder"          )     , Comment("1: test order"              ) };
      fhicl::Sequence<int> Helicities                     {Name("Helicities"         )     , Comment("Helicity values"        ) };
      fhicl::Atom<bool>doSingleOutput                     {Name("doSingleOutput"     )     , Comment("Create a single ouputput with both helicities") };
      // interactive display of the output helices, see PhiZSeedFinderDisplay.hh (needs X, ignored in batch mode)
      fhicl::Atom<int>             display                {Name("display"            )     , Comment("1: display the output helices (XY and Phi-Z)"), 0 };
      fhicl::Atom<std::string>     displaySaveDir         {Name("displaySaveDir"     )     , Comment("if not empty: also save each picture as PNG there"), "" };
      fhicl::Sequence<std::string> displaySteps           {Name("displaySteps"       )     , Comment("segment-search steps to display (with display: 1): step00 step01 step02 step03 step04 step05 step06 cleanup minHits merge final, all, history, helix, candidates (all helix candidates), track"), std::vector<std::string>() };
      // TZClusterFinder copies a time cluster once per extra matching calo cluster (same hits, different calo cluster)
      fhicl::Atom<bool>            skipDuplicateTCs       {Name("skipDuplicateTCs"   )     , Comment("true: process only the first of time clusters with identical hit lists"), true };
      // segment search step00 - step03, see PhiZSegmentParams (defaults: Plan A)
      fhicl::Atom<double>          tripletSeedMaxDphi     {Name("tripletSeedMaxDphi" )     , Comment("step00: seed hits (station n, n-2) are rejected if the azimuth difference |dphi| >= this [rad]"), 2.0 };
      fhicl::Atom<double>          tripletSeedWindow      {Name("tripletSeedWindow"  )     , Comment("step00: first hit collection around the seed line, |residual| < this [rad]"), 0.4 };
      fhicl::Atom<int>             tripletMaxIterations   {Name("tripletMaxIterations")    , Comment("step00: fit and re-collect hits until the hit set is stable, at most this many times"), 5 };
      fhicl::Atom<int>             tripletMinHits         {Name("tripletMinHits"     )     , Comment("step00: minimum number of hits of a segment candidate (3 stations are always required)"), 5 };
      fhicl::Atom<double>          tripletMaxSlope        {Name("tripletMaxSlope"    )     , Comment("step00: |dphi/dz| <= this [rad/mm]"), 5.0e-3 };
      fhicl::Atom<double>          tripletMaxChi2NDF      {Name("tripletMaxChi2NDF"  )     , Comment("step00: chi2/ndf of the phi-z fit < this (Plan B: (RMS/error)^2)"), 3.0 };
      fhicl::Atom<double>          tripletMaxPull         {Name("tripletMaxPull"     )     , Comment("step00: hit collection, |residual|/error < this (Plan B: |residual| < this*error)"), 3.0 };
      fhicl::Atom<double>          tripletCommonPhiError  {Name("tripletCommonPhiError")   , Comment("step00, step01: 0 = Plan A (phi error of each hit from the ComboHit resolutions, weighted fit); > 0 = Plan B (common phi error [rad], plain fit)"), 0.0 };
      fhicl::Atom<bool>            pairSearch             {Name("pairSearch"         )     , Comment("step00: also search candidates in the station pair (n, n-1) (>= tripletMinHits hits in 2 stations), competing with the 3-station ones in step01"), false };
      fhicl::Atom<double>          pairSeedMaxDphi        {Name("pairSeedMaxDphi"    )     , Comment("step00 (pairSearch): seed hits (station n, n-1) are rejected if |dphi| >= this [rad]"), 1.0 };
      fhicl::Atom<double>          pairMaxChi2NDF         {Name("pairMaxChi2NDF"     )     , Comment("step00 (pairSearch): chi2/ndf of the phi-z fit of a 2-station candidate < this"), 3.0 };
      fhicl::Atom<bool>            pairLowerVeto          {Name("pairLowerVeto"      )     , Comment("step01 (pairSearch): the candidates of the lower station pair (n-1, n-2) compete as a veto only (not stored, hits stay free)"), false };
      fhicl::Atom<double>          extensionMaxPull       {Name("extensionMaxPull"   )     , Comment("step02, step03: added hits must have |residual|/error < this (Plan B: |residual| < this*error)"), 3.0 };
      fhicl::Atom<double>          extensionCommonPhiError{Name("extensionCommonPhiError") , Comment("step02, step03: 0 = Plan A (phi error of each hit), > 0 = Plan B (common phi error [rad])"), 0.0 };
      fhicl::Atom<bool>            extensionUpContinuous  {Name("extensionUpContinuous") , Comment("step03: extend upstream (station+1, +2, ...) as long as hits are added, instead of station+1 only"), false };
      fhicl::Atom<bool>            extensionDropOutlier   {Name("extensionDropOutlier" ) , Comment("step03: drop the hit of largest leave-one-out pull if the line without it adds more hits; the segment is rejected if < tripletMinHits hits or < 2 stations are left"), true };
      fhicl::Atom<double>          extensionDropMinPull   {Name("extensionDropMinPull" ) , Comment("step03 (extensionDropOutlier): the hit is dropped only if its leave-one-out |pull| exceeds this"), 2.0 };
      fhicl::Atom<int>             extensionDropMinGain   {Name("extensionDropMinGain" ) , Comment("step03 (extensionDropOutlier): the line without the hit must add at least this many more hits"), 2 };
      fhicl::Atom<bool>            helixRangeCheck        {Name("helixRangeCheck"    )     , Comment("helix circle (e): require d+R <= helixMaxDplusR and d-R <= helixMaxDminusR, else refit inside this region"), false };
      fhicl::Atom<double>          helixMaxDplusR         {Name("helixMaxDplusR"     )     , Comment("helix circle (e): max d+R [mm], d = distance of the centre from the axis"), 720. };
      fhicl::Atom<double>          helixMaxDminusR        {Name("helixMaxDminusR"    )     , Comment("helix circle (e): max d-R [mm], closest approach of the circle to the axis"), 250. };
      fhicl::Atom<bool>            helixPhiSlopeCheck     {Name("helixPhiSlopeCheck" )     , Comment("helix circle (f): sign of the phase slope about the centre = sign of the tracker-phi slope per segment, else refit"), false };
      fhicl::Atom<double>          helixPhiSlopeMin       {Name("helixPhiSlopeMin"   )     , Comment("helix circle (f): segments with |tracker dphi/dz| below this [rad/mm] are not used"), 2.0e-4 };
      fhicl::Atom<bool>            helixTargetConstraint  {Name("helixTargetConstraint")   , Comment("helix circle (g): refit the circle with the axis point (0, 0) added as a pseudo-hit (stopping-target point as in AgnosticHelixFinder useStoppingTarget)"), true };
      fhicl::Atom<double>          helixTargetSigma       {Name("helixTargetSigma"   )     , Comment("helix circle (g): error of the target pseudo-hit [mm]"), 200. };
      fhicl::Atom<bool>            helixCircleCleanup     {Name("helixCircleCleanup" )     , Comment("helix fit: if the circle chi2/ndf > 5 with > 10 hits, drop hits one at a time (largest chi2/ndf improvement) as in the merge"), true };
      fhicl::Atom<double>          helixMaxChi2XY         {Name("helixMaxChi2XY"     )     , Comment("final helix selection: chi2/ndf of the circle (XY) <= this"), 5.0 };
      fhicl::Atom<double>          helixMaxChi2ZPhi       {Name("helixMaxChi2ZPhi"   )     , Comment("final helix selection: chi2/ndf of the phi-z line <= this"), 5.0 };
      fhicl::Atom<int>             helixMinHits           {Name("helixMinHits"       )     , Comment("final helix selection: number of ComboHits of the helix >= this"), 10 };
      fhicl::Atom<bool>            helixT0FixedSlope      {Name("helixT0FixedSlope"  )     , Comment("helix t0 (z = 0): fit only the offset of t(z), slope fixed to 1/vz of the helix (downstream, beta = 1); false: free linear fit"), false };
      // helix candidates: study options, all off by default
      fhicl::Atom<bool>            helixRecoverHits       {Name("helixRecoverHits"   )     , Comment("helix: add time-cluster hits close to the helix (circle and phi-z pulls < helixRecoverMaxPull, one per face), refit, repeat"), false };
      fhicl::Atom<double>          helixRecoverMaxPull    {Name("helixRecoverMaxPull")     , Comment("helixRecoverHits: max |pull| to the circle and to the phi-z line"), 3.0 };
      fhicl::Atom<bool> projectedXY {Name("projectedXY"), Comment("use projected radial variance"), false};
      fhicl::Atom<bool> smoothPhi {Name("smoothPhi"), Comment("add constant variance for all phi hits"), false};
      fhicl::Atom<double> mergeChi2Limit {Name("mergeChi2Limit"), Comment("maximum chi2/ndf in either merge fit"), -1.};
      fhicl::Atom<int>             helixSplitMerged       {Name("helixSplitMerged"   )     , Comment("1: pre-merge segments of a merged segment whose helix fails are tried as helices; 2: of every merged segment"), 0 };
      fhicl::Atom<bool>            helixCircleRetry       {Name("helixCircleRetry"   )     , Comment("helix failing the chi2 cuts: refit with the target constraint forced (sigma helixTargetSigma, 100, 50 mm)"), false };
      fhicl::Atom<bool>            helixCleanupAfterTarget{Name("helixCleanupAfterTarget") , Comment("after the target-constrained circle refit: drop the hit of largest circle pull while chi2/ndf > helixMaxChi2XY"), false };
      fhicl::Atom<double>          helixT0SlopeTol        {Name("helixT0SlopeTol"    )     , Comment("helixT0FixedSlope: > 0: the fixed slope only if the free slope differs from it by more than tol*dtdz"), 0 };
      fhicl::Atom<bool>            helixRecoverExclusive  {Name("helixRecoverExclusive")   , Comment("helixRecoverHits: do not recover hits of the other segments"), false };
      fhicl::Atom<bool>            helixTurnScan          {Name("helixTurnScan"      )     , Comment("helix phi-z fit: 2 pi turns between the sub-segments by a scan of all combinations (min chi2), |dphi/dz| <= helixTurnScanMaxSlope"), false };
      fhicl::Atom<double>          helixTurnScanMaxSlope  {Name("helixTurnScanMaxSlope")   , Comment("helixTurnScan: max |dphi/dz| [rad/mm]"), 0.025 };
      fhicl::Table<PhiZLeftoverSearch::Config> collectLeftover {Name("collectLeftover")   , Comment("after the segments of a time cluster: (a) helix candidates from the hits not used by the output helices (PhiZLeftoverSearch), (b) fitted and cut as the segments; on/off: collectLeftover.enable (default false)") };
      fhicl::Atom<bool>            leftoverTCs            {Name("leftoverTCs"        )     , Comment("also produce TimeClusterCollection 'leftover': hits of each time cluster not used by any output helix (input of a second, circle-first helix finder)"), false };
      fhicl::Atom<int>             leftoverMinHits        {Name("leftoverMinHits"    )     , Comment("leftoverTCs: minimum number of ComboHits of a leftover time cluster"), 10 };
      fhicl::Atom<bool>            helixPairTimeSelection {Name("helixPairTimeSelection")  , Comment("true: an output helix (passHelixCuts) is kept only if another one of the event has |t0_i - t0_j| <= helixPairTimeWindow (as THelixAnaModule Step 4.3 / MultiHelixFilter)"), false };
      fhicl::Atom<double>          helixPairTimeWindow    {Name("helixPairTimeWindow")     , Comment("helixPairTimeSelection: max |t0_i - t0_j| of a helix pair [ns]"), 80. };
      fhicl::Atom<bool>            helixPairKeepSingle    {Name("helixPairKeepSingle")     , Comment("helixPairTimeSelection: no helix pair in time -> keep the helix with the most ComboHits"), true };
    };
//-----------------------------------------------------------------------------
// PhiZSeedFinder Constructors
//-----------------------------------------------------------------------------
      // another struct for debugging
      //type1
      //type2

  protected:
//-----------------------------------------------------------------------------
// talk-to parameters: input collections and algorithm parameters
// naming: a member ending in "_fcl" holds the value of a fcl parameter of the module
//-----------------------------------------------------------------------------
    art::InputTag    _chCollTag_fcl;
    art::InputTag    _tcCollTag_fcl;                 // time cluster coll tag
    // int             _writeStrawHitFlags;        // obsolete
    int              _debugLevel_fcl;
    bool             _skipDuplicateTCs_fcl;          // skip time clusters whose hit list equals that of an earlier one
    int              _testOrder_fcl;
//-----------------------------------------------------------------------------
// collections
//-----------------------------------------------------------------------------
    //const ComboHitCollection*      _chColl;
    //const TimeClusterCollection*   _tcColl;
    //const CaloClusterCollection*   _ccColl;
//-----------------------------------------------------------------------------
// cache event/geometry objects
//-----------------------------------------------------------------------------
    //TimeClusterCollection* tccol1;
    HelixSeedCollection* _hsColl;
    //const DiskCalorimeter*       _calorimeter;
    const mu2e::Calorimeter*       _calorimeter;
    PhiZSeedFinderTypes::Data_t  _data;               // all data used
    int                           _testOrderPrinted;
    PhiZSeedFinderAlg*           _finder;
    int run;
    int subrun;
    int eventNumber;
    // interactive display of the output helices (no effect on the reconstruction)
    std::unique_ptr<PhiZSeedFinderDisplay> _display;
    std::vector<HelixSeed>   _dispCands;        // display only: all helix candidates of the event ("candidates")
    std::vector<std::string> _dispCandLabels;
    std::vector<std::string> _dumpFit;          // TEMP MC dump: helix fit of every final segment (PHIZ_MCDUMP_FULL)
//-----------------------------------------------------------------------------
// functions
//-----------------------------------------------------------------------------
  public:
    explicit PhiZSeedFinder(const art::EDProducer::Table<Config>& config);
  private:
    bool         findData             (const art::Event&  Evt);
//-----------------------------------------------------------------------------
// overloaded methods of the module class
//-----------------------------------------------------------------------------
    void         beginJob() override;
    void         beginRun(art::Run& ARun) override;
    void         endJob  () override;
    void         produce (art::Event& E ) override;
//-----------------------------------------------------------------------------
// helper functions for TimeCluster
//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
// helper functions for phizseed finder
//-----------------------------------------------------------------------------
    // Side-effect free evaluation of one merge pair.
    // Returns true if the pair passes all vetoes and is a merge candidate.
//-----------------------------------------------------------------------------
// helper functions for helix finder
//-----------------------------------------------------------------------------
    //void findHelix(int tc, int isegment, HelixSeedCollection& HSColl);
    int tcPreSelection(int tc);
//-----------------------------------------------------------------------------
// need to use mcUtils if in debug mode
//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
// diagnostics
//-----------------------------------------------------------------------------
    art::Event*             _event;
//-----------------------------------------------------------------------------
// debug
//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
// stuff for doing segment search
//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
// stuff for doing helix search
//-----------------------------------------------------------------------------
    std::vector<std::vector<PhiZHit>> all_BestSegmentInfo;
    // thresholds for mergeSegmentsAll (can be promoted to fhicl params)
    float               _bz0;
    double _dphidz;
    double _fz0;
    std::vector<double> _FitRadius;
    std::vector<Helicity> _hels_fcl; // helicity values to fit
    bool                                _doSingleOutput_fcl;
    bool                                _leftoverTCs_fcl;      // produce the 'leftover' time clusters
    int                                 _leftoverMinHits_fcl;  // minimum ComboHits of a leftover time cluster
    bool                                _helixPairTimeSelection_fcl; // helix pair time selection on/off
    double                              _helixPairTimeWindow_fcl;  // helix pair time selection: window [ns]
    bool                                _helixPairKeepSingle_fcl;  // helix pair time selection: single-helix fallback
//-----------------------------------------------------------------------------
// data members specifically for when doing debugging
//-----------------------------------------------------------------------------
    //std::vector<std::vector<mcInfoList>>  _simPerTC; // filled once per SimID[/TC]
    // The main container: 18 Stations
//-----------------------------------------------------------------------------
// constants
//-----------------------------------------------------------------------------
  static constexpr float mmTconversion = CLHEP::c_light/1000.0;
//-----------------------------------------------------------------------------
// function
//-----------------------------------------------------------------------------
  void initTimeCluster(TimeCluster& tc);
//-----------------------------------------------------------------------------
// functions for debug mode and runDisplay mode
//-----------------------------------------------------------------------------
  };
//-----------------------------------------------------------------------------
  PhiZSeedFinder::PhiZSeedFinder(const art::EDProducer::Table<Config>& config):
    art::EDProducer{config},
    _chCollTag_fcl             (config().chCollTag()         ),
    _tcCollTag_fcl             (config().tcCollTag()         ),
    _debugLevel_fcl            (config().debugLevel()        ),
    _skipDuplicateTCs_fcl      (config().skipDuplicateTCs()  ),
    _testOrder_fcl             (config().testOrder()         ),
    _doSingleOutput_fcl        (config().doSingleOutput()    ),
    _leftoverTCs_fcl           (config().leftoverTCs()       ),
    _leftoverMinHits_fcl       (config().leftoverMinHits()   ),
    _helixPairTimeSelection_fcl(config().helixPairTimeSelection()),
    _helixPairTimeWindow_fcl   (config().helixPairTimeWindow()),
    _helixPairKeepSingle_fcl   (config().helixPairKeepSingle())
    {
      std::vector<int> helvals = config().Helicities();
      for(auto hv : helvals) {
        Helicity hel(hv);
        _hels_fcl.push_back(hel);
      }
      if (_doSingleOutput_fcl){
        produces<HelixSeedCollection>();
      }else {
        std::vector<int> helvals = config().Helicities();
        for(auto hel : _hels_fcl) {
          produces<HelixSeedCollection>(Helicity::name(hel));
        }
      }
    consumes<TimeClusterCollection>(_tcCollTag_fcl);
    consumes<ComboHitCollection>   (_chCollTag_fcl);
    if (_leftoverTCs_fcl) produces<TimeClusterCollection>("leftover");
    //produces<TimeClusterCollection>();
    //produces<HelixSeedCollection>();
    // the algorithm uses the debugLevel of the module and the segment search parameters
    PhiZSegmentParams segParams;
    segParams.tripletSeedMaxDphi      = config().tripletSeedMaxDphi();
    segParams.tripletSeedWindow       = config().tripletSeedWindow();
    segParams.tripletMaxIterations    = config().tripletMaxIterations();
    segParams.tripletMinHits          = config().tripletMinHits();
    segParams.tripletMaxSlope         = config().tripletMaxSlope();
    segParams.tripletMaxChi2NDF       = config().tripletMaxChi2NDF();
    segParams.tripletMaxPull          = config().tripletMaxPull();
    segParams.tripletCommonPhiError   = config().tripletCommonPhiError();
    segParams.pairSearch              = config().pairSearch();
    segParams.pairSeedMaxDphi         = config().pairSeedMaxDphi();
    segParams.pairMaxChi2NDF          = config().pairMaxChi2NDF();
    segParams.pairLowerVeto           = config().pairLowerVeto();
    segParams.extensionMaxPull        = config().extensionMaxPull();
    segParams.extensionCommonPhiError = config().extensionCommonPhiError();
    segParams.extensionUpContinuous   = config().extensionUpContinuous();
    segParams.extensionDropOutlier    = config().extensionDropOutlier();
    segParams.extensionDropMinPull    = config().extensionDropMinPull();
    segParams.extensionDropMinGain    = config().extensionDropMinGain();
    segParams.helixRangeCheck         = config().helixRangeCheck();
    segParams.helixMaxDplusR          = config().helixMaxDplusR();
    segParams.helixMaxDminusR         = config().helixMaxDminusR();
    segParams.helixPhiSlopeCheck      = config().helixPhiSlopeCheck();
    segParams.helixTargetConstraint   = config().helixTargetConstraint();
    segParams.helixTargetSigma        = config().helixTargetSigma();
    segParams.helixCircleCleanup      = config().helixCircleCleanup();
    segParams.helixMaxChi2XY          = config().helixMaxChi2XY();
    segParams.helixMaxChi2ZPhi        = config().helixMaxChi2ZPhi();
    segParams.helixMinHits            = config().helixMinHits();
    segParams.helixT0FixedSlope       = config().helixT0FixedSlope();
    segParams.helixRecoverHits        = config().helixRecoverHits();
    segParams.helixRecoverMaxPull     = config().helixRecoverMaxPull();
    segParams.helixSplitMerged        = config().helixSplitMerged();
    segParams.helixCircleRetry        = config().helixCircleRetry();
    segParams.helixCleanupAfterTarget = config().helixCleanupAfterTarget();
    segParams.helixRecoverExclusive   = config().helixRecoverExclusive();
    segParams.helixT0SlopeTol         = config().helixT0SlopeTol();
    segParams.leftover                = PhiZLeftoverSearch::fromConfig(config().collectLeftover());
    segParams.helixTurnScan           = config().helixTurnScan();
    segParams.helixTurnScanMaxSlope   = config().helixTurnScanMaxSlope();
    segParams.helixPhiSlopeMin        = config().helixPhiSlopeMin();
    _finder = new PhiZSeedFinderAlg(&_data, _debugLevel_fcl, segParams);
    _finder->projectedXY = config().projectedXY();
    _finder->smoothPhi = config().smoothPhi();
    _finder->mergeChi2Limit = config().mergeChi2Limit();
    _testOrderPrinted = 0;
    _data.chCollTag       = _chCollTag_fcl;
    _data.tcCollTag       = _tcCollTag_fcl;
    _display = std::make_unique<PhiZSeedFinderDisplay>(config().display() != 0, config().displaySaveDir(),
                                                       config().displaySteps());
  }
  //-----------------------------------------------------------------------------
  void PhiZSeedFinder::beginJob() {
  }
  //-----------------------------------------------------------------------------
  void PhiZSeedFinder::endJob() {
  }
//-----------------------------------------------------------------------------
// create a Z-ordered representation of the tracker
//-----------------------------------------------------------------------------
  void PhiZSeedFinder::beginRun(art::Run& aRun) {
    //-----------------------------------------------------------------------------
    // it is enough to print that once
    //-----------------------------------------------------------------------------
    if (_testOrder_fcl && (_testOrderPrinted == 0)) {
      ChannelID::testOrderID  ();
      ChannelID::testdeOrderID();
      _testOrderPrinted = 1;
    }
    GeomHandle<mu2e::Calorimeter> ch;
    _calorimeter = ch.get();
    GeomHandle<BFieldManager> bfmgr;
    GeomHandle<DetectorSystem> det;
    CLHEP::Hep3Vector vpoint_mu2e = det->toMu2e(CLHEP::Hep3Vector(0.0, 0.0, 0.0));
    _bz0 = bfmgr->getBField(vpoint_mu2e).z();
  }
//-----------------------------------------------------------------------------
  bool PhiZSeedFinder::findData(const art::Event& Evt) {
    auto tccH    = Evt.getValidHandle<mu2e::TimeClusterCollection>(_tcCollTag_fcl);
    _data.tccol = tccH.product();
    auto chcH = Evt.getValidHandle<mu2e::ComboHitCollection>(_chCollTag_fcl);
    _data.chcol = chcH.product();
    return (_data.tccol != nullptr) and (_data.chcol != nullptr);
  }
//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------

//-----------------------------------------------------------------------------
 //PhiZSeedFinder::HelixComp PhiZSeedFinder::compareHelices(art::Event const& evt, HelixSeed const& h1, HelixSeed const& h2) {
 /*PhiZSeedFinder::HelixComp PhiZSeedFinder::compareHelices(HelixSeed const& h1, HelixSeed const& h2) {
    HelixComp retval(unique);
    unsigned nh1, nh2, nover;
    // count the StrawHit overlap between the helices
    countHits(evt,h1,h2, nh1, nh2, nover);
    unsigned minh = std::min(nh1, nh2);
    float chih1xy(0),chih1zphi(0),chih2xy(0),chih2zphi(0);
    //findchisq(evt,h1,chih1xy,chih1zphi);
    // Calculate the chi-sq of the helices
    //findchisq(evt,h2,chih2xy,chih2zphi);
    // overlapping helices: decide which is best
    if(nover >= _minnover && nover/float(minh) > _minoverfrac) {
      if(h1.caloCluster().isNonnull() && h2.caloCluster().isNull())
        retval = first;
      // Pick the one with a CaloCluster first
      else if( h2.caloCluster().isNonnull() && h1.caloCluster().isNull())
        retval = second;
      // then compare active StrawHit counts and if difference of the StrawHit counts greater than deltanh
      else if((nh1 > nh2) && (nh1-nh2) > _deltanh)
        retval = first;
      else if((nh2 > nh1) && (nh2-nh1) > _deltanh)
        retval = second;
      // finally compare chisquared: sum xy and fz
      else if(chih1xy+chih1zphi  < chih2xy+chih2zphi)
        retval = first;
      else
        retval = second;
    }
    return retval;
  }*/
//-----------------------------------------------------------------------------
//--------------------------------------------------------------------------------//
//--------------------------------------------------------------------------------//
//--------------------------------------------------------------------------------//
//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
//--------------------------------------------------------------------------------//
//--------------------------------------------------------------------------------//

//--------------------------------------------------------------------------------//
/*    void PhiZSeedFinder::fitSegmentLine(const std::vector<ev5_Segment>& hit_diag, double& alpha, double& beta, double& chindf){
      //Plot graph: Phi vs. Z of each segment
      TGraph *graph = new TGraph();
      int p = 0;
      int nthStation = 0;
      double z_max = -9999.;
      double z_min = 9999.;
      int nComboHitsSegment = (int)hit_diag.size();
      for(int j=0; j<nComboHitsSegment; j++){
        // z as x-axis and phi as y-axis
        double z = hit_diag.at(j).z;
        double phi = hit_diag.at(j).deltaphi;
        graph->SetPoint(p++, z, phi);
        if(z_min > z) z_min = z;
        if(z_max < z) z_max = z;
        if(nthStation < hit_diag.at(j).station) nthStation = hit_diag.at(j).station;
      }
      //Fitting function: f(x) = a*x + b
      TF1* fitFunc = new TF1("linearFit", "[0]*x + [1]", graph->GetXaxis()->GetXmin(), graph->GetXaxis()->GetXmax());
      double slope_alpha = hit_diag.at(0).alpha;
      double slope_beta = 0.0;
      fitFunc->SetParameter(0, slope_alpha);
      fitFunc->SetParameter(1, slope_beta);
      fitFunc->SetLineColor(kBlue);
      fitFunc->SetLineStyle(2);
      graph->Fit(fitFunc, "R");
      //Print fitting result
      //std::cout << "Fit Results:" << std::endl;
      //std::cout << "Slope (a): " << fitFunc->GetParameter(0) << " +/- " << fitFunc->GetParError(0) << std::endl;
      //std::cout << "Intercept (b): " << fitFunc->GetParameter(1) << " +/- " << fitFunc->GetParError(1) << std::endl;
      //std::cout << "Chi-square *100.: " << fitFunc->GetChisquare()*100.0 << std::endl;
      //std::cout << "NDF: " << fitFunc->GetNDF() << std::endl;
      TCanvas *canvas = new TCanvas("canvas", "My TGraph", 800, 600);
      canvas->SetMargin(0.1, 0.1, 0.1, 0.1);
      graph->SetMarkerColor(kRed);
      graph->SetMarkerStyle(20);
      graph->SetMarkerSize(0.5);
      graph->Draw("AP");
      graph->GetXaxis()->SetTitle("Z [mm]");
      graph->GetYaxis()->SetTitle("#Delta #Phi [rad]");
      // Add title at the top
      TPaveText *title = new TPaveText(0.1, 0.92, 0.9, 0.98, "NDC");
      title->SetFillColor(0);
      title->SetTextAlign(22);
      title->Draw("same");
      // Set the range
      graph->GetXaxis()->SetLimits(z_min-200, z_max+200);
      graph->GetYaxis()->SetRangeUser(-2.0, 2.0);
      // Draw dashed line y = 0
      //TLine *zeroLine = new TLine(z[0]-200, 0, z[2]+200, 0);
      //zeroLine->SetLineColor(kBlack);
      //zeroLine->SetLineStyle(2);
      //zeroLine->SetLineWidth(2);
      //zeroLine->Draw("same");
      // Draw dphi/dX in text
      TLatex dphidx;
      dphidx.SetTextSize(0.03);
      dphidx.SetTextAlign(13);
      dphidx.DrawLatexNDC(0.15, 0.88, Form("Station (%d - %d - %d)", nthStation-2, nthStation-1, nthStation));
      dphidx.DrawLatexNDC(0.15, 0.85, Form("#frac{d#phi}{dZ} = %f, fitted with 2 CHs #candidate %d", slope_alpha, 999));
      dphidx.DrawLatexNDC(0.15, 0.78, Form("CHs in Segment = %d", (int)hit_diag.size()));
      dphidx.DrawLatexNDC(0.15, 0.70, "Fit Results: ");
      dphidx.DrawLatexNDC(0.15, 0.67, Form("Slope (a): %f +/- %f", fitFunc->GetParameter(0), fitFunc->GetParError(0)));
      dphidx.DrawLatexNDC(0.15, 0.64, Form("Intercept (b): %f +/- %f", fitFunc->GetParameter(1), fitFunc->GetParError(1)));
      dphidx.DrawLatexNDC(0.15, 0.61, Form("Chi-square: %f", fitFunc->GetChisquare()));
      dphidx.DrawLatexNDC(0.15, 0.58, Form("NDF: %d", fitFunc->GetNDF()));
      //select best candidate
      double ChiNDF = fitFunc->GetChisquare()/fitFunc->GetNDF();
      //std::cout<<"chiNDF*100.0 = "<<ChiNDF*100.0<<std::endl;
      //delete
      delete canvas;
      delete graph;
      delete title;
      //delete zeroLine;
      //Plot end
      //return fitting values
      alpha = fitFunc->GetParameter(0);
      beta = fitFunc->GetParameter(1);
      chindf = ChiNDF;
  }
*/
//--------------------------------------------------------------------------------//
// phi-z line fit of a segment: z of the hit, phi = fit.deltaphi of the hit
//--------------------------------------------------------------------------------//

//----------------------------------------------------------------------------
//--------------------------------------------------------------------------------//
// fitSegmentLineWithTurns
//
// Fits a single straight line phi = alpha*z + beta through the hits stored in
// _segmentHits.at(index), resolving the 2*n*pi ambiguity of helixPhi as it goes.
// This routine is used ONLY to judge whether two PhiZ segments can be merged;
// nothing it computes is meant to survive into the final helix parameters, and
// it is deliberately free of side effects on anything outside _segmentHits.
//
// Physics model
// -------------
// A particle spirals through the tracker, so its trajectory is a straight line
// in the (z, helixPhi) plane. helixPhi comes from atan2 and is therefore folded
// into (-pi,pi], while the true phi keeps growing with z. Two distinct effects
// have to be undone, and they are NOT the same thing:
//
//   m_i  (intra-segment winding)
//        Even inside one segment the trajectory keeps turning, so as z grows
//        the folded helixPhi wraps past +/-pi one or more times. Because the
//        segment is continuously observed, m_i follows unambiguously from the
//        hit ordering - it varies from hit to hit and is NOT constant within a
//        segment.
//
//   N_S  (per-segment offset)
//        While the particle crosses the hollow central region of the tracker no
//        hits are produced, and it reappears one or more full turns later as a
//        separate segment with a different segmentIndex. That invisible number
//        of turns is unknown, but it is a single integer shared by every hit of
//        the segment, since the segment itself is continuously observed.
//
// So the total turn number of hit i in segment S is
//
//        n_i = m_i + N_S
//
// and only the N_S part is common to a segment. Treating the whole segment as
// one common n (as an earlier version did) is wrong; resolving every hit
// independently is also wrong, because a single noisy hit could then be pushed
// a full turn away from its own segment.
//
// Dependency order
// ----------------
//   alpha (trusted slope)  ->  m_i  ->  N_S
//
// m_i is measured relative to the segment's OWN first hit, so it is a purely
// relative quantity and does not need N_S. It also uses only alpha, never the
// intercept beta: early in the fit beta is the unstable parameter, and keeping
// it out of this step is what prevents the runaway seen in earlier versions.
// N_S is then fixed by comparing the m-corrected segment against the global
// line, and therefore has to come second.
//
// Algorithm
// ---------
//   PHASE 1 (seed, reference segment)
//     Reference hit = smallest z in the whole array. Hits are added with only a
//     [-pi,pi] wrap relative to the reference phi - no line prediction - until
//     the fit is trustworthy: station gap >= kMinStationGapForTrustedFit AND
//     fitter points >= kMinHitsForTrustedPrediction. Over such a short lever
//     arm the trajectory cannot have turned by more than pi, so the simple wrap
//     is safe here. Seed hits are added to the fitter so it grows toward the
//     trusted regime.
//
//   PHASE 2 (reference segment, m_i)
//     Once a trusted alpha exists, m_i is recomputed for EVERY hit of the
//     reference segment - including the seed hits - and the fitter is rebuilt
//     from scratch. This repairs any seed hit that the naive wrap got wrong.
//     N_S is 0 for the reference segment by definition: it anchors the fit.
//
//   PHASE 3 (remaining segments, m_i then N_S)
//     Segments are visited in order of increasing z. For each one, m_i is
//     derived from the current alpha, then a single N_S is chosen by scanning
//     candidate offsets and keeping the one with the smallest weighted residual
//     against the current line. All hits are then added with n_i = m_i + N_S,
//     after which alpha and beta update for the next segment.
//
// Note on the running fit: LsqSums2 accumulates sums, so dydx() and y0() change
// after every addPoint(). Predictions therefore always reflect every hit added
// so far - which is also why a hit added with a wrong turn number immediately
// contaminates the next prediction.
//
// Debug levels (_debugLevel_fcl):
//   > 0 : input summary, reference hit, phase transitions, per-segment N_S,
//         final result
//   > 1 : per-hit trace with trust decision, m_i and n_i
//   > 2 : full N_S scan per segment and the complete list of fitted points
//--------------------------------------------------------------------------------//




//-----------------------------------------------------------------------------

//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
// -------------------------------------------------------------------
// mergeSegmentsAll : "greedy first-match" -> "global best-pair" version
// All pairs are evaluated first, then only the most consistent pair is
// merged; the whole procedure is repeated until no pair is left.
// -------------------------------------------------------------------

//-----------------------------------------------------------------------------
// Pair evaluation: never modifies all_ThisIsBestSegment (side-effect free).
// Returns true if the pair is a valid merge candidate.
//
// Structure (one step per stage, in this order):
//   1. VETO-0  station overlap
//   2. circle fit of the two segments together
//   3. clean-up: drop hits until the circle chi2/ndf is acceptable
//   4. refit the circle, recompute helixPhi about the common centre
//   5. fit dphi/dz separately for ref and test
//   6. VETO-1  are the two slopes compatible?
//   7. VETO-2  extrapolate the ref line to the centre of the test segment and
//              check that the test segment, shifted by n*2pi as a whole, lands
//              on it within the combined error
//   8. RANKING (only reached when the pair is mergeable): refit the merged
//              segment as one line and store the numbers used to rank
//              candidates against each other
//
// There is deliberately no absolute cut on the merged chi2/ndf: VETO-1 and
// VETO-2 decide mergeability, and the merged chi2/ndf is used only to order
// the surviving candidates.
//
// Debug output is controlled by _debugLevel_fcl:
//    >0 : one summary line per pair, plus the reason for every rejection
//    >1 : full step-by-step dump (circle fit, clean-up, both slope fits,
//         every veto with its numbers and thresholds)
//    >2 : per-hit dump of the merged segment
//-----------------------------------------------------------------------------


//-----------------------------------------------------------------------------
// (3) New mergeSegmentsAll: evaluate all pairs -> merge only the best one ->
//     repeat until no mergeable pair is left.
//-----------------------------------------------------------------------------







//-----------------------------------------------------------------------------
// fill vector with hits of a segment to search for helix
//-----------------------------------------------------------------------------





/*void PhiZSeedFinder::plot_2PiAmbiguityPhiVsZ_forSegment_mod(int tc, int isegment){
    std::cout<<"---------------------------------"<<std::endl;
    std::cout<<"---------------------------------"<<std::endl;
    std::cout<<" 2PiAmbiguityPhiVsZ_forSegment_mod "<<isegment<<std::endl;
    std::cout<<"---------------------------------"<<std::endl;
    std::cout<<"---------------------------------"<<std::endl;
    _circleFitter.clear();
    //Step1: fit circle of i-th segment with fixed weight
    for(size_t i=0; i<_tcHits.size(); i++){
      if(_tcHits[i].used == false) continue;
      double x = _tcHits.at(i).x;
      double y = _tcHits.at(i).y;
      double wP = 0.1;//tentative value
      _circleFitter.addPoint(x, y, wP);
    }
    double xC = _circleFitter.x0();
    double yC = _circleFitter.y0();
    double rC = _circleFitter.radius();
    //Step2: fit circle of i-th segment with correct weight
    _circleFitter.clear();
    for(size_t i=0; i<_tcHits.size(); i++){
      if(_tcHits[i].used == false) continue;
      computeCircleError2(i, xC, yC, rC);
      double x = _tcHits.at(i).x;
      double y = _tcHits.at(i).y;
      double wP = 1.0 / (_tcHits[i].circleError2);
      _circleFitter.addPoint(x, y, wP);
    }
    //Step3: fit circle of i-th segment with correct weight
    xC = _circleFitter.x0();
    yC = _circleFitter.y0();
    rC = _circleFitter.radius();
    _circleFitter.clear();
    for(size_t i=0; i<_tcHits.size(); i++){
      if(_tcHits[i].used == false) continue;
      computeCircleError2(i, xC, yC, rC);
      //computeHelixPhi(i, xC, yC);
      double x = _tcHits.at(i).x;
      double y = _tcHits.at(i).y;
      double wP = 1.0 / (_tcHits[i].circleError2);
      _circleFitter.addPoint(x, y, wP);
    }
std::cout << "Sorted _tcHits by z:\n";
for (size_t i = 0; i < _tcHits.size(); ++i) {
    std::cout << "Index " << i
              << ": hitIndice = " << _tcHits[i].hitIndice
              << ": z = " << _tcHits[i].z
              << ", x = " << _tcHits[i].x
              << ", y = " << _tcHits[i].y
              << ", phi = " << _tcHits[i].phi
              << ", helixphi = " << _tcHits[i].helixPhi
              << ", used/no = " << _tcHits[i].used
              << ", station = " << _tcHits[i].station
              << std::endl;
}
    //Get the slope value from the 1st segment
    //continue collecting hits until station gap is > 1
    int Reference_HitIndex = 0;// hit should be located in the upstream tracker
    int Reference_HitIndice = -1;// hit should be located in the upstream tracker
    int Reference_station = 0;
    int LastStation = 0;
    double Reference_Phi = -999.9;
    std::cout<<"_tcHits.size() = "<<_tcHits.size()<<std::endl;
    for(size_t i=0; i<_tcHits.size(); i++){
      std::cout<<"hitIndice = "<<_tcHits[i].hitIndice<<std::endl;
      std::cout<<"i = "<<i<<std::endl;
      if(_tcHits[i].used == false) continue;
      Reference_HitIndex = i;
      Reference_HitIndice = _tcHits[i].hitIndice;
      Reference_station = _tcHits[i].station;
      computeHelixPhi(i, xC, yC);
      Reference_Phi = _tcHits[i].helixPhi;
      _tcHits[i].ambigPhi = _tcHits[i].helixPhi;
      std::cout<<"_tcHits[i].helixPhi = "<<_tcHits[i].helixPhi<<std::endl;
      std::cout<<"_tcHits[i].ambigPhi = "<<_tcHits[i].ambigPhi<<std::endl;
      std::cout<<"station_z = "<<_tcHits[i].z<<std::endl;
      std::cout<<"station_Reference = "<<_tcHits[i].station<<std::endl;
      std::cout<<"Reference_Index = "<<Reference_HitIndex<<std::endl;
      std::cout<<"Reference_Indice = "<<Reference_HitIndice<<std::endl;
      std::cout<<"Reference_Phi = "<<Reference_Phi<<std::endl;
      break;
    }
    _lineFitter.clear();
    // Prepare graph with errors
    TGraphErrors* gr = new TGraphErrors();
    int graphIndex = 0;
    std::cout<<"========================================"<<std::endl;
    for(size_t i=0; i<_tcHits.size(); i++){
      if(Reference_HitIndex == (int)i) continue;
      if(_tcHits[i].used == false) continue;
      if(_tcHits[i].hitIndice == Reference_HitIndice) continue;
      std::cout<<"i = "<<i<<std::endl;
      double z = _tcHits[i].z;
      computeHelixPhi(i, xC, yC);
      double phiWeight = 1.0 / (_tcHits[i].helixPhiError2);
      float deltaPhi = _tcHits[i].helixPhi - Reference_Phi;
      std::cout<<"hitIndice = "<<_tcHits[i].hitIndice<<std::endl;
      std::cout<<"Helixphi = "<<_tcHits[i].helixPhi<<std::endl;
      std::cout<<"Z = "<<z<<std::endl;
      std::cout<<"station = "<<_tcHits[i].station<<std::endl;
      std::cout<<"phi = "<<_tcHits[i].helixPhi<<std::endl;
      std::cout<<"deltaPhi = "<<deltaPhi<<std::endl;
      // If it turns more than pi then, consinder the 2pi boundary
      int turns = 0;
      if (deltaPhi > M_PI) turns--;
      if (deltaPhi < -M_PI) turns++;
      double phi = _tcHits[i].helixPhi + turns * 2 * M_PI;
      _tcHits[i].ambigPhi = phi;
      std::cout<<"_tcHits[i].ambigPhi = "<<phi<<std::endl;
      // quality cut for the 1st segment
      if(abs(_tcHits[i].station - Reference_station) >= 3 and _lineFitter.qn() > 5) continue;
      std::cout<<"============= "<<std::endl;
      std::cout<<"=======================================0= "<<std::endl;
      std::cout<<"addd "<<std::endl;
      std::cout<<"i = "<<i<<std::endl;
      _lineFitter.addPoint(z, _tcHits[i].ambigPhi, phiWeight);
      LastStation = _tcHits[i].station;
      // Set point with error
      //gr->SetPoint(graphIndex, z, phi);
      //gr->SetPointError(graphIndex, 0, phiError);
      //graphIndex++;
    }
    //Final
    double lineSlope = _lineFitter.dydx();
    double lineIntercept = _lineFitter.y0();
    std::cout<<"lineSlope = "<<lineSlope<<std::endl;
    std::cout<<"lineIntercept = "<<lineIntercept<<std::endl;
    std::cout<<"========================================== "<<std::endl;
    std::cout<<"00======================================== "<<std::endl;
    std::cout<<"========================================= "<<std::endl;
    _lineFitter.clear();
    for (size_t i = 0; i < _tcHits.size(); i++) {
      if(_tcHits[i].used == false) continue;
      std::cout<<"No  = "<<graphIndex<<std::endl;
      double z = _tcHits[i].z;
      double phiWeight = 1.0 / (_tcHits[i].helixPhiError2);
      double phi = _tcHits[i].ambigPhi;
      double deltaPhi = lineSlope * z + lineIntercept - phi;
      std::cout<<"Z = "<<z<<std::endl;
      std::cout<<"phi = "<<phi<<std::endl;
      std::cout<<"deltaPhi = "<<deltaPhi<<std::endl;
      std::cout<<"deltaPhi / (2 * M_PI) = "<<deltaPhi/ (2 * M_PI)<<std::endl;
      //_tcHits[i].helixPhiCorrection = std::floor(deltaPhi / (2 * M_PI));
      _tcHits[i].helixPhiCorrection = std::round(deltaPhi / (2 * M_PI));
      std::cout<<"helixPhiCorrection  = "<<_tcHits[i].helixPhiCorrection<<std::endl;
      phi = phi + _tcHits[i].helixPhiCorrection * 2 * M_PI;
      std::cout<<"phi  = "<<phi<<std::endl;
      //std::cout<<"No. : z/deltaPhi/helixPhiCorrection/helixphi/phi = "<<graphIndex<<" :  "<<z<<"/"<<deltaPhi<<"/"<<_tcHits[i].helixPhiCorrection<<"/"<<_tcHits[i].helixPhi<<"/"<<phi<<std::endl;
      _lineFitter.addPoint(z, phi, phiWeight);
      // Set point with error
      gr->SetPoint(graphIndex, z, phi);
      gr->SetPointError(graphIndex, 0.0, std::sqrt(_tcHits[i].helixPhiError2));
      graphIndex++;
      //use updated slope value
      if(LastStation < _tcHits[i].station){
        lineSlope = _lineFitter.dydx();
        lineIntercept = _lineFitter.y0();
      }
   }
  //gr->SetMarkerStyle(20);
  //gr->SetMarkerSize(0.8);
  //gr->SetMarkerColor(kRed);
gr->SetTitle("");
gr->SetMarkerStyle(20);        // 'x' style marker. Use 1 for '+' style if preferred
gr->SetMarkerSize(0.4);       // Increase size a bit to make the cross clearer
gr->SetMarkerColor(kRed);
gr->SetLineColor(kRed);       // Set line color for the error bars
// Perform ROOT linear fit on graph with errors
//TF1* fitFunc = new TF1("fitFunc", "pol1", -1600, 1600);
//gr->Fit(fitFunc, "Q"); // Quiet fit
// Extract ROOT fit parameters
//double root_intercept = fitFunc->GetParameter(0);
//double root_slope = fitFunc->GetParameter(1);
//double root_intercept_err = fitFunc->GetParError(0);
//double root_slope_err = fitFunc->GetParError(1);
//double chi2 = fitFunc->GetChisquare();
//int ndf = fitFunc->GetNDF();
  //Draw
  TCanvas *canvas = new TCanvas("canvas", "", 800, 600);
  canvas->SetMargin(0.1, 0.1, 0.1, 0.1);
  gr->Draw("AP");
  gr->GetXaxis()->SetTitle("Z [mm]");
  gr->GetYaxis()->SetTitle("Phi [rad]");
  gr->GetXaxis()->SetLimits(-1600, 1600);
  //gr->GetYaxis()->SetRangeUser(-8*M_PI, 8*M_PI);
  //gr->GetYaxis()->SetRangeUser(0, 4*M_PI);
  gr->GetYaxis()->SetRangeUser(-M_PI*3, M_PI*3);
  // Add title at the top
  TPaveText *title = new TPaveText(0.1, 0.92, 0.9, 0.98, "NDC");
  std::stringstream eventStringStream;
  eventStringStream << "run: " << run << " subRun: " << subrun << " event: " << eventNumber;
  title->AddText(Form("Phi vs. Z (Run-subRun-Event, TC, #cand) = (%d-%d-%d, %d, #%d) (pbar1b0)", run, subrun, eventNumber, tc, isegment));
  title->SetFillColor(0);
  title->SetTextAlign(22);
  title->Draw("same");
  //Draw vertical lines at specified X-coordinate of stations (18 stations)
  double stations_x[18] = {-1518.320, -1344.320, -1170.320, -996.320, -822.320, -648.320, -474.320, -300.320, -126.320, 47.680, 221.680, 395.680, 569.680, 743.680, 917.680, 1091.680, 1265.680, 1439.680};
  TLine *line[18];
  for(int j=0; j<18; j++){
    double x = stations_x[j];
    line[j] = new TLine(x, -M_PI*3, x, M_PI*3);
    line[j]->SetLineStyle(2);  // Dashed line style
    line[j]->SetLineWidth(1);
    line[j]->SetLineColor(kBlack);
    line[j]->Draw("same");
  }
  // Draw the fitted slope line: y = dydx * x + y0 from x = -1600 to 1600
  double x_min = -1600;
  double x_max = 1600;
  double y_min = _lineFitter.dydx() * x_min + _lineFitter.y0();
  double y_max = _lineFitter.dydx() * x_max + _lineFitter.y0();
  TLine *fitLine = new TLine(x_min, y_min, x_max, y_max);
  fitLine->SetLineColor(kBlack);
  fitLine->SetLineStyle(2);  // Dashed line
  fitLine->SetLineWidth(2);
  fitLine->Draw("same");
// Draw manual fit parameters text
TLatex paramsText;
paramsText.SetTextSize(0.04);
paramsText.SetTextAlign(13);
double textX = 0.15;
double textY = 0.85;
paramsText.DrawLatexNDC(textX, textY,        Form("LsqSums2 fit dydx: %f", _lineFitter.dydx()));
paramsText.DrawLatexNDC(textX, textY - 0.05, Form("LsqSums2 fit y0: %f", _lineFitter.y0()));
paramsText.DrawLatexNDC(textX, textY - 0.10, Form("LsqSums2 fit #chi^{2}/ndf: %f", _lineFitter.chi2Dof()));
// Draw ROOT fit parameters text below manual
//paramsText.DrawLatexNDC(textX, textY - 0.18, Form("ROOT fit slope: %.5f #pm %.5f", root_slope, root_slope_err));
//paramsText.DrawLatexNDC(textX, textY - 0.23, Form("ROOT fit intercept: %.5f #pm %.5f", root_intercept, root_intercept_err));
//paramsText.DrawLatexNDC(textX, textY - 0.28, Form("ROOT fit #chi^{2}/ndf: %.2f / %d", chi2, ndf));
   //canvas->SaveAs(Form("/exp/mu2e/data/users/kitagawa/output/20240424/PhiZSeedFinder/pbar/PhiVsZ/2PiAmbiguityPhiVsZ_forSegment/pbar_PhiVsZ-%04d-%04d-%06d_TC_%d-%d.pdf", run, subrun, eventNumber, tc, isegment));
   //canvas->SaveAs(Form("/exp/mu2e/data/users/kitagawa/output/20240424/PhiZSeedFinder/ce/PhiVsZ/2PiAmbiguityPhiVsZ_forSegment/pbar_PhiVsZ-%04d-%04d-%06d_TC_%d-%d.pdf", run, subrun, eventNumber, tc, isegment));
  //delete
  delete canvas;
delete gr;
for (int j = 0; j < 18; j++) delete line[j];
delete fitLine;
//delete fitFunc;
}
*/
//-----------------------------------------------------------------------------
// updates circleError of hit given some circle parameters
//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
// updates circleError of hit given some circle parameters
//-----------------------------------------------------------------------------



//-----------------------------------------------------------------------------

    //-----------------------------------------------------------------------------
    // function to find the best time cluster in debug mode given particle of interest (set in fcl)
    //-----------------------------------------------------------------------------
    //  void PhiZSeedFinder::findBestTC() {
    //_simIDsPerTC.clear();
    //GlobalConstantsHandle<ParticleDataList> pdt;
    //int _debugPdgID = 11;
    //float qSign = pdt->particle(_debugPdgID).charge();
    /*   _data._nTimeClusters = _data.tccol->size();
    //int nsh = .size();
    //loop over TCs
    for (int i=0; i<_data._nTimeClusters; i++) {
    const TimeCluster* tc = &_data.tccol->at(i);
    _finder->run(tc);
    const std::vector<StrawHitIndex>& ordchcol = tc->hits();
    int nComboHitsInTC = ordchcol.size();
    std::cout<<"nComboHitsInTC = "<<nComboHitsInTC<<std::endl;
    for (int ih=0; ih<nComboHitsInTC; ih++) {
    int ind = ordchcol[ih];
    const ComboHit* ch = &_data.chcol->at(ind);
    //PhiZHit hitsincluster;
    //hitsincluster.hitIndice = ind;
    //hitsincluster.hitID = ch->_sid.asUint16();
    //hitsincluster.phi = ch->phi();
    //hitsincluster.x = ch->pos().x();
    //hitsincluster.y = ch->pos().y();
    //hitsincluster.z = ch->pos().z();
    //hitsincluster.strawhits = ch->_nsh;
    //hitsincluster.station = ch.strawId().station();
    //hitsincluster.station = ch->strawId().station();
    //ComboHitsInCluster.push_back(hitsincluster);
    const mu2e::SimParticle * sim (0);
    mu2e::GenId gen_id;
    int      pdg_id(-1), mother_pdg_id(-1), generator_id(-1), sim_id(-1);
    double   mc_mom(-1.), mc_pT(-1.), mc_pZ(0.);
    const mu2e::StrawDigiMC*  sdmc = &mcdigis->at(ind);
    const mu2e::StrawGasStep* step = sdmc->earlyStrawGasStep().get();
    if (Step) {
      art::Ptr<mu2e::SimParticle> const& simptr = Step->simParticle();
      art::Ptr<mu2e::SimParticle> mother        = simptr;
      while(mother->hasParent()) mother  = mother->parent();
      sim           = mother.operator ->();
      pdg_id        = simptr->pdgId();
      mother_pdg_id = sim->pdgId();
      if (simptr->fromGenerator()) generator_id = simptr->genParticle()->generatorId().id();
      else                         generator_id = -1;
      sim_id        = simptr->id().asInt();
      mc_mom        = Step->momvec().mag();
      mc_mom_z      = Step->momvec().z();
    }
    }
    }*/
    //-----------------------------------------------------------------------------
    // tcpreselection
    //-----------------------------------------------------------------------------
    int PhiZSeedFinder::tcPreSelection(int tc){
    std::cout<<"tc = "<<tc<<std::endl;
    std::cout<<"======================"<<std::endl;
    std::cout<<"======================"<<std::endl;
    std::cout<<"  _tcPreSelection     "<<std::endl;
    std::cout<<"======================"<<std::endl;
    std::cout<<"======================"<<std::endl;
    // loop over ComboHits in a TimeCluster
    int flag = 1;
    int nstrawhits = 0;
    //int ncombohits = 0;
    for (size_t i = 0; i < _data.tccol->at(tc)._strawHitIdxs.size(); i++) {
      int hitIndice = _data.tccol->at(tc)._strawHitIdxs[i];
      std::vector<StrawDigiIndex> shids;
      _data.chcol->fillStrawDigiIndices(hitIndice, shids);
      nstrawhits = nstrawhits + (int)shids.size();
    }
    //if(nstrawhits >= 15) flag = 1;
    //if(ncombohits >= 10) flag = 1;
    std::cout<<"nstrawhits = "<<nstrawhits<<std::endl;
    return flag;
    }
    //-----------------------------------------------------------------------------
    // Function to create the time clusters
    //-----------------------------------------------------------------------------
    void PhiZSeedFinder::initTimeCluster(TimeCluster& tc){
    int nstrs = tc._strawHitIdxs.size();
    tc._nsh = 0;
    double tacc(0),tacc2(0),xacc(0),yacc(0),zacc(0),weight(0);
    for (int i=0; i<nstrs; i++) {
    int loc = tc._strawHitIdxs[i];
    const ComboHit* ch = &_data.chcol->at(loc);
    double htime = ch->correctedTime();
    double hwt = ch->nStrawHits();
    weight += hwt;
    tacc   += htime*hwt;
    tacc2  += htime*htime*hwt;
    xacc   += ch->pos().x()*hwt;
    yacc   += ch->pos().y()*hwt;
    zacc   += ch->pos().z()*hwt;
    tc._nsh += ch->nStrawHits();
    }
    tacc/=weight;
    tacc2/=weight;
    xacc/=weight;
    yacc/=weight;
    zacc/=weight;
    tc._t0._t0    = tacc;
    tc._t0._t0err = sqrtf(tacc2-tacc*tacc);
    tc._pos        = XYZVectorF(xacc, yacc, zacc);
    }
//-----------------------------------------------------------------------------
// event entry point
//-----------------------------------------------------------------------------
  void PhiZSeedFinder::produce(art::Event& Event) {
    if (_debugLevel_fcl) printf("* >>> PhiZSeedFinder::produce  event number: %10i\n",Event.event());
    //-----------------------------------------------------------------------------
    // Run-SubRun-EventNumber
    //-----------------------------------------------------------------------------
    run = Event.id().run();
    subrun = Event.id().subRun();
    eventNumber = Event.id().event();
    _event = &Event;
    //-----------------------------------------------------------------------------
    // clear memory in the beginning of event processing and cache event pointer
    //-----------------------------------------------------------------------------
    _data.InitEvent(&Event,_debugLevel_fcl);
    // display only: keep the segments after each step of the segment search
    _data.stepSnapshots.clear();
    _data.recordSteps = _display->showsSteps();
    _dispCands.clear();
    _dispCandLabels.clear();
    _dumpFit.clear();   // TEMP MC dump
    if (getenv("PHIZ_MCDUMP")) _data.recordSteps = true;   // TEMP MC dump
    //-----------------------------------------------------------------------------
    // process event
    //-----------------------------------------------------------------------------
    if (! findData(Event)) {
      const char* message = "mu2e::PhiZSeedFinder_module::produce: data missing or incomplete";
      throw cet::exception("RECO")<< message << endl;
    }
    //-----------------------------------------------------------------------------
    // produce a new "HelixSeedCollection" as an output
    //-----------------------------------------------------------------------------
    std::unique_ptr<HelixSeedCollection> hsColl(new HelixSeedCollection);
    //_hsColl = hsColl.get();
    _hsColl = nullptr;
    // create output: separate by helicity
    std::map<Helicity,unique_ptr<HelixSeedCollection>> helcols;
    int counter(0);
    if (!_doSingleOutput_fcl)  {
      for( auto const& hel : _hels_fcl) {
        helcols[hel] = std::unique_ptr<HelixSeedCollection>(new HelixSeedCollection());
        //_data.nseeds [counter] = 0;
        ++counter;
      }
    }else {
      helcols[0] = std::unique_ptr<HelixSeedCollection>(new HelixSeedCollection());
      //_data.nseeds [counter] = 0;
    }
    //-----------------------------------------------------------------------------
    // run PhiZ finder to search segment
    //-----------------------------------------------------------------------------
    _data._nTimeClusters = _data.tccol->size();
    std::set<int> leftoverUsed;   // leftoverTCs: ComboHit indices of the output helices (all time clusters)
    //loop over TimeClusters (TCs)
    //std::cout<<"Loop_start"<<std::endl;
    std::cout<<"_data._nTimeClusters = "<<_data._nTimeClusters<<std::endl;
    for (int i=0; i<_data._nTimeClusters; i++) {
      const TimeCluster* tc = &_data.tccol->at(i);
      //const TimeCluster& tc = &_data.tccol->at(i);
      //-----------------------------------------------------------------------------
      // TZClusterFinder::checkCaloClusters adds a copy of a time cluster for each
      // additional calo cluster matching it in time: the copy has the same hits and
      // a different calo cluster. Running on the copies would give identical helices,
      // so only the first of them (the one with the first matching calo cluster) is used.
      //-----------------------------------------------------------------------------
      if (_skipDuplicateTCs_fcl) {
        int dupOf = -1;
        for (int j=0; j<i; j++) {
          if (_data.tccol->at(j)._strawHitIdxs == tc->_strawHitIdxs) { dupOf = j; break; }
        }
        if (dupOf >= 0) {
          if (_debugLevel_fcl > 0) {
            std::cout << "PhiZSeedFinder: skip TC " << i << " (nhits = " << tc->nhits()
                      << "), identical hits to TC " << dupOf << std::endl;
          }
          continue;
        }
      }
      _data._nComboHits  = _data.chcol->size();
      _data._nStrawHits   = -1;
    //std::cout<<"_data._nComboHits = "<<_data._nComboHits<<std::endl;
    //std::cout<<"_data._nStrawHits = "<<_data._nStrawHits<<std::endl;
 /*         int nseeds = _data.nSeeds();
    int count = 0;
    //std::cout << "Total seeds found: " << nseeds << "\n";
for (int i = 0; i < _data.nSeeds(); ++i) {
    PhiZSeed* seed = _data.seed(i);
    std::cout << "Seed #" << i
              << " (station " << seed->Station() << ")"
              << " with " << seed->nHits() << " hits\n";
    for (int j = 0; j < seed->nHits(); ++j) {
          count++;
        const auto* hd = seed->Hit(j);
        const auto& pos = hd->fHit->pos();
        int hitIndex = hd->fHit->index(0);  // <-- corrected
        double phi   = hd->fHit->phi();     // already exists
        std::cout << "   hit " << j
                  << " index=" << hitIndex
                  << " station=" << seed->Station()
                  << " x=" << pos.x()
                  << " y=" << pos.y()
                  << " z=" << pos.z()
                  << " phi=" << phi
                  << "\n";
    }
}*/
      //--------------------------------------------
      // initialize structure for each time cluster
      //--------------------------------------------
      //HelixSeed hseed;
      //hseed._status.merge(TrkFitFlag::TPRHelix);
      //_ev_timeCluster = NULL;
       //set variables used for searching the helix candidate
      //_ev_hseed              = hseed;
      //_ev_timeCluster        = tc;
      //_ev_hseed._hhits.setParent(chcol.parent());
      //_ev_hseed._t0          = tc->_t0;
      //_ev_hseed._timeCluster = art::Ptr<TimeCluster>(*_data.tccol, i);
      //_ev_hseed._timeCluster = art::Ptr<TimeCluster>(tccH, i);
      //_ev_hseed._status.merge(TrkFitFlag::hitsOK);
      //std::cout<<"_ev_hseed._t0 = "<<_ev_hseed._t0<<std::endl;
      //std::cout << "  Number of hits: " << _ev_hseed._hhits.size() << std::endl;
      //std::cout<<"_ev_hseed_timeCluster = "<< _ev_hseed._timeCluster->nhits()<<std::endl;
      //std::cout<<"_ev_hseed_timeCluster = "<< _ev_hseed._timeCluster->_nsh<<std::endl;
      //_ev_hseed._timeCluster->_nsh = 70;
      //--------------------
      // for diagnostic
      //--------------------
      //--------------------
      // Pre-selection on strawhits
      //--------------------
      int tcflag = 0;
      tcflag = tcPreSelection(i);
      if(tcflag == 0) continue;
      //--------------------
      // for MC
      //--------------------
      //clear functions
      all_BestSegmentInfo.clear();
      //--------------------
      // PhiZ finder start
      //--------------------
      _data.hitsInCluster.clear();
      _finder->fillHitsInTimeCluster(i);
      //ev5_FillHitsInTimeCluster_ver2(i);
      //clusterInfo(i);
      double thre_residual = 0.4;// +/-0.4[rad] delta phi window for the slope
      //-----------------------------------------
      // find segment in 3 consecutive stations
      //-----------------------------------------
      _finder->findSegments(thre_residual, i);
      //-----------------------------------------------------------------------------
      // make a new time cluster (maybe not needed, can be removed in the future)
      //-----------------------------------------------------------------------------
      for(int j=0; j<(int)_data.segmentHits.size(); j++){
      std::vector<int> hitindex;
      for(size_t k=0; k<_data.tccol->at(i)._strawHitIdxs.size(); k++){
        int hitIndice = _data.tccol->at(i)._strawHitIdxs[k];
        std::vector<StrawDigiIndex> shids;
        _data.chcol->fillStrawDigiIndices(hitIndice, shids);
        int hitID[2];
        hitID[0] = hitIndice;
        for(int l=0; l<(int)_data.segmentHits.at(j).size(); l++){
          hitID[1] = _data.segmentHits.at(j).at(l).hitID;
          if(hitID[0] == hitID[1]) hitindex.push_back(l);
        }
      }
      //std::cout<<"kitagawa_9092"<<std::endl;
      //fill to the new TimeCluster
      TimeCluster new_tc;
      //std::cout<<"(int)hitindex.size() = "<<(int)hitindex.size()<<std::endl;
      //std::cout<<"kitagawa_180"<<std::endl;
      for(int k=0; k<(int)hitindex.size(); k++){
        int ih = hitindex[k];
        //new_tc._strawHitIdxs.push_back(ordchcol[ih]);
        new_tc._strawHitIdxs.push_back(StrawHitIndex(ih));
      }
        initTimeCluster(new_tc);
        //tccol1->push_back(new_tc);
      }
      //-------------------------------
      // find Helix for each segment
      //-------------------------------
      //if((int)_segmentHits.size() == 0) continue;
      std::vector<HelixSeed>          helix_seed_vec;
      _FitRadius.clear();
      int nSegments = _data.segmentHits.size();
      //nSegments = 0;//kitagawa 2025/08/26
      if(nSegments == 0 && !_finder->_p.leftover.enable) continue;
      //if(nSegments != 2) continue;
      //if(_ev_hseed._timeCluster->_nsh < 112) continue;
      //if(tc->_nsh < 112) continue;
      std::cout<<"LESSSSSGOOOO"<<std::endl;
      std::cout<<"nSegments = "<<nSegments<<std::endl;
      std::cout<<"nsh = "<<tc->_nsh<<std::endl;
      for(int j=0; j<nSegments; j++){
        int hit_count = 0;
        for(int k=0; k<(int)_data.segmentHits.at(j).size(); k++){
          hit_count =  _data.segmentHits.at(j).at(k).strawhits + hit_count;
        }
        //std::cout<<"Segment #/ComboHits/StrawHits = "<<j<<"/"<<(int)_segmentHits.at(j).size()<<"/"<<hit_count<<std::endl;
      }
      // helixSplitMerged: pre-merge segments appended to _data.segmentHits are processed in this loop as well;
      // splitFrom[j] >= 0 marks such a segment (it is not split again)
      std::vector<int> splitFrom(_data.segmentHits.size(), -1);
      // collectLeftover: when all segments are done, step (a) appends the candidates from the hits not used
      // by the output helices (splitFrom = -2: not split); they go through the same fit and cuts (step (b))
      bool leftoverDone = !_finder->_p.leftover.enable;
      auto moreSegments = [&](int j) {
        if (j < (int)_data.segmentHits.size()) return true;
        if (leftoverDone) return false;
        leftoverDone = true;
        const int nNew = _finder->leftoverCircleCandidates(leftoverUsed);
        for (int k = 0; k < nNew; ++k) splitFrom.push_back(-2);
        return j < (int)_data.segmentHits.size();
      };
      for(int j=0; moreSegments(j); j++){
        _finder->tcHitsFill(j);

        //maybe we can delete this ver2 as well (no need anymore),_hsColl is not filled, make sure if parametrs are added into _hsColl
        _finder->fitSegmentHelix(i, j);

        // Step H.1: helixCircleRetry: a helix failing the chi2 cuts is refitted with the target constraint forced
        double forcedSigma = -1;
        if (_finder->_p.helixCircleRetry) forcedSigma = _finder->retryHelixCircle(i, j);
        // Step H.2: helixRecoverHits: add the time-cluster hits close to the helix and refit, until none is added
        //            safeguard: if the helix passed the chi2 cuts before an iteration and fails them after it,
        //            the hits of that iteration are removed again (refit) and the recovery stops
        if (_finder->_p.helixRecoverHits) {
          auto chi2Pass = [&]() {
            HelixSeed hs; double d = 0; bool w = false;
            _finder->setHelixParameters(hs, d, w);
            return !(hs._helix._chi2dXY > _finder->_p.helixMaxChi2XY) && !(hs._helix._chi2dZPhi > _finder->_p.helixMaxChi2ZPhi);
          };
          for (int iter = 0; iter < 5; ++iter) {
            const auto saved   = _data.segmentHits[j];
            const bool passOld = chi2Pass();
            if (_finder->recoverHelixHits(j) == 0) break;
            _finder->refitSegmentHelix(i, j, forcedSigma);
            if (passOld && !chi2Pass()) {
              std::cout << "[recoverHelixHits] segment " << j << ": the helix fails the chi2 cuts after the recovery, hits removed again" << std::endl;
              _data.segmentHits[j] = saved;
              _finder->refitSegmentHelix(i, j, forcedSigma);
              break;
            }
          }
        }
        // End Step H.2


        // circle fit result of fitSegmentHelix (used in the printout of the helix parameters)
        double xC = _finder->_circleOverride ? _finder->_ovX0 : _finder->_circleFitter.x0();
        double yC = _finder->_circleOverride ? _finder->_ovY0 : _finder->_circleFitter.y0();
        double rC = _finder->_circleOverride ? _finder->_ovR  : _finder->_circleFitter.radius();
        // TEMP MC dump (not to be committed): circle of the helix fit and the hits it used
        if (getenv("PHIZ_MCDUMP_FULL")) {
          std::string l = Form("HFIT %d %d %.3f %.3f %.3f %.4f %d :", i, j, xC, yC, rC,
                               _finder->_circleOverride ? _finder->_ovChi2Dof : _finder->_circleFitter.chi2DofCircle(),
                               (int) _finder->_circleOverride);
          for (const auto& h : _data.tcHits) if (h.used) l += Form(" %d", h.hitIndice);
          l += " | dropped:";
          for (const auto& h : _data.tcHits) if (!h.used) l += Form(" %d", h.hitIndice);
          _dumpFit.push_back(l);
        }


        //define Helix
        //HelixSeed temp_hseed;
        //findHelix(i, j, *_hsColl);
        //findHelix(i, j, *hsColl);
        //findHelix(i, j, *hsColl, temp_hseed);
        //findHelix(i, j, *_hsColl, _ev_hseed);
        //if(_mcParticleInTC != 1) continue;
        //double r_diff = 111;
        //get_diffrad(i, j, r_diff);
        //if(fabs(r_diff) > 10.0) continue;
        //std::cout<<"hakken "<<std::endl;
        //std::cout<<"run/subrun/eventNumber = "<<run<<"/"<<subrun<<"/"<<eventNumber<<std::endl;
        //segment_check(i, j);//remove unwanted hits here from the segment
        //helix_check(i, j);//remove unwanted hits here from the segment
        //if (_diagLevel_fcl > 0) {
          //plot_PhiVsZ_forSegment(i, j);
          //plot_CirclePhiVsZ_forSegment(i, j);
          //plot_2PiAmbiguityPhiVsZ_forSegment(i, j);
          //plot_RVsZ_forSegment(i, j);
        //}
        //kitagawa
        std::cout<<"kitagawa_05 "<<std::endl;
        //for(auto const& hel : _hels_fcl ) {
          // tentatively put a copy with the specified helicity in the appropriate output vector
          //_ev_hseed._helix._helicity = hel;
      //std::cout<<"_ev_hseed_timeCluster = "<< _ev_hseed._timeCluster->nhits()<<std::endl;
      //std::cout<<"_ev_hseed._t0 = "<< _ev_hseed._t0 <<std::endl;
      //std::cout<<"_ev_hseed_helix = "<< _ev_hseed._helix._helicity <<std::endl;
          HelixSeed   _ev_hseed;
          //findHelix(i, j, *_hsColl, _ev_hseed);//maybe we can delete this function(no need anymore), _hsColl is not filled, make sure if parametrs are added into _hsColl
          //findHelix_ver2(i, j, *_hsColl, _ev_hseed);////maybe we can delete this ver2 as well (no need anymore),_hsColl is not filled, make sure if parametrs are added into _hsColl
          // --- Calculate Helix Parameters ---

        bool wrapped = false;
        _finder->setHelixParameters(_ev_hseed, _dphidz, wrapped);
        // _ev_hseed._helix._chi2dZPhi = _lineFitter.chi2Dof(); // Preserved comment

        // --- Debug Printout ---
        // --- Debug Printout ---
        if (_debugLevel_fcl > 0) {
            std::cout << "\n" << std::string(60, '=') << "\n";
            std::cout << std::format(" [Helix Fit Results] Segment (i: {}, j: {})\n", i, j);
            std::cout << std::string(60, '-') << "\n";

            std::cout << std::fixed << std::setprecision(4);
            // Circle Fit Info
            std::cout << std::format("  {:<18} = {:>10.4f} [mm]\n", "Radius", rC);
            std::cout << std::format("  {:<18} = {:>10.4f} [mm]\n", "RCent", _ev_hseed._helix._rcent);
            std::cout << std::format("  {:<18} = ({:.2f}, {:.2f}) [mm]\n", "Center (X,Y)", xC, yC);

            // Line Fit Info
            std::cout << std::format("  {:<18} = {:>10.4f} [rad/mm]\n", "dPhi/dZ", _dphidz);
            std::cout << std::format("  {:<18} = {:>10.4f} [mm/rad]\n", "Lambda", _ev_hseed._helix._lambda);
            std::cout << std::format("  {:<18} = {:>10.4f} [rad] {}\n", "fz0", _ev_hseed._helix._fz0, (wrapped ? "(2Pi Wrapped)" : ""));

            // Quality Metrics
            std::cout << std::string(60, '-') << "\n";
            std::cout << std::format("  {:<18} = {:>10.4f}\n", "Chi2/DOF (XY)", _ev_hseed._helix._chi2dXY);
            std::cout << std::format("  {:<18} = {:>10.4f}\n", "Chi2/DOF (ZPhi)", _ev_hseed._helix._chi2dZPhi);
            std::cout << std::format("  {:<18} = {:>10}\n", "Helicity", (_ev_hseed._helix._helicity == Helicity::poshel ? "Positive" : "Negative"));
            std::cout << std::string(60, '=') << std::endl;

            // --- Future Use / Commented out variables ---
            /*
            std::cout << std::format("  {:<15} = {:>10.4f} [rad]\n", "fz0", _ev_hseed._helix._fz0);
            std::cout << std::format("  {:<15} = {:>10}\n", "Helicity", (_ev_hseed._helix._helicity == Helicity::poshel ? "poshel" : "neghel"));
            std::cout << std::format("  {:<15} = {:>10.4f}\n", "Chi2dXY", _ev_hseed._helix._chi2dXY);
            */
        }


        std::cout<<"CROSSCHECK222"<<std::endl;
            // Print Header using std::format
            std::cout << std::format("{:<8} {:<10} {:<8} {:<8} {:<12} {:<12} {:<12} {:<12} {:<12} {:<12}\n",
                                     "Seg#", "HitID", "Used", "nTurn", "X [mm]", "Y [mm]", "Z [mm]", "Phi [rad]", "HelixPhi", "Err2");
            std::cout << std::string(115, '-') << "\n";

            // Print Rows using std::format
            _finder->_lineFitter.clear();
            for (const auto& h : _data.tcHits) {
                std::cout << std::format("{:<8} {:<10} {:<8} {:<8} {:<12.4f} {:<12.4f} {:<12.4f} {:<12.4f} {:<12.4f} {:<12.4f}\n",
                                         j,
                                         h.segmentIndice,
                                         (h.used ? "YES" : "NO"),
                                         h.nturn,
                                         h.x,
                                         h.y,
                                         h.z,
                                         h.phi,
                                         h.helixPhi,
                                         h.helixPhiError2);
      double phiWeight = 1.0 / (h.helixPhiError2);
      _finder->_lineFitter.addPoint(h.z, h.helixPhi, phiWeight);

            }
            std::cout << std::string(115, '=') << std::endl;
      std::cout << "LineFitter "
      << " dPhidZ =" << _finder->_lineFitter.dydx()
      << " Phi0 =" << _finder->_lineFitter.y0()
      << " chi2dZPhi =" << _finder->_lineFitter.chi2Dof() << std::endl;

        //saveHelix(i, _ev_hseed);//_hsColl is not filled, make sure if parametrs are added into _hsColl
    //HelixSeed hseed;
    _finder->setHelixHits(i, _ev_hseed);
    auto const& tccH    = _event->getValidHandle<mu2e::TimeClusterCollection>(_tcCollTag_fcl);
    _ev_hseed._timeCluster = art::Ptr<TimeCluster>(tccH, i);

          std::cout<<"CROSSCHECK = "<<std::endl;
          size_t nComboHitsInSegment = _data.tcHits.size();
          int nstrawhits__ = 0;
          for (size_t k = 0; k < nComboHitsInSegment; k++) {
            if(_data.tcHits[k].used == false) continue;
            //std::cout<<"_tcHits["<<k<<"].hitIndice = "<<_tcHits[k].hitIndice<<std::endl;
            std::cout<<"_tcHits["<<k<<"].hitIndice = "<<_data.tcHits[k].hitIndice<<std::endl;
            nstrawhits__ = nstrawhits__ + _data.tcHits[k].strawhits;
          }
          //std::cout<<"nstrawhits = "<<nstrawhits__<<std::endl;
      //-----------------------------------------------
      // Pre-selection on hits of helix candidate
      //-----------------------------------------------
      double      radius   = _ev_hseed._helix._radius;
      double      lambda   = _ev_hseed._helix._lambda;
      double      tanDip   = lambda/radius;
      // assuming B=1T
      double      mm2MeV   = 3/10.;
      double      pT       = radius*mm2MeV;
      double      p        = pT/std::cos( std::atan(tanDip));
      std::cout<<"p  = "<<p<<std::endl;
      std::cout<<"pT  = "<<pT<<std::endl;
      //if(p < 50) continue;
      //if(pT < 50) continue;
      // display only: keep every candidate, also the ones rejected by passHelixCuts
      if (_display->showsCandidates()) {
        const bool failXY = _ev_hseed._helix._chi2dXY   > _finder->_p.helixMaxChi2XY;
        const bool failZP = _ev_hseed._helix._chi2dZPhi > _finder->_p.helixMaxChi2ZPhi;
        const bool failN  = (int) _ev_hseed.hits().size() < _finder->_p.helixMinHits;
        std::string verdict = (failXY || failZP || failN) ? std::string("FAIL (") + (failXY ? Form("#chi^{2}_{XY}>%g", _finder->_p.helixMaxChi2XY) : "") +
                              ((failXY && failZP) ? ", " : "") + (failZP ? Form("#chi^{2}_{Z#phi}>%g", _finder->_p.helixMaxChi2ZPhi) : "") +
                              (((failXY || failZP) && failN) ? ", " : "") + (failN ? Form("nHits<%d", _finder->_p.helixMinHits) : "") + ")" : std::string("PASS");
        _dispCands.push_back(_ev_hseed);
        _dispCandLabels.push_back(Form("final seg %d : %s", j, verdict.c_str()));
      }
      if (getenv("PHIZ_MCDUMP_FULL"))   // TEMP MC dump
        _dumpFit.push_back(Form("HCUT %d %d %.3f %.3f %.3f %.3f %.4f %.4f %d", i, j, _ev_hseed._helix._radius,
                                _ev_hseed._helix._lambda, _ev_hseed._helix.centerx(), _ev_hseed._helix.centery(),
                                _ev_hseed._helix._chi2dXY, _ev_hseed._helix._chi2dZPhi,
                                (int) _finder->passHelixCuts(_ev_hseed)));
      // Step H.3: helixSplitMerged: the pre-merge segments of a merged segment become helix candidates
      {
        const bool pass = _finder->passHelixCuts(_ev_hseed);
        const int  mode = _finder->_p.helixSplitMerged;
        if (mode > 0 && splitFrom[j] == -1 && (mode == 2 || !pass)) {
          std::set<int> parts;
          for (const auto& h : _data.segmentHits[j]) parts.insert(h.segmentIndex);
          if (parts.size() > 1) {
            for (int s : parts) {
              if (s < 0 || s >= (int) _finder->_preMergeSegments.size()) continue;
              _data.segmentHits.push_back(_finder->_preMergeSegments[s]);
              splitFrom.push_back(j);
              std::cout << "[helixSplitMerged] segment " << j << (pass ? " (passed)" : " (failed)")
                        << ": pre-merge segment " << s << " with " << _finder->_preMergeSegments[s].size()
                        << " hits added as candidate " << _data.segmentHits.size() - 1 << std::endl;
            }
          }
        }
      }
      // End Step H.3
      if (!_finder->passHelixCuts(_ev_hseed)) continue;
    if (abs(lambda) <  100.) std::cout<<"0_CHECKKK__lambda<100 "<<std::endl;
    if (abs(lambda) >  1500.) std::cout<<"1_CHECKKK__lambda>1500 "<<std::endl;
    if (pT <  40.) std::cout<<"2_CHECKKK__pT<40 "<<std::endl;
    if (nstrawhits__ > 100) std::cout<<"3_CHECKKK__nhits>100 "<<std::endl;
    if (_ev_hseed._helix._chi2dXY > 5) std::cout<<"4_CHECKKK__chi2dxy "<<std::endl;
    if (_ev_hseed._helix._chi2dZPhi > 5) std::cout<<"5_CHECKKK__chi2dZPhi "<<std::endl;
    if (_ev_hseed._helix._chi2dZPhi > 5 and _ev_hseed._helix._chi2dXY > 5) std::cout<<"6_CHECKKK__chi2dXY_chi2dZPhi"<<std::endl;
    if (pT > 150) std::cout<<"7_CHECKKK__pT150 "<<std::endl;
    if (p > 500) std::cout<<"8_CHECKKK__p500 "<<std::endl;
    std::cout<<"========================================="<<std::endl;
    std::cout<<"run/subrun/eventNumber = "<<run<<"/"<<subrun<<"/"<<eventNumber<<std::endl;
    //std::cout<<"run_subrun_eventNumber_"<<run<<"_"<<subrun<<"_"<<eventNumber<<std::endl;
    std::cout<<"nTimeClusters_/_#_:"<<_data._nTimeClusters<<" / "<<i<<std::endl;
    std::cout<<"nSegments_/_#_:"<<nSegments<<" / "<<j<<std::endl;
    std::cout<<"Combohits/Strawhits_:"<<_ev_hseed._hhits.size()<<" / "<<nstrawhits__<<std::endl;
    std::cout << "timeclsuter_nChits = " << _data.tccol->at(i)._strawHitIdxs.size() << std::endl;
    std::cout << "timeclsuter_nShits = " << tc->_nsh << std::endl;
    std::cout << "radius = " << radius << std::endl;
    std::cout << "lambda = " << lambda << std::endl;
    std::cout << "pT     = " << pT << std::endl;
    std::cout << "p      = " << p  << std::endl;
    std::cout << "chi2dXY = " << _ev_hseed._helix._chi2dXY << std::endl;
   // _ev_hseed._helix._chi2dZPhi = 100;
    std::cout << "chi2dZPhi = " << _ev_hseed._helix._chi2dZPhi << std::endl;
    std::cout<<"========================================="<<std::endl;
        std::cout<<"kitagawa_06 "<<std::endl;
          //_ev_hseed._helix._helicity = hel;
            std::cout<<"kitagawa_07 "<<std::endl;
          //if (_ev_hseed.status().hasAnyProperty(_saveflag)){
            std::cout<<"kitagawa_08 "<<std::endl;
            helix_seed_vec.push_back(_ev_hseed);
            for (const auto& h : _data.tcHits) if (h.used) leftoverUsed.insert(h.hitIndice);
            std::cout<<"kitagawa_09 "<<std::endl;
      std::cout<<"_ev_hseed_radius = "<< _ev_hseed._helix._radius<<std::endl;
      std::cout<<"_ev_hseed_timeCluster = "<< _ev_hseed._timeCluster->nhits()<<std::endl;
      //std::cout<<"_ev_hseed._t0 = "<< _ev_hseed._t0 <<std::endl;
      //std::cout<<"_ev_hseed_helix = "<< _ev_hseed._helix._helicity <<std::endl;
              //kitagawa
            for (int m = 0; m < (int) helix_seed_vec.size(); ++m) {
    const HelixSeed& seed = helix_seed_vec.at(m); // Get the current HelixSeed
    std::cout << "HelixSeed [" << m << "]:" << std::endl;
    // Print time cluster information
    if (seed._timeCluster.isNonnull()) {
        std::cout << "  TimeCluster nhits: " << seed._timeCluster->nhits() << std::endl;
    } else {
        std::cout << "  TimeCluster: NULL PTR" << std::endl;
    }
    if (seed._timeCluster.isNonnull()) {
    std::cout << "  TimeCluster nhits: " << seed._timeCluster->nhits() << std::endl;
    // Try printing t0 using available methods
    std::cout << "  t0: " << seed._timeCluster->t0().t0() << std::endl;
    std::cout << "  t0 error: " << seed._timeCluster->t0().t0Err() << std::endl;
    // Print basic properties
    std::cout << "  Status: " << seed._status << std::endl;
    // Print helix parameters
    //std::cout << "  Helicity: " << seed._helix._helicity << std::endl;
    std::cout << "  Radius: " << seed._helix._radius << std::endl;
    std::cout << "  chi2ndf: " << seed._helix._chi2dXY<< std::endl;
    std::cout << "  chi2dZPhi: " << seed._helix._chi2dZPhi<< std::endl;
    //std::cout << "  Phi0: " << seed._helix._phi0 << std::endl;
    //std::cout << "  Lambda: " << seed._helix._lambda << std::endl;
    // Print hit information
    std::cout << "  Number of hits: " << seed._hhits.size() << std::endl;
} else {
    std::cout << "  TimeCluster: NULL PTR" << std::endl;
}
    std::cout << "--------------------------------------" << std::endl;
}
          //}
        //}//end loop over the helicity
        //int    index_best(-1);
    /*    int    index_best(0);
        //pickBestHelix(helix_seed_vec, index_best);
        std::cout<<"kitagawa_10 "<<std::endl;
        if ( (index_best>=0) && (index_best < 2) ){
          Helicity              hel_best = helix_seed_vec[index_best]._helix._helicity;
        std::cout<<"kitagawa_11 "<<std::endl;
          //Helicity              hel_best = temp_hseed._helix._helicity;
          if (_doSingleOutput_fcl) {
            hel_best = 0;
          }
          std::cout<<"hel_best = "<<hel_best<<std::endl;//kitagawa
          HelixSeedCollection*  hcol     = helcols[hel_best].get();
          hcol->push_back(helix_seed_vec[index_best]);
          //_hsColl
          //_hsColl     = helcols[hel_best].get();
          std::cout<<"kitagawa_111 "<<std::endl;
          //_hsColl->push_back(helix_seed_vec[index_best]);
          _hsColl = hcol;
          std::cout << "_hsColl_size = " << _hsColl->size() << std::endl;
          //helcols
          //helcols[hel_best]->push_back(helix_seed_vec[index_best]);
          std::cout<<"kitagawa_12 "<<std::endl;
          std::cout << "_hsColl_size = " << _hsColl->size() << std::endl;
          //std::cout << "_helcols = " << helcols->size() << std::endl;
       std::cout<<"kitagawa_12"<<std::endl;
    if (_hsColl && !_hsColl->empty()) {
    for (int m = 0; m < (int)_hsColl->size(); ++m) {
        if (_hsColl->at(m)._timeCluster.isNonnull()) {
            std::cout << "_hsColl_nhits[" << m << "] = " << _hsColl->at(m)._timeCluster->nhits() << std::endl;
        } else {
            std::cout << "_hsColl_nhits[" << m << "] = NULL PTR" << std::endl;
        }
    }
} else {
    std::cout << "_hsColl is nullptr or empty" << std::endl;
}
       std::cout<<"kitagawa_1"<<std::endl;
          //hcol->push_back(temp_hseed);
        } else if (index_best == 2){//both helices need to be saved
        std::cout<<"kitagawa_12_5 "<<std::endl;
*/
          /*for (unsigned k=0; k<_hels_fcl.size(); ++k){
            Helicity              hel   = helix_seed_vec[k]._helix._helicity;
            if (_doSingleOutput_fcl) {
              hel = 0;
            }
            HelixSeedCollection*  hcol  = helcols[hel].get();
            hcol->push_back(helix_seed_vec[k]);
          }*/
        //}
        std::cout<<"kitagawa_13 "<<std::endl;
        //std::cout << "_hsColl_size = " << _hsColl->size() << std::endl;
        //break;//kitagawa
      }// end loop over nSegments
      std::cout<<"kitagawa_14"<<std::endl;
      int    index_best(0);
      if ( (index_best>=0) && (index_best < 2) ){
      std::cout<<"(int)helix_seed_vec.size() = "<<(int)helix_seed_vec.size()<<std::endl;
      for(int s=0;s<(int)helix_seed_vec.size();s++){
        index_best = s;
        Helicity hel_best = helix_seed_vec[index_best]._helix._helicity;
          //Helicity              hel_best = temp_hseed._helix._helicity;
          if (_doSingleOutput_fcl) {
            hel_best = 0;
          }
          //std::cout<<"hel_best = "<<hel_best<<std::endl;//kitagawa
          HelixSeedCollection*  hcol     = helcols[hel_best].get();
          hcol->push_back(helix_seed_vec[index_best]);
          //hsColl->push_back(helix_seed_vec[index_best]);
          //_hsColl = hsColl;
      }
      }
      //Fill
      /*if(nSegments == 0) continue;
      double rmax = 0.0;
      for(int j=0; j<(int)_FitRadius.size(); j++){
        if(_FitRadius[j] > rmax) rmax = _FitRadius[j];
      }
      double diff = _mcRadius - rmax;
      if(_mcRadius > 10.0) _data.h_diffradius.push_back(diff);
      */
      //_data.h_diffradius.push_back(50.0);
      //break;
    }//end loop over TimeClusters (TCs)
    //-----------------------------------------------------------------------------
    // set diagnostic tool data members
    //-----------------------------------------------------------------------------
    //-----------------------------------------------------------------------------
    // put helix seed collection into the event record
    //-----------------------------------------------------------------------------
    std::cout<<"kitagawa_15"<<std::endl;
    //std::cout<<"hsColl = "<<hsColl->size()<<std::endl;
    //Event.put(std::move(tccol1));
    //Event.put(std::move(hsColl));
    // Print out all helicity values before moving hsColl
    //    std::cout<<"hsColl/hel = "<<"/"<<hel<<std::endl;
    //    Event.put(std::move(hsColl),Helicity::name(hel));
   // }
       // Print out all helicity values before moving hsColl
    for (auto const& hel : _hels_fcl) {
        std::cout << "Helicity: " << Helicity::name(hel) << std::endl;
    }
       std::cout<<"kitagawa_16"<<std::endl;
    if (_hsColl && !_hsColl->empty()) {
    for (int j = 0; j < (int)_hsColl->size(); ++j) {
        if (_hsColl->at(j)._timeCluster.isNonnull()) {
            std::cout << "_hsColl_timeclsuter_nhits[" << j << "] = " << _hsColl->at(j)._timeCluster->nhits() << std::endl;
            std::cout << "_hsColl_hits[" << j << "] = " << _hsColl->at(j)._hhits.size() << std::endl;
            if((int)_hsColl->at(j)._hhits.size() < 10 ) std::cout<<"akanyaro"<<std::endl;
            std::cout << "_hsColl_radius[" << j << "] = " << _hsColl->at(j)._helix._radius << std::endl;
            std::cout << "_hsColl_chi2dXY[" << j << "] = " << _hsColl->at(j)._helix._chi2dXY << std::endl;
            std::cout << "_hsColl_chi2dXY[" << j << "] = " << _hsColl->at(j)._helix._chi2dZPhi << std::endl;
            //std::cout << "_hsColl_mom[" << j << "] = " << _hsColl->at(j)._helix._momentum < std::endl;
        } else {
            std::cout << "_hsColl_nhits[" << j << "] = NULL PTR" << std::endl;
        }
    }
    } else {
      std::cout << "_hsColl is nullptr or empty" << std::endl;
    }
       std::cout<<"kitagawa_17"<<std::endl;
// Geometry handle once (not inside loops)
    // Store a copy of hsColl for each helicity
    /*for (auto const& hel : _hels_fcl) {
        std::cout << "hsColl/hel = " << Helicity::name(hel) << std::endl;
        Event.put(std::make_unique<HelixSeedCollection>(*hsColl), Helicity::name(hel));
    }*/
    // TEMP MC dump (not to be committed)
    if (getenv("PHIZ_MCDUMP") && moduleDescription().moduleLabel() == "PhiZSeedFinder") {   // TEMP: first instance only
      FILE* fo = fopen(Form("%s_%d_%d_%d.txt", getenv("PHIZ_MCDUMP"), run, subrun, eventNumber), "w");
      art::Handle<StrawDigiMCCollection> sdmcH;
      Event.getByLabel(art::InputTag("compressDigiMCs"), sdmcH);
      const StrawDigiMCCollection* sdmc = sdmcH.isValid() ? sdmcH.product() : nullptr;
      const int nsh = sdmc ? sdmc->size() : 0;
      std::map<int, std::pair<int,double>> simInfo;
      std::map<int, std::array<double,4>> simMom;   // pt, pz, start r, start z
      for (size_t itc = 0; itc < _data.tccol->size(); itc++) {
        for (auto ih : _data.tccol->at(itc)._strawHitIdxs) {
          const ComboHit& ch = _data.chcol->at(ih);
          std::vector<StrawHitIndex> shids;
          const ComboHitCollection* shcol = _data.chcol->fillStrawHitIndices(ih, shids);
          std::map<int,int> cnt;
          for (auto ish : shids) {
            if ((int) ish >= nsh) continue;
            auto const& step = (*sdmc)[ish].earlyStrawGasStep();
            if (step.isNonnull()) {
              int id = step->simParticle()->id().asInt();
              cnt[id]++;
              if (!simInfo.count(id)) {
                simInfo[id] = {step->simParticle()->pdgId(), step->simParticle()->startMomentum().vect().mag()};
                auto const& sp = step->simParticle();
                simMom[id] = {sp->startMomentum().vect().perp(), sp->startMomentum().vect().z(),
                              sp->startPosition().perp(), sp->startPosition().z()};
              }
            }
          }
          int best = -1, nb = 0;
          for (auto& kv : cnt) if (kv.second > nb) { best = kv.first; nb = kv.second; }
          fprintf(fo, "HIT %zu %d %d %d %d %d %.2f %.4f %.2f %.2f %zu %d %d %.1f %.4f %.4f %.2f %.2f\n", itc, (int) ih,
                  ch.strawId().station(), ch.strawId().plane(), ch.strawId().face(), ch.strawId().panel(),
                  ch.pos().z(), ch.pos().phi(), ch.pos().x(), ch.pos().y(), shids.size(), best, nb, ch.correctedTime(),
                  ch.uDir2D().x(), ch.uDir2D().y(), ch.uRes(), ch.vRes());
          if (getenv("PHIZ_MCDUMP_FULL")) {
            // CHX: ComboHit errors and straw id; SH: its straw hits with the MC truth of the straw
            fprintf(fo, "CHX %zu %d %d %d %d %d %.3f %.3f %.3f %.3f %.5f %.3f %.3f %.4f %.4f\n", itc, (int) ih,
                    ch.strawId().station(), ch.strawId().plane(), ch.strawId().panel(), ch.strawId().straw(),
                    ch.wireRes(), ch.transRes(), ch.timeRes(), ch.correctedTime(), ch.energyDep(),
                    ch.wireDist(), ch.qual(), ch.vDir().x(), ch.vDir().y());
            for (auto ish : shids) {
              const ComboHit& sh = shcol->at(ish);
              int sim = -1, pdg = 0;
              double mx = 0, my = 0, mz = 0, mpx = 0, mpy = 0, mpz = 0, mt = 0;
              if ((int) ish < nsh) {
                auto const& step = (*sdmc)[ish].earlyStrawGasStep();
                if (step.isNonnull()) {
                  sim = step->simParticle()->id().asInt(); pdg = step->simParticle()->pdgId();
                  mx = step->position().x(); my = step->position().y(); mz = step->position().z();
                  mpx = step->momentum().x(); mpy = step->momentum().y(); mpz = step->momentum().z();
                  mt = step->time();
                }
              }
              fprintf(fo, "SH %zu %d %d %d %d %d %d %.3f %.3f %.3f %.3f %.3f %.5f %.3f %.3f %.3f %.4f %.4f %d %d %.3f %.3f %.3f %.3f %.3f %.3f %.3f\n",
                      itc, (int) ih, (int) ish, sh.strawId().station(), sh.strawId().plane(), sh.strawId().panel(), sh.strawId().straw(),
                      sh.pos().x(), sh.pos().y(), sh.pos().z(), sh.correctedTime(), sh.wireDist(), sh.energyDep(),
                      sh.wireRes(), sh.transRes(), sh.timeRes(), sh.uDir().x(), sh.uDir().y(),
                      sim, pdg, mx, my, mz, mpx, mpy, mpz, mt);
            }
          }
        }
      }
      if (getenv("PHIZ_MCDUMP_FULL")) {
        for (auto& kv : simInfo) {
          art::Ptr<SimParticle> spp;
          for (size_t itc = 0; itc < _data.tccol->size() && spp.isNull(); itc++) {
            for (auto ih : _data.tccol->at(itc)._strawHitIdxs) {
              std::vector<StrawHitIndex> sv; _data.chcol->fillStrawHitIndices(ih, sv);
              for (auto ish : sv) {
                if ((int) ish >= nsh) continue;
                auto const& st = (*sdmc)[ish].earlyStrawGasStep();
                if (st.isNonnull() && (int) st->simParticle()->id().asInt() == kv.first) { spp = st->simParticle(); break; }
              }
              if (spp.isNonnull()) break;
            }
          }
          if (spp.isNull()) continue;
          const int par = (spp->parent().isNonnull()) ? (int) spp->parent()->id().asInt() : -1;
          fprintf(fo, "SIMX %d %d %d %d %.3f %.3f %.3f %.3f %.3f %.3f %.3f\n", kv.first, spp->pdgId(), par,
                  (int) spp->creationCode(), spp->startPosition().x(), spp->startPosition().y(), spp->startPosition().z(),
                  spp->startGlobalTime(), spp->startMomentum().x(), spp->startMomentum().y(), spp->startMomentum().z());
        }
        for (const auto& l : _dumpFit) fprintf(fo, "%s\n", l.c_str());
      }
      for (auto& kv : simInfo) fprintf(fo, "SIM %d %d %.1f %.1f %.1f %.1f %.1f\n", kv.first, kv.second.first, kv.second.second,
                                       simMom[kv.first][0], simMom[kv.first][1], simMom[kv.first][2], simMom[kv.first][3]);
      // NSIMP1: particles of THelixAna fNSimp[1]: >= 20 straw hits (all StrawDigiMCs), p(start) >= 80 MeV/c, ancestry
      // reaches the primary pbar and the direct pbar daughter starts at the pbar vertex (1e-2 mm, 1e-3 ns)
      if (sdmc) {
        std::map<int, int> nshAll;
        std::map<int, art::Ptr<SimParticle>> sps;
        for (auto const& dmc : *sdmc) {
          auto const& step = dmc.earlyStrawGasStep();
          if (step.isNull()) continue;
          int id = step->simParticle()->id().asInt();
          nshAll[id]++; sps[id] = step->simParticle();
        }
        fprintf(fo, "NSIMP1 :");
        for (auto& kv : nshAll) {
          const auto& sp = sps[kv.first];
          if (kv.second < 20 || sp->startMomentum().vect().mag() < 80.0) continue;
          art::Ptr<SimParticle> cur = sp, top;
          for (int depth = 0; depth < 1000 && cur.isNonnull(); depth++) {
            art::Ptr<SimParticle> par = cur->parent();
            if (par.isNull() || !par.isAvailable()) break;
            if (par->pdgId() == -2212 && (par->parent().isNull())) {
              double dr = (cur->startPosition() - par->startPosition()).mag();
              double dt = cur->startGlobalTime() - par->startGlobalTime();
              if (dr < 1.0e-2 && std::fabs(dt) < 1.0e-3) top = par;
              break;
            }
            cur = par;
          }
          if (top.isNonnull()) fprintf(fo, " %d", kv.first);
        }
        fprintf(fo, "\n");
      }
      for (const auto& sn : _data.stepSnapshots) {
        for (size_t is = 0; is < sn.segments.size(); is++) {
          fprintf(fo, "SNAP %s %d %d %d %zu :", sn.step.c_str(), sn.tc, sn.iteration, sn.pass, is);
          for (int h : sn.segments[is]) fprintf(fo, " %d", h);
          fprintf(fo, "\n");
        }
      }
      for (auto& kv : helcols) {
        for (size_t k = 0; k < kv.second->size(); k++) {
          const HelixSeed& hs = kv.second->at(k);
          const RobustHelix& rh = hs.helix();
          fprintf(fo, "HELIX %d %zu %.2f %.2f %.2f %.2f %.3f %.3f :", (int) kv.first.value(), k,
                  rh.radius(), rh.centerx(), rh.centery(), rh.lambda(), rh.chi2dXY(), rh.chi2dZPhi());
          for (size_t j = 0; j < hs.hits().size(); j++) {
            // find index in chcol by position match
            const ComboHit& hh = hs.hits()[j];
            int idx = -1;
            for (size_t c = 0; c < _data.chcol->size(); c++)
              if (std::fabs(_data.chcol->at(c).pos().z()-hh.pos().z()) < 1e-3 && std::fabs(_data.chcol->at(c).pos().x()-hh.pos().x()) < 1e-3
                  && std::fabs(_data.chcol->at(c).pos().y()-hh.pos().y()) < 1e-3) { idx = c; break; }
            fprintf(fo, " %d", idx);
          }
          fprintf(fo, "\n");
        }
      }
      fclose(fo);
    }
    // interactive display: the helices written to the output collection(s), one at a time
    if (_display->enabled()) {
      std::vector<const HelixSeed*> outHelices;
      if (_doSingleOutput_fcl) {
        auto it = helcols.find(Helicity(0));
        if (it != helcols.end()) for (const auto& hs : *it->second) outHelices.push_back(&hs);
      }
      else {
        for (auto const& hel : _hels_fcl) {
          auto it = helcols.find(hel);
          if (it != helcols.end()) for (const auto& hs : *it->second) outHelices.push_back(&hs);
        }
      }
      if (_display->showsCandidates()) {
        std::vector<const HelixSeed*> cands;
        for (const auto& hs : _dispCands) cands.push_back(&hs);
        _display->setCandidates(cands, _dispCandLabels);
      }
      _display->showEvent(run, subrun, eventNumber, outHelices, _data.stepSnapshots, _data.chcol, _data.tccol);
    }
    // leftoverTCs: for every input time cluster, the ComboHits not used by any output helix of this module;
    // clusters with >= leftoverMinHits ComboHits are written (t0, position and calo cluster of the input cluster)
    if (_leftoverTCs_fcl) {
      auto lo = std::make_unique<TimeClusterCollection>();
      for (size_t itc = 0; itc < _data.tccol->size(); ++itc) {
        const TimeCluster& in = _data.tccol->at(itc);
        TimeCluster out = in;
        out._strawHitIdxs.clear();
        out._nsh = 0;
        for (auto idx : in._strawHitIdxs) {
          if (leftoverUsed.count((int) idx)) continue;
          out._strawHitIdxs.push_back(idx);
          out._nsh += _data.chcol->at(idx).nStrawHits();
        }
        if ((int) out._strawHitIdxs.size() < _leftoverMinHits_fcl) continue;
        std::cout << "[leftoverTCs] TC " << itc << ": " << out._strawHitIdxs.size() << " of " << in._strawHitIdxs.size()
                  << " ComboHits left" << std::endl;
        lo->push_back(out);
      }
      Event.put(std::move(lo), "leftover");
    }
    //-----------------------------------------------------------------------------
    // Step P: helix pair time selection (helixPairTimeSelection), as THelixAnaModule Step 4.3 (MultiHelixFilter):
    //   good helix = passHelixCuts (chi2XY <= helixMaxChi2XY, chi2ZPhi <= helixMaxChi2ZPhi, >= helixMinHits ComboHits);
    //   a good helix is kept if another good helix of the event (all time clusters and helicities) has
    //   |t0_i - t0_j| <= helixPairTimeWindow. Without any pair in time, helixPairKeepSingle keeps the good helix
    //   with the most ComboHits. The other helices are removed from the output.
    //-----------------------------------------------------------------------------
    if (_helixPairTimeSelection_fcl) {
      struct HRef { HelixSeedCollection* col; size_t idx; double t0; size_t nch; };
      std::vector<HRef> good;
      for (auto& kv : helcols) {
        if (!kv.second) continue;
        for (size_t k = 0; k < kv.second->size(); ++k) {
          const HelixSeed& hs = kv.second->at(k);
          if (!_finder->passHelixCuts(hs)) continue;
          good.push_back({kv.second.get(), k, hs.t0().t0(), hs.hits().size()});
        }
      }
      std::vector<bool> keep(good.size(), false);
      bool anyPair = false;
      for (size_t a = 0; a < good.size(); ++a)
        for (size_t b = a + 1; b < good.size(); ++b)
          if (std::fabs(good[a].t0 - good[b].t0) <= _helixPairTimeWindow_fcl) { keep[a] = keep[b] = true; anyPair = true; }
      if (!anyPair && _helixPairKeepSingle_fcl && !good.empty()) {
        size_t best = 0;
        for (size_t a = 1; a < good.size(); ++a) if (good[a].nch > good[best].nch) best = a;
        keep[best] = true;
      }
      std::map<HelixSeedCollection*, std::set<size_t>> kept;
      for (size_t a = 0; a < good.size(); ++a) if (keep[a]) kept[good[a].col].insert(good[a].idx);
      int nIn = 0, nOut = 0;
      for (auto& kv : helcols) {
        if (!kv.second) continue;
        HelixSeedCollection sel;
        const auto& ks = kept[kv.second.get()];
        for (size_t k = 0; k < kv.second->size(); ++k) if (ks.count(k)) sel.push_back(kv.second->at(k));
        nIn += kv.second->size(); nOut += sel.size();
        *kv.second = sel;
      }
      if (_debugLevel_fcl > 0)
        std::cout << "[helixPairTimeSelection] helices " << nIn << " -> " << nOut << (anyPair ? " (pairs in time)" : " (no pair in time)") << std::endl;
    }
    // End Step P

     if (_doSingleOutput_fcl) {
      std::cout<<"_doSingleOutput"<<std::endl;
      Event.put(std::move(helcols[0]));
      //Event.put(std::move(hsColl));
    } else{
      std::cout<<"kitagawa_hel"<<std::endl;
      std::cout<<"_hels.size() = "<<_hels_fcl.size()<<std::endl;
      for(auto const& hel : _hels_fcl ) {
        //std::cout<<"hel = "<<hel<<std::endl;
        //Event.put(std::move(helcols[hel]),Helicity::name(hel));
        Event.put(std::move(helcols[hel]),Helicity::name(hel));
      }
    }
    std::cout << "kitagawa_18" << std::endl;
  }//end event entry point
}
//-----------------------------------------------------------------------------
// macro that makes this class a module.
//-----------------------------------------------------------------------------
DEFINE_ART_MODULE(mu2e::PhiZSeedFinder)
//-----------------------------------------------------------------------------
// done
//-----------------------------------------------------------------------------
