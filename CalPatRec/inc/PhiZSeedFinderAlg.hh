//
// Compton electron finder algorithm
//
//
#ifndef CalPatRec_PhiZSeedFinderAlg_hh
#define CalPatRec_PhiZSeedFinderAlg_hh



#include "Offline/RecoDataProducts/inc/StrawHit.hh"
#include "Offline/RecoDataProducts/inc/StrawHitFlag.hh"
#include "Offline/RecoDataProducts/inc/TimeCluster.hh"
#include "Offline/RecoDataProducts/inc/ComboHit.hh"

#include "Offline/Mu2eUtilities/inc/LsqSums2.hh"
#include "Offline/Mu2eUtilities/inc/LsqSums4.hh"

#include "Offline/CalPatRec/inc/PhiZSeedFinder_types.hh"
#include "Offline/CalPatRec/inc/PhiZLeftoverSearch.hh"
#include <functional>
#include <array>
#include <map>
#include <set>


namespace mu2e {
  class Calorimeter;
  class Tracker;

  using PhiZSeedFinderTypes::Data_t;
  using PhiZSeedFinderTypes::PhiZHit;
  using PhiZSeedFinderTypes::PhiZHitFitInfo;
  using PhiZSeedFinderTypes::PhiZAddCandidate;
  using PhiZSeedFinderTypes::PhiZSegment;
  using PhiZSeedFinderTypes::PhiZMergeCandidate;
  using PhiZSeedFinderTypes::cHit;

//-----------------------------------------------------------------------------
// fcl parameters of the segment search step00 - step03 (PhiZSeedFinder module).
// The defaults are the Plan A settings: errors from the ComboHit resolutions,
// chi2/ndf < 3, pull < 3. For Plan B (common phi error, plain distance to the line) set
// tripletCommonPhiError and extensionCommonPhiError to 0.1, see CalPatRec/fcl/prolog.fcl.
//-----------------------------------------------------------------------------
  struct PhiZSegmentParams {
    // step00: segment candidates in 3 consecutive stations
    double tripletSeedMaxDphi     = 2.0;     // seed (station n, n-2 hits): reject if |dphi| >= this [rad]
    double tripletSeedWindow      = 0.4;     // first hit collection around the seed line: |residual| < this [rad]
    int    tripletMaxIterations   = 5;       // fit and re-collect until the hit set is stable, at most this many times
    int    tripletMinHits         = 5;       // minimum number of hits (in the 3 stations)
    double tripletMaxSlope        = 5.0e-3;  // |dphi/dz| <= this [rad/mm]
    double tripletMaxChi2NDF      = 3.0;     // chi2/ndf < this (Plan B: (RMS/commonPhiError)^2)
    double tripletMaxPull         = 3.0;     // hit collection: |residual|/error < this (Plan B: |residual| < this*commonPhiError)
    double tripletCommonPhiError  = 0.0;     // 0: Plan A (sigmaPhi of the hits), > 0: Plan B (common error [rad])
    // step00: segment candidates in 2 consecutive stations, competing with the 3-station ones in step01
    bool   pairSearch             = false;   // search the station pair (n, n-1) in each window
    double pairSeedMaxDphi        = 1.0;     // seed (station n, n-1 hits): reject if |dphi| >= this [rad]
    double pairMaxChi2NDF         = 3.0;     // chi2/ndf < this for the 2-station candidates
    bool   pairLowerVeto          = false;   // (pairSearch) the lower pair (n-1, n-2) competes in step01 as a veto only
    // step02, step03: hits added to a segment
    double extensionMaxPull       = 3.0;     // |residual|/error < this (Plan B: |residual| < this*commonPhiError)
    double extensionCommonPhiError = 0.0;    // 0: Plan A (sigmaPhi of the hits), > 0: Plan B (common error [rad])
    bool   extensionUpContinuous  = false;   // step03: extend upstream (station+1, +2, ...) while hits are added
    bool   extensionDropOutlier   = true;    // step03: drop the hit of largest leave-one-out pull if the line without it adds more hits
    double extensionDropMinPull   = 2.0;     // step03 (extensionDropOutlier): leave-one-out |pull| of that hit must exceed this
    int    extensionDropMinGain   = 2;       // step03 (extensionDropOutlier): the line without the hit must add at least this many more hits
    // helix circle: physical range check (e) and tracker-phi slope check (f); a circle failing a
    // check is refitted to the hits with its centre restricted to the allowed region;
    // target constraint (g): the circle is refitted with the target point (see checkHelixCircle)
    bool   helixRangeCheck        = false;   // (e) require d+R <= helixMaxDplusR and d-R <= helixMaxDminusR
    double helixMaxDplusR         = 720.;    // max d+R [mm] (d: distance of the circle centre from the axis)
    double helixMaxDminusR        = 250.;    // max d-R [mm] (closest approach of the circle to the axis)
    bool   helixPhiSlopeCheck     = false;   // (f) sign of the helix phase slope = sign of the tracker phi slope
    double helixPhiSlopeMin       = 2.0e-4;  // (f) segments with |tracker dphi/dz| below this [rad/mm] are not used
    bool   helixTargetConstraint  = true;    // (g) refit the circle with the axis point (0, 0) added as a pseudo-hit
                                             //     (stopping-target point of AgnosticHelixFinder, useStoppingTarget)
    double helixTargetSigma       = 200.;    // (g) error of the target pseudo-hit [mm]
    bool   helixCircleCleanup     = true;    // helix fit: circle clean-up as in the merge (cleanupCircleHits)
    // final helix selection (passHelixCuts)
    double helixMaxChi2XY         = 5.0;     // keep the helix if chi2/ndf of the circle (XY) <= this
    double helixMaxChi2ZPhi       = 5.0;     // keep the helix if chi2/ndf of the phi-z line <= this
    int    helixMinHits           = 10;      // keep the helix if it has >= this many ComboHits
    bool   helixT0FixedSlope      = false;   // helix t0 at z = 0: fit only the offset, slope fixed to 1/vz of the helix (beta = 1)
    // helix candidates (study options, all off by default)
    bool   helixRecoverHits       = false;   // add time-cluster hits close to the helix (circle and phi-z pulls), refit, repeat
    double helixRecoverMaxPull    = 3.0;     // (helixRecoverHits) max |pull| of a hit to the circle and to the phi-z line
    int    helixSplitMerged       = 0;       // 1: a merged segment whose helix fails -> its pre-merge segments are tried as helices
                                             // 2: the pre-merge segments of every merged segment are tried as well
    bool   helixCircleRetry       = false;   // a helix failing the chi2 cuts is refitted with the target constraint forced
                                             // (sigma helixTargetSigma, 100, 50 mm); the passing variant of smallest chi2 is kept
    double helixT0SlopeTol        = 0;       // (helixT0FixedSlope) > 0: fixed slope only if |free slope - dtdz| > tol*dtdz
    bool   helixRecoverExclusive  = false;   // (helixRecoverHits) do not recover hits of the other segments
    bool   helixTurnScan          = false;   // phi-z fit: 2 pi turns between the sub-segments by a scan of all combinations (min chi2)
    double helixTurnScanMaxSlope  = 0.025;   // (helixTurnScan) max |dphi/dz| [rad/mm] (maxDphiDz of AgnosticHelixFinder)
    bool   helixCleanupAfterTarget = false;  // after the target-constrained refit: drop the hit of largest circle pull while
                                             // chi2/ndf > helixMaxChi2XY and > 10 hits, if the chi2 improves
    // collectLeftover: helix candidates from the time-cluster hits not used by the output helices,
    // (a) PhiZLeftoverSearch, (b) fitted and cut as the segments (enable false: off)
    PhiZLeftoverSearch::Params leftover;
  };

  class PhiZSeedFinderAlg {
  public:
//-----------------------------------------------------------------------------
// data members
//-----------------------------------------------------------------------------
    Data_t*         _data;
    bool projectedXY = false;
    bool smoothPhi = false;
    double mergeChi2Limit = -1.;

    // members ending in "_fcl" hold values of fcl parameters (here: of the PhiZSeedFinder module)
    int             _debugLevel_fcl;      // debugLevel of the module (fcl)
    PhiZSegmentParams _p;                  // fcl parameters of the segment search
    ::LsqSums2      _lineFitter;          // phi-z line fitter of the segment steps, the merging and the helix fit
    int             _currentTC = -1;      // time cluster processed by findSegments (for recordStep)
    ::LsqSums4      _circleFitter;        // circle fitter of the merging and of the helix fit
    // circle of the helix replaced by checkHelixCircle (used by setHelixParameters instead of _circleFitter)
    bool            _circleOverride = false;
    bool            _circleCheckFirstPass = false;   // fitSegmentHelix runs without the circle checks
    double          _ovX0 = 0, _ovY0 = 0, _ovR = 0, _ovChi2Dof = 0;
    bool            _forceTargetPass = false;          // helixCircleRetry: skip the first pass, always apply the circle checks
    std::map<int, std::array<double,2>> _phiHint;        // collectLeftover: segment -> (dphi/dz, phi0) of (a), unwrapping hint
    std::vector<std::vector<PhiZHit>> _preMergeSegments;   // segments before mergeSegmentsAll (minHits stage), index = segmentIndex
    // thresholds of mergeSegmentsAll (can be promoted to fhicl parameters)
    double          _circleCleanupMaxChi2NDF = 5.0;  // target chi2/ndf of the circle clean-up (merge pair, helix fit)
    double          _mergeMaxZalpha  = 5.0;  // upper limit on the slope pull (VETO-1)
    double          _mergeMaxZphi    = 5.0;  // upper limit on the phase pull (VETO-2)
//-----------------------------------------------------------------------------
// functions
//-----------------------------------------------------------------------------

    explicit     PhiZSeedFinderAlg(Data_t* Data, int DebugLevel, const PhiZSegmentParams& Params = PhiZSegmentParams());
//-----------------------------------------------------------------------------
// other functions
//-----------------------------------------------------------------------------

    // fill _data->hitsInCluster with the hits of time cluster 'Tc', ordered in z
    void         fillHitsInTimeCluster(int Tc);
    // fill _data->stationData: indices of _data->hitsInCluster per station and face
    void         organizeHitsByFace  ();

//-----------------------------------------------------------------------------
// segment selection steps of the PhiZ segment search (moved from PhiZSeedFinder_module.cc)
//-----------------------------------------------------------------------------
    enum SegmentComp{unique=-1,first=0,second=1};
    void step00_findTriplets(std::vector<PhiZHit> (&Hits_In_Station)[3], std::vector<std::vector<PhiZHit>>& segment_candidates);
    void step00_findPairs(const std::vector<PhiZHit>& A, const std::vector<PhiZHit>& B, std::vector<std::vector<PhiZHit>>& segment_candidates);
    void findLineSegments(const std::vector<const PhiZHit*>& Pool, const std::vector<PhiZHit>& SeedA, const std::vector<PhiZHit>& SeedB,
                          double MaxDphi, int NStations, std::vector<std::vector<PhiZHit>>& segment_candidates);
    std::vector<const PhiZHit*> selectPerFace(const std::vector<const PhiZHit*>& Pool, const std::function<double(const PhiZHit*)>& Score,
                                              double MaxScore) const;   // step00 hit selection per face
    void refitSegmentLine(std::vector<PhiZHit>& seg);   // refit after a change of the hits (step05)
    void step01_applyLowerPairVeto(std::vector<std::vector<PhiZHit>>& segment_candidates, const std::vector<std::vector<PhiZHit>>& lower_pairs);
    void step01_removeDuplicateSegments(const std::vector<std::vector<PhiZHit>>& segment_candidates, std::vector<std::vector<PhiZHit>>& ThisIsBestSegment, int nCH);
    void step02_addHitsInTriplet(int station, std::vector<std::vector<PhiZHit>>& ThisIsBestSegment, int nCH);
    void step03_extendToNeighbourStations(std::vector<std::vector<PhiZHit>>& ThisIsBestSegment, int station, int nCH);
    void step05_resolveSharedHits(std::vector<std::vector<PhiZHit>>& all_ThisIsBestSegment);
    void step06_removeOverlappingSegments(std::vector<std::vector<PhiZHit>>& all_ThisIsBestSegment, double threshold_deltaphi);
    void removeRedundantSegments(std::vector<std::vector<PhiZHit>>& all_ThisIsBestSegment, double threshold_deltaphi);
    SegmentComp compareSegments(const std::vector<PhiZHit>& seg1,
    const std::vector<PhiZHit>& seg2);
    void countHits(const std::vector<PhiZHit>& seg1, const std::vector<PhiZHit>& seg2, unsigned& nh1, unsigned& nh2, unsigned& nover);
    void fitPhiZLineFixedError(const std::vector<PhiZHit>& segment, double& chi2ndf, double& alpha, double& beta) const;

//-----------------------------------------------------------------------------
// merging of segments (moved from PhiZSeedFinder_module.cc)
//-----------------------------------------------------------------------------
    bool evaluateMergePair(const std::vector<PhiZHit>& segRef,
                           const std::vector<PhiZHit>& segTest,
                           int refIdx, int testIdx,
                           PhiZMergeCandidate& cand);
 void mergeSegmentsAll(
    std::vector<std::vector<PhiZHit>>& all_ThisIsBestSegment,
    double thre_residual);
    void fitSegmentLineWithTurns(int index, double& alpha, double& alphaError, double& beta, double& betaError, double& chindf);
    // circle error^2 of a ComboHit for the circle (xC, yC, rC) (weight 1/error^2 of the circle fit)
    double computeCircleError2(int hitIndice, double xC, double yC, double rC) const;
    // phase of a ComboHit around the circle centre and its error^2
    void computeHelixPhi(int hitIndice, double xC, double yC, double& helixPhi, double& helixPhiError2) const;
    // circle clean-up (merge pair and helix fit): while the circle chi2/ndf > _circleCleanupMaxChi2NDF and
    // > 10 hits are used, drop the hit whose removal lowers the chi2/ndf most, then refit the circle.
    // Hit: PhiZHit or cHit (x, y, hitIndice, station, used, circleError2). _circleFitter must hold the
    // weighted fit of the used hits. Returns the number of dropped hits (used = false).
    template <class Hit> int cleanupCircleHits(std::vector<Hit>& hits, double& xC, double& yC, double& rC, const std::string& tag);

//-----------------------------------------------------------------------------
// helix fit of a segment (moved from PhiZSeedFinder_module.cc)
//-----------------------------------------------------------------------------
    void tcHitsFill(int isegment);
    // helix of one segment (_data->tcHits): circle fit (clean-up if helixCircleCleanup), circle checks,
    // helix phase of the hits, phi-z line fit with the 2 pi turns of the sub-segments
    void fitSegmentHelix(int tc, int isegment);
    // (e), (f), (g): check the helix circle (centre xC, yC, radius rC) of the used tcHits; if it fails,
    // refit with the centre restricted to the allowed region. Returns true if the circle was replaced.
    bool checkHelixCircle(double& xC, double& yC, double& rC);
    // helixRecoverHits: add to segment 'isegment' the time-cluster hits close to its current helix (circle and
    // phi-z line of fitSegmentHelix), at most one per face, none on the faces of the segment; returns the number added
    int  recoverHelixHits(int isegment);
    int  leftoverCircleCandidates(const std::set<int>& used);   // collectLeftover (a): appends candidates to segmentHits
    // helixCircleRetry: if the helix of segment 'isegment' fails the chi2 cuts, refit it with the target constraint
    // forced (several target sigmas) and keep the passing variant of smallest chi2XY + chi2ZPhi (else the original)
    // returns the forced target sigma of the kept variant, -1 if the original fit is kept
    double retryHelixCircle(int tc, int isegment);
    // tcHitsFill + fitSegmentHelix; forcedSigma > 0: target constraint with this sigma, first pass skipped
    void refitSegmentHelix(int tc, int isegment, double forcedSigma = -1);

//-----------------------------------------------------------------------------
// segment search of a time cluster (moved from PhiZSeedFinder_module.cc)
//-----------------------------------------------------------------------------
    void findSegments(double thre_residual, int tc);

//-----------------------------------------------------------------------------
// helix seed of a fitted segment (moved from PhiZSeedFinder::produce)
//-----------------------------------------------------------------------------
    // helix parameters from the circle and phi-z line fits of fitSegmentHelix;
    // also returns dphi/dz and whether fz0 was wrapped by 2pi (for the printout)
    void         setHelixParameters  (HelixSeed& Hs, double& DPhiDZ, bool& Wrapped);
    // hits (with helixPhi), t0 and status of the helix seed of time cluster 'Tc';
    // the time cluster Ptr is set by the module
    void         setHelixHits        (int Tc, HelixSeed& Hs);
    // final helix selection: chi2/dof of the XY and ZPhi fits <= helixMaxChi2XY / helixMaxChi2ZPhi, >= helixMinHits ComboHits
    bool         passHelixCuts       (const HelixSeed& Hs) const;
    // display only: keep the segments after a step of findSegments, see Data_t::stepSnapshots
    void         recordStep          (const char* Step, int Iteration, int Pass,
                                      const std::vector<std::vector<PhiZHit>>& Segments);

//-----------------------------------------------------------------------------
// stateless helpers of the PhiZ segment search (moved from PhiZSeedFinder_module.cc)
//-----------------------------------------------------------------------------
    // angle between the transverse positions (x1,y1) and (x2,y2), in [0,pi]
    static double azimuthDifference(double x1, double y1, double x2, double y2);
    // sign (+1/-1) of the rotation from (x1,y1) to (x2,y2): sign of the z component of the cross product
    static double rotationSign     (double x1, double y1, double x2, double y2);
    // |phi2 - (alpha*z2 + beta)|: residual of (z2,phi2) to the line phi = alpha*z + beta
    static double phiResidual      (double alpha, double beta, double z1, double phi1, double z2, double phi2);
    // phi-z line fit of a segment: z of the hits, phi = fit.deltaphi of the hits
    static void   fitSegmentLine   (const std::vector<PhiZSeedFinderTypes::PhiZHit>& hits, double& alpha, double& beta, double& chindf);
  };
}
#endif
