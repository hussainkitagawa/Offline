//
// PhiZLeftoverSearch: helix candidates from the time-cluster hits not used by the PhiZSeedFinder output helices
// (fcl table "collectLeftover" of the PhiZSeedFinder module, switched on/off with collectLeftover.enable).
//
//   (a) this class: circle from hit pairs + axis point (0, 0) (or hit triplets), then a dphi/dz scan
//       (one hit per face); each candidate is returned with its phi-z line
//   (b) PhiZSeedFinderAlg: the candidates are fitted and cut as the segments (fitSegmentHelix,
//       passHelixCuts); the phi-z line of (a) is used to unwrap the helix phi (phiHint)
//
// No calorimeter information is used.
//
#ifndef CalPatRec_PhiZLeftoverSearch_hh
#define CalPatRec_PhiZLeftoverSearch_hh

#include <vector>

#include "fhiclcpp/types/Atom.h"

#include "Offline/CalPatRec/inc/PhiZSeedFinder_types.hh"

namespace mu2e {

  class PhiZLeftoverSearch {
  public:
//-----------------------------------------------------------------------------
// fcl configuration (table collectLeftover); the defaults are the values tuned on the
// 300 1BB events with 2 reconstructable particles (2026-12-09)
//-----------------------------------------------------------------------------
    struct Config {
      using Name    = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::Atom<bool>   enable      {Name("enable"     ), Comment("search helices in the hits not used by the output helices"), false };
      fhicl::Atom<int>    mode        {Name("mode"       ), Comment("circle votes: 0 = hit pairs + axis point (0, 0), 1 = hit triplets"), 0 };
      fhicl::Atom<double> bin         {Name("bin"        ), Comment("circle-center histogram bin [mm] (peak = sum of 3x3 bins)"), 40. };
      fhicl::Atom<double> minR        {Name("minR"       ), Comment("min circle radius [mm]"), 40. };
      fhicl::Atom<double> maxR        {Name("maxR"       ), Comment("max circle radius [mm]"), 500. };
      fhicl::Atom<double> minPairDist {Name("minPairDist"), Comment("min XY distance between the hits of a vote [mm]"), 50. };
      fhicl::Atom<double> circleTol   {Name("circleTol"  ), Comment("max |distance to the center - R| of a candidate hit [mm]"), 50. };
      fhicl::Atom<double> phiTol      {Name("phiTol"     ), Comment("max phi residual to the phi-z line [rad]"), 0.5 };
      fhicl::Atom<double> minSlope    {Name("minSlope"   ), Comment("min |dphi/dz| of the scan [rad/mm]"), 0.0003 };
      fhicl::Atom<double> maxSlope    {Name("maxSlope"   ), Comment("max |dphi/dz| of the scan [rad/mm]"), 0.025 };
      fhicl::Atom<double> slopeStep   {Name("slopeStep"  ), Comment("step of the dphi/dz scan [rad/mm]"), 0.0001 };
      fhicl::Atom<int>    minHits     {Name("minHits"    ), Comment("min ComboHits of a candidate"), 10 };
      fhicl::Atom<int>    maxCand     {Name("maxCand"    ), Comment("max candidates per time cluster"), 5 };
      fhicl::Atom<int>    maxFail     {Name("maxFail"    ), Comment("max circle peaks without a candidate per time cluster"), 5 };
      fhicl::Atom<bool>   phiHint     {Name("phiHint"    ), Comment("(b): unwrap the helix phi of a candidate with its phi-z line"), true };
      fhicl::Atom<int>    debugLevel  {Name("debugLevel" ), Comment("> 0: print the candidates"), 0 };
    };

    struct Params {
      bool   enable      = false;
      int    mode        = 0;
      double bin         = 40.;
      double minR        = 40.;
      double maxR        = 500.;
      double minPairDist = 50.;
      double circleTol   = 50.;
      double phiTol      = 0.5;
      double minSlope    = 0.0003;
      double maxSlope    = 0.025;
      double slopeStep   = 0.0001;
      int    minHits     = 10;
      int    maxCand     = 5;
      int    maxFail     = 5;
      bool   phiHint     = true;
      int    debugLevel  = 0;
    };

    // one helix candidate of step (a)
    struct Candidate {
      std::vector<PhiZSeedFinderTypes::PhiZHit> hits;   // sorted by z, one per face
      double cx = 0, cy = 0, R = 0;                     // circle of step a.1
      double slope = 0, phi0 = 0;                       // phi-z line of step a.2: phi = slope*z + phi0 (around (cx, cy))
      int    nOnCircle = 0, nLeft = 0;
    };

    static Params fromConfig(const Config& c);

    PhiZLeftoverSearch() = default;
    explicit PhiZLeftoverSearch(const Params& p) : _p(p) {}

    const Params& params() const { return _p; }
    bool  enabled()        const { return _p.enable; }

    // step (a): candidates from the given (leftover) hits
    std::vector<Candidate> find(const std::vector<PhiZSeedFinderTypes::PhiZHit>& hits) const;

  private:
    Params _p;
  };
}

#endif
