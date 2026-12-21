#ifndef CalPatRec_PhiZSeedFinder_types_hh
#define CalPatRec_PhiZSeedFinder_types_hh

namespace art {
  class Event;
}

namespace fhicl {
  class ParameterSet;
}

#include <algorithm>
#include <map>
#include <string>
#include <vector>

#include "TObject.h"
#include "TClonesArray.h"

#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Table.h"

#include "Offline/DataProducts/inc/StrawId.hh"
#include "Offline/RecoDataProducts/inc/StereoHit.hh"
#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/TimeCluster.hh"
#include "Offline/TrackerGeom/inc/Straw.hh"
#include "Offline/TrackerGeom/inc/Tracker.hh"
#include "Offline/RecoDataProducts/inc/HelixHit.hh"
#include "Offline/RecoDataProducts/inc/HelixSeed.hh"
#include "Offline/CalorimeterGeom/inc/DiskCalorimeter.hh"

#include "Offline/CalPatRec/inc/ChannelID.hh"


#include "Offline/CalPatRec/inc/CalPatRec_enums.hh"

using CalPatRec::ChannelID;

namespace mu2e {
  class Panel;
  class SimParticle;
//-----------------------------------------------------------------------------
// delta-electron seed: structure within the station
// doesn't own anything, no need to delete any pinters
//-----------------------------------------------------------------------------
  namespace PhiZSeedFinderTypes {


//-----------------------------------------------------------------------------
// hits and segments of the PhiZ segment search (moved from PhiZSeedFinder_module.cc)
//-----------------------------------------------------------------------------
     //-----------------------------------------------------------------------------
     // per-hit information of the phi-z line fit of the segment the hit belongs to.
     // Used to be kept in a separate, parallel "diag" segment (a vector of per-hit records)
     // that had to be updated in lockstep with the hit vector; it now travels with
     // the hit, so adding, removing or sorting hits keeps it consistent by construction.
     // z and station are not duplicated here: use the ones of the hit.
     //-----------------------------------------------------------------------------
     struct PhiZHitFitInfo {
          double deltaphi        = 0.0;   // phi used in the phi-z fit (relative to the reference hit, or line residual)
          double alpha           = 0.0;   // slope of the segment phi-z line
          double beta            = 0.0;   // intercept of the segment phi-z line
          double chiNDF          = 0.0;   // chi2/ndf of the segment phi-z line
          int    reference_point = -1;    // hitIndice of the reference hit
          bool   usedforfit      = false; // hit was used in the fit
      };
     struct PhiZHit {
          int hitIndice;
          double phi;
          int strawhits;
          double x;
          double y;
          double z;
          int station;
          int plane;
          int face;
          int panel;
          int hitID;
          int segmentIndex; //index of segment group
          bool used; //whether or not hit is used in fits, default = -1
          double phiDiag;
          double circleError2;
          double helixPhi;
          double helixPhiError2;
          int nturn;
          PhiZHitFitInfo fit;  // segment phi-z fit information at this hit (former "diag" segment)
          double sigmaPhi = 0.1;   // phi error from the ComboHit u/v resolutions [rad]
          double time     = 0.0;   // ComboHit corrected time [ns]
      };
     //-----------------------------------------------------------------------------
     // candidate hit for a segment, see PhiZSegment::addBestPerFace
     //-----------------------------------------------------------------------------
     struct PhiZAddCandidate {
          int                  order;     // index in _HitsInCluster: winners are appended in this order
          double               residual;  // |residual| to the segment line: the smallest one wins its face
          PhiZHit hit;       // hit with its fit information already filled
      };
     //-----------------------------------------------------------------------------
     // PhiZSegment: rules for the hits of a segment (a std::vector<PhiZHit>).
     // The 3 panels of a tracker face are at the same z and cover different XY regions,
     // so a particle crosses a face at most once: a segment holds at most one hit per face.
     // After the triplet search, every hit added to a segment goes through addBestPerFace().
     // Face numbering is the one of _stationData: face in station = (plane%2)*2 + face.
     //-----------------------------------------------------------------------------
     struct PhiZSegment {
          static int  faceInStation(const PhiZHit& h) { return (h.plane % 2) * 2 + h.face; }
          static int  faceIndex    (const PhiZHit& h) { return h.station * 4 + faceInStation(h); }

          static bool hasFace(const std::vector<PhiZHit>& seg, int face) {
            for (const auto& h : seg) if (faceIndex(h) == face) return true;
            return false;
          }
          static bool hasHit(const std::vector<PhiZHit>& seg, int hitID) {
            for (const auto& h : seg) if (h.hitID == hitID) return true;
            return false;
          }
          // number of faces holding more than one hit of the segment (0 if the rule holds)
          static int  nSharedFaces(const std::vector<PhiZHit>& seg) {
            std::map<int, int> n;
            for (const auto& h : seg) n[faceIndex(h)]++;
            int ns = 0;
            for (const auto& kv : n) if (kv.second > 1) ns++;
            return ns;
          }
          // add to 'seg' the candidate with the smallest residual in each face that does
          // not hold a hit of 'seg' yet; returns the number of hits added.
          // Ties keep the candidate that comes first in 'cands'.
          static int  addBestPerFace(std::vector<PhiZHit>& seg, const std::vector<PhiZAddCandidate>& cands) {
            std::map<int, int> best;                 // face -> index in cands
            for (int i = 0; i < (int)cands.size(); i++) {
              const auto& h = cands[i].hit;
              int face = faceIndex(h);
              if (hasFace(seg, face) || hasHit(seg, h.hitID)) continue;
              auto it = best.find(face);
              if (it == best.end() || cands[i].residual < cands[it->second].residual) best[face] = i;
            }
            std::vector<int> winners;
            for (const auto& kv : best) winners.push_back(kv.second);
            std::sort(winners.begin(), winners.end(),
                      [&](int a, int b) { return cands[a].order < cands[b].order; });
            for (int w : winners) seg.push_back(cands[w].hit);
            return (int)winners.size();
          }
      };

      // ---------------------------------------------------------
      // New Structures inspired by DeltaFinderTypes::FaceZ_t
      // ---------------------------------------------------------
      // Holds all hits belonging to one specific Face (Z-layer)
      struct PhiZFace {
        // Indices pointing to the original hitsInCluster or _chcol vector
        std::vector<int> fHitIndices;

        // Helper to clear for next event
        void clear() { fHitIndices.clear(); }
      };

      // Holds the 4 faces (Z-layers) for one Station
      struct PhiZStation {
        // 2 Planes * 2 Faces = 4 unique Z-layers per station
        PhiZFace fFaces[4];

        void clear() {
            for(int i=0; i<4; ++i) fFaces[i].clear();
        }
      };

      // Result of evaluating one candidate merge pair
      struct PhiZMergeCandidate {
        int    refIdx      = -1;
        int    testIdx     = -1;
        bool   valid       = false;   // passed all vetoes

        // --- ranking quantities, filled only for a mergeable pair ---
        // primary   : chi2/ndf of the merged phi-z fit after the n*2pi shift
        // secondary : chi2/ndf of the circle fit, used only to break ties
        double chi2_circle = 0.0;   // circle fit chi2 of the merged hypothesis (total)
        double chi2_phiz   = 0.0;   // phi-z fit chi2 of the merged hypothesis (total)
        double ndf_circle  = 0.0;
        double ndf_phiz    = 0.0;
        double Zalpha      = 0.0;   // pull of the slope difference (VETO-1)
        double Zphi        = 0.0;   // pull of the extrapolated phi difference (VETO-2)
        double fDropped    = 0.0;   // fraction of hits removed by the clean-up

        // --- helix parameters ---
        double xC = 0.0, yC = 0.0, rC = 0.0;
        double alpha = 0.0, alphaError = 0.0;
        double beta  = 0.0, betaError  = 0.0;
        int    deltaCorrection = 0;   // 2pi turn correction applied to the test segment

        // --- bookkeeping filled in for the debug summary table ---
        std::string rejectReason;      // empty when the pair is accepted
        int    nHitRef        = 0;     // hits in ref  after the circle clean-up
        int    nHitTest       = 0;     // hits in test after the circle clean-up
        int    nHitRefIn      = 0;     // hits in ref  before the clean-up
        int    nHitTestIn     = 0;     // hits in test before the clean-up
        int    nDropped       = 0;
        double chi2ndf_circle = 0.0;
        double chi2ndf_phiz   = 0.0;
        double alphaRef       = 0.0, alphaRefErr  = 0.0, chi2ndfRef  = 0.0;
        double alphaTest      = 0.0, alphaTestErr = 0.0, chi2ndfTest = 0.0;
        double alphaDiff      = 0.0, alphaThr     = 0.0;
        double dPhi           = 0.0, dPhiThr      = 0.0;
        bool   okAlpha        = false;
        bool   okPhi          = false;
        bool   okFit          = false;

        // --- the merge product itself (used directly when committing) ---
        std::vector<PhiZHit> mergedHits;   // carries the per-hit fit info (former mergedDiag)
      };

      // hit of the helix fit (filled from a segment by PhiZSeedFinderAlg::tcHitsFill)
      struct cHit {
        int hitIndice; // index of point in _data.chcol
        double circleError2;
        double helixPhi;
        double helixPhiError2;
        int helixPhiCorrection;
        //for 2Pi correction
        int segmentIndice;
        int nturn;
        double ambigPhi;
        bool inHelix;
        bool used; // whether or not hit is used in fits
        bool isolated;
        bool averagedOut;
        bool notOnLine;
        bool uselessTripletSeed;
        bool notOnSegment;
        bool debugParticle; // only filled in debug mode -- true if mc particle, false if background
        int station;
        int plane;
        int face;
        int panel;
        double x;
        double y;
        double z;
        double phi;
        int strawhits;
      };


//-----------------------------------------------------------------------------
// display only: segments after one step of the segment search of a time cluster
//-----------------------------------------------------------------------------
    struct PhiZStepSnapshot {
      std::string                    step;          // step00, step01, step02, step03, step04, step05, step06, cleanup, minHits, merge, final
      int                            tc;            // time cluster index
      int                            iteration;     // station loop: n (stations n, n-1, n-2); -1 after the loop
      int                            pass;          // merge pass; -1 otherwise
      std::vector<std::vector<int>>  segments;      // ComboHit indices of each segment
    };

    struct Data_t {
      const art::Event*             event;

      art::InputTag                 chCollTag;
      art::InputTag                 tcCollTag;

      const ComboHitCollection*     chcol;
      const TimeClusterCollection*  tccol;

      int                           debugLevel;              // printout level

      int                           _nTimeClusters;
      int                           _nComboHits;
      int                           _nStrawHits;
//-----------------------------------------------------------------------------
// hits of the current time cluster used by the PhiZ segment search
//-----------------------------------------------------------------------------
      std::vector<PhiZHit>          hitsInCluster;           // hits of the time cluster, ordered in z
      PhiZStation                   stationData[18];         // indices in hitsInCluster, per station and face
      std::vector<std::vector<PhiZHit>> segmentHits;         // segments of the current time cluster (work area of the segment search and merging)
      std::vector<cHit>             tcHits;                  // hits of the segment being fitted as a helix
      bool                          recordSteps = false;     // display only: fill stepSnapshots
      std::vector<PhiZStepSnapshot> stepSnapshots;           // display only: segments after each step, cleared every event

//-----------------------------------------------------------------------------
// functions
//-----------------------------------------------------------------------------
      Data_t();
      ~Data_t();

      //class in PhiZSeedFinder_types
      void     InitEvent(const art::Event* Evt, int DebugLevel);


    };

  }// namespace PhiZSeedFinderTypes
}// namespace mu2e
#endif
