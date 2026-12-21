///////////////////////////////////////////////////////////////////////////////
// PhiZSeedFinderAlg uses a face-based (instead of a panel-based) data organization
///////////////////////////////////////////////////////////////////////////////
#include "Offline/CalPatRec/inc/ChannelID.hh"
#include "Offline/CalPatRec/inc/PhiZSeedFinderAlg.hh"
#include "Offline/Mu2eUtilities/inc/polyAtan2.hh"

#include <algorithm>
#include <cmath>
#include <format>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using CalPatRec::ChannelID;

namespace mu2e {

  using namespace PhiZSeedFinderTypes;

//-----------------------------------------------------------------------------
// phi-z line fits of the segment search (step00 - step03)
//
// phi error of a hit, two options (fcl: tripletCommonPhiError, extensionCommonPhiError):
//   Plan A: common error = 0. The error is sigmaPhi of the hit (PhiZHit::sigmaPhi, from the
//           ComboHit u/v resolutions) and the fits are weighted with 1/sigmaPhi^2.
//   Plan B: common error > 0 (e.g. 0.1 rad). Every hit gets the same error, so the fit is a plain
//           least-squares fit, the pull is the distance to the line over the common error, and
//           chi2/ndf = (RMS/error)^2: "pull < 3" is |residual| < 3*error, "chi2/ndf < 3" is
//           RMS < 1.73*error.
//
// phi wrapping: phi is the azimuth of the hit, so a track near phi = +-pi has hits at, e.g., +3.0 and
// -3.0. The fits unwrap every hit around a reference phi in a first pass and around the first-pass
// line in a second pass; residuals are always wrapped to [-pi, pi].
//-----------------------------------------------------------------------------
  namespace {
    double wrapPi(double x) { while (x > M_PI) x -= 2*M_PI; while (x < -M_PI) x += 2*M_PI; return x; }

    // apparent (unwrapped) phi of a hit: the copy of phi (mod 2pi) closest to the value `near`
    double unwrapNear(double phi, double near) { return near + wrapPi(phi - near); }

    // phi error of a hit: the common error (Plan B) or sigmaPhi of the hit (Plan A)
    double hitError(const PhiZHit& h, double commonError) { return (commonError > 0) ? commonError : h.sigmaPhi; }

    // weighted phi-z line fit phi = a*z + b (weights 1/error^2); ref: reference phi for the unwrapping
    void wfit(const std::vector<const PhiZHit*>& hs, double ref, double commonError, double& a, double& b, double& chi2ndf) {
      for (int pass = 0; pass < 2; pass++) {
        double sw = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
        for (auto h : hs) {
          double e = hitError(*h, commonError), w = 1/(e*e), p = unwrapNear(h->phi, (pass == 0) ? ref : a*h->z + b);
          sw += w; sx += w*h->z; sy += w*p; sxx += w*h->z*h->z; sxy += w*h->z*p;
        }
        double D = sw*sxx - sx*sx;
        double a1 = (D != 0) ? (sw*sxy - sx*sy)/D : 0, b1 = (sy - a1*sx)/sw;
        a = a1; b = b1;
      }
      double chi = 0;
      for (auto h : hs) { double r = wrapPi(h->phi - (a*h->z + b))/hitError(*h, commonError); chi += r*r; }
      chi2ndf = (hs.size() > 2) ? chi/(hs.size() - 2) : 0;
    }

    // the same fit for the stored fit.deltaphi values (phi relative to a reference hit, step03)
    void wfitDeltaPhi(const std::vector<PhiZHit>& hs, double commonError, double& a, double& b) {
      for (int pass = 0; pass < 2; pass++) {
        double sw = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
        for (auto& h : hs) {
          double e = hitError(h, commonError), w = 1/(e*e), p = (pass == 0) ? h.fit.deltaphi : unwrapNear(h.fit.deltaphi, a*h.z + b);
          sw += w; sx += w*h.z; sy += w*p; sxx += w*h.z*h.z; sxy += w*h.z*p;
        }
        double D = sw*sxx - sx*sx;
        double a1 = (D != 0) ? (sw*sxy - sx*sy)/D : 0, b1 = (sy - a1*sx)/sw;
        a = a1; b = b1;
      }
    }

    // chi2/ndf of a segment (phi unwrapped around the hit with the largest z); 0 for < 3 hits
    double segChi2(const std::vector<PhiZHit>& seg, double commonError) {
      if (seg.size() < 3) return 0;
      std::vector<const PhiZHit*> hs; double zmax = -1e9, ref = 0;
      for (auto& h : seg) { hs.push_back(&h); if (h.z > zmax) { zmax = h.z; ref = h.phi; } }
      double a, b, c; wfit(hs, ref, commonError, a, b, c);
      return c;
    }

    // (z, phi) of the hits ordered in z, phi unwrapped hit by hit (each phi is the copy closest to the
    // previous one), so that a segment crossing phi = +-pi gives a continuous phi-z line
    std::vector<std::pair<double, double>> unwrappedZPhi(const std::vector<PhiZHit>& seg) {
      std::vector<std::pair<double, double>> zp;
      for (const auto& h : seg) zp.push_back({h.z, h.phi});
      std::stable_sort(zp.begin(), zp.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
      for (size_t i = 1; i < zp.size(); i++) zp[i].second = unwrapNear(zp[i].second, zp[i-1].second);
      return zp;
    }
  }

  PhiZSeedFinderAlg::PhiZSeedFinderAlg(Data_t* Data, int DebugLevel, const PhiZSegmentParams& Params) :
    _data                  (Data      ),
    _debugLevel_fcl        (DebugLevel),
    _p                     (Params    )
  {
    printf("PhiZSeedFinderAlg created\n");
  }

//-----------------------------------------------------------------------------
// step00 hit selection: per face the hit with the smallest score (< MaxScore), ordered by face index
//-----------------------------------------------------------------------------
  std::vector<const PhiZHit*> PhiZSeedFinderAlg::selectPerFace(const std::vector<const PhiZHit*>& Pool,
                                                               const std::function<double(const PhiZHit*)>& Score,
                                                               double MaxScore) const {
    std::map<int, std::pair<double, const PhiZHit*>> best;          // face index: (score, hit)
    for (auto h : Pool) {
      double sc = Score(h);
      if (sc >= MaxScore) continue;
      int key = PhiZSegment::faceIndex(*h);
      auto it = best.find(key);
      if (it == best.end() || sc < it->second.first) best[key] = {sc, h};
    }
    std::vector<const PhiZHit*> sel;
    for (auto& kv : best) sel.push_back(kv.second.second);
    return sel;
  }

//-----------------------------------------------------------------------------
// step00: segment candidates in 3 consecutive stations (n, n-1, n-2)
//   1. seed: a hit in station n and a hit in station n-2 with an azimuth difference
//      |dphi| < tripletSeedMaxDphi; their phi-z line is the first line
//   2. per face, collect the hit closest to the line (|residual| < tripletSeedWindow)
//   3. fit the collected hits, then collect again per face the hit with the smallest pull
//      (< tripletMaxPull) around the fitted line; repeat until the set is stable
//      (at most tripletMaxIterations times). The seed hits are not protected: they can drop out.
//   4. accept: >= tripletMinHits hits in all 3 stations, chi2/ndf < tripletMaxChi2NDF and
//      |slope| <= tripletMaxSlope; identical hit sets from different seeds are kept once
//-----------------------------------------------------------------------------
  void PhiZSeedFinderAlg::step00_findTriplets(std::vector<PhiZHit> (&S)[3], std::vector<std::vector<PhiZHit>>& out) {
    if (S[0].empty() || S[1].empty() || S[2].empty() || S[0].size() + S[1].size() + S[2].size() < 5) return;
    std::vector<const PhiZHit*> pool;
    for (int k = 0; k < 3; k++) for (auto& h : S[k]) pool.push_back(&h);
    findLineSegments(pool, S[0], S[2], _p.tripletSeedMaxDphi, 3, out);
  }

//-----------------------------------------------------------------------------
// step00 (pairSearch): segment candidates in 2 consecutive stations (A, B)
//   the same search as step00_findTriplets, with the seed hits in A and B
//   (|dphi| < pairSeedMaxDphi) and hits in both stations required
//-----------------------------------------------------------------------------
  void PhiZSeedFinderAlg::step00_findPairs(const std::vector<PhiZHit>& A, const std::vector<PhiZHit>& B,
                                           std::vector<std::vector<PhiZHit>>& out) {
    if (A.empty() || B.empty() || A.size() + B.size() < 5) return;
    std::vector<const PhiZHit*> pool;
    for (auto& h : A) pool.push_back(&h);
    for (auto& h : B) pool.push_back(&h);
    findLineSegments(pool, A, B, _p.pairSeedMaxDphi, 2, out);
  }

//-----------------------------------------------------------------------------
// step00 search: seeds (a in SeedA, b in SeedB, |dphi| < MaxDphi), hits from Pool,
// accepted candidates have hits in at least NStations stations
//-----------------------------------------------------------------------------
  void PhiZSeedFinderAlg::findLineSegments(const std::vector<const PhiZHit*>& pool, const std::vector<PhiZHit>& SeedA,
                                           const std::vector<PhiZHit>& SeedB, double MaxDphi, int NStations,
                                           std::vector<std::vector<PhiZHit>>& out) {
    const double err = _p.tripletCommonPhiError;
    std::set<std::vector<int>> seen;
    for (auto& a : SeedA) {
      for (auto& b : SeedB) {
        double c  = (a.x*b.x + a.y*b.y)/(std::hypot(a.x, a.y)*std::hypot(b.x, b.y));
        double dp = std::acos(std::max(-1.0, std::min(1.0, c)));          // |dphi| of the two hits, in [0, pi]
        double sg = (a.x*b.y - a.y*b.x < 0) ? -1 : 1;                     // rotation sense from a to b
        if (dp >= MaxDphi) continue;
        const double ref = a.phi;
        double al = sg*dp/(b.z - a.z), be = ref - al*a.z, chi = 0;
        // the seed line: per face the hit with the smallest residual (seed hits first)
        std::vector<const PhiZHit*> cur = selectPerFace(pool, [&](const PhiZHit* h) {
          if (h == &a || h == &b) return -1.0;
          return std::fabs(wrapPi(h->phi - (al*h->z + be)));
        }, _p.tripletSeedWindow);
        for (int iter = 0; iter < _p.tripletMaxIterations && cur.size() >= 3; iter++) {
          wfit(cur, ref, err, al, be, chi);
          std::vector<const PhiZHit*> nw = selectPerFace(pool, [&](const PhiZHit* h) {
            return std::fabs(wrapPi(h->phi - (al*h->z + be)))/hitError(*h, err);
          }, _p.tripletMaxPull);
          if (nw == cur) break;
          cur = nw;
        }
        if ((int) cur.size() < _p.tripletMinHits) continue;
        std::set<int> st;
        for (auto h : cur) st.insert(h->station);
        if ((int) st.size() < NStations) continue;
        wfit(cur, ref, err, al, be, chi);
        const double maxChi2 = (NStations == 2) ? _p.pairMaxChi2NDF : _p.tripletMaxChi2NDF;
        if (chi > maxChi2 || std::fabs(al) > _p.tripletMaxSlope) continue;
        std::vector<int> ids;
        for (auto h : cur) ids.push_back(h->hitIndice);
        std::sort(ids.begin(), ids.end());
        if (!seen.insert(ids).second) continue;
        std::vector<PhiZHit> seg;
        for (auto h : cur) {
          PhiZHit x = *h;
          x.fit = PhiZHitFitInfo();
          x.fit.deltaphi   = unwrapNear(h->phi, al*h->z + be) - ref;      // on the branch of the line
          x.fit.alpha      = al;
          x.fit.beta       = be - ref;
          x.fit.chiNDF     = chi;
          x.fit.usedforfit = true;
          seg.push_back(x);
        }
        out.push_back(seg);
      }
    }
  }

    void PhiZSeedFinderAlg::fitSegmentLine(const std::vector<PhiZHit>& hits, double& alpha, double& beta, double& chindf){
      ::LsqSums2 fitter;
      fitter.clear();
      for(int j=0; j<(int)hits.size(); j++){
        // z as x-axis and phi as y-axis
        double z = hits.at(j).z;
        double phi = hits.at(j).fit.deltaphi;
        double seedError2 = 0.1;
        double seedWeight = 1.0 / (seedError2);
        std::cout<<"j/z/phi = "<<j<<"/"<<z<<"/"<<phi<<std::endl;
        fitter.addPoint(z, phi, seedWeight);
      }
      //return fitting values
      double dphidz = fitter.dydx();
      alpha = dphidz;
      beta = fitter.y0();
      chindf = fitter.chi2Dof();
  }


//-----------------------------------------------------------------------------
// hit preparation of the PhiZ segment search (moved from PhiZSeedFinder_module.cc)
//-----------------------------------------------------------------------------
    void PhiZSeedFinderAlg::fillHitsInTimeCluster(int Tc) {
    // loop over ComboHits in a TimeCluster
    for (size_t i = 0; i < _data->tccol->at(Tc)._strawHitIdxs.size(); i++) {
      int hitIndice = _data->tccol->at(Tc)._strawHitIdxs[i];
      std::vector<StrawDigiIndex> shids;
      _data->chcol->fillStrawDigiIndices(hitIndice, shids);
      PhiZHit hitsincluster;
      hitsincluster.hitIndice = hitIndice;
      hitsincluster.hitID = hitIndice;
      hitsincluster.phi = _data->chcol->at(hitIndice).pos().phi();
      hitsincluster.x = _data->chcol->at(hitIndice).pos().x();
      hitsincluster.y = _data->chcol->at(hitIndice).pos().y();
      hitsincluster.z = _data->chcol->at(hitIndice).pos().z();
      hitsincluster.strawhits = (int)shids.size();
      hitsincluster.station =  _data->chcol->at(hitIndice).strawId().station();
      hitsincluster.plane   =  _data->chcol->at(hitIndice).strawId().plane();
      hitsincluster.face    =  _data->chcol->at(hitIndice).strawId().face();
      hitsincluster.panel   =  _data->chcol->at(hitIndice).strawId().panel();
      hitsincluster.used    = false;
      hitsincluster.phiDiag = 0.0;
      hitsincluster.segmentIndex = 0;
      hitsincluster.circleError2 = 0.0;
      hitsincluster.helixPhi = 0.0;
      hitsincluster.helixPhiError2 = 0.0;
      hitsincluster.nturn = 0;
      hitsincluster.time  = _data->chcol->at(hitIndice).correctedTime();
      {   // phi error of the ComboHit from its along-wire (u) and transverse (v) resolutions
        const ComboHit& ch = _data->chcol->at(hitIndice);
        double r  = std::hypot(hitsincluster.x, hitsincluster.y);
        double fx = -hitsincluster.y/r, fy = hitsincluster.x/r;
        double cu = ch.uDir2D().x()*fx + ch.uDir2D().y()*fy;
        double cv = -ch.uDir2D().y()*fx + ch.uDir2D().x()*fy;
        hitsincluster.sigmaPhi = std::sqrt(cu*cu*ch.uVar() + cv*cv*ch.vVar())/r;
      }
      _data->hitsInCluster.push_back(hitsincluster);
    }
    //sort the vector in ascending order of the z-coordinate
    std::sort(_data->hitsInCluster.begin(), _data->hitsInCluster.end(), [](const PhiZHit& a, const PhiZHit& b) { return a.z < b.z; } );
}

void PhiZSeedFinderAlg::organizeHitsByFace() {
    // 1. Clear previous event data
    for(int s=0; s<18; ++s) _data->stationData[s].clear();

    // 2. Loop over your collected hits (Assuming _data->hitsInCluster is already filled)
    for (size_t i = 0; i < _data->hitsInCluster.size(); ++i) {
        const auto& hit = _data->hitsInCluster[i];

        // 3. Calculate the unique Face Index (0 to 3) within the station
        // Logic: Plane (0 or 1) * 2 + Face (0 or 1)
        // Plane 0 Face 0 -> Index 0
        // Plane 0 Face 1 -> Index 1
        // Plane 1 Face 0 -> Index 2
        // Plane 1 Face 1 -> Index 3

        // Note: hit.plane is usually 0-35 globally, or 0-1 locally.
        // Ensure you use the local plane index (0 or 1).
        int faceIndex  = PhiZSegment::faceInStation(hit);

        // 4. Store the index of this hit in the structured container
        if (hit.station < 18 && faceIndex < 4) {
            _data->stationData[hit.station].fFaces[faceIndex].fHitIndices.push_back(i);
        }
    }
}


//-----------------------------------------------------------------------------
// segment selection steps of the PhiZ segment search (moved from PhiZSeedFinder_module.cc)
//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
// pairLowerVeto: the candidates of the lower station pair (n-1, n-2) compete with the candidates
// of the window (n, n-1, n-2) as a veto only.
//   - the competition is that of step01 on all candidates: duplicates and subsets of another
//     candidate are removed (a lower pair contained in a 3-station candidate does not compete),
//     then the candidates are taken in the order of chi2/ndf (ties: more hits first) if they share
//     no hit with a better taken candidate
//   - if a lower pair is taken and a window candidate shares a hit with it, the window candidates
//     are replaced by the window candidates taken in this competition (so step01 gives the same
//     result as the full competition)
//   - the lower pairs are not stored and their hits stay free: the pair is searched again, as the
//     upper pair, in the next window (n-1), together with the station n-3
//-----------------------------------------------------------------------------
  void PhiZSeedFinderAlg::step01_applyLowerPairVeto(std::vector<std::vector<PhiZHit>>& cands,
                                                    const std::vector<std::vector<PhiZHit>>& lower) {
    auto ids = [](const std::vector<PhiZHit>& seg) {
      std::vector<int> v;
      for (const auto& h : seg) v.push_back(h.hitID);
      std::sort(v.begin(), v.end());
      return v;
    };
    // true if a is a subset of b (a, b sorted)
    auto subsetOf = [](const std::vector<int>& a, const std::vector<int>& b) {
      return std::includes(b.begin(), b.end(), a.begin(), a.end());
    };

    struct Entry { int index; bool lower; std::vector<int> ids; double chi2; size_t nhits; };
    std::vector<Entry> all;
    for (int i = 0; i < (int) cands.size(); i++)
      all.push_back({i, false, ids(cands[i]), segChi2(cands[i], _p.tripletCommonPhiError), cands[i].size()});
    for (int i = 0; i < (int) lower.size(); i++)
      all.push_back({i, true, ids(lower[i]), segChi2(lower[i], _p.tripletCommonPhiError), lower[i].size()});

    // duplicates (the first one is kept) and subsets of another candidate do not compete
    std::vector<int> alive;
    for (int i = 0; i < (int) all.size(); i++) {
      bool keep = true;
      for (int j = 0; j < (int) all.size() && keep; j++) {
        if (i == j || !subsetOf(all[i].ids, all[j].ids)) continue;
        if (all[i].ids != all[j].ids || j < i) keep = false;
      }
      if (keep) alive.push_back(i);
    }
    std::stable_sort(alive.begin(), alive.end(), [&](int a, int b) {
      if (all[a].chi2 != all[b].chi2) return all[a].chi2 < all[b].chi2;
      return all[a].nhits > all[b].nhits; });

    std::map<int, bool> owner;                 // hitID of a taken candidate -> taken by a lower pair
    std::vector<int> taken;
    bool vetoed = false;
    for (int i : alive) {
      bool shared = false, byLower = false;
      for (int id : all[i].ids) {
        auto it = owner.find(id);
        if (it == owner.end()) continue;
        shared = true;
        if (it->second) byLower = true;
      }
      if (shared) {
        if (!all[i].lower && byLower) vetoed = true;
        continue;
      }
      for (int id : all[i].ids) owner[id] = all[i].lower;
      taken.push_back(i);
    }
    if (!vetoed) return;

    std::vector<std::vector<PhiZHit>> kept;
    for (int i : taken) if (!all[i].lower) kept.push_back(cands[all[i].index]);
    std::cout << "step01_applyLowerPairVeto: " << cands.size() << " candidate(s) -> " << kept.size()
              << " (vetoed by the lower station pair)" << std::endl;
    cands = kept;
  }

  void PhiZSeedFinderAlg::step01_removeDuplicateSegments(const std::vector<std::vector<PhiZHit>>& segment_candidates, std::vector<std::vector<PhiZHit>>& ThisIsBestSegment, int nCH){
    //std::cout << "-----------------------------------" << std::endl;
    //std::cout << "-----------------------------------" << std::endl;
    std::cout << " step01_removeDuplicateSegments     " << std::endl;
    //std::cout << "-----------------------------------" << std::endl;
    //std::cout << "-----------------------------------" << std::endl;
    //-----------------------------------------------------------------
    //    Remove same combination in the same 3 consecutive stations
    //-----------------------------------------------------------------
    //---------------------------------------------------------------------------------------------------------
    //  (1). Check all hitIDs in each segments and remove segments if there is duplicate
    //---------------------------------------------------------------------------------------------------------
    std::vector<std::vector<int>> hitID_list;
    hitID_list.clear();
    for(int i=0; i<(int)segment_candidates.size(); i++){
      std::vector<int> temp_hitID_list;
      temp_hitID_list.clear();
      for(int j=0; j<(int)segment_candidates.at(i).size(); j++){
        temp_hitID_list.push_back(segment_candidates.at(i).at(j).hitID);
      }
      //Sort temp_hitID_list in increasing order
      sort(temp_hitID_list.begin(), temp_hitID_list.end());
      hitID_list.push_back(temp_hitID_list);
    }
    // Remove duplicates
    std::sort(hitID_list.begin(), hitID_list.end());
    hitID_list.erase(std::unique(hitID_list.begin(), hitID_list.end()), hitID_list.end());
    //---------------------------------------------------------------------------------------------------------
    // (2). Delete if there is overlap: example, 0-1-2 and 0-1-2-4, 1-2-4 and 0-1-2-4, in this case 0-1-2-4 will remain
    //---------------------------------------------------------------------------------------------------------
    std::vector<int> delete_index;
    delete_index.clear();
    for (int i = 0; i < (int)hitID_list.size(); i++) {
      //std::cout << "i = " << i << std::endl;
      for (int j = 0; j <(int)hitID_list.size(); j++) {
        if(i == j) continue;
        if(hitID_list.at(j) == hitID_list.at(i)){
          //std::cout << "found j = " << j << std::endl;
          continue;
        }
        int size = 0;
        for (int k = 0; k <(int)hitID_list.at(j).size(); k++) {
          for (int l = 0; l <(int)hitID_list.at(i).size(); l++) {
            if(hitID_list.at(i).at(l) == hitID_list.at(j).at(k)) size++;
          }
        }
        if(size == (int)hitID_list.at(i).size()) delete_index.push_back(i);
      }
    }
    //  make a new hitID after removing the overlap event
    std::vector<std::vector<int>> new_hitID_list;
    for(int i = 0; i <(int)hitID_list.size(); i++){
      int go = 1;
      for(int j=0; j<(int)delete_index.size(); j++){
        if(delete_index.at(j) == i) go = 0;
      }
      if(go == 1) new_hitID_list.push_back(hitID_list.at(i));
    }
    //---------------------------------------------------------------------------------------------------------
    // (3)  find an endex in "new hitID" correspond to the segment_candidates
    //---------------------------------------------------------------------------------------------------------
    std::vector<int> find_index;
    find_index.clear();
    for (int i = 0; i < (int)new_hitID_list.size(); i++) {
      //std::cout << "i = " << i << std::endl;
        bool flag = 0;
        int index_for_segment = 0;
        for(int j=0; j<(int)segment_candidates.size(); j++){
          int count = 0;
          if(new_hitID_list.at(i).size() != segment_candidates.at(j).size()) continue;
          for (int k = 0; k<(int)new_hitID_list.at(i).size(); k++) {
              for(int l=0; l<(int)segment_candidates.at(j).size(); l++){
                if(new_hitID_list.at(i).at(k) == segment_candidates.at(j).at(l).hitID) count++;
              }
          }
          if(count == (int)new_hitID_list.at(i).size()){
            flag = 1;
            index_for_segment = j;
            break;
          }
        }
        if(flag == 1) find_index.push_back(index_for_segment);
    }
    //---------------------------------------------------------------------------------------------------------
    // Fit segments
    //---------------------------------------------------------------------------------------------------------
    int nSegmentInTriplet = (int)segment_candidates.size();
    //select the best candidate
    for(int i=0; i<nSegmentInTriplet; i++){
      bool go = 0;
      for(int j=0; j<(int)find_index.size(); j++){
        if(find_index[j] == i) go = 1;
      }
      if(go != 1) continue;
      double slope_alpha = 0.0;//Slope (a)
      double slope_beta = 0.0;//Intercept (b)
      double ChiNDF = 0.0;
      PhiZSeedFinderAlg::fitSegmentLine(segment_candidates.at(i), slope_alpha, slope_beta, ChiNDF);
      //push back segment
      ThisIsBestSegment.push_back(segment_candidates.at(i));
      int index = (int)ThisIsBestSegment.size()-1;
      for(int j=0; j<(int)ThisIsBestSegment.at(index).size(); j++){
        ThisIsBestSegment.at(index).at(j).fit.alpha  = slope_alpha;
        ThisIsBestSegment.at(index).at(j).fit.beta   = slope_beta;
        ThisIsBestSegment.at(index).at(j).fit.chiNDF = ChiNDF;
      }
    }//end nSegmentInTriplet
    // Candidate selection: order the candidates by chi2/ndf of the phi-z line fit (Plan A: weighted
    // with sigmaPhi, Plan B: common error; ties: more hits first) and keep a candidate only if it
    // shares no hit with a better one. The hits of a rejected candidate stay free for the next
    // iterations (they are not marked as used).
    if (ThisIsBestSegment.size() > 1) {
      std::vector<int> order(ThisIsBestSegment.size());
      std::iota(order.begin(), order.end(), 0);
      std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
        double ca = segChi2(ThisIsBestSegment[a], _p.tripletCommonPhiError), cb = segChi2(ThisIsBestSegment[b], _p.tripletCommonPhiError);
        if (ca != cb) return ca < cb;
        return ThisIsBestSegment[a].size() > ThisIsBestSegment[b].size(); });
      std::set<int> taken;                                           // hits of the kept candidates
      std::vector<std::vector<PhiZHit>> sel;
      for (int i : order) {
        bool shared = false;
        for (const auto& h : ThisIsBestSegment[i]) if (taken.count(h.hitID)) shared = true;
        if (shared) continue;
        for (const auto& h : ThisIsBestSegment[i]) taken.insert(h.hitID);
        sel.push_back(ThisIsBestSegment[i]);
      }
      ThisIsBestSegment = sel;
    }

// Make sure to include this at the top of your file
// #include <format>
// #include <iostream>
if (_debugLevel_fcl) {
    // --- 1. Print Total Collection Size ---
    std::cout << "\n" << std::string(180, '=') << "\n";
    std::cout << std::format(" TOTAL: {} Segments found.\n", ThisIsBestSegment.size());
    std::cout << std::string(180, '=') << "\n";

    // --- 2. Loop over each Segment ---
    for (size_t i = 0; i < ThisIsBestSegment.size(); ++i) {

        // --- A. Print Summary for THIS Segment ---
        std::cout << "\n" << std::string(180, '=') << "\n";
        std::cout << std::format(" Segment Index: {} | Number of Hits: {}\n", i, ThisIsBestSegment[i].size());
        std::cout << std::string(180, '=') << "\n";

        // --- B. Print Table Header ---
        // Using {:<N} for Left Align, width N
        std::cout << std::format(
            "{:<8} {:<8} {:<10} {:<10} {:<10} {:<10} {:<10} {:<10} {:<10} {:<10} {:<10} {:<10} "
            "{:<12} {:<12} {:<12} {:<12} {:<12} {:<12} {:<12} {:<12}\n",
            "#Seg", "Hit#", "HitInd", "HitID", "Stn", "Pln", "Fce", "Pnl", "SegIdx", "Used", "nTurn", "Straws",
            "X", "Y", "Z", "Phi", "PhiDiag", "HelixPhi", "CircErr2", "HPhiErr2"
        );
        std::cout << std::string(180, '-') << "\n";

        // --- C. Loop over Hits in this Segment ---
        for (size_t j = 0; j < ThisIsBestSegment[i].size(); ++j) {
            const auto& h = ThisIsBestSegment[i][j];

            // .2f = 2 decimal places, .3f = 3 decimal places
            std::cout << std::format(
                "{:<8} {:<8} {:<10} {:<10} {:<10} {:<10} {:<10} {:<10} {:<10} {:<10} {:<10} {:<10} "
                "{:<12.2f} {:<12.2f} {:<12.2f} {:<12.3f} {:<12.3f} {:<12.3f} {:<12.3f} {:<12.3f}\n",
                i, j,
                h.hitIndice, h.hitID, h.station, h.plane, h.face, h.panel,
                h.segmentIndex, h.used, h.nturn, h.strawhits,
                h.x, h.y, h.z, h.phi, h.phiDiag, h.helixPhi, h.circleError2, h.helixPhiError2
            );
        }
    }
    // Final closing line
    std::cout << std::string(180, '-') << "\n";
}

  }//end step01_removeDuplicateSegments

  void PhiZSeedFinderAlg::step02_addHitsInTriplet(int station, std::vector<std::vector<PhiZHit>>& ThisIsBestSegment, int nCH){
    const double commonErr = _p.extensionCommonPhiError;   // Plan A: 0, Plan B: common phi error
      std::vector<std::vector<PhiZHit>> segments = ThisIsBestSegment;
      //std::cout << "-----------------------------------" << std::endl;
      //std::cout << "-----------------------------------" << std::endl;
      std::cout << " step02_addHitsInTriplet  " << std::endl;
      //std::cout << "-----------------------------------" << std::endl;
      //std::cout << "-----------------------------------" << std::endl;
      std::cout<<"station = "<<station<<std::endl;
      //---------------------------------------------------------------------------------------------
      // Search remaining ComboHit candidates in 3 consecutive stations
      //---------------------------------------------------------------------------------------------
      int max_station = station;
      std::vector<std::vector<PhiZHit>> new_segments;
      new_segments.clear();

      // Take segment
      for(int i = 0; i < (int)segments.size(); i++){
        std::vector<PhiZHit> hit_candidates;

        for(int j = 0; j < (int)segments.at(i).size(); j++){
          hit_candidates.push_back(segments.at(i).at(j));
        }

        // ========================================================
        // DEBUG PRINTOUT: Print Segment and Hit Info
        // ========================================================
        std::cout << "\n========================================================================\n";
        std::cout << " [DEBUG] PROCESSING SEGMENT INDEX: " << i << "\n";
        std::cout << " Total Hits in this Segment: " << hit_candidates.size() << "\n";
        std::cout << "------------------------------------------------------------------------\n";
        std::cout << std::left
                  << std::setw(10) << "HitIdx"
                  << std::setw(10) << "Station"
                  << std::setw(12) << "X [mm]"
                  << std::setw(12) << "Y [mm]"
                  << std::setw(12) << "Z [mm]"
                  << std::setw(12) << "Phi [rad]" << "\n";
        std::cout << "------------------------------------------------------------------------\n";

        for (const auto& h : hit_candidates) {
            double phi = std::atan2(h.y, h.x); // Calculate phi for the printout
            std::cout << std::left
                      << std::setw(10) << h.hitIndice
                      << std::setw(10) << h.station
                      << std::setw(12) << std::fixed << std::setprecision(3) << h.x
                      << std::setw(12) << std::fixed << std::setprecision(3) << h.y
                      << std::setw(12) << std::fixed << std::setprecision(3) << h.z
                      << std::setw(12) << std::fixed << std::setprecision(4) << phi << "\n";
        }
        std::cout << "========================================================================\n";

        // ========================================================
        // 1. Sort hit_candidates and hit_diag_candidates by Z (Descending: max Z to min Z)
        // ========================================================
        std::vector<int> idx(hit_candidates.size());
        std::iota(idx.begin(), idx.end(), 0); // Fill with 0, 1, 2...
        std::sort(idx.begin(), idx.end(), [&](int a, int b) {
            return hit_candidates[a].z > hit_candidates[b].z;
        });

        std::vector<PhiZHit> sorted_hits;
        for (int index : idx) {
            sorted_hits.push_back(hit_candidates[index]);
        }
        hit_candidates = sorted_hits;

        // ========================================================
        // 2. Setup Reference Hit & Calculate Linear Fit (Phi vs Z)
        // ========================================================
        size_t refIdx = 0; // After sorting, 0 is the max Z
        int reference_indice = hit_candidates[refIdx].hitIndice; // <--- ADD THIS LINE
        double refZ   = hit_candidates[refIdx].z;
        double refPhi = std::atan2(hit_candidates[refIdx].y, hit_candidates[refIdx].x);
        double defaultWeight = 1.0 / 0.01; // From your previous snippet

        // Clear the fitter for this new segment
        _lineFitter.clear();

        for (auto& h : hit_candidates) {
            double raw_phi = std::atan2(h.y, h.x);

            // Calculate absolute shortest delta phi to avoid +/- Pi wrap-around
            double dPhi = raw_phi - refPhi;
            while (dPhi > M_PI)  dPhi -= 2.0 * M_PI;
            while (dPhi < -M_PI) dPhi += 2.0 * M_PI;

            // This creates a smooth continuous Phi value for the linear fit
            double unwrapped_phi = refPhi + dPhi;

            // Add the point to your LineFitter (X = Z, Y = unwrapped_phi)
            // Note: Adjust the method name "addPoint" if your class uses something else!
            _lineFitter.addPoint(h.z, unwrapped_phi, defaultWeight);
        }

        // Execute the fit (if your class requires an explicit fit command)
        // _lineFitter.fit();

        // Extract the parameters from the fitter
        // Note: Adjust "slope()" and "intercept()" to match your class methods
        double lineSlope     = _lineFitter.dydx(); // The Slope (dphi/dz)
        double lineIntercept = _lineFitter.y0();   // The Intercept (phi at z=0)
        {   // weighted fit (Plan A) or plain fit (Plan B) with phi wrapping
          std::vector<const PhiZHit*> hs;
          for (auto& h : hit_candidates) hs.push_back(&h);
          double c2; wfit(hs, refPhi, commonErr, lineSlope, lineIntercept, c2);
        }

        if (_debugLevel_fcl > 0) {
            std::cout << "\n[DEBUG] --- Segment " << i << " _lineFitter Results ---\n";
            std::cout << "Ref Hit Z: " << refZ << " | Ref Phi: " << refPhi << "\n";
            std::cout << "Slope (dPhi/dZ): " << lineSlope << " | Intercept: " << lineIntercept << "\n";
        }



        // ========================================================
        // 3. Scan remaining ComboHits to see if they fit the slope
        // ========================================================
        for(int k = max_station; k >= max_station - 2; k--) {
            if (k < 0 || k >= 18) continue;
            //-----------------------------------------------------------------------
            // candidates: unused hits of station k, taken from the face-ordered hit
            // storage (_stationData) in the order of _HitsInCluster. At most one of
            // them per face is added (PhiZSegment::addBestPerFace below).
            //-----------------------------------------------------------------------
            std::vector<int> candIndices;
            for (int f = 0; f < 4; ++f) {
                for (int j : _data->stationData[k].fFaces[f].fHitIndices) candIndices.push_back(j);
            }
            std::sort(candIndices.begin(), candIndices.end());
            std::vector<PhiZAddCandidate> addCands;

            for(int j : candIndices) {
                if(_data->hitsInCluster.at(j).used == true) continue;

                // Check if already in hit_candidates
                if (PhiZSegment::hasHit(hit_candidates, _data->hitsInCluster.at(j).hitID)) continue;

                // Grab coordinates
                double x = _data->hitsInCluster.at(j).x;
                double y = _data->hitsInCluster.at(j).y;
                double z = _data->hitsInCluster.at(j).z;

                double raw_phi = std::atan2(y, x);
                double predictedPhi = lineSlope * z + lineIntercept;

                // Residual distance: Actual Phi - Predicted Phi
                double residual_phi = raw_phi - predictedPhi;

                // CRITICAL: Handle the +/- Pi wrap boundary for the residual!
                while (residual_phi > M_PI)  residual_phi -= 2.0 * M_PI;
                while (residual_phi < -M_PI) residual_phi += 2.0 * M_PI;

                if (_debugLevel_fcl > 0) {
                    std::cout << "  -> Testing HitID " << _data->hitsInCluster.at(j).hitID
                              << " at Z: " << z
                              << " | RawPhi: " << raw_phi
                              << " | PredPhi: " << predictedPhi
                              << " | Residual: " << std::abs(residual_phi) << "\n";
                }

                // If within threshold, it is a candidate
                const double sig02 = hitError(_data->hitsInCluster.at(j), commonErr);
                if(std::abs(residual_phi)/sig02 < _p.extensionMaxPull) {   // pull cut

                    // the hit together with its fit information
                    PhiZHit new_hit = _data->hitsInCluster.at(j);
                    new_hit.fit                 = PhiZHitFitInfo();
                    new_hit.fit.deltaphi        = residual_phi;       // residual to the line fitted above
                    new_hit.fit.alpha           = lineSlope;          // the slope we used
                    new_hit.fit.beta            = lineIntercept;      // the intercept we used
                    new_hit.fit.chiNDF          = 0.0;                // default/placeholder
                    new_hit.fit.reference_point = reference_indice;   // from the reference hit
                    new_hit.fit.usedforfit      = false;              // added AFTER the fit
                    addCands.push_back({j, std::abs(residual_phi)/sig02, new_hit});

                    if (_debugLevel_fcl > 0) {
                        std::cout << "     *** HIT CANDIDATE ***\n";
                    }
                }
            } // end loop on cluster hits

            // add at most one hit per face (the one closest to the line)
            int nAdded = PhiZSegment::addBestPerFace(hit_candidates, addCands);
            // refit the line after a station where hits were added, before the next station
            // (and after the last one), with the same fit as above
            if (nAdded > 0) {
              std::vector<const PhiZHit*> hs;
              for (auto& h : hit_candidates) hs.push_back(&h);
              double c2; wfit(hs, refPhi, commonErr, lineSlope, lineIntercept, c2);
              for (auto& h : hit_candidates) { h.fit.alpha = lineSlope; h.fit.beta = lineIntercept; }
            }
            if (_debugLevel_fcl > 0) {
                std::cout << "  station " << k << ": " << addCands.size() << " candidate(s), "
                          << nAdded << " added (one per free face)\n";
            }
        } // end loop on stations

        new_segments.push_back(hit_candidates);

      } // end loop on segment

      // Re-Fill
      ThisIsBestSegment.clear();
      ThisIsBestSegment = new_segments;
        // ========================================================
        // DEBUG PRINTOUT: Print hits inside ThisIsBestSegment
        // ========================================================
        std::cout << "end step02_addHitsInTriplet\n";
        std::cout << "\n========================================================================\n";
        std::cout << " [DEBUG] HITS IN ThisIsBestSegment (Station: " << station << ")\n";
        std::cout << " Total Segments: " << ThisIsBestSegment.size() << "\n";
        std::cout << "------------------------------------------------------------------------\n";
        std::cout << std::left
                  << std::setw(10) << "SegIdx"
                  << std::setw(10) << "HitIdx"
                  << std::setw(10) << "Station"
                  << std::setw(12) << "X [mm]"
                  << std::setw(12) << "Y [mm]"
                  << std::setw(12) << "Z [mm]"
                  << std::setw(12) << "Phi [rad]" << "\n";
        std::cout << "------------------------------------------------------------------------\n";

        // Outer loop: iterate through each segment
        for (size_t seg_idx = 0; seg_idx < ThisIsBestSegment.size(); ++seg_idx) {
            // Inner loop: iterate through the hits within this specific segment
            for (const auto& h : ThisIsBestSegment[seg_idx]) {
                double phi = std::atan2(h.y, h.x); // Calculate phi for the printout
                std::cout << std::left
                          << std::setw(10) << seg_idx
                          << std::setw(10) << h.hitIndice
                          << std::setw(10) << h.station
                          << std::setw(12) << std::fixed << std::setprecision(3) << h.x
                          << std::setw(12) << std::fixed << std::setprecision(3) << h.y
                          << std::setw(12) << std::fixed << std::setprecision(3) << h.z
                          << std::setw(12) << std::fixed << std::setprecision(4) << phi << "\n";
            }
        }
        std::cout << "========================================================================\n";
  }//end step02_addHitsInTriplet

void PhiZSeedFinderAlg::step03_extendToNeighbourStations(std::vector<std::vector<PhiZHit>> &ThisIsBestSegment, int station, int nCH){
    const double commonErr = _p.extensionCommonPhiError;   // Plan A: 0, Plan B: common phi error

    std::cout<<"================================"<<std::endl;
    std::cout<<"step03_extendToNeighbourStations"<<std::endl;
    std::cout<<"================================"<<std::endl;
      std::cout<<"station = "<<station<<std::endl;
    // ------------------------------------------------------------
    // Make local copies of the current "best" segments
    // ------------------------------------------------------------
    std::vector<std::vector<PhiZHit>> segments = ThisIsBestSegment;
    // sort the hits of each segment in z (the fit information moves with the hits)
for (auto &seg : segments) {
    std::sort(seg.begin(), seg.end(),
              [](const PhiZHit& a, const PhiZHit& b) {
                  return a.z < b.z; // ascending
              });
}
    // Containers for the new refined segments
    std::vector<std::vector<PhiZHit>> new_segment;
    // Allowed station range: the segment (station, station-1, station-2) is
    // extended by one station on each side
    int min_station = station - 3;   // downstream neighbour
    int max_station = station + 1;   // upstream neighbour
    std::cout<<"max_station/min_station = "<<max_station<<"/"<<min_station<<std::endl;
    // ------------------------------------------------------------
    // Loop over all current segment candidates
    // ------------------------------------------------------------
    for (int i = 0; i < (int)segments.size(); i++) {
        std::vector<PhiZHit> hit_candidates = segments.at(i);
        // --------------------------------------------------------
        // Step 1: Check that there are hits in 3 consecutive stations:
        // (station, station-1, station-2)
        // --------------------------------------------------------
        bool hit_exist[3] = {false, false, false};
        for (auto &h : hit_candidates) {
            if (h.station == station)   hit_exist[0] = true;
            if (h.station == station-1) hit_exist[1] = true;
            if (h.station == station-2) hit_exist[2] = true;
        }
        if (!(hit_exist[0] && hit_exist[1] && hit_exist[2])) {
          new_segment.push_back(hit_candidates);
          continue;
        }
        // ========================================================
        // DEBUG PRINTOUT: Print Segment and Hit Info
        // ========================================================
        std::cout << "\n========================================================================\n";
        std::cout << " [DEBUG] PROCESSING SEGMENT INDEX: " << i << "\n";
        std::cout << " Total Hits in this Segment: " << hit_candidates.size() << "\n";
        std::cout << "------------------------------------------------------------------------\n";
        std::cout << std::left
                  << std::setw(10) << "HitIdx"
                  << std::setw(10) << "Station"
                  << std::setw(12) << "X [mm]"
                  << std::setw(12) << "Y [mm]"
                  << std::setw(12) << "Z [mm]"
                  << std::setw(12) << "Phi [rad]" << "\n";
        std::cout << "------------------------------------------------------------------------\n";

        for (const auto& h : hit_candidates) {
            double phi = std::atan2(h.y, h.x); // Calculate phi for the printout
            std::cout << std::left
                      << std::setw(10) << h.hitIndice
                      << std::setw(10) << h.station
                      << std::setw(12) << std::fixed << std::setprecision(3) << h.x
                      << std::setw(12) << std::fixed << std::setprecision(3) << h.y
                      << std::setw(12) << std::fixed << std::setprecision(3) << h.z
                      << std::setw(12) << std::fixed << std::setprecision(4) << phi << "\n";
        }
        std::cout << "========================================================================\n";
        // ========================================================

        // --------------------------------------------------------
        // Step 2: Fit slope using current diagnostics
        // --------------------------------------------------------
        // reference hit: the hit with the largest z.
        // (a local "int max_station" used to be defined here: it hid the upstream
        //  neighbour station+1 defined above, so the "max_station" extension below
        //  searched the top station of the segment itself instead of station+1)
        int reference_indice = 0; //smallest "z"
        double max_z = -9999; //smallest "z"
        double phi_ref = 0.0;  // reference hit phi
        for(int j=0; j<(int)hit_candidates.size(); j++){
            double x = hit_candidates.at(j).x;
            double y = hit_candidates.at(j).y;
            double z = hit_candidates.at(j).z;
            if(max_z < z) {
              reference_indice = hit_candidates.at(j).hitIndice;
              phi_ref = atan2(y, x);
              max_z = z;
            }
        }
            std::cout << "reference_indice/phi_ref/max_z " << reference_indice<<"/"<<phi_ref<<"/"<<max_z<<std::endl;
          //recalculate deltaphi in hit_diag_candidates
          for (int j = 0; j < (int)hit_candidates.size(); j++) {
            if(reference_indice == hit_candidates.at(j).hitIndice) {
              hit_candidates.at(j).fit.deltaphi = 0.0;
              std::cout<<"hit_candidates hitIndice/phi/z = "<<hit_candidates.at(j).hitIndice<<"/"<<hit_candidates.at(j).fit.deltaphi<<"/"<<hit_candidates.at(j).z<<std::endl;
              continue;
            }
            double x2 = hit_candidates.at(j).x;
            double y2 = hit_candidates.at(j).y;
            double phi = atan2(y2, x2);
            double dphi = phi - phi_ref;
            // normalize into [-pi, pi]
            if (dphi > M_PI)  dphi -= 2*M_PI;
            if (dphi < -M_PI) dphi += 2*M_PI;
            std::cout << "Hit " << j
                << " phi=" << phi
                << " dphi (relative to ref)=" << dphi << "\n";
            hit_candidates.at(j).fit.deltaphi = dphi;
         }
        // --------------------------------------------------------
        // Step 2.0: unwrap deltaphi hit by hit in z (from the reference hit down), so that a segment
        //   spanning more than pi in phi gives a continuous phi-z line (deltaphi in [-pi, pi] relative
        //   to the reference hit folds the far end of such a segment and breaks the line fit)
        // --------------------------------------------------------
        {
          std::vector<int> order(hit_candidates.size());
          for (int j = 0; j < (int)order.size(); j++) order[j] = j;
          std::stable_sort(order.begin(), order.end(),
                           [&](int a, int b) { return hit_candidates[a].z > hit_candidates[b].z; });
          for (size_t k = 1; k < order.size(); k++) {
            auto& h = hit_candidates[order[k]];
            h.fit.deltaphi = unwrapNear(h.fit.deltaphi, hit_candidates[order[k-1]].fit.deltaphi);
          }
        }
        // End Step 2.0
        double slope_alpha = 0.0;
        double slope_beta  = 0.0;
        double ChiNDF      = 0.0;
        PhiZSeedFinderAlg::fitSegmentLine(hit_candidates, slope_alpha, slope_beta, ChiNDF);
        wfitDeltaPhi(hit_candidates, commonErr, slope_alpha, slope_beta);   // weighted (Plan A) or plain (Plan B) fit
        // --------------------------------------------------------
        // Step 2.1: extensionDropOutlier - a single hit can fix the slope of the line (high leverage) and
        //   then hides its own residual. For every hit, the leave-one-out pull (residual to the line fitted
        //   without the hit, with the error of the hit and of the line prediction) is
        //   r_i / (sigma_i * sqrt(1 - h_i)), r_i: residual to the full fit, h_i: leverage.
        //   Every hit with |pull| > extensionDropMinPull is a candidate (the largest pull can belong to a
        //   good hit, pushed away by the outlier); for each candidate the line without it is fitted and the
        //   hits it would add in min_station and max_station are counted. The candidate whose line adds the
        //   most hits (ties: larger |pull|) is dropped (it becomes free again) if that line adds at least
        //   extensionDropMinGain more hits than the line of all hits. If the segment then has fewer than
        //   tripletMinHits hits or fewer than 2 stations, the segment is rejected (all its hits become free).
        // --------------------------------------------------------
        bool rejectSegment = false;
        if (_p.extensionDropOutlier && (int)hit_candidates.size() >= 3) {
          // weighted mean z and spread of a hit set
          auto zMoments = [&](const std::vector<PhiZHit>& hs, double& sw, double& zbar, double& szz) {
            sw = 0; double swz = 0; szz = 0;
            for (const auto& h : hs) { double e = hitError(h, commonErr); sw += 1/(e*e); swz += h.z/(e*e); }
            zbar = swz/sw;
            for (const auto& h : hs) { double e = hitError(h, commonErr); szz += (h.z - zbar)*(h.z - zbar)/(e*e); }
          };
          double sw, zbar, szz;
          zMoments(hit_candidates, sw, zbar, szz);
          // number of hits the line (a, b) would add in min_station and max_station (one per free face)
          auto nAddable = [&](const std::vector<PhiZHit>& seg, double a, double b) {
            std::set<int> faces;
            for (int s : {min_station, max_station}) {
              if (s < 0 || s > 17) continue;
              for (int f = 0; f < 4; ++f) {
                for (int j : _data->stationData[s].fFaces[f].fHitIndices) {
                  const auto& h = _data->hitsInCluster.at(j);
                  if (h.used || PhiZSegment::hasFace(seg, PhiZSegment::faceIndex(h))) continue;
                  double dphi = wrapPi(std::atan2(h.y, h.x) - phi_ref);
                  if (std::fabs(wrapPi(dphi - (a*h.z + b)))/hitError(h, commonErr) < _p.extensionMaxPull)
                    faces.insert(PhiZSegment::faceIndex(h));
                }
              }
            }
            return (int)faces.size();
          };
          const int nAll  = nAddable(hit_candidates, slope_alpha, slope_beta);
          int    kDrop = -1, nDrop = -1;
          double pullK = 0, levK = 0, a2 = 0, b2 = 0;
          std::vector<PhiZHit> without;
          for (int k = 0; k < (int)hit_candidates.size(); k++) {
            const auto& h = hit_candidates[k];
            double e    = hitError(h, commonErr);
            double lev  = (1/sw + (h.z - zbar)*(h.z - zbar)/szz)/(e*e);
            double r    = wrapPi(h.fit.deltaphi - (slope_alpha*h.z + slope_beta));
            double pull = r/(e*std::sqrt(std::max(1 - lev, 1e-6)));
            if (std::fabs(pull) <= _p.extensionDropMinPull) continue;
            std::vector<PhiZHit> w = hit_candidates;
            w.erase(w.begin() + k);
            double a = 0, b = 0;
            wfitDeltaPhi(w, commonErr, a, b);
            int n = nAddable(w, a, b);
            if (_debugLevel_fcl > 0)
              std::cout << "extensionDropOutlier: candidate hit " << h.hitIndice << " (station " << h.station
                        << ", leverage " << lev << ") leave-one-out pull " << pull << ", slope "
                        << slope_alpha << " -> " << a << ", addable hits " << nAll << " -> " << n << std::endl;
            if (n > nDrop || (n == nDrop && std::fabs(pull) > std::fabs(pullK))) {
              kDrop = k; nDrop = n; pullK = pull; levK = lev; a2 = a; b2 = b; without = w;
            }
          }
          const bool drop = (kDrop >= 0) && (nDrop >= nAll + _p.extensionDropMinGain);
          const PhiZHit hk = (kDrop >= 0) ? hit_candidates[kDrop] : PhiZHit();
          std::set<int> stationsLeft;
          for (const auto& h : without) stationsLeft.insert(h.station);
          rejectSegment = drop && ((int)without.size() < _p.tripletMinHits || stationsLeft.size() < 2);
          if (_debugLevel_fcl > 0 && kDrop >= 0) {
            std::cout << "extensionDropOutlier: best hit " << hk.hitIndice << " (station " << hk.station
                      << ", leverage " << levK << ") leave-one-out pull " << pullK
                      << ", addable hits " << nAll << " -> " << nDrop << (drop ? " : DROPPED" : " : kept")
                      << (rejectSegment ? ", segment REJECTED (too few hits/stations left)" : "") << std::endl;
          }
          if (drop) {
            for (auto& h : _data->hitsInCluster) if (h.hitIndice == hk.hitIndice) h.used = false;
            if (rejectSegment) {
              for (const auto& s : without)
                for (auto& h : _data->hitsInCluster) if (h.hitIndice == s.hitIndice) h.used = false;
            }
            hit_candidates = without;
            slope_alpha = a2;
            slope_beta  = b2;
            for (auto& h : hit_candidates) { h.fit.alpha = a2; h.fit.beta = b2; }
          }
        }
        if (rejectSegment) continue;
        // End Step 2.1
        // --------------------------------------------------------
        // Step 3: Extend ONLY to min_station and max_station
        // Update slope every time a hit is added
        // --------------------------------------------------------
        // -- Extend to min_station
       // --------------------------------------------------------
// Step 3: Extend ONLY to min_station
// Update slope every time a hit is added
// --------------------------------------------------------
if (min_station >= 0) {
    //-----------------------------------------------------------------------
    // candidates: unused hits of min_station, taken from the face-ordered hit storage
    // (_stationData) in the order of _HitsInCluster. At most one of them per face
    // is added (PhiZSegment::addBestPerFace below).
    //-----------------------------------------------------------------------
    std::vector<int> stnIndices;
    if (min_station >= 0 && min_station < 18) {
        for (int f = 0; f < 4; ++f) {
            for (int j : _data->stationData[min_station].fFaces[f].fHitIndices) stnIndices.push_back(j);
        }
    }
    std::sort(stnIndices.begin(), stnIndices.end());
    std::vector<PhiZHit> Hits_In_Station;
    std::vector<int>                  Hits_In_Station_Index;   // index in _HitsInCluster
    for (int j : stnIndices) {
        const auto& h = _data->hitsInCluster.at(j);
        if (h.used) continue;
        Hits_In_Station.push_back(h);
        Hits_In_Station_Index.push_back(j);
    }
    std::vector<PhiZAddCandidate> addCands;
    std::cout << "Hits in min station " << min_station << ":\n";
for (const auto &h : Hits_In_Station) {
    std::cout << "hitIndice = " << h.hitIndice
              << ", station = " << h.station
              << ", phi = " << h.phi
              << "\n";
}
    std::cout << std::fixed << std::setprecision(10);
std::cout << "slope_alpha/beta = "
          << slope_alpha << " / " << slope_beta
          << std::endl;
    for (size_t ic = 0; ic < Hits_In_Station.size(); ++ic) {
        const auto& candHit = Hits_In_Station[ic];
          //recalculate deltaphi in hit_diag_candidates
            double x2 = candHit.x;
            double y2 = candHit.y;
            double phi = atan2(y2, x2);// candHit.phi
            double dphi = phi - phi_ref;
            // normalize into [-pi, pi]
            if (dphi > M_PI)  dphi -= 2*M_PI;
            if (dphi < -M_PI) dphi += 2*M_PI;
            //std::cout << std::fixed << std::setprecision(2);
            std::cout << " dphi (relative to ref)=" << dphi << "\n";
        PhiZHit newHit = candHit;
        newHit.fit            = PhiZHitFitInfo();
        newHit.fit.deltaphi   = dphi;
        newHit.fit.alpha      = slope_alpha;
        newHit.fit.usedforfit = false;
        // residual with phi wrapping; the hit is stored on the branch of the line
        double residual_phi = std::fabs(wrapPi(dphi - (slope_alpha*candHit.z + slope_beta)));
        newHit.fit.deltaphi = unwrapNear(dphi, slope_alpha*candHit.z + slope_beta);
         std::cout << " hitIndice/residual_phi/candHit.z = " << candHit.hitIndice<<"/"<<residual_phi << "/"<<candHit.z<< "\n";
        const double sig03 = hitError(candHit, commonErr);
        if (residual_phi/sig03 < _p.extensionMaxPull) {   // pull cut
            // candidate hit, see addBestPerFace below
            addCands.push_back({Hits_In_Station_Index[ic], residual_phi/sig03, newHit});
            // --- Update slope immediately ---
            /*PhiZSeedFinderAlg::fitSegmentLine(hit_diag_candidates, slope_alpha, slope_beta, ChiNDF);
            for (auto &seg2 : hit_diag_candidates) {
                seg2.alpha = slope_alpha;
                seg2.chiNDF = ChiNDF;
            }*/
        }
    }
    // add at most one hit per free face (the one closest to the line)
    int nAddedMin = PhiZSegment::addBestPerFace(hit_candidates, addCands);
    std::cout << "min station " << min_station << ": " << addCands.size() << " candidate(s), "
              << nAddedMin << " added (one per free face)\n";
}
        // -- Extend to max_station (= station+1, upstream neighbour). extensionUpContinuous: continue
        //    with station+2, +3, ... as long as hits are added, refitting the line before each further
        //    station (station+1 uses the same line as the downstream extension)
        for (int up = max_station; up <= 17; up++) {
    if (up > max_station) wfitDeltaPhi(hit_candidates, commonErr, slope_alpha, slope_beta);
    int nAddedMax = 0;
    {
    //-----------------------------------------------------------------------
    // candidates: unused hits of up, taken from the face-ordered hit storage
    // (_stationData) in the order of _HitsInCluster. At most one of them per face
    // is added (PhiZSegment::addBestPerFace below).
    //-----------------------------------------------------------------------
    std::vector<int> stnIndices;
    if (up >= 0 && up < 18) {
        for (int f = 0; f < 4; ++f) {
            for (int j : _data->stationData[up].fFaces[f].fHitIndices) stnIndices.push_back(j);
        }
    }
    std::sort(stnIndices.begin(), stnIndices.end());
    std::vector<PhiZHit> Hits_In_Station;
    std::vector<int>                  Hits_In_Station_Index;   // index in _HitsInCluster
    for (int j : stnIndices) {
        const auto& h = _data->hitsInCluster.at(j);
        if (h.used) continue;
        Hits_In_Station.push_back(h);
        Hits_In_Station_Index.push_back(j);
    }
    std::vector<PhiZAddCandidate> addCands;
    std::cout << "Hits in max station " << up << ":\n";
for (const auto &h : Hits_In_Station) {
    std::cout << "hitIndice = " << h.hitIndice
              << ", station = " << h.station
              << ", phi = " << h.phi
              << "\n";
}
    //std::cout << std::fixed << std::setprecision(10);
std::cout << "slope_alpha/beta = "
          << slope_alpha << " / " << slope_beta
          << std::endl;
    for (size_t ic = 0; ic < Hits_In_Station.size(); ++ic) {
        const auto& candHit = Hits_In_Station[ic];
          //recalculate deltaphi in hit_diag_candidates
            double x2 = candHit.x;
            double y2 = candHit.y;
            double phi = atan2(y2, x2);// candHit.phi
            double dphi = phi - phi_ref;
            // normalize into [-pi, pi]
            if (dphi > M_PI)  dphi -= 2*M_PI;
            if (dphi < -M_PI) dphi += 2*M_PI;
            //std::cout << std::fixed << std::setprecision(2);
            std::cout << " dphi (relative to ref)=" << dphi << "\n";
        PhiZHit newHit = candHit;
        newHit.fit            = PhiZHitFitInfo();
        newHit.fit.deltaphi   = dphi;
        newHit.fit.alpha      = slope_alpha;
        newHit.fit.usedforfit = false;
        // residual with phi wrapping; the hit is stored on the branch of the line
        double residual_phi = std::fabs(wrapPi(dphi - (slope_alpha*candHit.z + slope_beta)));
        newHit.fit.deltaphi = unwrapNear(dphi, slope_alpha*candHit.z + slope_beta);
        std::cout<<"residual_phi = "<<residual_phi<<std::endl;
        std::cout << "phi = " << phi<<std::endl;
        const double sig03 = hitError(candHit, commonErr);
        if (residual_phi/sig03 < _p.extensionMaxPull) {   // pull cut
            // candidate hit, see addBestPerFace below
            addCands.push_back({Hits_In_Station_Index[ic], residual_phi/sig03, newHit});
            // --- Update slope immediately ---
            /*PhiZSeedFinderAlg::fitSegmentLine(hit_diag_candidates, slope_alpha, slope_beta, ChiNDF);
            for (auto &seg2 : hit_diag_candidates) {
                seg2.alpha = slope_alpha;
                seg2.chiNDF = ChiNDF;
            }*/
        }
    }
    // add at most one hit per free face (the one closest to the line)
    nAddedMax = PhiZSegment::addBestPerFace(hit_candidates, addCands);
    std::cout << "max station " << up << ": " << addCands.size() << " candidate(s), "
              << nAddedMax << " added (one per free face)\n";
        }
    if (!_p.extensionUpContinuous || nAddedMax == 0) break;
        }
        new_segment.push_back(hit_candidates);
    }
    // ------------------------------------------------------------
    // Overwrite the input with the new refined segment lists
    // ------------------------------------------------------------
    ThisIsBestSegment      = new_segment;
}

//-----------------------------------------------------------------------------
// refit of a segment after a change of its hits, with the conventions of step01 - step03:
//   reference hit = the hit with the largest z, fit.deltaphi = phi - phi(reference) on the branch
//   of the line, fit.alpha / fit.beta = weighted line fit of fit.deltaphi (wfitDeltaPhi, Plan A/B as
//   extensionCommonPhiError), fit.chiNDF = chi2/ndf of fitSegmentLine (as in step01)
//-----------------------------------------------------------------------------
  void PhiZSeedFinderAlg::refitSegmentLine(std::vector<PhiZHit>& seg) {
    if (seg.empty()) return;
    const PhiZHit* ref = &seg[0];
    for (const auto& h : seg) if (h.z > ref->z) ref = &h;
    const int    refIndice = ref->hitIndice;
    const double phiRef    = ref->phi;
    for (auto& h : seg) h.fit.deltaphi = wrapPi(h.phi - phiRef);
    {   // unwrap hit by hit in z from the reference hit down (segments spanning more than pi in phi)
      std::vector<int> order(seg.size());
      for (int j = 0; j < (int)order.size(); j++) order[j] = j;
      std::stable_sort(order.begin(), order.end(), [&](int i, int j) { return seg[i].z > seg[j].z; });
      for (size_t k = 1; k < order.size(); k++)
        seg[order[k]].fit.deltaphi = unwrapNear(seg[order[k]].fit.deltaphi, seg[order[k-1]].fit.deltaphi);
    }
    double a = 0, b = 0, chi = 0;
    wfitDeltaPhi(seg, _p.extensionCommonPhiError, a, b);
    for (auto& h : seg) h.fit.deltaphi = unwrapNear(h.fit.deltaphi, a*h.z + b);   // on the branch of the line
    double a1, b1;
    fitSegmentLine(seg, a1, b1, chi);
    for (auto& h : seg) {
      h.fit.alpha           = a;
      h.fit.beta            = b;
      h.fit.chiNDF          = chi;
      h.fit.reference_point = refIndice;
    }
  }

void PhiZSeedFinderAlg::step05_resolveSharedHits(std::vector<std::vector<PhiZHit>>& all_ThisIsBestSegment){
      // number of hits of each segment at the start: a segment that loses hits in this step is refitted (Step 4)
      std::vector<size_t> nHitsAtStart;
      for (const auto& seg : all_ThisIsBestSegment) nHitsAtStart.push_back(seg.size());
      std::vector<std::vector<PhiZHit>> segments = all_ThisIsBestSegment;

      if (_debugLevel_fcl) {
        std::cout << "--------------------------------------------------------------------------------\n";
        std::cout << " step05_resolveSharedHits (Resolve Shared Hits)\n";
        std::cout << "--------------------------------------------------------------------------------\n";
    }

    // =====================================================================
    // DEFINITIONS
    // =====================================================================
    const double CHI2_NDF_CUT = 5.0;  // User suggested ~5.0
    const double RATIO_CUT    = 3.0;  // The best match must be 3x closer to win exclusive rights

    // ---------------------------------------------------------------------
    // Step 1: Build a mapping from "hit index" -> "which segments contain it"
    // ---------------------------------------------------------------------
    std::unordered_map<int, std::set<int>> hitToSegments;

    if (_debugLevel_fcl) std::cout << "\n[SharedHit] --- ALL SEGMENTS AND HITS ---\n";

    for (size_t i = 0; i < segments.size(); ++i) {
        if (_debugLevel_fcl) {
            std::cout << std::format("\nSegment {} contains {} hits:\n", i, segments[i].size());
            // Print the header row just once per segment
            std::cout << "  Index | X        | Y        | Z         | Phi\n";
            std::cout << "  --------------------------------------------------\n";
        }

        for (auto& h : segments[i]) {
            hitToSegments[h.hitIndice].insert(i);

            // Print only the values, aligned to match the header
            if (_debugLevel_fcl) {
                std::cout << std::format("  {:<5} | {:<8.2f} | {:<8.2f} | {:<9.2f} | {:.3f}\n",
                                         h.hitIndice, h.x, h.y, h.z, h.phi);
            }
        }
    }

    // --- Print Summary of Shared Hits ---
    if (_debugLevel_fcl) {
        std::cout << "\n[SharedHit] --- SHARED HITS SUMMARY ---\n";

        // Table header for shared hits
        std::cout << "  Index | Segments      | X        | Y        | Z         | Phi\n";
        std::cout << "  -----------------------------------------------------------------------\n";

        bool foundShared = false;

        for (const auto& kv : hitToSegments) {
            if (kv.second.size() > 1) {
                foundShared = true;
                int hitIdx = kv.first;

                // Group the segment indices into a single string to fit nicely in the column
                std::string segList;
                for (int segIdx : kv.second) {
                    segList += std::to_string(segIdx) + " ";
                }

                // Grab coordinates from the first segment that owns this hit
                int firstSegIdx = *kv.second.begin();
                auto it = std::find_if(segments[firstSegIdx].begin(), segments[firstSegIdx].end(),
                                       [&](const auto& h){ return h.hitIndice == hitIdx; });

                if (it != segments[firstSegIdx].end()) {
                    // Print the tabular row
                    std::cout << std::format("  {:<5} | {:<13} | {:<8.2f} | {:<8.2f} | {:<9.2f} | {:.3f}\n",
                                             hitIdx, segList, it->x, it->y, it->z, it->phi);
                }
            }
        }
        if (!foundShared) {
            std::cout << "  No shared hits found in this event.\n";
        }
        std::cout << "--------------------------------------------------------------------------------\n";
    }

// ---------------------------------------------------------------------
// Step 2: Resolve Shared Hits (Corrected)
// ---------------------------------------------------------------------
for (auto& kv : hitToSegments) {
    // kv.first is the HitIndex
    // kv.second is the Set of Segment Indices containing this hit
    if (kv.second.size() < 2) continue; // If hit is unique (not shared), skip.

    int hitIdx = kv.first;
    std::set<int>& segSet = kv.second;

    struct SegCandidate {
        int segIdx;
        double chi2ndf;
        double distance; // Geometric distance (residual)
    };
    std::vector<SegCandidate> goodCandidates;

    // Print the header for this specific hit's evaluation
    if (_debugLevel_fcl) {
      std::cout << std::format("\n  Evaluating Hit {} shared by {} segments:\n", hitIdx, segSet.size());
      std::cout << "  Seg | Chi2/NDF | Alpha    | Beta     | Hit Phi | Pred Phi | Resid (rad)\n";
      std::cout << "  ---------------------------------------------------------------------------\n";
    }

    // --- SUB-STEP A: Check Chi2/NDF Quality ---
    for (int segIdx : segSet) {
        auto& seg = segments[segIdx];

        // 1. Fit this segment: chi2/ndf, slope alpha (dphi/dz) and intercept beta (phi at z=0)
        double this_chi2, alpha, beta;
        fitPhiZLineFixedError(seg, this_chi2, alpha, beta);

        // 3. Threshold Check
        // If the segment is "bad" (chi2 > 5), we ignore it as a candidate for this hit.
        if (this_chi2 < CHI2_NDF_CUT) {

            // 4. Calculate the distance (residual) of THIS hit from the line
            // We need to find the specific hit object to get its Z and Phi coordinates
            auto it = std::find_if(seg.begin(), seg.end(),
                                   [&](auto& h){ return h.hitIndice == hitIdx; });

            if (it != seg.end()) {
                double hitZ   = it->z;
                double hitPhi = it->phi;

                // Mathematical Distance: | Measured - Predicted |
                // Predicted Phi = alpha * Z + beta
                double prediction = alpha * hitZ + beta;
                double residual   = std::abs(wrapPi(hitPhi - prediction));   // wrapped to [-pi, pi]

                // Store this segment as a valid candidate
                goodCandidates.push_back({segIdx, this_chi2, residual});
            }
        }
    }

    // --- SUB-STEP B: Decision Making ---

    // Case 1: All segments failed the Chi2 check (All are > 5.0)
    if (goodCandidates.empty()) {
        std::cout << "Hit " << hitIdx << ": All sharing segments have poor Chi2. Removing from ALL.\n";
        // Remove this hit from *every* segment in the original set
        for (int segIdx : segSet) {
            auto& seg = segments[segIdx];
            // Remove hit (together with its fit information) from the segment
            seg.erase(std::remove_if(seg.begin(), seg.end(),
                [&](auto& h){ return h.hitIndice == hitIdx; }), seg.end());
        }
        continue; // Done with this hit
    }

    // Case 2: We have at least one good segment. Let's compare distances.
    // Sort candidates by distance (closest/smallest residual first)
    std::sort(goodCandidates.begin(), goodCandidates.end(),
        [](const SegCandidate& a, const SegCandidate& b) {
            return a.distance < b.distance;
        });

    int bestSegIdx = goodCandidates[0].segIdx;
    double bestDist = goodCandidates[0].distance;

    // Determine if we should be Exclusive or Inclusive (Shared)
    bool makeExclusive = false;

    if (goodCandidates.size() > 1) {
        double secondBestDist = goodCandidates[1].distance;

        // Ratio Check: Is the best one significantly better?
        // e.g. if Best=1.0 and Second=1.5 (Ratio 1.5), Keep Shared.
        //      if Best=1.0 and Second=5.0 (Ratio 5.0), Give to Best.
        if (secondBestDist > (RATIO_CUT * bestDist)) {
            makeExclusive = true;
            std::cout << "Hit " << hitIdx << ": Winner found (Ratio " << secondBestDist/bestDist << " > " << RATIO_CUT << "). Assigned to Seg " << bestSegIdx << "\n";
        } else {
            std::cout << "Hit " << hitIdx << ": Ambiguous (Ratio " << secondBestDist/bestDist << "). Keeping shared among good segments.\n";
        }
    } else {
        // Only one segment passed the Chi2 cut, so it wins by default
        makeExclusive = true;
        std::cout << "Hit " << hitIdx << ": Only one valid segment (Seg " << bestSegIdx << "). Assigned exclusively.\n";
    }

    // --- SUB-STEP C: Execute Removal ---

    // We iterate over the ORIGINAL set of segments that claimed this hit
    for (int segIdx : segSet) {
        bool keepHit = false;

        if (makeExclusive) {
            // If exclusive, keep ONLY in the best segment
            if (segIdx == bestSegIdx) keepHit = true;
        } else {
            // If shared/ambiguous, keep in ANY segment that passed the Chi2 cut
            for (const auto& cand : goodCandidates) {
                if (cand.segIdx == segIdx) {
                    keepHit = true;
                    break;
                }
            }
        }

        if (!keepHit) {
            // Remove the hit from this segment
            auto& seg = segments[segIdx];
            seg.erase(std::remove_if(seg.begin(), seg.end(),
                [&](auto& h){ return h.hitIndice == hitIdx; }), seg.end());
        }
    }
}
/*
    // ---------------------------------------------------------------------
    // Step 1: Build a mapping from "hit index" -> "which segments contain it"
    // ---------------------------------------------------------------------
    std::unordered_map<int, std::set<int>> hitToSegments;
    std::cout << "Step 1: Building hit -> segment mapping\n";
    for (size_t i = 0; i < segments.size(); ++i) {
        std::cout << " Segment " << i << " contains hits: ";
        for (auto& h : segments[i]) {
            std::cout << h.hitIndice << " ";
            hitToSegments[h.hitIndice].insert(i);
        }
        std::cout << "\n";
    }
    std::cout << "Hit -> segment map:\n";
    for (auto& kv : hitToSegments) {
        std::cout << " Hit " << kv.first << " in segments: ";
        for (int segIdx : kv.second) std::cout << segIdx << " ";
        std::cout << "\n";
    }
// ---------------------------------------------------------------------
// Step 2: For each shared hit, decide ownership
// ---------------------------------------------------------------------
double chi2diffThreshold = 0.005;  // <-- require chi² improvement > 3
for (std::unordered_map<int, std::set<int>>::iterator kv = hitToSegments.begin();
     kv != hitToSegments.end(); ++kv) {
    if (kv->second.size() < 2) continue;  // skip non-shared hits
    int hitIdx = kv->first;
    std::set<int>& segSet = kv->second;
    std::cout << "\nResolving shared hit " << hitIdx << " present in segments: ";
    for (std::set<int>::iterator it = segSet.begin(); it != segSet.end(); ++it) {
        std::cout << *it << " ";
    }
    std::cout << "\n";
    double bestChi2Diff = -1e12;
    int bestSeg = -1;
    // Step 2a: check chi² effect of removing this hit
    for (std::set<int>::iterator it = segSet.begin(); it != segSet.end(); ++it) {
        int segIdx = *it;
        std::vector<PhiZHit>& seg = segments[segIdx];
        // --- find the hit inside this segment ---
        std::vector<PhiZHit>::iterator hitIt =
            std::find_if(seg.begin(), seg.end(),
                         [hitIdx](const PhiZHit& h){ return h.hitIndice == hitIdx; });
        if (hitIt == seg.end()) continue;
        PhiZHit backupHit = *hitIt;
        // --- compute chi2 WITH hit ---
        double chi2ndf_with = 0.0;
        double a_with, b_with; fitPhiZLineFixedError(seg, chi2ndf_with, a_with, b_with);
        // --- temporarily remove the hit ---
        seg.erase(hitIt);
        // --- compute chi2 WITHOUT hit ---
        double chi2ndf_without = 0.0;
        double a_wo, b_wo; fitPhiZLineFixedError(seg, chi2ndf_without, a_wo, b_wo);
        // --- restore hit ---
        seg.push_back(backupHit);
        double chi2diff = chi2ndf_without - chi2ndf_with;
        std::cout << "  Segment " << segIdx
                  << " chi2/ndf WITH hit=" << chi2ndf_with
                  << ", WITHOUT hit=" << chi2ndf_without
                  << ", diff=" << chi2diff << "\n";
        if (chi2diff > bestChi2Diff) {
            bestChi2Diff = chi2diff;
            bestSeg = segIdx;
        }
    }
    // ------------------------------------------------------------------
    // Step 3: Remove the hit only if chi² diff is significant
    // ------------------------------------------------------------------
    if (bestChi2Diff > chi2diffThreshold && bestSeg >= 0) {
        std::cout << " Best segment for hit " << hitIdx << " is segment " << bestSeg
                  << " (max chi2 improvement = " << bestChi2Diff << ")\n";
        for (std::set<int>::iterator it = segSet.begin(); it != segSet.end(); ++it) {
            int segIdx = *it;
            if (segIdx == bestSeg) continue;
            std::vector<PhiZHit>& seg = segments[segIdx];
            std::vector<ev5_Segment>& diag = diag_segments[segIdx];
            seg.erase(std::remove_if(seg.begin(), seg.end(),
                                     [hitIdx](const PhiZHit& h){ return h.hitIndice == hitIdx; }),
                      seg.end());
            diag.erase(std::remove_if(diag.begin(), diag.end(),
                                      [hitIdx](const ev5_Segment& d){ return d.reference_point == hitIdx; }),
                       diag.end());
            std::cout << " Removed hit " << hitIdx << " from segment " << segIdx << "\n";
        }
    } else {
        std::cout << " Hit " << hitIdx
                  << " kept in all segments (chi2 improvement too small: "
                  << bestChi2Diff << ")\n";
    }
}
*/
    // ------------------------------------------------------------------
    // Step 4:  Refit the segments that lost hits in this step (their fit information is used in
    //          step06), then remove the segments with less than 5 hits (the final minHits cut;
    //          no later step adds hits to a segment)
    // ------------------------------------------------------------------
    for (size_t k = 0; k < segments.size(); ++k) {
        if (segments[k].size() < nHitsAtStart[k] && segments[k].size() >= 3) refitSegmentLine(segments[k]);
    }
    const size_t kMinHitsAfterSharedHits = 5;
    for (int k = segments.size() - 1; k >= 0; --k) { // iterate backward safely
        if (segments[k].size() < kMinHitsAfterSharedHits) {
            segments.erase(segments.begin() + k);
        }
    }
      std::cout<<"nsegment = "<<segments.size()<<std::endl;
    // ------------------------------------------------------------------
    // Step 5: Flag hits in _HitsInCluster that are already used in segments
    // ------------------------------------------------------------------
    /*for (size_t i = 0; i < segments.size(); ++i) {
    for (size_t j = 0; j < segments[i].size(); ++j) {
        int segHitIndex = segments[i][j].hitIndice;  // hit index in this segment
        for (size_t k = 0; k < _HitsInCluster.size(); ++k) {
            if (_HitsInCluster[k].hitIndice == segHitIndex) {
                _HitsInCluster[k].used = true; // mark as used
            }
        }
    }
    }*/
    std::cout << "-----------------------------------\n";
    std::cout << "         _HitsInCluster dump       \n";
    std::cout << "-----------------------------------\n";
    for (size_t i = 0; i < _data->hitsInCluster.size(); ++i) {
        const auto& h = _data->hitsInCluster[i];
        std::cout << "Hit #" << i
                  << " (hitIndice=" << h.hitIndice << ") "
                  << "phi=" << h.phi
                  << " xyz=(" << h.x << ", " << h.y << ", " << h.z << ") "
                  << "station=" << h.station
                  << " plane=" << h.plane
                  << " face=" << h.face
                  << " panel=" << h.panel
                  << " segmentIndex=" << h.segmentIndex
                  << " used=" << (h.used ? "true" : "false")
                  << "\n";
    }
    //Re-Fill
    all_ThisIsBestSegment.clear();
    all_ThisIsBestSegment = segments;
    std::cout<<"ThisIsBestSegment = "<<all_ThisIsBestSegment.size()<<std::endl;
  }//end step05_resolveSharedHits

void PhiZSeedFinderAlg::step06_removeOverlappingSegments(std::vector<std::vector<PhiZHit>>& all_ThisIsBestSegment, double threshold_deltaphi){

    // --- Helper Lambda for Printing ---
    auto printCurrentSegments = [&](const std::string& label, const std::vector<std::vector<PhiZHit>>& currentSegs) {
        if (!_debugLevel_fcl) return; // Only print if debug is on
        std::cout << "\n================================================================================\n";
        std::cout << " [Step 06 State] " << label << " (Count: " << currentSegs.size() << ")\n";
        std::cout << "================================================================================\n";

        for (size_t i = 0; i < currentSegs.size(); ++i) {
             std::cout << std::format("\nSegment {} contains {} hits:\n", i, currentSegs[i].size());
             std::cout << "  HitID | X        | Y        | Z         | Phi\n";
             std::cout << "  --------------------------------------------------\n";
             for (const auto& h : currentSegs[i]) {
                  // Assuming h.hitID is the unique identifier you are filtering by
                  std::cout << std::format("  {:<5} | {:<8.2f} | {:<8.2f} | {:<9.2f} | {:.3f}\n",
                                           h.hitID, h.x, h.y, h.z, h.phi);
             }
        }
        std::cout << "--------------------------------------------------------------------------------\n";
    };

    // 1. PRINT INITIAL STATE
    printCurrentSegments("INITIAL INPUT", all_ThisIsBestSegment);

    //-----------------------------------------------------------------
    //    Remove identical segments
    //-----------------------------------------------------------------

    // (1). Create Sorted Hit Lists for Uniqueness Check
    std::vector<std::vector<int>> hitID_list;
    hitID_list.clear();
    for(int i=0; i<(int)all_ThisIsBestSegment.size(); i++){
        std::vector<int> temp_hitID_list;
        temp_hitID_list.clear();
        for(int j=0; j<(int)all_ThisIsBestSegment.at(i).size(); j++){
            temp_hitID_list.push_back(all_ThisIsBestSegment.at(i).at(j).hitID);
        }
        //Sort temp_hitID_list in increasing order
        sort(temp_hitID_list.begin(), temp_hitID_list.end());
        hitID_list.push_back(temp_hitID_list);
    }

    // Remove duplicates from the list of IDs
    std::sort(hitID_list.begin(), hitID_list.end());
    hitID_list.erase(std::unique(hitID_list.begin(), hitID_list.end()), hitID_list.end());

    //---------------------------------------------------------------------------------------------------------
    // (2). Remove Subsets (e.g., if 0-1-2 and 0-1-2-4 exist, remove 0-1-2)
    //---------------------------------------------------------------------------------------------------------
    std::vector<int> delete_index;
    delete_index.clear();
    for (int i = 0; i < (int)hitID_list.size(); i++) {
        for (int j = 0; j <(int)hitID_list.size(); j++) {
            if(i == j) continue;
            // If lists are identical, skip (handled by unique above, but safe to keep)
            if(hitID_list.at(j) == hitID_list.at(i)) continue;

            int size = 0;
            // Check if List I is fully contained in List J
            for (int k = 0; k <(int)hitID_list.at(j).size(); k++) {
                for (int l = 0; l <(int)hitID_list.at(i).size(); l++) {
                    if(hitID_list.at(i).at(l) == hitID_list.at(j).at(k)) size++;
                }
            }
            // If all hits in I are found in J, mark I for deletion
            if(size == (int)hitID_list.at(i).size()) delete_index.push_back(i);
        }
    }

    // Make a new hitID list after removing the subset events
    std::vector<std::vector<int>> new_hitID_list;
    for(int i = 0; i <(int)hitID_list.size(); i++){
        int go = 1;
        for(int j=0; j<(int)delete_index.size(); j++){
            if(delete_index.at(j) == i) go = 0;
        }
        if(go == 1) new_hitID_list.push_back(hitID_list.at(i));
    }

    //---------------------------------------------------------------------------------------------------------
    // (3) Map the "New HitIDs" back to Segment Objects
    //---------------------------------------------------------------------------------------------------------
    std::vector<int> find_index;
    find_index.clear();
    for (int i = 0; i < (int)new_hitID_list.size(); i++) {
        bool flag = 0;
        int index_for_segment = 0;

        // Find the first segment in the original list that matches this HitID pattern
        for(int j=0; j<(int)all_ThisIsBestSegment.size(); j++){
            int count = 0;
            if(new_hitID_list.at(i).size() != all_ThisIsBestSegment.at(j).size()) continue;

            for (int k = 0; k<(int)new_hitID_list.at(i).size(); k++) {
                for(int l=0; l<(int)all_ThisIsBestSegment.at(j).size(); l++){
                    if(new_hitID_list.at(i).at(k) == all_ThisIsBestSegment.at(j).at(l).hitID) count++;
                }
            }
            if(count == (int)new_hitID_list.at(i).size()){
                flag = 1;
                index_for_segment = j;
                break;
            }
        }
        if(flag == 1) find_index.push_back(index_for_segment);
    }

    // Create the temporary "Cleaned" lists
    std::vector<std::vector<PhiZHit>> temp_ThisIsBestSegment;
    temp_ThisIsBestSegment.clear();

    for(int i=0; i<(int)all_ThisIsBestSegment.size(); i++){
        bool go = 0;
        for(int j=0; j<(int)find_index.size(); j++){
            if(find_index[j] == i) go = 1;
        }
        if(go != 1) continue;
        temp_ThisIsBestSegment.push_back(all_ThisIsBestSegment.at(i));
    }

    // 2. PRINT AFTER SUBSET/DUPLICATE REMOVAL
    printCurrentSegments("AFTER SUBSET/DUPLICATE REMOVAL", temp_ThisIsBestSegment);

    //---------------------------------------------------------------------------------------------------------
    // Select good segments and remove unwanted segments based on Overlap/Alpha
    //---------------------------------------------------------------------------------------------------------
    /*std::vector<int> delete_segmentID;
    delete_segmentID.clear();

    for(int i=0; i<(int)temp_ThisIsBestSegment.size(); i++){
        for(int j=0; j<(int)temp_ThisIsBestSegment.size(); j++){
            if(i==j) continue;

            double alpha[2] = {temp_ThisIsBestSegment_Diag.at(i).at(0).alpha, temp_ThisIsBestSegment_Diag.at(j).at(0).alpha};
            double alpha_diff = 0.0;
            double alpha_sigma = 0.0003199; // Obtained from "plot_AlphaDiagBestSegment" (earlier study)

            if(alpha[0]*alpha[1] > 0){ // Both slopes same sign
                alpha_diff = fabs(alpha[0] - alpha[1]);
            }
            if(alpha[0]*alpha[1] < 0){ // Opposite signs
                alpha[0] = fabs(alpha[0]);
                alpha[1] = fabs(alpha[1]);
                alpha_diff = alpha[0] + alpha[1];
            }

            double chiNDF[2] = {temp_ThisIsBestSegment_Diag.at(i).at(0).chiNDF, temp_ThisIsBestSegment_Diag.at(j).at(0).chiNDF};
            int TotalHitinSegments[2] = {(int)temp_ThisIsBestSegment_Diag.at(i).size(), (int)temp_ThisIsBestSegment_Diag.at(j).size()};

            int overlappedHits = 0;
            for(int k=0; k<(int)temp_ThisIsBestSegment.at(i).size(); k++){
                for(int l=0; l<(int)temp_ThisIsBestSegment.at(j).size(); l++){
                    // Using hitID to check overlap
                    if(temp_ThisIsBestSegment.at(i).at(k).hitID == temp_ThisIsBestSegment.at(j).at(l).hitID) overlappedHits++;
                }
            }

            double fraction[2] = {0.0};
            if(TotalHitinSegments[0] > 0) fraction[0] = (double)overlappedHits/TotalHitinSegments[0];
            if(TotalHitinSegments[1] > 0) fraction[1] = (double)overlappedHits/TotalHitinSegments[1];

            if(alpha_diff > alpha_sigma*5) continue; // Slopes are too different, likely distinct tracks

            // (1) 2 segments are not identical but ComboHits are overlapped -> Remove the one with less unique content?
            if(fraction[0] <= 0.3 and fraction[1] >= 0.6){
                delete_segmentID.push_back(i);
            }
            // (2) 2 segments are identical/highly overlapped -> Select the one with better Chi2
            if(fraction[0] >= 0.7 and fraction[1] >= 0.7){
                if(chiNDF[0] < chiNDF[1]) delete_segmentID.push_back(j); // Delete J if I is better
                else delete_segmentID.push_back(i);                      // Delete I if J is better
            }
        }
    }*/
    //---------------------------------------------------------------------------------------------------------
    // Select good segments and remove unwanted segments based on Overlap/Alpha
    //---------------------------------------------------------------------------------------------------------
    std::vector<int> delete_segmentID;
    delete_segmentID.clear();

    for(int i=0; i<(int)temp_ThisIsBestSegment.size(); i++){
        for(int j=0; j<(int)temp_ThisIsBestSegment.size(); j++){
            if(i == j) continue;
            if (j < i) continue;   // judge each pair (i, j) once

            // --- 1. Slope Difference Check ---
            double alpha[2] = {temp_ThisIsBestSegment.at(i).at(0).fit.alpha, temp_ThisIsBestSegment.at(j).at(0).fit.alpha};
            double alpha_diff = 0.0;
            double alpha_sigma = 0.0003199; // Obtained from "plot_AlphaDiagBestSegment" (earlier study)

            if(alpha[0]*alpha[1] > 0){ // Both slopes same sign
                alpha_diff = fabs(alpha[0] - alpha[1]);
            }
            else { // Opposite signs
                alpha_diff = fabs(fabs(alpha[0]) + fabs(alpha[1])); // Corrected logic for sign flip
            }

            // If slopes are too different, they are likely different tracks crossing, so don't merge/delete.
            if(alpha_diff > alpha_sigma * 5) continue;

            // --- 2. Calculate Overlap ---
            double chiNDF[2] = {temp_ThisIsBestSegment.at(i).at(0).fit.chiNDF, temp_ThisIsBestSegment.at(j).at(0).fit.chiNDF};

            // Note: Ensure we divide by the correct size.
            // Using the size of the hit vector is safer for the fraction calculation.
            int size_i = (int)temp_ThisIsBestSegment.at(i).size();
            int size_j = (int)temp_ThisIsBestSegment.at(j).size();

            int overlappedHits = 0;
            for(int k=0; k < size_i; k++){
                for(int l=0; l < size_j; l++){
                    if(temp_ThisIsBestSegment.at(i).at(k).hitID == temp_ThisIsBestSegment.at(j).at(l).hitID) {
                        overlappedHits++;
                    }
                }
            }

            double frac_i = (size_i > 0) ? (double)overlappedHits / size_i : 0.0;
            double frac_j = (size_j > 0) ? (double)overlappedHits / size_j : 0.0;

            // --- 3. The "More than 50% Mutual Overlap" Logic ---
            if (frac_i > 0.5 && frac_j > 0.5) {

                // Case A: Segment i has a higher shared fraction (it is "more covered" / shorter). Remove i.
                if (frac_i > frac_j) {
                    delete_segmentID.push_back(i);
                    if(_debugLevel_fcl) std::cout << std::format("  -> Removing Seg {} (Frac {:.2f}) vs Seg {} (Frac {:.2f})\n", i, frac_i, j, frac_j);
                }
                // Case B: Segment j has a higher shared fraction. Remove j.
                else if (frac_j > frac_i) {
                    delete_segmentID.push_back(j);
                     if(_debugLevel_fcl) std::cout << std::format("  -> Removing Seg {} (Frac {:.2f}) vs Seg {} (Frac {:.2f})\n", j, frac_j, i, frac_i);
                }
                // Case C: Exact same overlap fraction (likely same length). Use Chi2 tie-breaker.
                else {
                    if (chiNDF[0] > chiNDF[1]) { // i has worse (larger) Chi2
                        delete_segmentID.push_back(i);
                    } else { // j has worse Chi2
                        delete_segmentID.push_back(j);
                    }
                }
            }

        }
    }

    std::sort(delete_segmentID.begin(), delete_segmentID.end());
    delete_segmentID.erase(std::unique(delete_segmentID.begin(), delete_segmentID.end()), delete_segmentID.end());

    // Construct the Final Output List
    all_ThisIsBestSegment.clear();

    for(int i=0; i<(int)temp_ThisIsBestSegment.size(); i++){
        int flag = 0;
        for(int j=0; j<(int)delete_segmentID.size(); j++){
            if(delete_segmentID[j] == i) flag = 1;
        }
        if(flag == 1) continue;

        all_ThisIsBestSegment.push_back(temp_ThisIsBestSegment.at(i));
    }

    // 3. PRINT FINAL STATE
    printCurrentSegments("FINAL OUTPUT (AFTER OVERLAP REMOVAL)", all_ThisIsBestSegment);

    // =====================================================================
    // STEP 4: Resolve Shared Hits (display step05)
    // =====================================================================
    // This handles hits shared by distinct tracks that weren't merged/deleted above.

    const double CHI2_NDF_CUT_FINAL = 5.0;
    const double RATIO_CUT_FINAL    = 3.0;

    // 1. Build the mapping for the survivors
    std::unordered_map<int, std::set<int>> hitToSegments;
    for (size_t i = 0; i < all_ThisIsBestSegment.size(); ++i) {
        for (auto& h : all_ThisIsBestSegment[i]) {
            hitToSegments[h.hitID].insert(i);
        }
    }

    if (_debugLevel_fcl) {
        std::cout << "\n[SharedHit-Fine] Starting Final Hit-Level Resolution...\n";
    }

    for (auto& kv : hitToSegments) {
        if (kv.second.size() < 2) continue; // Only process hits shared by 2+ survivors

        int hitIdx = kv.first;
        std::set<int>& segSet = kv.second;

        struct FinalCandidate {
            int segIdx;
            double chi2ndf;
            double residual;
        };
        std::vector<FinalCandidate> goodCandidates;

        if (_debugLevel_fcl) {
            std::cout << std::format("\n  Refining Shared Hit {}:\n", hitIdx);
            std::cout << "  Seg | Chi2/NDF | Resid (rad)\n";
            std::cout << "  ----------------------------\n";
        }

        for (int segIdx : segSet) {
            auto& seg = all_ThisIsBestSegment[segIdx];

            // Perform fit to get current Alpha/Beta
            double this_chi2, alpha, beta;
            fitPhiZLineFixedError(seg, this_chi2, alpha, beta);

            auto it = std::find_if(seg.begin(), seg.end(),
                                   [&](auto& h){ return h.hitID == hitIdx; });

            if (it != seg.end()) {
                double residual = std::abs(wrapPi(it->phi - (alpha * it->z + beta)));   // wrapped to [-pi, pi]

                if (_debugLevel_fcl) {
                    std::cout << std::format("  {:<3} | {:<8.2f} | {:.4f} {}\n",
                                             segIdx, this_chi2, residual,
                                             (this_chi2 >= CHI2_NDF_CUT_FINAL ? "(FAIL)" : ""));
                }

                if (this_chi2 < CHI2_NDF_CUT_FINAL) {
                    goodCandidates.push_back({segIdx, this_chi2, residual});
                }
            }
        }

        // --- Decision Logic ---
        if (goodCandidates.empty()) {
            if (_debugLevel_fcl) {
                std::cout << std::format("  RESULT for Hit {}: REMOVED from all segments (Zero candidates passed Chi2 cut).\n", hitIdx);
            }
            // Remove hit from all segments if none are good fits
            for (int segIdx : segSet) {
                auto& s = all_ThisIsBestSegment[segIdx];
                s.erase(std::remove_if(s.begin(), s.end(), [&](auto& h){ return h.hitID == hitIdx; }), s.end());
            }
            continue;
        }

        // Sort candidates by residual (best fit first)
        // Sort candidates by residual (best fit first)
        std::sort(goodCandidates.begin(), goodCandidates.end(), [](auto& a, auto& b){ return a.residual < b.residual; });

        // --- New Robust Decision Logic (N > 2 Support) ---

        // 1. Determine which segments are "Good Enough" to keep the hit
        std::set<int> segmentsToKeep;

        // The best candidate ALWAYS keeps the hit
        int bestSegIdx = goodCandidates[0].segIdx;
        double r0 = goodCandidates[0].residual;
        segmentsToKeep.insert(bestSegIdx);

        if (_debugLevel_fcl) {
             std::cout << std::format("  RESULT for Hit {}: Winner is Seg {} (Resid {:.4f})\n", hitIdx, bestSegIdx, r0);
        }

        // Check the runners-up (indices 1 to N)
        for (size_t i = 1; i < goodCandidates.size(); ++i) {
            int currSegIdx = goodCandidates[i].segIdx;
            double r_curr  = goodCandidates[i].residual;

            // Calculate ratio relative to the winner
            // Protect against divide-by-zero if perfect fit
            double ratio = (r0 > 1e-9) ? (r_curr / r0) : 999.0;

            if (ratio <= RATIO_CUT_FINAL) {
                // This segment is close enough to the winner (Ambiguous). Keep it.
                segmentsToKeep.insert(currSegIdx);
                if (_debugLevel_fcl) {
                    std::cout << std::format("    -> Seg {} is ambiguous (Ratio {:.2f} <= {}). Keeping hit.\n",
                                             currSegIdx, ratio, RATIO_CUT_FINAL);
                }
            } else {
                // This segment is significantly worse. Drop it.
                // (Note: It is not added to segmentsToKeep)
                if (_debugLevel_fcl) {
                    std::cout << std::format("    -> Seg {} is too poor (Ratio {:.2f} > {}). Marking for removal.\n",
                                             currSegIdx, ratio, RATIO_CUT_FINAL);
                }
            }
        }

        // 2. Execution of removal
        // Iterate over ALL segments that originally claimed this hit (segSet).
        // If a segment is NOT in 'segmentsToKeep', we remove the hit.
        // This handles:
        //   a. Segments that passed Chi2 but failed the Ratio cut.
        //   b. Segments that failed the initial Chi2 cut (never made it to goodCandidates).
        for (int segIdx : segSet) {
            if (segmentsToKeep.find(segIdx) == segmentsToKeep.end()) {

                // Remove hit from this segment
                auto& s = all_ThisIsBestSegment[segIdx];

                s.erase(std::remove_if(s.begin(), s.end(), [&](auto& h){ return h.hitID == hitIdx; }), s.end());

                if (_debugLevel_fcl) {
                     // Optional verbose logging for removal
                     // std::cout << std::format("       [Removed hit {} from Seg {}]\n", hitIdx, segIdx);
                }
            }
        }

        /*if (goodCandidates.empty()) {
            // Remove hit from all segments if none are good fits
            for (int segIdx : segSet) {
                auto& s = all_ThisIsBestSegment[segIdx];
                auto& d = all_ThisIsBestSegment_Diag[segIdx];
                s.erase(std::remove_if(s.begin(), s.end(), [&](auto& h){ return h.hitID == hitIdx; }), s.end());
                d.erase(std::remove_if(d.begin(), d.end(), [&](auto& x){ return x.reference_point == hitIdx; }), d.end());
            }
            continue;
        }

        std::sort(goodCandidates.begin(), goodCandidates.end(), [](auto& a, auto& b){ return a.residual < b.residual; });

        int bestSegIdx = goodCandidates[0].segIdx;
        bool makeExclusive = (goodCandidates.size() == 1) || (goodCandidates[1].residual / goodCandidates[0].residual > RATIO_CUT_FINAL);

        for (int segIdx : segSet) {
            if (makeExclusive && segIdx != bestSegIdx) {
                // Remove from losers
                auto& s = all_ThisIsBestSegment[segIdx];
                auto& d = all_ThisIsBestSegment_Diag[segIdx];
                s.erase(std::remove_if(s.begin(), s.end(), [&](auto& h){ return h.hitID == hitIdx; }), s.end());
                d.erase(std::remove_if(d.begin(), d.end(), [&](auto& x){ return x.reference_point == hitIdx; }), d.end());
            }
        }*/

    }

    if (_debugLevel_fcl) {
        printCurrentSegments("06 FINAL STATE (AFTER MACRO & MICRO CLEANING)", all_ThisIsBestSegment);
    }

} // end step06_removeOverlappingSegments

  void PhiZSeedFinderAlg::removeRedundantSegments(std::vector<std::vector<PhiZHit>>& all_ThisIsBestSegment, double threshold_deltaphi){
    std::cout << "-----------------------------------" << std::endl;
    std::cout << " removeRedundantSegments  " << std::endl;
    std::cout << "-----------------------------------" << std::endl;
/*    // Make a combined index vector
std::vector<size_t> indices(all_ThisIsBestSegment.size());
std::iota(indices.begin(), indices.end(), 0); // 0, 1, 2, ...
// Define a lambda that returns the max z in a segment
auto getMaxZ = [&](const std::vector<PhiZHit>& segment) {
    double maxZ = -1e9;
    for (const auto& hit : segment) {
        if (hit.z > maxZ) maxZ = hit.z;
    }
    return maxZ;
};
// Sort indices based on descending max Z
std::sort(indices.begin(), indices.end(),
          [&](size_t a, size_t b) {
              return getMaxZ(all_ThisIsBestSegment[a]) >
                     getMaxZ(all_ThisIsBestSegment[b]);
          });
// Apply the new order to both vectors
std::vector<std::vector<PhiZHit>> sortedSegments;
std::vector<std::vector<ev5_Segment>> sortedSegmentsDiag;
for (size_t idx : indices) {
    sortedSegments.push_back(all_ThisIsBestSegment[idx]);
    sortedSegmentsDiag.push_back(all_ThisIsBestSegment_Diag[idx]);
}
// Replace originals
all_ThisIsBestSegment.swap(sortedSegments);
all_ThisIsBestSegment_Diag.swap(sortedSegmentsDiag);
*/
    auto iseg = all_ThisIsBestSegment.begin();
    while (iseg != all_ThisIsBestSegment.end()) {
        auto jseg = iseg + 1;
        while (jseg != all_ThisIsBestSegment.end()) {
            auto hcomp = compareSegments(*iseg, *jseg);
            if (hcomp == unique) {
                ++jseg;
            } else if (hcomp == first) {
                jseg = all_ThisIsBestSegment.erase(jseg);
            } else if (hcomp == second) {
                iseg = all_ThisIsBestSegment.erase(iseg);
                break;
            }
        }
        if (jseg == all_ThisIsBestSegment.end()) {
            ++iseg;
        }
    }
    std::cout << " end  " << std::endl;
    std::cout << "-----------------------------------" << std::endl;
}

  PhiZSeedFinderAlg::SegmentComp PhiZSeedFinderAlg::compareSegments(const std::vector<PhiZHit>& seg1, const std::vector<PhiZHit>& seg2) {
    std::cout<<"compareSegments"<<std::endl;
    SegmentComp retval(unique);
    unsigned nh1, nh2, nover;
    // count the StrawHit overlap between the helices
    countHits(seg1, seg2, nh1, nh2, nover);
    std::cout<<"nh1/nh2/nover = "<<nh1<<"/"<<nh2<<"/"<<nover<<std::endl;
    unsigned minh = std::min(nh1, nh2);
    double chih1zphi(0),chih2zphi(0), a, b;
    // Calculate the chi-sq of the segment
    fitPhiZLineFixedError(seg1, chih1zphi, a, b);
    fitPhiZLineFixedError(seg2, chih2zphi, a, b);
    std::cout<<"chih1zphi/chih2zphi = "<<chih1zphi<<"/"<<chih2zphi<<"/"<<std::endl;
    std::cout<<"nover/float(minh) = "<<nover/float(minh)<<nover<<std::endl;
    double _minnover = 10;
    double _minoverfrac = 0.5;
    double _deltanh = 5;
    // overlapping segments: decide which is best
    if(nover >= _minnover && nover/float(minh) > _minoverfrac) {
      //if(h1.caloCluster().isNonnull() && h2.caloCluster().isNull())
        //retval = first;
      // Pick the one with a CaloCluster first
      //else if( h2.caloCluster().isNonnull() && h1.caloCluster().isNull())
        //retval = second;
      // then compare active StrawHit counts and if difference of the StrawHit counts greater than deltanh
      if((nh1 > nh2) && (nh1-nh2) > _deltanh)
        retval = first;
      else if((nh2 > nh1) && (nh2-nh1) > _deltanh)
        retval = second;
      // finally compare chisquared: sum xy and fz
      else if(chih1zphi  < chih2zphi)
        retval = first;
      else
        retval = second;
    }
    // if it is still retval = unqiue
    if(retval == unique && nover/float(minh) > _minoverfrac) {
      if(chih1zphi  < chih2zphi)
        retval = first;
      else
        retval = second;
    }
    std::cout<<"Esto = "<<retval<<std::endl;
    return retval;
  }

void PhiZSeedFinderAlg::countHits(
    const std::vector<PhiZHit>& seg1,
    const std::vector<PhiZHit>& seg2,
    unsigned& nh1,
    unsigned& nh2,
    unsigned& nover){
    nh1 = seg1.size();
    nh2 = seg2.size();
    nover = 0;
    std::unordered_set<int> h1_indices;
    for (const auto& hit : seg1) {
        h1_indices.insert(hit.hitIndice);
    }
    for (const auto& hit : seg2) {
        if (h1_indices.count(hit.hitIndice)) {
            nover++;
        }
    }
  }

//-----------------------------------------------------------------------------
// phi-z line fit of the shared-hit checks (step05, step06) and of compareSegments:
// common phi error 0.1 rad for every hit, phi unwrapped along z (+-pi crossing).
// Returns chi2/ndf, the slope alpha (dphi/dz) and the intercept beta (phi at z = 0).
//-----------------------------------------------------------------------------
void PhiZSeedFinderAlg::fitPhiZLineFixedError(const std::vector<PhiZHit>& segment, double& chi2ndf,
                                              double& alpha, double& beta) const {
    ::LsqSums2 fitter;
    fitter.clear();
    const double Error2 = 0.1 * 0.1;                          // common phi error^2 [rad^2]
    for (const auto& zp : unwrappedZPhi(segment)) fitter.addPoint(zp.first, zp.second, 1.0 / Error2);
    chi2ndf = fitter.chi2Dof();
    alpha   = fitter.dydx();
    beta    = fitter.y0();
}


//-----------------------------------------------------------------------------
// circle clean-up of the merge pair (evaluateMergePair STEP 3) and of the helix fit (fitSegmentHelix):
//   if > 10 hits are used and the circle chi2/ndf > _circleCleanupMaxChi2NDF, remove the hit whose
//   removal lowers the chi2/ndf most, refit the circle (errors recomputed with the previous circle);
//   repeat until chi2/ndf < _circleCleanupMaxChi2NDF, <= 10 hits are left or no removal improves it.
//   _circleFitter holds the weighted fit of the used hits on input and the final circle on output.
//-----------------------------------------------------------------------------
template <class Hit>
int PhiZSeedFinderAlg::cleanupCircleHits(std::vector<Hit>& hits, double& xC, double& yC, double& rC,
                                         const std::string& T) {
  const bool dbg2 = (_debugLevel_fcl > 1);
  int nDropped = 0;
  if (!(_circleFitter.qn() > 10 && _circleFitter.chi2DofCircle() > _circleCleanupMaxChi2NDF)) {
    if (dbg2)
      std::cout << T << " circle clean-up skipped (nPoint=" << _circleFitter.qn()
                << ", chi2/ndf=" << _circleFitter.chi2DofCircle() << ")" << std::endl;
    return 0;
  }
  double chi2ndf = _circleFitter.chi2DofCircle();
  if (dbg2)
    std::cout << T << " circle clean-up starts : chi2/ndf=" << chi2ndf
              << " > " << _circleCleanupMaxChi2NDF << std::endl;
  while (chi2ndf > _circleCleanupMaxChi2NDF) {
    int    bestRemove = -1;
    double bestChi2   = chi2ndf;
    for (size_t i = 0; i < hits.size(); ++i) {
      if (!hits[i].used) continue;
      _circleFitter.clear();
      for (size_t j = 0; j < hits.size(); ++j) {
        if (!hits[j].used || i == j) continue;
        _circleFitter.addPoint(hits[j].x, hits[j].y, 1.0 / hits[j].circleError2);
      }
      if (_circleFitter.chi2DofCircle() < bestChi2) {
        bestChi2   = _circleFitter.chi2DofCircle();
        bestRemove = (int)i;
      }
    }
    if (bestRemove < 0) {
      if (dbg2)
        std::cout << T << " circle clean-up stops : no single hit improves chi2/ndf ("
                  << chi2ndf << ")" << std::endl;
      break;
    }
    hits[bestRemove].used = false;
    ++nDropped;
    if (dbg2)
      std::cout << std::fixed << std::setprecision(3)
                << T << " circle clean-up   drop hit " << hits[bestRemove].hitIndice
                << " (station " << hits[bestRemove].station
                << ") chi2/ndf " << chi2ndf << " -> " << bestChi2 << std::endl;
    _circleFitter.clear();
    for (auto& h : hits) {
      if (!h.used) continue;
      h.circleError2 = computeCircleError2(h.hitIndice, xC, yC, rC);
      _circleFitter.addPoint(h.x, h.y, 1.0 / h.circleError2);
    }
    chi2ndf = _circleFitter.chi2DofCircle();
    xC = _circleFitter.x0();
    yC = _circleFitter.y0();
    rC = _circleFitter.radius();
    if (chi2ndf < _circleCleanupMaxChi2NDF) {
      if (dbg2) std::cout << T << " circle clean-up done : chi2/ndf=" << chi2ndf << std::endl;
      break;
    }
    if (_circleFitter.qn() <= 10) {
      if (dbg2) std::cout << T << " circle clean-up stops : only " << _circleFitter.qn()
                          << " hits left" << std::endl;
      break;
    }
  }
  return nDropped;
}

//-----------------------------------------------------------------------------
// merging of segments (moved from PhiZSeedFinder_module.cc)
//-----------------------------------------------------------------------------
bool PhiZSeedFinderAlg::evaluateMergePair(const std::vector<PhiZHit>& segRef,
                                       const std::vector<PhiZHit>& segTest,
                                       int refIdx, int testIdx,
                                       PhiZMergeCandidate& cand) {

  cand = PhiZMergeCandidate();
  cand.refIdx     = refIdx;
  cand.testIdx    = testIdx;
  cand.nHitRefIn  = (int)segRef.size();
  cand.nHitTestIn = (int)segTest.size();

  const bool dbg  = (_debugLevel_fcl > 0);
  const bool dbg2 = (_debugLevel_fcl > 1);
  const bool dbg3 = (_debugLevel_fcl > 2);

  std::ostringstream tag;
  tag << "[evalPair " << std::setw(2) << refIdx << "-" << std::setw(2) << testIdx << "]";
  const std::string T = tag.str();

  auto reject = [&](const std::string& why) {
    cand.valid        = false;
    cand.rejectReason = why;
    if (dbg) std::cout << T << "  REJECT : " << why << std::endl;
    return false;
  };

  if (dbg2) {
    std::cout << "\n" << T << " ======================================================" << std::endl;
    std::cout << T << " nHit ref = " << segRef.size()
              << " , nHit test = " << segTest.size() << std::endl;
  }

  if (segRef.empty() || segTest.empty())
    return reject("empty segment");

  //---------------------------------------------------------------------------
  // Station / z ranges (context for the later messages)
  //---------------------------------------------------------------------------
  int    stRefMin = 9999, stRefMax = -1, stTstMin = 9999, stTstMax = -1;
  double zRefLo = 1e9, zRefHi = -1e9, zTstLo = 1e9, zTstHi = -1e9;
  for (const auto& h : segRef) {
    stRefMin = std::min(stRefMin, h.station);  stRefMax = std::max(stRefMax, h.station);
    zRefLo   = std::min(zRefLo,   h.z);        zRefHi   = std::max(zRefHi,   h.z);
  }
  for (const auto& h : segTest) {
    stTstMin = std::min(stTstMin, h.station);  stTstMax = std::max(stTstMax, h.station);
    zTstLo   = std::min(zTstLo,   h.z);        zTstHi   = std::max(zTstHi,   h.z);
  }
  if (dbg2) {
    std::cout << std::fixed << std::setprecision(1)
              << T << " ref  : station [" << stRefMin << "," << stRefMax << "]"
              << "  z [" << zRefLo << "," << zRefHi << "]" << std::endl;
    std::cout << T << " test : station [" << stTstMin << "," << stTstMax << "]"
              << "  z [" << zTstLo << "," << zTstHi << "]" << std::endl;
  }

  //===========================================================================
  // STEP 1 : VETO-0 - station overlap
  //          Two segments sharing a station cannot come from the same track.
  //===========================================================================
  {
    std::vector<int> shared;
    for (const auto& hR : segRef)
      for (const auto& hT : segTest)
        if (hR.station == hT.station &&
            std::find(shared.begin(), shared.end(), hR.station) == shared.end())
          shared.push_back(hR.station);

    if (!shared.empty()) {
      std::ostringstream m;
      m << "VETO-0 station overlap, n=" << shared.size() << " station(s) {";
      for (size_t k = 0; k < shared.size(); ++k) m << (k ? "," : "") << shared[k];
      m << "}";
      return reject(m.str());
    }
    if (dbg2) std::cout << T << " STEP1 VETO-0 station overlap : PASS" << std::endl;
  }

  // Local copies: everything below operates on temporaries only.
  std::vector<PhiZHit> locRef  = segRef;
  std::vector<PhiZHit> locTest = segTest;

  for (auto& h : locRef ) { h.used = true; h.nturn = 0; }
  for (auto& h : locTest) { h.used = true; h.nturn = 0; }

  //===========================================================================
  // STEP 2 : circle fit of both segments together
  //          (flat weights first, then proper weights)
  //===========================================================================
  _circleFitter.clear();
  for (const auto& h : locRef ) _circleFitter.addPoint(h.x, h.y, 0.1);
  for (const auto& h : locTest) _circleFitter.addPoint(h.x, h.y, 0.1);
  double xC = _circleFitter.x0();
  double yC = _circleFitter.y0();
  double rC = _circleFitter.radius();

  if (dbg2)
    std::cout << std::fixed << std::setprecision(3)
              << T << " STEP2 circle (flat weights)   : xC=" << xC << " yC=" << yC
              << " rC=" << rC << " chi2/ndf=" << _circleFitter.chi2DofCircle() << std::endl;

  std::vector<PhiZHit> allHits;
  allHits.insert(allHits.end(), locRef.begin(),  locRef.end());
  allHits.insert(allHits.end(), locTest.begin(), locTest.end());

  _circleFitter.clear();
  for (auto& h : allHits) {
    h.circleError2 = computeCircleError2(h.hitIndice, xC, yC, rC);
    _circleFitter.addPoint(h.x, h.y, 1.0 / h.circleError2);
  }
  xC = _circleFitter.x0();
  yC = _circleFitter.y0();
  rC = _circleFitter.radius();

  if (dbg2)
    std::cout << std::fixed << std::setprecision(3)
              << T << " STEP2 circle (proper weights) : xC=" << xC << " yC=" << yC
              << " rC=" << rC << " chi2/ndf=" << _circleFitter.chi2DofCircle()
              << " nPoint=" << _circleFitter.qn() << std::endl;

  //===========================================================================
  // STEP 3 : clean-up - drop hits one at a time while the circle chi2/ndf
  //          keeps improving (cleanupCircleHits, shared with the helix fit)
  //===========================================================================
  const int nDropped = cleanupCircleHits(allHits, xC, yC, rC, T);

  const int nUsed = (int)_circleFitter.qn();
  cand.nDropped   = nDropped;
  if (nUsed < 5) {
    std::ostringstream m;
    m << "too few hits survive the circle clean-up (" << nUsed << " < 5, dropped " << nDropped << ")";
    return reject(m.str());
  }

  //===========================================================================
  // STEP 4 : final circle parameters, then recompute helixPhi about the
  //          common circle centre
  //===========================================================================
  cand.xC = xC;  cand.yC = yC;  cand.rC = rC;
  cand.ndf_circle     = std::max(1.0, (double)(nUsed - 3));
  cand.chi2ndf_circle = _circleFitter.chi2DofCircle();
  cand.chi2_circle    = cand.chi2ndf_circle * cand.ndf_circle;
  cand.fDropped       = (double)nDropped / (double)allHits.size();

  if (dbg2)
    std::cout << std::fixed << std::setprecision(3)
              << T << " STEP4 circle result : nUsed=" << nUsed << " nDropped=" << nDropped
              << " chi2/ndf_circle=" << cand.chi2ndf_circle
              << " R=" << rC << std::endl;

  // Remove the dropped hits from the local segments.
  auto pruneSegment = [&](std::vector<PhiZHit>& seg) {
    auto itS = seg.begin();
    while (itS != seg.end()) {
      bool drop = false;
      for (const auto& h : allHits)
        if (!h.used && h.hitIndice == itS->hitIndice) { drop = true; break; }
      if (drop) itS = seg.erase(itS);
      else      ++itS;
    }
  };
  pruneSegment(locRef );
  pruneSegment(locTest);

  cand.nHitRef  = (int)locRef.size();
  cand.nHitTest = (int)locTest.size();

  if (locRef.size() < 2 || locTest.size() < 2) {
    std::ostringstream m;
    m << "segment shrank below 2 hits after clean-up (ref=" << locRef.size()
      << ", test=" << locTest.size() << ")";
    return reject(m.str());
  }

  auto recomputeHelixPhi = [&](std::vector<PhiZHit>& seg) {
    for (auto& h : seg) {
      double hPhi = 0.0, hPhiErr2 = 0.0;
      computeHelixPhi(h.hitIndice, xC, yC, hPhi, hPhiErr2);
      h.helixPhi       = hPhi;
      h.helixPhiError2 = hPhiErr2;
    }
  };
  recomputeHelixPhi(locRef);
  recomputeHelixPhi(locTest);

  if (dbg2)
    std::cout << std::fixed << std::setprecision(4)
              << T << " STEP4 helixPhi recomputed about (" << xC << "," << yC << ")"
              << std::endl;

  //===========================================================================
  // STEP 5 : fit dphi/dz separately for ref and test
  //          fitSegmentLineWithTurns reads _data->segmentHits by index, so a
  //          scratch container is swapped in and restored afterwards.
  //===========================================================================
  std::vector<std::vector<PhiZHit>> saved_segmentHits = _data->segmentHits;

  auto sortByZ = [](std::vector<PhiZHit>& v) {
    std::sort(v.begin(), v.end(),
              [](const PhiZHit& a, const PhiZHit& b) { return a.z < b.z; });
  };
  sortByZ(locRef);
  sortByZ(locTest);

  _data->segmentHits.clear();
  _data->segmentHits.push_back(locRef);    // index 0
  _data->segmentHits.push_back(locTest);   // index 1

  double aR = 0, aRe = 0, bR = 0, bRe = 0, cR = 0;
  double aT = 0, aTe = 0, bT = 0, bTe = 0, cT = 0;
  fitSegmentLineWithTurns(0, aR, aRe, bR, bRe, cR);
  fitSegmentLineWithTurns(1, aT, aTe, bT, bTe, cT);

  cand.alphaRef  = aR;  cand.alphaRefErr  = aRe;  cand.chi2ndfRef  = cR;
  cand.alphaTest = aT;  cand.alphaTestErr = aTe;  cand.chi2ndfTest = cT;

  if (dbg2) {
    std::cout << std::scientific << std::setprecision(4)
              << T << " STEP5 ref  fit : alpha=" << aR << " +- " << aRe
              << "  beta=" << bR << " +- " << bRe
              << std::fixed << std::setprecision(3)
              << "  chi2/ndf=" << cR << std::endl;
    std::cout << std::scientific << std::setprecision(4)
              << T << " STEP5 test fit : alpha=" << aT << " +- " << aTe
              << "  beta=" << bT << " +- " << bTe
              << std::fixed << std::setprecision(3)
              << "  chi2/ndf=" << cT << std::endl;
  }

  //===========================================================================
  // STEP 6 : VETO-1 - are the two slopes compatible?
  //===========================================================================
  const double alpha_sigma = 0.0003199;                 // empirical value
  double alpha_diff = (aR * aT > 0) ? std::fabs(aR - aT)
                                    : std::fabs(aR) + std::fabs(aT);
  double combErrA = std::sqrt(aRe * aRe + aTe * aTe);
  if (combErrA < 1e-12) combErrA = 1e-12;
  double thrA = std::max(alpha_sigma * _mergeMaxZalpha, _mergeMaxZalpha * combErrA);
  cand.Zalpha    = alpha_diff / combErrA;
  cand.alphaDiff = alpha_diff;
  cand.alphaThr  = thrA;
  bool okAlpha   = (alpha_diff <= thrA);
  cand.okAlpha   = okAlpha;

  if (dbg2)
    std::cout << std::scientific << std::setprecision(4)
              << T << " STEP6 VETO-1 slope : |dAlpha|=" << alpha_diff
              << " thr=" << thrA
              << " (sigma-term=" << alpha_sigma * _mergeMaxZalpha
              << " , err-term=" << _mergeMaxZalpha * combErrA << ")"
              << std::fixed << std::setprecision(2)
              << "  pull=" << cand.Zalpha
              << "  -> " << (okAlpha ? "PASS" : "FAIL")
              << (aR * aT > 0 ? "" : "  [opposite sign slopes]") << std::endl;

  if (!okAlpha) {
    _data->segmentHits = saved_segmentHits;
    std::ostringstream m;
    m << "VETO-1 slope mismatch: |dAlpha|=" << std::scientific << std::setprecision(3)
      << alpha_diff << " > " << thrA << ", pull=" << std::fixed << std::setprecision(2)
      << cand.Zalpha;
    return reject(m.str());
  }

  //===========================================================================
  // STEP 7 : VETO-2 - extrapolate the ref line to the centre of the test
  //          segment and check that the test segment, shifted as a whole by
  //          n*2pi, lands on that line within the combined error.
  //
  //          zTest is the hit-density-weighted centre of the test segment, so
  //          the comparison is made where the test segment is best determined
  //          and the extrapolation from ref is shortest.
  //          Both sides are evaluated from their own line fits rather than
  //          from a single hit, so hit-level noise does not drive the test.
  //===========================================================================
  double zTest = 0.0;
  for (const auto& h : locTest) zTest += h.z;
  zTest /= (double)locTest.size();

  const double phiPred   = aR * zTest + bR;   // ref line extrapolated to zTest
  const double phiObsRaw = aT * zTest + bT;   // test line evaluated at zTest

  // Rigid n*2pi shift of the whole test segment onto the extended ref line.
  const int    nShift  = (int)std::round((phiPred - phiObsRaw) / (2.0 * M_PI));
  const double phiObs  = phiObsRaw + nShift * 2.0 * M_PI;
  const double dPhi    = phiPred - phiObs;

  const double errPred  = std::sqrt(zTest * zTest * aRe * aRe + bRe * bRe);
  const double errObs   = std::sqrt(zTest * zTest * aTe * aTe + bTe * bTe);
  double combErrP = std::sqrt(errPred * errPred + errObs * errObs);
  if (combErrP < 1e-12) combErrP = 1e-12;
  const double thrP = std::max(0.4, _mergeMaxZphi * combErrP);

  cand.Zphi            = std::fabs(dPhi) / combErrP;
  cand.dPhi            = dPhi;
  cand.dPhiThr         = thrP;
  bool okPhi           = (std::fabs(dPhi) <= thrP);
  cand.okPhi           = okPhi;
  cand.deltaCorrection = nShift;

  if (dbg2) {
    std::cout << std::fixed << std::setprecision(4)
              << T << " STEP7 VETO-2 phase : zTest=" << std::setprecision(1) << zTest
              << std::setprecision(4)
              << "  phiPred=" << phiPred << " (+-" << errPred << ")"
              << "  phiObsRaw=" << phiObsRaw << " (+-" << errObs << ")"
              << "  n=" << nShift << std::endl;
    std::cout << std::fixed << std::setprecision(4)
              << T << "                     phiObs(shifted)=" << phiObs
              << "  dPhi=" << dPhi
              << " thr=" << thrP
              << " (floor=0.4 , err-term=" << _mergeMaxZphi * combErrP << ")"
              << std::setprecision(2) << "  pull=" << cand.Zphi
              << "  -> " << (okPhi ? "PASS" : "FAIL") << std::endl;
  }

  if (!okPhi) {
    _data->segmentHits = saved_segmentHits;
    std::ostringstream m;
    m << "VETO-2 phase mismatch: |dPhi|=" << std::fixed << std::setprecision(4)
      << std::fabs(dPhi) << " > " << thrP << ", pull=" << std::setprecision(2)
      << cand.Zphi << ", n=" << nShift;
    return reject(m.str());
  }

  //===========================================================================
  // STEP 8 : the pair IS mergeable. Build the merged segment and produce the
  //          numbers used to rank this candidate against the other mergeable
  //          pairs. Ranking order:
  //            primary   - chi2/ndf of the merged phi-z fit after the n*2pi
  //                        shift (smaller is better)
  //            secondary - chi2/ndf of the circle fit, used only when the
  //                        primary values are effectively equal
  //          No cut is applied here; this stage only scores.
  //===========================================================================
  std::vector<PhiZHit> merged;
  merged.reserve(locRef.size() + locTest.size());
  for (auto h : locRef ) { h.nturn = 0;      merged.push_back(h); }
  for (auto h : locTest) { h.nturn = nShift; merged.push_back(h); }
  sortByZ(merged);                        // most upstream hit becomes the reference

  _data->segmentHits.clear();
  _data->segmentHits.push_back(merged);         // index 0
  double aM = 0, aMe = 0, bM = 0, bMe = 0, cM = 0;
  fitSegmentLineWithTurns(0, aM, aMe, bM, bMe, cM);

  _data->segmentHits = saved_segmentHits;       // restore the member

  cand.alpha        = aM;  cand.alphaError = aMe;
  cand.beta         = bM;  cand.betaError  = bMe;
  cand.ndf_phiz     = std::max(1.0, (double)merged.size() - 2.0);
  cand.chi2ndf_phiz = cM;
  cand.chi2_phiz    = cM * cand.ndf_phiz;

  if (dbg2)
    std::cout << std::scientific << std::setprecision(4)
              << T << " STEP8 merged fit : alpha=" << aM << " +- " << aMe
              << "  beta=" << bM << " +- " << bMe
              << std::fixed << std::setprecision(3)
              << "  chi2/ndf=" << cM << " (nHit=" << merged.size() << ")" << std::endl;

  if (dbg3) {
    std::cout << T << " STEP8 merged hits :" << std::endl;
    std::cout << T << "   idx  station        z     helixPhi   nturn    resid" << std::endl;
    for (const auto& h : merged) {
      const double phiFit = aM * h.z + bM;
      const double resid  = (h.helixPhi + 2 * M_PI * h.nturn) - phiFit;
      std::cout << std::fixed
                << T << "  " << std::setw(5) << h.hitIndice
                << std::setw(9)  << h.station
                << std::setw(10) << std::setprecision(1) << h.z
                << std::setw(12) << std::setprecision(4) << h.helixPhi
                << std::setw(8)  << h.nturn
                << std::setw(10) << std::setprecision(4) << resid << std::endl;
    }
  }

  if (mergeChi2Limit > 0.0 &&
      (!(cand.chi2ndf_phiz <= mergeChi2Limit) || !(cand.chi2ndf_circle <= mergeChi2Limit))) {
    return reject("merged segment exceeds chi-square limit");
  }
  cand.okFit = true;
  cand.valid = true;

  cand.mergedHits = merged;

  if (dbg)
    std::cout << std::fixed << std::setprecision(4)
              << T << "  ACCEPT : chi2/ndf_phiz=" << cand.chi2ndf_phiz
              << " (primary)  chi2/ndf_circle=" << cand.chi2ndf_circle
              << " (secondary)  Zalpha=" << std::setprecision(2) << cand.Zalpha
              << " Zphi=" << cand.Zphi
              << " n=" << cand.deltaCorrection
              << " nHit=" << cand.mergedHits.size() << std::endl;

  return true;
}

void PhiZSeedFinderAlg::mergeSegmentsAll(std::vector<std::vector<PhiZHit>>& all_ThisIsBestSegment,
                                      double thre_residual) {

  (void)thre_residual;   // kept for signature compatibility, not used any more

  const bool dbg  = 1;

  std::cout << "\n############################################################" << std::endl;
  std::cout << "# mergeSegmentsAll (best-pair version)  : start with "
            << all_ThisIsBestSegment.size() << " segment(s)" << std::endl;
  std::cout << "############################################################" << std::endl;

  // Initialisation: stamp the original segment number on every hit, since
  // fitSegmentLineWithTurns groups hits by segmentIndex.
  for (size_t s = 0; s < all_ThisIsBestSegment.size(); ++s) {
    for (auto& h : all_ThisIsBestSegment[s]) {
      h.nturn        = 0;
      h.segmentIndex = (int)s;
      h.used         = true;
    }
  }

  if (dbg) {
    std::cout << "# input segments:" << std::endl;
    for (size_t s = 0; s < all_ThisIsBestSegment.size(); ++s) {
      int    stLo = 9999, stHi = -1;
      double zLo = 1e9, zHi = -1e9;
      for (const auto& h : all_ThisIsBestSegment[s]) {
        stLo = std::min(stLo, h.station);  stHi = std::max(stHi, h.station);
        zLo  = std::min(zLo,  h.z);        zHi  = std::max(zHi,  h.z);
      }
      std::cout << std::fixed << std::setprecision(1)
                << "#   seg " << std::setw(2) << s
                << " : nHit=" << std::setw(3) << all_ThisIsBestSegment[s].size()
                << "  station [" << stLo << "," << stHi << "]"
                << "  z [" << zLo << "," << zHi << "]" << std::endl;
    }
  }

  _data->segmentHits = all_ThisIsBestSegment;

  if (all_ThisIsBestSegment.size() < 2) {
    std::cout << "# only one segment, nothing to merge" << std::endl;
    std::cout << "Final #segments = " << all_ThisIsBestSegment.size() << std::endl;
    return;
  }

  int pass       = 0;
  int nMergeDone = 0;

  while (all_ThisIsBestSegment.size() >= 2) {

    ++pass;
    const int nSeg  = (int)all_ThisIsBestSegment.size();
    const int nPair = nSeg * (nSeg - 1) / 2;
    std::cout << "\n=========== merge pass " << pass
              << " : " << nSeg << " segment(s), " << nPair << " pair(s) to test"
              << " ===========" << std::endl;

    //-------------------------------------------------------------------------
    // PHASE A : evaluate every pair (nothing is modified at this point)
    //-------------------------------------------------------------------------
    std::vector<PhiZMergeCandidate> evaluated;   // every pair, accepted or not
    evaluated.reserve(nPair);

    for (size_t i = 0; i + 1 < all_ThisIsBestSegment.size(); ++i) {
      for (size_t j = i + 1; j < all_ThisIsBestSegment.size(); ++j) {
        PhiZMergeCandidate cand;
        evaluateMergePair(all_ThisIsBestSegment[i],
                          all_ThisIsBestSegment[j],
                          (int)i, (int)j, cand);
        evaluated.push_back(cand);
      }
    }

    //-------------------------------------------------------------------------
    // Summary table of the whole pass: one line per pair, accepted or rejected
    //-------------------------------------------------------------------------
    int nAccept = 0;
    for (const auto& c : evaluated) if (c.valid) ++nAccept;

    std::cout << "--- pass " << pass << " summary : "
              << nAccept << " accepted / " << evaluated.size() << " pairs ---" << std::endl;
    std::cout << "  pair    nHit(r,t)  drop  chi2/ndf_phiz  chi2/ndf_cir   Zalpha    Zphi   n   verdict"
              << std::endl;
    for (const auto& c : evaluated) {
      std::cout << std::fixed
                << "  " << std::setw(2) << c.refIdx << "-" << std::setw(2) << c.testIdx
                << "   (" << std::setw(3) << c.nHitRefIn << "," << std::setw(3) << c.nHitTestIn << ")"
                << std::setw(6) << c.nDropped;
      if (c.valid) {
        std::cout << std::setprecision(3)
                  << std::setw(15) << c.chi2ndf_phiz
                  << std::setw(14) << c.chi2ndf_circle
                  << std::setprecision(2)
                  << std::setw(9)  << c.Zalpha
                  << std::setw(8)  << c.Zphi
                  << std::setw(4)  << c.deltaCorrection;
      } else {
        std::cout << std::setw(15) << "-" << std::setw(14) << "-"
                  << std::setw(9)  << "-" << std::setw(8) << "-" << std::setw(4) << "-";
      }
      std::cout << "   " << (c.valid ? std::string("ACCEPT") : ("REJECT: " + c.rejectReason))
                << std::endl;
    }

    //-------------------------------------------------------------------------
    // PHASE B : pick the single most consistent pair
    //-------------------------------------------------------------------------
    std::vector<PhiZMergeCandidate> candidates;
    for (const auto& c : evaluated) if (c.valid) candidates.push_back(c);

    if (candidates.empty()) {
      std::cout << "[mergeSegmentsAll] no mergeable pair left in pass " << pass
                << " -> stop" << std::endl;
      break;
    }

    // Ranking: the merged phi-z chi2/ndf after the n*2pi shift decides.
    // The circle chi2/ndf is consulted only when the phi-z values are
    // effectively equal, so it acts purely as a tie-breaker.
    const double kChi2TieEpsilon = 1.0e-3;
    std::sort(candidates.begin(), candidates.end(),
              [kChi2TieEpsilon](const PhiZMergeCandidate& a, const PhiZMergeCandidate& b) {
                if (std::fabs(a.chi2ndf_phiz - b.chi2ndf_phiz) > kChi2TieEpsilon)
                  return a.chi2ndf_phiz < b.chi2ndf_phiz;
                return a.chi2ndf_circle < b.chi2ndf_circle;
              });

    std::cout << "--- accepted candidates ranked (primary: chi2/ndf_phiz, tie-break: chi2/ndf_circle)"
              << " (pass " << pass << ") ---" << std::endl;
    for (size_t k = 0; k < candidates.size(); ++k) {
      const auto& c = candidates[k];
      std::cout << std::fixed << std::setprecision(4)
                << "  #" << k << " (" << c.refIdx << "," << c.testIdx << ")"
                << " chi2ndf_phiz=" << std::setw(9) << c.chi2ndf_phiz
                << " chi2ndf_cir="  << std::setw(9) << c.chi2ndf_circle
                << " | Zalpha=" << std::setprecision(2) << std::setw(6) << c.Zalpha
                << " Zphi="     << std::setw(6) << c.Zphi
                << " n="        << std::setw(3) << c.deltaCorrection
                << " nHitMerged=" << std::setw(4) << c.mergedHits.size()
                << (k == 0 ? "   <== WINNER" : "")
                << std::endl;
    }

    const PhiZMergeCandidate& best = candidates.front();

    if (candidates.size() > 1) {
      const auto& second = candidates[1];
      std::cout << std::fixed << std::setprecision(4)
                << "  margin over runner-up (" << second.refIdx << "," << second.testIdx << ") : "
                << "d(chi2/ndf_phiz)=" << (second.chi2ndf_phiz - best.chi2ndf_phiz)
                << "  d(chi2/ndf_circle)=" << (second.chi2ndf_circle - best.chi2ndf_circle)
                << std::endl;
    }

    //-------------------------------------------------------------------------
    // PHASE C : commit only the winning pair
    //-------------------------------------------------------------------------
    std::cout << "  --> MERGE segment " << best.testIdx << " into " << best.refIdx
              << " : nHit " << best.nHitRefIn << " + " << best.nHitTestIn
              << " - " << best.nDropped << " dropped = " << best.mergedHits.size()
              << std::fixed << std::setprecision(4)
              << " , chi2/ndf_phiz=" << best.chi2ndf_phiz
              << " , chi2/ndf_circle=" << best.chi2ndf_circle
              << " , n=" << best.deltaCorrection
              << std::scientific << std::setprecision(4)
              << " , alpha=" << best.alpha << " +- " << best.alphaError
              << std::fixed << std::setprecision(2)
              << " , R=" << best.rC << std::endl;

    all_ThisIsBestSegment[best.refIdx]      = best.mergedHits;   // helixPhi/nturn already updated

    all_ThisIsBestSegment.erase     (all_ThisIsBestSegment.begin()      + best.testIdx);
    ++nMergeDone;
    recordStep("merge", -1, pass, all_ThisIsBestSegment);   // display only

    // Keep everything ordered in increasing z
    for (auto& seg : all_ThisIsBestSegment)
      std::sort(seg.begin(), seg.end(),
                [](const PhiZHit& a, const PhiZHit& b) { return a.z < b.z; });

    _data->segmentHits = all_ThisIsBestSegment;

    if (dbg) {
      std::cout << "  segments after pass " << pass << ":" << std::endl;
      for (size_t s = 0; s < all_ThisIsBestSegment.size(); ++s) {
        int    stLo = 9999, stHi = -1;
        double zLo = 1e9, zHi = -1e9;
        for (const auto& h : all_ThisIsBestSegment[s]) {
          stLo = std::min(stLo, h.station);  stHi = std::max(stHi, h.station);
          zLo  = std::min(zLo,  h.z);        zHi  = std::max(zHi,  h.z);
        }
        std::cout << std::fixed << std::setprecision(1)
                  << "    seg " << std::setw(2) << s
                  << " : nHit=" << std::setw(3) << all_ThisIsBestSegment[s].size()
                  << "  station [" << stLo << "," << stHi << "]"
                  << "  z [" << zLo << "," << zHi << "]" << std::endl;
      }
    }

    // Next pass: re-evaluate all pairs with one fewer segment
  }

  _data->segmentHits = all_ThisIsBestSegment;

  std::cout << "\n############################################################" << std::endl;
  std::cout << "# mergeSegmentsAll done : " << nMergeDone << " merge(s) in "
            << pass << " pass(es)" << std::endl;
  std::cout << "Final #segments = " << all_ThisIsBestSegment.size() << std::endl;
  std::cout << "############################################################" << std::endl;
}

void PhiZSeedFinderAlg::fitSegmentLineWithTurns(int index, double& alpha, double& alphaError,
                                        double& beta, double& betaError, double& chindf) {

  const bool dbg  = (_debugLevel_fcl > 0);
  const bool dbg2 = (_debugLevel_fcl > 1);
  const bool dbg3 = (_debugLevel_fcl > 2);

  const std::string T = "[fitSegmentLineWithTurns idx=" + std::to_string(index) + "]";

  auto& hits = _data->segmentHits.at(index);

  // --- tunable thresholds ---
  const int kMinStationGapForTrustedFit  = 2;   // |hit.station - Reference_station|
  const int kMinHitsForTrustedPrediction = 4;   // minimum points already in the fitter
  const int kMaxTurnSearch               = 6;   // range of N_S offsets scanned

  alpha = alphaError = beta = betaError = chindf = 0.0;
  if (hits.empty()) {
    if (dbg) std::cout << T << " empty segment, nothing to fit" << std::endl;
    return;
  }

  //---------------------------------------------------------------------------
  // Order hits by z without disturbing the caller's array: work on indices.
  //---------------------------------------------------------------------------
  std::vector<size_t> order(hits.size());
  for (size_t k = 0; k < hits.size(); ++k) order[k] = k;
  std::sort(order.begin(), order.end(),
            [&hits](size_t a, size_t b) { return hits[a].z < hits[b].z; });

  const size_t Reference_HitIndex     = order.front();   // smallest z overall
  const int    Reference_segmentIndex = hits.at(Reference_HitIndex).segmentIndex;
  const int    Reference_station      = hits.at(Reference_HitIndex).station;
  const double Reference_Phi          = hits.at(Reference_HitIndex).helixPhi;
  const double Reference_z            = hits.at(Reference_HitIndex).z;

  //---------------------------------------------------------------------------
  // Group hits by segmentIndex (each group z-ordered); visit groups by min z.
  //---------------------------------------------------------------------------
  std::map<int, std::vector<size_t>> hitsBySegment;
  for (size_t p : order) hitsBySegment[hits[p].segmentIndex].push_back(p);

  std::vector<int> segmentOrder;
  for (const auto& kv : hitsBySegment) segmentOrder.push_back(kv.first);
  std::sort(segmentOrder.begin(), segmentOrder.end(),
            [&](int a, int b) {
              return hits[hitsBySegment[a].front()].z < hits[hitsBySegment[b].front()].z;
            });

  if (dbg) {
    std::cout << "\n" << T << " ---------------------------------------------" << std::endl;
    std::cout << T << " nHit = " << hits.size()
              << " , nSegment = " << segmentOrder.size() << std::endl;
    std::cout << std::fixed << std::setprecision(4)
              << T << " reference hit (smallest z) : arrayIdx=" << Reference_HitIndex
              << "  hitIndice=" << hits.at(Reference_HitIndex).hitIndice
              << "  segmentIndex=" << Reference_segmentIndex
              << "  station=" << Reference_station
              << "  z=" << std::setprecision(1) << Reference_z
              << "  helixPhi=" << std::setprecision(4) << Reference_Phi << std::endl;
    std::cout << T << " trust thresholds : station gap >= " << kMinStationGapForTrustedFit
              << "  AND  fitter points >= " << kMinHitsForTrustedPrediction << std::endl;
    for (int s : segmentOrder) {
      const auto& g = hitsBySegment[s];
      std::cout << std::fixed << std::setprecision(1)
                << T << "   segmentIndex=" << s
                << "  nHit=" << g.size()
                << "  z [" << hits[g.front()].z << "," << hits[g.back()].z << "]"
                << "  station [" << hits[g.front()].station << "," << hits[g.back()].station << "]"
                << (s == Reference_segmentIndex ? "   <== reference segment" : "")
                << std::endl;
    }
  }

  ::LsqSums2 _lineFitter;
  _lineFitter.clear();

  std::vector<std::tuple<int,double,double,int>> fitted;   // (hitIndice, z, phi, n)

  // Add one hit with turn number n; also records it for the debug dump.
  auto addHit = [&](size_t arrayIdx, int n, const char* branch) {
    auto& h = hits.at(arrayIdx);
    const double phi = h.helixPhi + n * 2.0 * M_PI;
    _lineFitter.addPoint(h.z, phi, 1.0 / h.helixPhiError2);
    h.nturn   = n;      // diagnostic only; not relied on downstream
    h.phiDiag = phi;    // diagnostic only; the phi actually fitted
    fitted.emplace_back(h.hitIndice, h.z, phi, n);
    if (dbg2)
      std::cout << std::fixed << std::setprecision(4)
                << T << "    ADD hitIndice=" << std::setw(4) << h.hitIndice
                << "  station=" << std::setw(2) << h.station
                << "  z=" << std::setw(9) << std::setprecision(1) << h.z
                << "  helixPhi=" << std::setw(8) << std::setprecision(4) << h.helixPhi
                << "  n=" << std::setw(3) << n
                << "  phi=" << std::setw(9) << phi
                << "  [" << branch << "]"
                << "  qn_after=" << _lineFitter.qn() << std::endl;
  };

  // m_i for one hit: winding relative to the segment's own first hit, using
  // only the slope. Independent of N_S and of the intercept.
  auto intraSegmentWinding = [&](size_t arrayIdx, size_t firstIdx, double slope) {
    const auto& h  = hits.at(arrayIdx);
    const auto& h0 = hits.at(firstIdx);
    const double dPhiExpected = slope * (h.z - h0.z);
    const double dPhiObserved = h.helixPhi - h0.helixPhi;
    return (int)std::round((dPhiExpected - dPhiObserved) / (2.0 * M_PI));
  };

  const std::vector<size_t>& refGroup = hitsBySegment[Reference_segmentIndex];

  //---------------------------------------------------------------------------
  // PHASE 1 : seed the fit from the reference segment
  //---------------------------------------------------------------------------
  if (dbg) std::cout << T << " --- PHASE 1 : seed (reference segment "
                     << Reference_segmentIndex << ") ---" << std::endl;

  addHit(Reference_HitIndex, 0, "PHASE1 reference hit");

  bool trustReached = false;
  for (size_t k = 0; k < refGroup.size(); ++k) {
    const size_t p = refGroup[k];
    if (p == Reference_HitIndex) continue;

    const auto& h = hits.at(p);
    const int  stationGap = std::abs(h.station - Reference_station);
    const bool stationOK  = (stationGap >= kMinStationGapForTrustedFit);
    const bool countOK    = (_lineFitter.qn() >= kMinHitsForTrustedPrediction);

    if (stationOK && countOK) {
      trustReached = true;
      if (dbg)
        std::cout << std::scientific << std::setprecision(4)
                  << T << "   trust reached at hitIndice=" << h.hitIndice
                  << " (stationGap=" << stationGap << ", qn=" << _lineFitter.qn() << ")"
                  << "  seed slope=" << _lineFitter.dydx()
                  << std::fixed << std::endl;
      break;
    }

    // Short lever arm: the trajectory cannot have turned by more than pi here,
    // so a plain [-pi,pi] wrap against the reference phi is sufficient.
    const double deltaPhi = h.helixPhi - Reference_Phi;
    int n = 0;
    if (deltaPhi >  M_PI) n = -1;
    if (deltaPhi < -M_PI) n = +1;
    addHit(p, n, "PHASE1 seed wrap");
  }

  //---------------------------------------------------------------------------
  // PHASE 2 : reference segment, proper m_i for every hit (N_S = 0)
  //---------------------------------------------------------------------------
  if (trustReached) {

    const double alphaSeed = _lineFitter.dydx();

    if (dbg)
      std::cout << std::scientific << std::setprecision(4)
                << T << " --- PHASE 2 : reference segment m_i with alphaSeed="
                << alphaSeed << std::fixed << " ---" << std::endl;

    // Rebuild the fit from scratch so that seed hits wrapped by the naive rule
    // are corrected too.
    _lineFitter.clear();
    fitted.clear();

    for (size_t p : refGroup) {
      const int m = intraSegmentWinding(p, Reference_HitIndex, alphaSeed);
      addHit(p, m, "PHASE2 m_i (N_S=0)");
    }

    if (dbg)
      std::cout << std::scientific << std::setprecision(4)
                << T << "   after PHASE 2 : alpha=" << _lineFitter.dydx()
                << " beta=" << _lineFitter.y0()
                << std::fixed << std::setprecision(3)
                << " chi2/ndf=" << _lineFitter.chi2Dof()
                << " (qn=" << _lineFitter.qn() << ")" << std::endl;

  } else if (dbg) {
    std::cout << T << " --- PHASE 2 skipped : trust never reached, keeping seed wraps"
              << " (qn=" << _lineFitter.qn() << ") ---" << std::endl;
  }

  //---------------------------------------------------------------------------
  // PHASE 3 : remaining segments, m_i then a single N_S each
  //---------------------------------------------------------------------------
  for (int segIdx : segmentOrder) {
    if (segIdx == Reference_segmentIndex) continue;

    const std::vector<size_t>& group = hitsBySegment[segIdx];

    if (dbg) std::cout << T << " --- PHASE 3 : segment " << segIdx
                       << " (" << group.size() << " hits) ---" << std::endl;

    if (_lineFitter.qn() < 2) {
      if (dbg) std::cout << T << "   no usable line (qn=" << _lineFitter.qn()
                         << "), keeping stored nturn" << std::endl;
      for (size_t p : group) addHit(p, hits.at(p).nturn, "PHASE3 fallback");
      continue;
    }

    const double lineSlope     = _lineFitter.dydx();
    const double lineIntercept = _lineFitter.y0();
    const size_t firstIdx      = group.front();     // smallest z in this segment

    // --- step A: m_i inside this segment, from the slope only ---
    std::map<size_t,int> m;
    for (size_t p : group) m[p] = intraSegmentWinding(p, firstIdx, lineSlope);

    if (dbg2) {
      std::cout << std::fixed << std::setprecision(4)
                << T << "   line: slope=" << lineSlope << " intercept=" << lineIntercept
                << std::endl;
      std::cout << T << "   intra-segment winding m_i:" << std::endl;
      std::cout << T << "     hitIndice  station        z   helixPhi   m_i" << std::endl;
      for (size_t p : group) {
        const auto& h = hits.at(p);
        std::cout << std::fixed
                  << T << "     " << std::setw(9) << h.hitIndice
                  << std::setw(9)  << h.station
                  << std::setw(10) << std::setprecision(1) << h.z
                  << std::setw(11) << std::setprecision(4) << h.helixPhi
                  << std::setw(6)  << m[p] << std::endl;
      }
    }

    // --- step B: one common offset N_S for the whole segment ---
    int    bestN    = 0;
    double bestCost = std::numeric_limits<double>::max();

    for (int N = -kMaxTurnSearch; N <= kMaxTurnSearch; ++N) {
      double cost = 0.0;
      for (size_t p : group) {
        const auto& h = hits.at(p);
        const double phi   = h.helixPhi + (m[p] + N) * 2.0 * M_PI;
        const double resid = phi - (lineSlope * h.z + lineIntercept);
        cost += (1.0 / h.helixPhiError2) * resid * resid;
      }
      if (dbg3)
        std::cout << T << "     trial N_S=" << std::setw(3) << N
                  << "  weighted cost=" << std::scientific << std::setprecision(4)
                  << cost << std::fixed << std::endl;
      if (cost < bestCost) { bestCost = cost; bestN = N; }
    }

    if (dbg)
      std::cout << T << "   chosen N_S=" << bestN
                << "  (weighted cost=" << std::scientific << std::setprecision(4)
                << bestCost << std::fixed << ")" << std::endl;

    for (size_t p : group) addHit(p, m[p] + bestN, "PHASE3 m_i + N_S");

    if (dbg)
      std::cout << std::scientific << std::setprecision(4)
                << T << "   after segment " << segIdx << " : alpha=" << _lineFitter.dydx()
                << " beta=" << _lineFitter.y0()
                << std::fixed << std::setprecision(3)
                << " chi2/ndf=" << _lineFitter.chi2Dof()
                << " (qn=" << _lineFitter.qn() << ")" << std::endl;
  }

  //---------------------------------------------------------------------------
  // Final fit result
  //---------------------------------------------------------------------------
  alpha      = _lineFitter.dydx();
  alphaError = _lineFitter.dydxErr();
  beta       = _lineFitter.y0();
  betaError  = _lineFitter.y0Err();
  chindf     = _lineFitter.chi2Dof();

  if (dbg3) {
    std::cout << T << " points given to the fitter (in add order):" << std::endl;
    std::cout << T << "   #   hitIndice        z        phi    n     resid" << std::endl;
    for (size_t k = 0; k < fitted.size(); ++k) {
      const auto& [hid, zf, phif, nf] = fitted[k];
      const double resid = phif - (alpha * zf + beta);
      std::cout << std::fixed
                << T << "  " << std::setw(3) << k
                << std::setw(10) << hid
                << std::setw(11) << std::setprecision(1) << zf
                << std::setw(12) << std::setprecision(4) << phif
                << std::setw(5)  << nf
                << std::setw(10) << std::setprecision(4) << resid << std::endl;
    }
  }

  if (dbg) {
    std::cout << T << " nInputHits=" << hits.size()
              << "  nPointsInFitter=" << _lineFitter.qn()
              << (_lineFitter.qn() != (int)hits.size()
                    ? "   <-- mismatch: some hits were not fitted"
                    : "") << std::endl;
    std::cout << std::scientific << std::setprecision(4)
              << T << " RESULT alpha=" << alpha << " +- " << alphaError
              << "  beta=" << beta << " +- " << betaError
              << std::fixed << std::setprecision(3)
              << "  chi2/ndf=" << chindf << std::endl;
  }

}//end fitSegmentLineWithTurns

double PhiZSeedFinderAlg::computeCircleError2(int hitIndice, double xC, double yC, double rC) const {
  //default weight calculation
  double transVar = _data->chcol->at(hitIndice).transVar();
  double x = _data->chcol->at(hitIndice).pos().x();
  double y = _data->chcol->at(hitIndice).pos().y();
  double dx = x - xC;
  double dy = y - yC;
  double dxn = dx * _data->chcol->at(hitIndice).vDir().x() + dy * _data->chcol->at(hitIndice).vDir().y();
  double costh2 = dxn * dxn / (dx * dx + dy * dy);
  double sinth2 = 1 - costh2;
  double circleError2 = _data->chcol->at(hitIndice).wireVar() * sinth2 + transVar * costh2;
  if (projectedXY) return std::max(1.e-8, circleError2 / 1.1);
  //parameters for debug mode
  double deltaR = std::abs(rC - std::sqrt((x - xC) * (x - xC) + (y - yC) * (y - yC)));
  double wireErr = _data->chcol->at(hitIndice).wireRes();
  double wireVecX = _data->chcol->at(hitIndice).uDir().x();
  double wireVecY = _data->chcol->at(hitIndice).uDir().y();
  double transErr = _data->chcol->at(hitIndice).transRes();
  //method 2
  //liner equation: ax+by+c = 0
  //wire liner equation
  double wire_slope = wireVecY/wireVecX;
  double wire_a = wire_slope;
  double wire_b = -1.0;
  double wire_c = y - wire_a*x;
  double distance_wire = fabs(wire_a*xC + wire_b*yC + wire_c)/sqrt(wire_a*wire_a + wire_b*wire_b);
  double A = (wire_a*wire_a)/(wire_b*wire_b) + 1.0;
  double B = 2.0*((wire_a*wire_c)/(wire_b*wire_b) - xC + (wire_a/wire_b)*yC);
  double C = xC*xC + yC*yC + 2.0*wire_c*yC/wire_b + (wire_c*wire_c)/(wire_b*wire_b) - rC*rC;
  double D = B*B - 4.0*A*C;
  if(D > 0.0) {
    double intersection_x[2] = {0.0};
    double intersection_y[2] = {0.0};
    intersection_x[0] = (-B + sqrt(D))/(2.0*A);
    intersection_y[0] = wire_slope*intersection_x[0] + wire_c;
    intersection_x[1] = (-B - sqrt(D))/(2.0*A);
    intersection_y[1] = wire_slope*intersection_x[1] + wire_c;
    double distance[4] = {0.0};
    distance[0] = sqrt((x - intersection_x[0]) * (x - intersection_x[0]) + (y - intersection_y[0]) * (y - intersection_y[0]));
    distance[1] = sqrt((x - intersection_x[1]) * (x - intersection_x[1]) + (y - intersection_y[1]) * (y - intersection_y[1]));
    double residual_distance = 0.0;
    if(distance[0] < distance[1]) residual_distance = distance[0];
    else residual_distance = distance[1];
    circleError2 = (wireErr*wireErr) * (deltaR*deltaR) / (residual_distance*residual_distance);
  }else if(D == 0.0){
   double intersection_x = -B / (2.0*A);
   double intersection_y = wire_slope*intersection_x + wire_c;
   if(deltaR == 0) {
    circleError2 = wireErr*wireErr;
   }
   else {
    double residual_distance = sqrt((x - intersection_x) * (x - intersection_x) + (y - intersection_y) * (y - intersection_y));
    circleError2 = (wireErr*wireErr) * (deltaR*deltaR) / (residual_distance*residual_distance);
   }
  }else{
    //distance between wire and helix radius
    double distance[2] = {0.0};//0:wire, 1:transverse
    //orthogonal vector(unit vector) normal to wire vector
    double trans_a = wire_b/wire_a;
    double trans_b = -1.0;
    double trans_c = -wire_b/wire_a*xC + yC;
    double intersection_x = (wire_b*trans_c - trans_b*wire_c)/(wire_a*trans_b - trans_a*wire_b);
    double intersection_y = (wire_c*trans_a - trans_c*wire_a)/(wire_a*trans_b - trans_a*wire_b);
    distance[0] = sqrt((x - intersection_x) * (x - intersection_x) + (y - intersection_y) * (y - intersection_y));
    distance[1] = fabs(rC - distance_wire);
    double chi2[2] = {0.0};
    chi2[0] = (distance[0]*distance[0]) / (wireErr*wireErr);
    chi2[1] = (distance[1]*distance[1]) / (transErr*transErr);
    circleError2 = (deltaR*deltaR) / (chi2[0]+chi2[1]);
  }
  return circleError2;
}

void PhiZSeedFinderAlg::computeHelixPhi(int hitIndice, double xC, double yC, double& helixPhi, double& helixPhiError2) const {
  double X = _data->chcol->at(hitIndice).pos().x() - xC;
  double Y = _data->chcol->at(hitIndice).pos().y() - yC;
  helixPhi = polyAtan2(Y, X);
  // find phi error and initialize it
  // find phi error by projecting errors onto vector tangent to circle
  double deltaS2(0);
  double tanVecX = Y / std::sqrt(X * X + Y * Y);
  double tanVecY = -X / std::sqrt(X * X + Y * Y);
  double wireErr = _data->chcol->at(hitIndice).wireRes();
  double wireVecX = _data->chcol->at(hitIndice).uDir().x();
  double wireVecY = _data->chcol->at(hitIndice).uDir().y();
  double projWireErr = wireErr * (wireVecX * tanVecX + wireVecY * tanVecY);
  double transErr = _data->chcol->at(hitIndice).transRes();
  double transVecX = _data->chcol->at(hitIndice).uDir().y();
  double transVecY = -_data->chcol->at(hitIndice).uDir().x();
  double projTransErr = transErr * (transVecX * tanVecX + transVecY * tanVecY);
  deltaS2 = projWireErr * projWireErr + projTransErr * projTransErr;
  helixPhiError2 = deltaS2 / (X * X + Y * Y);
  double constant = 0.01;
  if (smoothPhi || helixPhiError2 < 0.01) helixPhiError2 += constant;
}


//-----------------------------------------------------------------------------
// helixRecoverHits (study option): hits of the time cluster close to the helix of segment 'isegment'
//   (circle: centre/radius of the last fitSegmentHelix, phi-z: _lineFitter of the last fitSegmentHelix)
//   circle pull |d - R|/sigma_circle and helix-phi pull |phi - (dphi/dz z + phi0)|/sigma_phi (2 pi turns
//   chosen to be closest to the line) must both be < helixRecoverMaxPull; at most one hit per face (smallest
//   pull sum), none on the faces already in the segment. The hits are appended to _data->segmentHits[isegment]
//   with the segmentIndex of the largest pre-merge segment of the helix. Returns the number of hits added.
//-----------------------------------------------------------------------------
int PhiZSeedFinderAlg::recoverHelixHits(int isegment) {
  auto& seg = _data->segmentHits.at(isegment);
  if (seg.empty()) return 0;
  const double xC = _circleOverride ? _ovX0 : _circleFitter.x0();
  const double yC = _circleOverride ? _ovY0 : _circleFitter.y0();
  const double rC = _circleOverride ? _ovR  : _circleFitter.radius();
  const double slope = _lineFitter.dydx();
  const double phi0  = _lineFitter.y0();
  if (!(rC > 0) || !std::isfinite(slope) || !std::isfinite(phi0)) return 0;

  std::set<int> inSeg, faces;
  std::map<int, int> nBySeg;
  for (const auto& h : seg) { inSeg.insert(h.hitIndice); faces.insert(h.plane*2 + h.face); nBySeg[h.segmentIndex]++; }
  int refSeg = seg.front().segmentIndex, nRef = -1;
  for (const auto& kv : nBySeg) if (kv.second > nRef) { nRef = kv.second; refSeg = kv.first; }

  // helixRecoverExclusive: hits of the other segments are not recovered (two close helices would otherwise
  // take each other's hits and be merged or dropped by MergeHelices)
  std::set<int> inOther;
  if (_p.helixRecoverExclusive)
    for (size_t k = 0; k < _data->segmentHits.size(); ++k)
      if ((int) k != isegment)
        for (const auto& h : _data->segmentHits[k]) inOther.insert(h.hitIndice);

  std::map<int, std::pair<double, PhiZHit>> best;   // face -> (pull sum, hit)
  const double maxPull = _p.helixRecoverMaxPull;
  for (const auto& h : _data->hitsInCluster) {
    if (inSeg.count(h.hitIndice)) continue;
    if (inOther.count(h.hitIndice)) continue;
    const int face = h.plane*2 + h.face;
    if (faces.count(face)) continue;
    const double dr  = std::hypot(h.x - xC, h.y - yC) - rC;
    const double pc  = std::fabs(dr)/std::sqrt(computeCircleError2(h.hitIndice, xC, yC, rC));
    if (pc >= maxPull) continue;
    double hphi = 0, hphiErr2 = 0;
    computeHelixPhi(h.hitIndice, xC, yC, hphi, hphiErr2);
    const double pred = slope*h.z + phi0;
    const double phiU = hphi + 2*M_PI*std::round((pred - hphi)/(2*M_PI));
    const double pp   = std::fabs(phiU - pred)/std::sqrt(hphiErr2);
    if (pp >= maxPull) continue;
    auto it = best.find(face);
    if (it == best.end() || pc + pp < it->second.first) {
      PhiZHit a = h;
      a.segmentIndex = refSeg;
      a.used         = true;
      a.nturn        = 0;
      best[face] = {pc + pp, a};
    }
  }
  for (const auto& kv : best) {
    seg.push_back(kv.second.second);
    std::cout << std::format("[recoverHelixHits] segment {} add hit {} station {} pull sum {:.2f}\n",
                             isegment, kv.second.second.hitIndice, kv.second.second.station, kv.second.first);
  }
  return (int) best.size();
}

//-----------------------------------------------------------------------------
// collectLeftover, step (a): helix candidates (PhiZLeftoverSearch) from the time-cluster hits not used by the
//   output helices (used = their ComboHit indices). Each candidate is appended to _data->segmentHits, with its
//   phi-z line as unwrapping hint (_phiHint), and is fitted and cut in step (b) as the segments
//   (fitSegmentHelix, passHelixCuts).
//-----------------------------------------------------------------------------
int PhiZSeedFinderAlg::leftoverCircleCandidates(const std::set<int>& used) {
  std::vector<PhiZHit> H;
  for (const auto& h : _data->hitsInCluster) if (!used.count(h.hitIndice)) H.push_back(h);
  const PhiZLeftoverSearch search(_p.leftover);
  const auto cands = search.find(H);
  for (const auto& c : cands) {
    std::vector<PhiZHit> seg;
    for (PhiZHit a : c.hits) {
      a.segmentIndex = 0;
      a.used         = true;
      a.nturn        = 0;
      seg.push_back(a);
    }
    _data->segmentHits.push_back(seg);
    // phi0 of the hint in the frame of the circle of (a); the fit (b) recomputes the center
    _phiHint[(int) _data->segmentHits.size() - 1] = {c.slope, c.phi0};
    if (_p.leftover.debugLevel > 0 || _debugLevel_fcl > 0)
      std::cout << std::format("[collectLeftover] candidate {}: center ({:.1f}, {:.1f}) R {:.1f}, dphi/dz {:.5f}, {} hits (on circle {}, left {})\n",
                               _data->segmentHits.size() - 1, c.cx, c.cy, c.R, c.slope, c.hits.size(), c.nOnCircle, c.nLeft);
  }
  return (int) cands.size();
}

//-----------------------------------------------------------------------------
// helixCircleRetry (study option): the first pass of fitSegmentHelix (without the circle checks) returns its
//   helix when it fails the chi2 cuts, so a short arc with a wrong circle is never refitted with the target
//   constraint. Here such a helix is refitted with the target constraint forced, for target sigmas
//   helixTargetSigma, 100 and 50 mm; the variant passing both chi2 cuts with the smallest chi2XY + chi2ZPhi is
//   kept (refitted last, so that the fitter state is the one of the kept helix), else the original fit.
//-----------------------------------------------------------------------------
void PhiZSeedFinderAlg::refitSegmentHelix(int tc, int isegment, double forcedSigma) {
  const double sigma0 = _p.helixTargetSigma;
  const bool   tgt0   = _p.helixTargetConstraint;
  if (forcedSigma > 0) { _p.helixTargetConstraint = true; _p.helixTargetSigma = forcedSigma; _forceTargetPass = true; }
  tcHitsFill(isegment);
  fitSegmentHelix(tc, isegment);
  _forceTargetPass = false;
  _p.helixTargetSigma = sigma0;
  _p.helixTargetConstraint = tgt0;
}

double PhiZSeedFinderAlg::retryHelixCircle(int tc, int isegment) {
  auto chi2s = [&](double& cxy, double& czp) {
    HelixSeed hs; double d = 0; bool w = false;
    setHelixParameters(hs, d, w);
    cxy = hs._helix._chi2dXY; czp = hs._helix._chi2dZPhi;
  };
  auto passes = [&](double cxy, double czp) { return !(cxy > _p.helixMaxChi2XY) && !(czp > _p.helixMaxChi2ZPhi); };
  double cxy = 0, czp = 0;
  chi2s(cxy, czp);
  if (passes(cxy, czp)) return -1;
  const std::vector<double> sigmas = {_p.helixTargetSigma, 100., 50.};
  double bestSigma = -1, bestSum = 1e30;
  for (double sg : sigmas) {
    refitSegmentHelix(tc, isegment, sg);
    double a = 0, b = 0;
    chi2s(a, b);
    std::cout << std::format("[retryHelixCircle] segment {} sigma {:.0f}: chi2XY {:.3f} chi2ZPhi {:.3f} (original {:.3f} {:.3f})\n",
                             isegment, sg, a, b, cxy, czp);
    if (passes(a, b) && a + b < bestSum) { bestSum = a + b; bestSigma = sg; }
  }
  refitSegmentHelix(tc, isegment, bestSigma);   // the kept variant (or the original fit)
  return bestSigma;
}

//-----------------------------------------------------------------------------
// helix fit of a segment (moved from PhiZSeedFinder_module.cc)
//-----------------------------------------------------------------------------
void PhiZSeedFinderAlg::tcHitsFill(int isegment) {
  _data->tcHits.clear();
  _data->tcHits.reserve(_data->segmentHits.at(isegment).size());

  for (size_t i = 0; i < _data->segmentHits.at(isegment).size(); ++i) {
    const auto& sh = _data->segmentHits.at(isegment).at(i);

    cHit hit;
  hit.circleError2 = 1.0;
  hit.helixPhi = 0.0;
  hit.helixPhiError2 = 0.0;
  hit.helixPhiCorrection = 0.0;
  hit.ambigPhi = 0.0;
  hit.segmentIndice = 0;
  hit.inHelix = false;
  hit.used = false;//default is false
  hit.isolated = false;
  hit.averagedOut = false;
  hit.notOnLine = true;
  hit.uselessTripletSeed = false;
  hit.notOnSegment = true;
  hit.station = 0;
  hit.plane = 0;
  hit.face = 0;
  hit.panel = 0;
  hit.x = 0.0;
  hit.y = 0.0;
  hit.z = 0.0;
  hit.phi = 0.0;
  hit.strawhits = 0;
  hit.nturn = 0;

    // ---- Copy EVERYTHING that exists in _segmentHits element (PhiZHit) ----
    hit.hitIndice       = sh.hitIndice;
    hit.phi             = sh.phi;
    hit.strawhits        = sh.strawhits;

    hit.x               = sh.x;
    hit.y               = sh.y;
    hit.z               = sh.z;

    hit.station         = sh.station;
    hit.plane           = sh.plane;
    hit.face            = sh.face;
    hit.panel           = sh.panel;

    //hit.hitID           = sh.hitID;
    hit.segmentIndice   = sh.segmentIndex;   // from _segmentHits
    hit.used            = sh.used;
    hit.nturn           = sh.nturn;

    hit.circleError2    = sh.circleError2;

    hit.helixPhi        = sh.helixPhi;
    hit.helixPhiError2  = sh.helixPhiError2;

    hit.used = true;
   //hit.strawhits = _segmentHits.at(isegment).at(i).strawhits;
   const ComboHit* ch = &_data->chcol->at(_data->segmentHits.at(isegment).at(i).hitIndice);
   hit.strawhits = ch->_nsh;
    _data->tcHits.push_back(hit);
  }

  // Sort by z ascending (as you already do)
  std::sort(_data->tcHits.begin(), _data->tcHits.end(),
            [](const cHit& a, const cHit& b) { return a.z < b.z; });

}

  void PhiZSeedFinderAlg::fitSegmentHelix(int tc, int isegment) {
    std::cout<<"fitSegmentHelix"<<std::endl;
    //Step0: with the circle checks (e)/(f)/(g), the helix is first built without them; only a helix
    //       that passes passHelixCuts is checked (a rejected helix is not rescued by the refit).
    //       The hits are restored before the second pass, which applies the checks.
    if ((_p.helixRangeCheck || _p.helixPhiSlopeCheck || _p.helixTargetConstraint) && !_circleCheckFirstPass && !_forceTargetPass) {
      const auto savedHits = _data->tcHits;
      _circleCheckFirstPass = true;
      fitSegmentHelix(tc, isegment);
      _circleCheckFirstPass = false;
      HelixSeed firstPass;
      double    dphidz  = 0;
      bool      wrapped = false;
      setHelixParameters(firstPass, dphidz, wrapped);
      // chi2 cuts of passHelixCuts only: firstPass has no hits (setHelixHits not called), so the
      // helixMinHits cut would reject every helix here; it is applied to the final helix
      if (firstPass._helix._chi2dXY   > _p.helixMaxChi2XY  ) return;
      if (firstPass._helix._chi2dZPhi > _p.helixMaxChi2ZPhi) return;
      _data->tcHits = savedHits;
    }
    //End Step0
    _circleOverride = false;
    _circleFitter.clear();
    //Step1: fit circle of the segment with fixed weight
    size_t nComboHitsInSegment = _data->tcHits.size();
    for(size_t i=0; i<nComboHitsInSegment; i++){
      if(_data->tcHits[i].used == false) continue;
      _data->tcHits[i].nturn = 0;
      double x = _data->tcHits.at(i).x;
      double y = _data->tcHits.at(i).y;
      double wP = 0.1;//tentative value
      _circleFitter.addPoint(x, y, wP);
    }
    double xC = _circleFitter.x0();
    double yC = _circleFitter.y0();
    double rC = _circleFitter.radius();

    // --- (1) Setup Debug Data Structure ---
    struct CircleDebugInfo {
        size_t hitIdx;
        double x;
        double y;
        double z;    // <-- Added Z coordinate
        double phi;
        double error2;
        double weight;
    };
    std::vector<CircleDebugInfo> debugData;
    if (_debugLevel_fcl > 0) {
        debugData.reserve(nComboHitsInSegment); // Pre-allocate memory for efficiency
    }

    //Step2: fit circle of the segment with corrected weight
    _circleFitter.clear();

    for(size_t i = 0; i < nComboHitsInSegment; i++) {
        if(_data->tcHits[i].used == false) continue;

        // This function prints its own debug info safely without mixing
        _data->tcHits[i].circleError2 = computeCircleError2(_data->tcHits[i].hitIndice, xC, yC, rC);

        double x = _data->tcHits.at(i).x;
        double y = _data->tcHits.at(i).y;
        double z = _data->tcHits.at(i).z;  // <-- Fetch Z coordinate
        double wP = 1.0 / (_data->tcHits[i].circleError2);

        _circleFitter.addPoint(x, y, wP);

        // Store debug info in the vector
        if (_debugLevel_fcl > 0) {
            double phi = polyAtan2(y, x);
            debugData.push_back({i, x, y, z, phi, _data->tcHits[i].circleError2, wP}); // <-- Store Z
        }
    }

    // --- Recalculate Parameters ---
    xC = _circleFitter.x0();
    yC = _circleFitter.y0();
    rC = _circleFitter.radius();

    //Step2a: helixCircleCleanup: the circle clean-up of the merge (cleanupCircleHits) also for the helix
    //        fit, so that a segment without merge partner is cleaned as well; dropped hits get used = false
    if (_p.helixCircleCleanup) cleanupCircleHits(_data->tcHits, xC, yC, rC, "[fitSegmentHelix]");
    //End Step2a

    // --- (2) Dump Formatted Table AFTER the Loop ---
    if (_debugLevel_fcl > 0) {
        std::cout << "\n" << std::string(110, '=') << "\n"; // Widened for the extra column
        std::cout << " [Circle Fitter] Weight & Hit Info (Step 2)\n";
        std::cout << std::string(110, '-') << "\n";

        // Header (Added Z)
        std::cout << std::format("{:<8} {:<12} {:<12} {:<12} {:<12} {:<15} {:<15}\n",
                                 "HitIdx", "X [mm]", "Y [mm]", "Z [mm]", "Phi [rad]", "Error2", "Weight (wP)");
        std::cout << std::string(110, '-') << "\n";

        // Rows (Added Z)
        for (const auto& data : debugData) {
            std::cout << std::format("{:<8} {:<12.4f} {:<12.4f} {:<12.4f} {:<12.4f} {:<15.6f} {:<15.6f}\n",
                                     data.hitIdx, data.x, data.y, data.z, data.phi, data.error2, data.weight);
        }

        // Summary
        std::cout << std::string(110, '-') << "\n";
        std::cout << std::format(" Final Circle Fit: xC = {:.4f}, yC = {:.4f}, rC = {:.4f}\n", xC, yC, rC);
        std::cout << std::format(" Chi2/DOF        : {:.4f}\n", _circleFitter.chi2DofCircle());
        std::cout << std::string(110, '=') << std::endl;
    }

    std::cout << "  rC = " << rC
    << "  rcent = " << sqrt(xC*xC + yC*yC)
    << "  fcent = " << polyAtan2(yC, xC)
    << "  chi2dXY = " << _circleFitter.chi2DofCircle()
    << std::endl;

    //Step2b: (e) physical range check and (f) tracker-phi slope check of the circle;
    //        a failing circle is refitted with its centre restricted to the allowed region.
    //        (g) target constraint: the circle is refitted with the target point added
    checkHelixCircle(xC, yC, rC);
    //End Step2b

    //Step2c: helixCleanupAfterTarget: the target-constrained circle (chi2 with the target term) can fail the chi2XY cut
    //        although the clean-up of Step2a passed; drop the used hit of largest circle pull and refit (with the
    //        target), as long as chi2/ndf > helixMaxChi2XY, > 10 hits are used and the chi2/ndf improves
    if (_p.helixCleanupAfterTarget && _circleOverride) {
      for (int iter = 0; iter < 20; ++iter) {
        if (_ovChi2Dof <= _p.helixMaxChi2XY) break;
        int nUsed = 0, worst = -1;
        double worstPull2 = -1;
        for (size_t i = 0; i < _data->tcHits.size(); ++i) {
          const auto& h = _data->tcHits[i];
          if (!h.used) continue;
          ++nUsed;
          const double dr = std::hypot(h.x - xC, h.y - yC) - rC;
          const double p2 = dr*dr/computeCircleError2(h.hitIndice, xC, yC, rC);
          if (p2 > worstPull2) { worstPull2 = p2; worst = (int) i; }
        }
        if (nUsed <= 10 || worst < 0) break;
        const double sx = xC, sy = yC, sr = rC, sChi2 = _ovChi2Dof;
        _data->tcHits[worst].used = false;
        _circleFitter.clear();
        for (const auto& h : _data->tcHits) if (h.used) _circleFitter.addPoint(h.x, h.y, 1.0/h.circleError2);
        xC = _circleFitter.x0(); yC = _circleFitter.y0(); rC = _circleFitter.radius();
        _circleOverride = false;
        checkHelixCircle(xC, yC, rC);
        if (!_circleOverride || _ovChi2Dof >= sChi2) {   // no improvement: restore the hit and the circle
          _data->tcHits[worst].used = true;
          xC = sx; yC = sy; rC = sr;
          _circleOverride = true; _ovX0 = sx; _ovY0 = sy; _ovR = sr; _ovChi2Dof = sChi2;
          break;
        }
        std::cout << std::format("[fitSegmentHelix] helixCleanupAfterTarget: drop hit {} chi2/n {:.3f} -> {:.3f}\n",
                                 _data->tcHits[worst].hitIndice, sChi2, _ovChi2Dof);
      }
    }
    //End Step2c

    //Step3: calculate helixPhi and helixPhiError
    for(size_t i=0; i<nComboHitsInSegment; i++){
      if(_data->tcHits[i].used == false) continue;
      _data->tcHits[i].circleError2 = computeCircleError2(_data->tcHits[i].hitIndice, xC, yC, rC);   // update circle error
      int hitIndice = _data->tcHits[i].hitIndice;
      double helixPhi = 0.0, helixPhiError2 = 0.0;
      computeHelixPhi(hitIndice, xC, yC, helixPhi, helixPhiError2);
      _data->tcHits[i].helixPhi = helixPhi;
      _data->tcHits[i].helixPhiError2 = helixPhiError2;
    }

    // --- (3) Dump Formatted Table AFTER Step 3 ---
    if (_debugLevel_fcl > 0) {
        std::cout << "\n" << std::string(60, '=') << "\n";
        std::cout << " [Helix Fitter] Computed Helix Phi (Step 3)\n";
        std::cout << std::string(60, '-') << "\n";

        // Header
        std::cout << std::format("{:<8} {:<12} {:<15} {:<15}\n",
                                 "HitIdx", "Z [mm]", "HelixPhi", "HelixPhiErr2");
        std::cout << std::string(60, '-') << "\n";

        // Rows
        for (size_t i = 0; i < nComboHitsInSegment; i++) {
            if (!_data->tcHits[i].used) continue;

            std::cout << std::format("{:<8} {:<12.4f} {:<15.6f} {:<15.6f}\n",
                                     i,
                                     _data->tcHits[i].z,
                                     _data->tcHits[i].helixPhi,
                                     _data->tcHits[i].helixPhiError2);
        }
        std::cout << std::string(60, '=') << std::endl;
    }


    _lineFitter.clear();

    // Step 1: find unique segmentIndex values
    std::set<int> uniqueSegmentIndices;
    for (const auto &hit : _data->tcHits) {
      uniqueSegmentIndices.insert(hit.segmentIndice);
    }

    std::cout << "Number of unique segmentIndex values = "
              << uniqueSegmentIndices.size() << std::endl;

    // Step 2: process each segmentIndex independently
    for (int segIdx : uniqueSegmentIndices) {

      // Step A: collect hit indices for this segmentIndex
      std::vector<size_t> hitIdx;
      for (size_t i = 0; i < nComboHitsInSegment; ++i) {
        if (!_data->tcHits[i].used) continue;
        if (_data->tcHits[i].segmentIndice == segIdx) {
          hitIdx.push_back(i);
        }
      }

      if (hitIdx.size() < 3) {
        if (_debugLevel_fcl > 0) {
          std::cout << "Segment " << segIdx
                    << ": not enough hits (" << hitIdx.size() << ")\n";
        }
        continue;
      }

      // Step B: sort hits by z
      std::sort(hitIdx.begin(), hitIdx.end(),
                [&](size_t a, size_t b) {
                  return _data->tcHits[a].z < _data->tcHits[b].z;
                });

      // Step C: Predictive Phi Unwrapping
      std::vector<double> phi_unwrapped;
      phi_unwrapped.reserve(hitIdx.size());

      _lineFitter.clear();

      // 1. Setup the Reference Hit (Most upstream hit, j=0)
      size_t refIdx = hitIdx[0];
      double refZ   = _data->tcHits[refIdx].z;
      double refPhi = _data->tcHits[refIdx].helixPhi;
      double refWeight = 1.0 / _data->tcHits[refIdx].helixPhiError2;
      // collectLeftover (phiHint): the phi-z line of step (a) predicts the turn of every hit
      const auto hintIt  = _phiHint.find(isegment);
      const bool useHint = _p.leftover.phiHint && hintIt != _phiHint.end();
      auto hintTurn = [&](double z, double raw) {
        return raw + 2.0*M_PI*std::round((hintIt->second[0]*z + hintIt->second[1] - raw)/(2.0*M_PI));
      };
      if (useHint) refPhi = hintTurn(refZ, refPhi);

      phi_unwrapped.push_back(refPhi);
      _lineFitter.addPoint(refZ, refPhi, refWeight);

      if (_debugLevel_fcl > 0) {
        std::cout << "\n>>> STARTING PREDICTIVE UNWRAPPING TRACE <<<\n";
        std::cout << std::format("Init: Added Ref Hit[0] at Z = {:.4f}, rawPhi = {:.4f}\n",
                                 refZ, refPhi);
      }

      // 2. Loop over remaining hits to unwrap and fit dynamically
      for (size_t i = 1; i < hitIdx.size(); ++i) {
        size_t idx = hitIdx[i];

        double z      = _data->tcHits[idx].z;
        double rawPhi = _data->tcHits[idx].helixPhi;
        double weight = 1.0 / _data->tcHits[idx].helixPhiError2;

        double candidatePhi = rawPhi;

        if (_debugLevel_fcl > 0) {
          std::cout << std::string(60, '-') << "\n";
          std::cout << std::format("Hit i={}, Idx={}, Z={:.4f}, rawPhi={:.4f} | Fitter N={}\n",
                                   i, idx, z, rawPhi, _lineFitter.qn());
        }

        // If we have enough points in fitter, predict from line
        if (useHint) {
          candidatePhi = hintTurn(z, rawPhi);
        }
        else if (_lineFitter.qn() >= 3) {
          double lineSlope     = _lineFitter.dydx();
          double lineIntercept = _lineFitter.y0();

          double predictedPhi  = lineSlope * z + lineIntercept;

          double diff  = predictedPhi - rawPhi;
          int turns    = std::round(diff / (2.0 * M_PI));
          candidatePhi = rawPhi + turns * 2.0 * M_PI;

          if (_debugLevel_fcl > 0) {
            std::cout << std::format("  [Mode: PREDICT]\n");
            std::cout << std::format("  Slope = {:.6f}, Intercept = {:.6f}\n",
                                     lineSlope, lineIntercept);
            std::cout << std::format("  Predicted Phi = {:.4f}\n", predictedPhi);
            std::cout << std::format("  Diff = {:.4f} -> Turns = {}\n", diff, turns);
          }
        }
        else {
          // fallback: compare to previous hit
          double prevPhi = phi_unwrapped.back();
          double diff    = prevPhi - rawPhi;
          int turns      = std::round(diff / (2.0 * M_PI));
          candidatePhi   = rawPhi + turns * 2.0 * M_PI;

          if (_debugLevel_fcl > 0) {
            std::cout << std::format("  [Mode: FALLBACK (Prev Hit)]\n");
            std::cout << std::format("  Prev Phi = {:.4f}\n", prevPhi);
            std::cout << std::format("  Diff = {:.4f} -> Turns = {}\n", diff, turns);
          }
        }

        if (_debugLevel_fcl > 0) {
          std::cout << std::format("  => Chosen Candidate Phi = {:.4f}\n", candidatePhi);
        }

        phi_unwrapped.push_back(candidatePhi);
        _lineFitter.addPoint(z, candidatePhi, weight);
      }

      if (_debugLevel_fcl > 0) {
        std::cout << ">>> END OF UNWRAPPING TRACE <<<\n\n";
      }

      // Step E: phi-z fit using _lineFitter
      _lineFitter.clear();
      for (size_t i = 0; i < hitIdx.size(); ++i) {
        size_t idx = hitIdx[i];
        double z   = _data->tcHits[idx].z;
        double phi = phi_unwrapped[i];
        double w   = 1.0 / _data->tcHits[idx].helixPhiError2;

        _lineFitter.addPoint(z, phi, w);
      }

      // Step F: retrieve fit results
      double dphidz    = _lineFitter.dydx();
      double dphidzErr = _lineFitter.dydxErr();
      double phi0      = _lineFitter.y0();
      double phi0Err   = _lineFitter.y0Err();
      double chi2ndf   = _lineFitter.chi2Dof();

      std::string stageName = "Step G";

      if (_debugLevel_fcl > 0) {
        std::cout << "\n" << std::string(80, '=') << "\n";
        std::cout << std::format(" [fitSegmentHelix] {}: Segment Index {}\n",
                                 stageName, segIdx);
        std::cout << std::string(80, '-') << "\n";

        std::cout << std::format("  {:<12} = {:<12.7f} +/- {:.7f}\n",
                                 "dPhi/dZ", dphidz, dphidzErr);
        std::cout << std::format("  {:<12} = {:<12.7f} +/- {:.7f}\n",
                                 "Phi0", phi0, phi0Err);
        std::cout << std::format("  {:<12} = {:<12.4f}\n",
                                 "Chi2/NDF", chi2ndf);
        std::cout << std::format("  {:<12} = {:<12}\n",
                                 "nHits", hitIdx.size());

        std::cout << std::string(80, '-') << "\n";
        std::cout << std::format("{:<8} {:<15} {:<15} {:<15}\n",
                                 "HitIdx", "Z [mm]", "HelixPhi", "PhiUnwrapped");
        std::cout << std::string(80, '-') << "\n";
      }

      for (size_t i = 0; i < hitIdx.size(); ++i) {
        size_t idx = hitIdx[i];

        if (_debugLevel_fcl > 0) {
          std::cout << std::format("{:<8} {:<15.4f} {:<15.7f} {:<15.7f}\n",
                                   idx, _data->tcHits[idx].z,
                                   _data->tcHits[idx].helixPhi, phi_unwrapped[i]);
        }

        // Critical update: store internally-unwrapped phi back to hit
        _data->tcHits[idx].helixPhi = phi_unwrapped[i];
      }

      if (_debugLevel_fcl > 0) {
        std::cout << std::string(80, '=') << std::endl;
      }
    }

    // Step 2d: helixTurnScan: the 2 pi turns between the sub-segments are chosen by a scan of all combinations
    //         (offsets -2..2 relative to the largest sub-segment; sub-segments with < 3 hits are split into
    //         single hits) minimising the chi2 of the weighted phi-z line, with |dphi/dz| <= helixTurnScanMaxSlope;
    //         all hits then belong to the largest sub-segment and the iterative alignment below does nothing.
    //         More than 7 units to scan: the iterative alignment is used.
    if (_p.helixTurnScan) {
      std::map<int, std::vector<size_t>> bySeg;
      for (size_t i = 0; i < nComboHitsInSegment; ++i)
        if (_data->tcHits[i].used) bySeg[_data->tcHits[i].segmentIndice].push_back(i);
      std::vector<std::vector<size_t>> units;
      int refSegIdx = -1; size_t nRef = 0;
      for (auto& kv : bySeg) if (kv.second.size() > nRef) { nRef = kv.second.size(); refSegIdx = kv.first; }
      units.push_back(bySeg[refSegIdx]);
      for (auto& kv : bySeg) {
        if (kv.first == refSegIdx) continue;
        if (kv.second.size() >= 3) units.push_back(kv.second);
        else for (auto i : kv.second) units.push_back({i});
      }
      const int nU = (int) units.size();
      if (nU > 1 && nU <= 8) {
        const int K = 2, nk = 2*K + 1;
        long nComb = 1;
        for (int u = 1; u < nU; ++u) nComb *= nk;
        double bestChi2 = 1e30; long bestC = -1;
        for (long c = 0; c < nComb; ++c) {
          ::LsqSums2 lf;
          long cc = c;
          for (int u = 0; u < nU; ++u) {
            int k = 0;
            if (u > 0) { k = (int)(cc % nk) - K; cc /= nk; }
            for (auto i : units[u])
              lf.addPoint(_data->tcHits[i].z, _data->tcHits[i].helixPhi + 2*M_PI*k, 1.0/_data->tcHits[i].helixPhiError2);
          }
          if (std::fabs(lf.dydx()) > _p.helixTurnScanMaxSlope) continue;
          const double c2 = lf.chi2Dof();
          if (c2 < bestChi2) { bestChi2 = c2; bestC = c; }
        }
        if (bestC >= 0) {
          long cc = bestC;
          for (int u = 1; u < nU; ++u) {
            const int k = (int)(cc % nk) - K; cc /= nk;
            for (auto i : units[u]) {
              _data->tcHits[i].helixPhi += 2*M_PI*k;
              _data->tcHits[i].nturn    += k;
            }
          }
          for (auto& h : _data->tcHits) if (h.used) h.segmentIndice = refSegIdx;
          if (_debugLevel_fcl > 0) std::cout << std::format("[fitSegmentHelix] helixTurnScan: {} units, best chi2/ndf {:.3f}\n", nU, bestChi2);
        }
      }
    }
    //End Step 2d

    // Step 3: iteratively align and merge segments by ±2π
    // Step 3: iteratively align and merge segments by ±2π
    while (true) {

      // ------------------------------------------------------------
      // Step 3.1: find current unique segment indices
      // ------------------------------------------------------------
      std::set<int> currentSegments;
      for (size_t i = 0; i < nComboHitsInSegment; ++i) {
        if (!_data->tcHits[i].used) continue;
        currentSegments.insert(_data->tcHits[i].segmentIndice);
      }

      if (_debugLevel_fcl > 0) {
        std::cout << "\n=============================================\n";
        std::cout << "Current number of segments = " << currentSegments.size() << "\n";
        std::cout << "=============================================\n";
      }

      // No.1: if only 1 segment remains, stop
      if (currentSegments.size() <= 1) break;

      // ------------------------------------------------------------
      // Step 3.2: for each segment, compute fit information
      // ------------------------------------------------------------
      std::vector<int>    curSegIndexList;
      std::vector<int>    curSegNHits;
      std::vector<double> curSegZc;
      std::vector<double> curSegPhic;
      std::vector<double> curSegdPhidZ;
      std::vector<double> curSegPhi0;
      std::vector<double> curSegdPhidZErr;
      std::vector<double> curSegPhi0Err;
      std::vector<double> curSegChi2;
      std::vector<double> curSegPhiErr;

      for (int segIdx : currentSegments) {
        std::vector<size_t> hitIdx;

        for (size_t i = 0; i < nComboHitsInSegment; ++i) {
          if (!_data->tcHits[i].used) continue;
          if (_data->tcHits[i].segmentIndice == segIdx) hitIdx.push_back(i);
        }

        if (hitIdx.size() < 2) continue;

        std::sort(hitIdx.begin(), hitIdx.end(),
                  [&](size_t a, size_t b) {
                    return _data->tcHits[a].z < _data->tcHits[b].z;
                  });

        // fit current segment using already-unwrapped helixPhi
        _lineFitter.clear();
        double sumW = 0.0, sumZ = 0.0, sumP = 0.0;

        for (size_t k = 0; k < hitIdx.size(); ++k) {
          size_t idx = hitIdx[k];
          double z   = _data->tcHits[idx].z;
          double phi = _data->tcHits[idx].helixPhi;
          double w   = 1.0 / _data->tcHits[idx].helixPhiError2;

          _lineFitter.addPoint(z, phi, w);

          sumW += w;
          sumZ += w * z;
          sumP += w * phi;
        }

        double zCentroid   = sumZ / sumW;
        double phiCentroid = sumP / sumW;

        curSegIndexList.push_back(segIdx);
        curSegNHits.push_back((int)hitIdx.size());
        curSegZc.push_back(zCentroid);
        curSegPhic.push_back(phiCentroid);
        curSegdPhidZ.push_back(_lineFitter.dydx());
        curSegPhi0.push_back(_lineFitter.y0());
        curSegdPhidZErr.push_back(_lineFitter.dydxErr());
        curSegPhi0Err.push_back(_lineFitter.y0Err());
        curSegChi2.push_back(_lineFitter.chi2Dof());
        curSegPhiErr.push_back((sumW > 0.0) ? std::sqrt(1.0 / sumW) : 0.0);

        if (_debugLevel_fcl > 0) {
          std::cout << "Segment " << segIdx
                    << " nHits=" << hitIdx.size()
                    << " zC=" << zCentroid
                    << " phiC=" << phiCentroid
                    << " dphidz=" << _lineFitter.dydx()
                    << " phi0=" << _lineFitter.y0()
                    << " chi2=" << _lineFitter.chi2Dof()
                    << "\n";
        }
      }

      if (curSegIndexList.size() <= 1) break;

      // ------------------------------------------------------------
      // Step 3.3: choose reference segment = largest number of hits
      // ------------------------------------------------------------
      int iRef = 0;
      for (int i = 1; i < (int)curSegIndexList.size(); ++i) {
        if (curSegNHits[i] > curSegNHits[iRef]) iRef = i;
      }

      int refSegIdx = curSegIndexList[iRef];

      if (_debugLevel_fcl > 0) {
        std::cout << "\nReference segment = " << refSegIdx
                  << " with nHits = " << curSegNHits[iRef] << "\n";
      }

      // ------------------------------------------------------------
      // Step 3.4: find the best segment to merge into the reference
      // ------------------------------------------------------------
      bool foundMerge = false;
      int  bestSegArrayIndex = -1;
      int  bestNturn = 0;
      double bestResidual = 1.0e30;

      for (int i = 0; i < (int)curSegIndexList.size(); ++i) {
        if (i == iRef) continue;

        double zc   = curSegZc[i];
        double phiC = curSegPhic[i];

        // predict phi at this segment centroid using reference segment fit
        double predPhi = curSegdPhidZ[iRef] * zc + curSegPhi0[iRef];

        double deltaPhi = predPhi - phiC;
        int nturn = std::lround(deltaPhi / (2.0 * M_PI));

        double shiftedPhi = phiC + nturn * 2.0 * M_PI;
        double residual = std::abs(predPhi - shiftedPhi);

        if (_debugLevel_fcl > 0) {
          std::cout << " Test seg " << curSegIndexList[i]
                    << " : predPhi=" << predPhi
                    << " phiC=" << phiC
                    << " deltaPhi=" << deltaPhi
                    << " nturn=" << nturn
                    << " shiftedPhi=" << shiftedPhi
                    << " residual=" << residual
                    << "\n";
        }

        double mergeThreshold = 15;  // rad, tune if needed
        if (residual < mergeThreshold && residual < bestResidual) {
          bestResidual = residual;
          bestSegArrayIndex = i;
          bestNturn = nturn;
          foundMerge = true;
        }
      }

      // if nothing can be merged, stop
      if (!foundMerge) {
        if (_debugLevel_fcl > 0) {
          std::cout << "No more segments can be merged.\n";
        }
        break;
      }

      int mergeSegIdx = curSegIndexList[bestSegArrayIndex];

      if (_debugLevel_fcl > 0) {
        std::cout << "\nMerging segment " << mergeSegIdx
                  << " into reference segment " << refSegIdx
                  << " with nturn = " << bestNturn
                  << " residual = " << bestResidual << "\n";
      }

      // ------------------------------------------------------------
      // Step 3.5: shift all hits of that segment and renumber them
      // ------------------------------------------------------------
      for (size_t j = 0; j < nComboHitsInSegment; ++j) {
        if (!_data->tcHits[j].used) continue;
        if (_data->tcHits[j].segmentIndice != mergeSegIdx) continue;

        _data->tcHits[j].helixPhi += bestNturn * 2.0 * M_PI;
        _data->tcHits[j].segmentIndice = refSegIdx;
        _data->tcHits[j].nturn    += bestNturn;
      }

      // loop again, because now the reference segment has more hits
      // ------------------------------------------------------------
      // Step 3.7: optional debug plot after each merge
      // ------------------------------------------------------------
      if (_debugLevel_fcl > 0) {
      }

      // then loop back and recompute everything from the new merged state
    }

      //fit phi-z with corrected helixPhi after 2pi shift
      _lineFitter.clear();

    if (_debugLevel_fcl > 0) {
        std::cout << "\n=======================================================\n";
        std::cout << "Final Phi-Z Fit (After 2pi Shifts Applied)\n";
        std::cout << "-------------------------------------------------------\n";
    }

    for(size_t i=0; i<nComboHitsInSegment; i++){
      if(_data->tcHits[i].used == false) continue;

      double z = _data->tcHits[i].z;
      double phi = _data->tcHits[i].helixPhi;
      double phiWeight = 1.0 / (_data->tcHits[i].helixPhiError2);

      _lineFitter.addPoint(z, phi, phiWeight);

      // Debug printout for each hit
      if (_debugLevel_fcl > 0) {
          // Back-calculate the original unshifted phi for the printout
          double originalPhi = phi - (_data->tcHits[i].nturn * 2.0 * M_PI);

          std::cout << "  HitIdx="    << std::setw(3) << i
                    << " | Seg="      << std::setw(2) << _data->tcHits[i].segmentIndice
                    << " | Station="  << std::setw(2) << _data->tcHits[i].station // Update this if your variable is named differently
                    << " | z="        << std::fixed << std::setprecision(3) << std::setw(8) << z
                    << " | Orig Phi=" << std::setw(8) << originalPhi
                    << " | n(turns)=" << std::setw(2) << _data->tcHits[i].nturn
                    << " | Shifted Phi=" << std::setw(8) << phi
                    << "\n";
      }
    }

    if (_debugLevel_fcl > 0) {
        std::cout << "-------------------------------------------------------\n";
        std::cout << "LineFitter Result:"
                  << " dPhidZ = " << _lineFitter.dydx()
                  << " | Phi0 = " << _lineFitter.y0()
                  << " | chi2dZPhi = " << _lineFitter.chi2Dof() << "\n";
        std::cout << "=======================================================\n\n";
    }



    } //end fitSegmentHelix


//-----------------------------------------------------------------------------
// segment search of a time cluster (moved from PhiZSeedFinder_module.cc)
//-----------------------------------------------------------------------------
      void PhiZSeedFinderAlg::findSegments(double thre_residual, int tc) {
      std::vector<std::vector<PhiZHit>> all_ThisIsBestSegment;
      all_ThisIsBestSegment.clear();
      _currentTC = tc;
      _preMergeSegments.clear();
      _phiHint.clear();

      // 1. Organize hits into the [Station][Face] grid ONCE
      organizeHitsByFace();


      // number of stations
      // search slope in 3 consecutive stations
      // Loop from 0 to 16 station
      //int nstation = 18;
      //-------------------------------
      // start loop on stations
      //-------------------------------
      for(int n=17; n>1; n--){
         //if(n==6) break;
          //----------------------------------------------------
          // Find triplet
          //----------------------------------------------------
          // Take combo hits in n-th, (n+1)-th, (n+2)-th stations
          /*std::vector<PhiZHit> Hits_In_Station[3];
          for(int k=0; k<3;k++) Hits_In_Station[k].clear();
          for(int j=0; j<(int)_HitsInCluster.size(); j++){
              PhiZHit hitsin_nthstation;
              hitsin_nthstation.hitIndice    = _HitsInCluster.at(j).hitIndice;
              hitsin_nthstation.phi          = _HitsInCluster.at(j).phi;
              hitsin_nthstation.strawhits    = _HitsInCluster.at(j).strawhits;
              hitsin_nthstation.x            = _HitsInCluster.at(j).x;
              hitsin_nthstation.y            = _HitsInCluster.at(j).y;
              hitsin_nthstation.z            = _HitsInCluster.at(j).z;
              hitsin_nthstation.station      = _HitsInCluster.at(j).station;
              hitsin_nthstation.plane        = _HitsInCluster.at(j).plane;
              hitsin_nthstation.face         = _HitsInCluster.at(j).face;
              hitsin_nthstation.panel        = _HitsInCluster.at(j).panel;
              hitsin_nthstation.hitID        = _HitsInCluster.at(j).hitID;
              if(_HitsInCluster.at(j).used == true) continue;
              if(n == _HitsInCluster.at(j).station) Hits_In_Station[0].push_back(hitsin_nthstation);
              if(n-1 == _HitsInCluster.at(j).station) Hits_In_Station[1].push_back(hitsin_nthstation);
              if(n-2 == _HitsInCluster.at(j).station) Hits_In_Station[2].push_back(hitsin_nthstation);
              //std::cout<<"hitsin_nthstation.strawhits = "<<hitsin_nthstation.strawhits<<std::endl;
          }
        //2 >= ComboHits [/station]
        size_t nCHsInStn_1 = Hits_In_Station[0].size();
        size_t nCHsInStn_2 = Hits_In_Station[1].size();
        size_t nCHsInStn_3 = Hits_In_Station[2].size();
        int nHitInStation = (int)nCHsInStn_1 + (int)nCHsInStn_2 + (int)nCHsInStn_3;
        *///if(!(nHitInStation >= 5)) continue;
        // (1st, 2nd, 3rd) = (CH>=1, CH>=1, CH>=1)
        //if(!((int)nCHsInStn_1 >= 1)) continue;
        //if(!((int)nCHsInStn_2 >= 1)) continue;
        //if(!((int)nCHsInStn_3 >= 1)) continue;

        // ----------------------------------------------------
          // Find triplet (Optimized using _stationData)
          // ----------------------------------------------------

          // 1. Clear local vectors for the 3 stations in this triplet
          std::vector<PhiZHit> Hits_In_Station[3];

          // 2. Define which stations we are looking at: n, n-1, n-2
          int targetStations[3] = {n, n - 1, n - 2};

          // 3. Loop over the 3 target stations (0=n, 1=n-1, 2=n-2)
          for (int k = 0; k < 3; ++k) {
              int stnIdx = targetStations[k];

              // Safety check: ensure station index is valid (0 to 17)
              if (stnIdx < 0 || stnIdx >= 18) continue;

              // 4. Loop over the 4 Faces in this station (Plane 0/1, Face 0/1)
              for (int f = 0; f < 4; ++f) {
                  // Access the pre-sorted list of indices for this face
                  const auto& faceHits = _data->stationData[stnIdx].fFaces[f].fHitIndices;

                  // 5. Retrieve the actual hit objects using the indices
                  for (int hitIndex : faceHits) {

                      // Access the master list directly by index
                      // NOTE: We make a COPY here so we can add it to the local list.
                      // If you want to modify 'used' flags later, you rely on the index match.
                      PhiZHit hitObj = _data->hitsInCluster.at(hitIndex);

                      // CRITICAL: Skip if this hit is already used by a previous segment
                      if (hitObj.used) continue;

                      // Add to the local list for this station
                      Hits_In_Station[k].push_back(hitObj);
                  }
              }
          }

          // ----------------------------------------------------
          // End of optimized collection
          // ----------------------------------------------------

          // [The rest of your code follows unchanged...]
          // 2 >= ComboHits [/station]
          size_t nCHsInStn_1 = Hits_In_Station[0].size();
          size_t nCHsInStn_2 = Hits_In_Station[1].size();
          size_t nCHsInStn_3 = Hits_In_Station[2].size();
          int nHitInStation = (int)nCHsInStn_1 + (int)nCHsInStn_2 + (int)nCHsInStn_3;
          // ...
/*      std::cout << "-----------------------------------" << std::endl;
      std::cout << "              Station               " << n        << std::endl;
      std::cout << "-----------------------------------" << std::endl;
        // Print informations for n-th and (n+1)-th stations
        std::cout<<"Station = "<<n<<std::endl;
       for(size_t p=0; p<Hits_In_Station[0].size(); p++){
          std::cout<<"phi/nStrawHits/station/plane/face/panel/x/y/z = "<<Hits_In_Station[0].at(p).phi<<"/"<<Hits_In_Station[0].at(p).strawhits<<"/"<<Hits_In_Station[0].at(p).station<<"/"<<Hits_In_Station[0].at(p).plane<<"/"<<Hits_In_Station[0].at(p).face<<"/"<<Hits_In_Station[0].at(p).panel<<"/"<<Hits_In_Station[0].at(p).x<<"/"<<Hits_In_Station[0].at(p).y<<"/"<<Hits_In_Station[0].at(p).z<<std::endl;
        }
        std::cout<<"Station = "<<n+1<<std::endl;
       for(size_t p=0; p<Hits_In_Station[1].size(); p++){
          std::cout<<"phi/nStrawHits/station/plane/face/panel/x/y/z = "<<Hits_In_Station[1].at(p).phi<<"/"<<Hits_In_Station[1].at(p).strawhits<<"/"<<Hits_In_Station[1].at(p).station<<"/"<<Hits_In_Station[1].at(p).plane<<"/"<<Hits_In_Station[1].at(p).face<<"/"<<Hits_In_Station[1].at(p).panel<<"/"<<Hits_In_Station[1].at(p).x<<"/"<<Hits_In_Station[1].at(p).y<<"/"<<Hits_In_Station[1].at(p).z<<std::endl;
        }
        std::cout<<"Station = "<<n+2<<std::endl;
       for(size_t p=0; p<Hits_In_Station[2].size(); p++){
          std::cout<<"phi/nStrawHits/station/plane/face/panel/x/y/z = "<<Hits_In_Station[2].at(p).phi<<"/"<<Hits_In_Station[2].at(p).strawhits<<"/"<<Hits_In_Station[2].at(p).station<<"/"<<Hits_In_Station[2].at(p).plane<<"/"<<Hits_In_Station[2].at(p).face<<"/"<<Hits_In_Station[2].at(p).panel<<"/"<<Hits_In_Station[2].at(p).x<<"/"<<Hits_In_Station[2].at(p).y<<"/"<<Hits_In_Station[2].at(p).z<<std::endl;
        }
*/
        //-------------------------------------------------------------
        //        Find segments in 3 consecutive stations
        //-------------------------------------------------------------
        //Segment candidates with MC true info
        std::vector<std::vector<PhiZHit>> segment_candidates;
        segment_candidates.clear();
        //Find segment candidate
        //Loop 1st station
        step00_findTriplets(Hits_In_Station, segment_candidates);
        // pairSearch: candidates in the upper station pair (n, n-1), and (1, 0) in the last window;
        // they compete with the 3-station candidates in step01
        // pairLowerVeto: candidates of the lower pair (n-1, n-2), used only as a veto in step01
        std::vector<std::vector<PhiZHit>> lower_pairs;
        if (_p.pairSearch) {
          step00_findPairs(Hits_In_Station[0], Hits_In_Station[1], segment_candidates);
          if (n == 2) step00_findPairs(Hits_In_Station[1], Hits_In_Station[2], segment_candidates);
          if (_p.pairLowerVeto && n > 2 && !segment_candidates.empty())
            step00_findPairs(Hits_In_Station[1], Hits_In_Station[2], lower_pairs);
        }

        // ==========================================================
        // INSERT PLOTTING HERE
        // This executes once per Station 'n', showing all candidates
        // found in the triplet (n, n-1, n-2)
        // ==========================================================
        std::cout<<"step_00_raw = "<<segment_candidates.size()<<std::endl;
        if (!segment_candidates.empty()) {
          recordStep("step00" , n, -1, segment_candidates);   // display only
             // Pass "step_00_raw" or similar as the stage name
             // 'tc' is the TimeCluster index, 'n' is the current Station index
        }
        if (!lower_pairs.empty()) {
          recordStep("step00L", n, -1, lower_pairs);          // display only: lower-pair candidates
          step01_applyLowerPairVeto(segment_candidates, lower_pairs);
          recordStep("step00V", n, -1, segment_candidates);   // display only: candidates after the veto
        }


        //-------------------------------------------------------------
        //        End Find segments in 3 consecutive stations
        //-------------------------------------------------------------




      //---------------------------------------------------------------------
      // Select several best candidates in 3 consecutive stations
      // Remove duplicat segments
      //---------------------------------------------------------------------
      std::vector<std::vector<PhiZHit>> ThisIsBestSegment;
      ThisIsBestSegment.clear();
      if(segment_candidates.size() != 0){
        // remove duplicate segments in 3 station based on hitID and fit each slope
        step01_removeDuplicateSegments(segment_candidates, ThisIsBestSegment, nHitInStation);
        recordStep("step01" , n, -1, ThisIsBestSegment);      // display only
        //plot_PhiVsZ_forEachStep(ThisIsBestSegment, "step_01", tc, n);
        /*std::cout<<"kimo_step1"<<std::endl;
        for(int j=0; j<(int)ThisIsBestSegment.size(); j++){
          std::cout<<"j = "<<j<<std::endl;
          for(int k=0; k<(int)ThisIsBestSegment.at(j).size(); k++){
          std::cout<<"k/strawhits/hitIndice = "<<k<<"/"<<ThisIsBestSegment.at(j).at(k).strawhits<<"/"<<ThisIsBestSegment.at(j).at(k).hitIndice<<std::endl;
          }
        }*/
        // collect remaining hits in 3 station and add those hits to the segment
        step02_addHitsInTriplet(n, ThisIsBestSegment, nHitInStation);
        recordStep("step02" , n, -1, ThisIsBestSegment);      // display only
        //plot_PhiVsZ_forEachStep(ThisIsBestSegment, "step_02", tc, n);
        /*std::cout<<"kimo_step2"<<std::endl;
        for(int j=0; j<(int)ThisIsBestSegment.size(); j++){
          std::cout<<"j = "<<j<<std::endl;
          for(int k=0; k<(int)ThisIsBestSegment.at(j).size(); k++){
          std::cout<<"k/strawhits = "<<k<<"/"<<ThisIsBestSegment.at(j).at(k).strawhits<<std::endl;
          }
        }*/
        //---------------------------------------------------------------------
        // flag hits as "used" in  best candidates in 3 consecutive stations
        //---------------------------------------------------------------------
        for(int j=0; j<(int)ThisIsBestSegment.size(); j++){
          for(int k=0; k<(int)ThisIsBestSegment.at(j).size(); k++){
            ThisIsBestSegment.at(j).at(k).used = true;
            for(int l=0; l<(int)_data->hitsInCluster.size(); l++){
              if(_data->hitsInCluster.at(l).hitIndice == ThisIsBestSegment.at(j).at(k).hitIndice) _data->hitsInCluster.at(l).used = true;
            }
          }
        }
      }
        std::cout<<"step_01 = "<<ThisIsBestSegment.size()<<std::endl;
        // ========================================================
        // DEBUG PRINTOUT: Print hits inside ThisIsBestSegment
        // ========================================================
        std::cout << "\n========================================================================\n";
        std::cout << " [DEBUG] HITS IN ThisIsBestSegment (Station: " << n << ")\n";
        std::cout << " Total Segments: " << ThisIsBestSegment.size() << "\n";
        std::cout << "------------------------------------------------------------------------\n";
        std::cout << std::left
                  << std::setw(10) << "SegIdx"
                  << std::setw(10) << "HitIdx"
                  << std::setw(10) << "Station"
                  << std::setw(12) << "X [mm]"
                  << std::setw(12) << "Y [mm]"
                  << std::setw(12) << "Z [mm]"
                  << std::setw(12) << "Phi [rad]" << "\n";
        std::cout << "------------------------------------------------------------------------\n";

        // Outer loop: iterate through each segment
        for (size_t seg_idx = 0; seg_idx < ThisIsBestSegment.size(); ++seg_idx) {
            // Inner loop: iterate through the hits within this specific segment
            for (const auto& h : ThisIsBestSegment[seg_idx]) {
                double phi = std::atan2(h.y, h.x); // Calculate phi for the printout
                std::cout << std::left
                          << std::setw(10) << seg_idx
                          << std::setw(10) << h.hitIndice
                          << std::setw(10) << h.station
                          << std::setw(12) << std::fixed << std::setprecision(3) << h.x
                          << std::setw(12) << std::fixed << std::setprecision(3) << h.y
                          << std::setw(12) << std::fixed << std::setprecision(3) << h.z
                          << std::setw(12) << std::fixed << std::setprecision(4) << phi << "\n";
            }
        }
        std::cout << "========================================================================\n";
        // ========================================================
        // ========================================================
        std::cout<<"statin = "<<n<<std::endl;
        if (!ThisIsBestSegment.empty()) {
        }
      //---------------------------------------------------------------------
      // Before extending the slope, flag hits already used in best candidates
      //---------------------------------------------------------------------
      for(int j=0; j<(int)all_ThisIsBestSegment.size(); j++){
        for(int k=0; k<(int)all_ThisIsBestSegment.at(j).size(); k++){
          all_ThisIsBestSegment.at(j).at(k).used = true;
          for(int l=0; l<(int)_data->hitsInCluster.size(); l++){
            if(_data->hitsInCluster.at(l).hitIndice == all_ThisIsBestSegment.at(j).at(k).hitIndice) _data->hitsInCluster.at(l).used = true;
          }
        }
      }
      //---------------------------------------------------------------------
      // extend the slope to only +/-1 neighboring station and then, add hits to the segment and fit the segment
      //---------------------------------------------------------------------
      std::cout<<" Hussain = "<<n<<std::endl;
      std::cout<<" ThisIsBestSegment.size() = "<<ThisIsBestSegment.size()<<std::endl;
      std::cout<<" all_ThisIsBestSegment.size() = "<<all_ThisIsBestSegment.size()<<std::endl;
      if (!all_ThisIsBestSegment.empty()) {
        for (auto &seg : all_ThisIsBestSegment) {
          ThisIsBestSegment.push_back(seg);
        }
      }
      std::cout<<" After ThisIsBestSegment.size() = "<<ThisIsBestSegment.size()<<std::endl;
      if(ThisIsBestSegment.size() == 0) continue;
      step03_extendToNeighbourStations(ThisIsBestSegment, n, nHitInStation);
      recordStep("step03" , n, -1, ThisIsBestSegment);        // display only
      /*std::cout<<"kimo_step3"<<std::endl;
      for(int j=0; j<(int)ThisIsBestSegment.size(); j++){
        std::cout<<"j = "<<j<<std::endl;
        for(int k=0; k<(int)ThisIsBestSegment.at(j).size(); k++){
        std::cout<<"k/strawhits/hitIndice = "<<k<<"/"<<ThisIsBestSegment.at(j).at(k).strawhits<<"/"<<ThisIsBestSegment.at(j).at(k).hitIndice<<std::endl;
        }
      }*/
      // falg hits as used
      for(int j=0; j<(int)ThisIsBestSegment.size(); j++){
        for(int k=0; k<(int)ThisIsBestSegment.at(j).size(); k++){
          ThisIsBestSegment.at(j).at(k).used = true;
          for(int l=0; l<(int)_data->hitsInCluster.size(); l++){
            if(_data->hitsInCluster.at(l).hitIndice == ThisIsBestSegment.at(j).at(k).hitIndice) _data->hitsInCluster.at(l).used = true;
          }
        }
      }
      std::cout<<"step_03 = "<<ThisIsBestSegment.size()<<std::endl;
        if (!ThisIsBestSegment.empty()) {
      }
      // falg hits as used and removed used hits in other segments to protect hits already used for other station cycle
      //std::cout<<" Here ThisIsBestSegment.size() = "<<ThisIsBestSegment.size()<<std::endl;
      //ev5_select_best_segments_step_030(ThisIsBestSegment, ThisIsBestSegment_Diag);
      //std::cout<<"kimo_step30"<<std::endl;
      //std::cout<<"ThisIsBestSegment size = "<<ThisIsBestSegment.size()<<std::endl;
      /*for(int j=0; j<(int)ThisIsBestSegment.size(); j++){
        std::cout<<"j = "<<j<<std::endl;
        for(int k=0; k<(int)ThisIsBestSegment.at(j).size(); k++){
        std::cout<<"k/strawhits/hitIndice = "<<k<<"/"<<ThisIsBestSegment.at(j).at(k).strawhits<<"/"<<ThisIsBestSegment.at(j).at(k).hitIndice<<std::endl;
        }
      }*/
      // extend the slope to neighboring and then, add hits to the segment and fit the segment
      //ev5_select_best_segments_step_03A(ThisIsBestSegment, ThisIsBestSegment_Diag, nHitInStation, thre_residual);
      _data->segmentHits.clear();
      _data->segmentHits = ThisIsBestSegment;
      //if(n == 8 or n == 7)
      //plot_PhiVsZ_forEachStep(_segmentHits, "step_030", tc, n);
      /*std::cout<<"kimo_step3A"<<std::endl;
      std::cout<<"ThisIsBestSegment size = "<<ThisIsBestSegment.size()<<std::endl;
      for(int j=0; j<(int)ThisIsBestSegment.size(); j++){
        std::cout<<"j = "<<j<<std::endl;
        for(int k=0; k<(int)ThisIsBestSegment.at(j).size(); k++){
        std::cout<<"k/strawhits/hitIndice = "<<k<<"/"<<ThisIsBestSegment.at(j).at(k).strawhits<<"/"<<ThisIsBestSegment.at(j).at(k).hitIndice<<std::endl;
        }
      }*/
      //plot_PhiVsZ_forEachStep(ThisIsBestSegment, "step_03", tc, n);
      // extend the slope to neighboring, allowing 2 gapped station and then, add hits to the segment and fit the segment
      //ev5_select_best_segments_step_031(ThisIsBestSegment, ThisIsBestSegment_Diag, nHitInStation, thre_residual);
      //plot_PhiVsZ_forEachStep(ThisIsBestSegment, "step_031", tc, n);
      /*std::cout<<"kimo_step31"<<std::endl;
      for(int j=0; j<(int)ThisIsBestSegment.size(); j++){
        std::cout<<"j = "<<j<<std::endl;
        for(int k=0; k<(int)ThisIsBestSegment.at(j).size(); k++){
        std::cout<<"k/strawhits/hitIndice = "<<k<<"/"<<ThisIsBestSegment.at(j).at(k).strawhits<<"/"<<ThisIsBestSegment.at(j).at(k).hitIndice<<std::endl;
        }
      }*/
      //if Segments >= 2, remove duplicate segments based on hitID
      //ev5_select_best_segments_step_04(ThisIsBestSegment, ThisIsBestSegment_Diag, nHitInStation, thre_residual);
      //plot_PhiVsZ_forEachStep(ThisIsBestSegment, "step_04", tc, n);
      /*std::cout<<"kimo_step4"<<std::endl;
      for(int j=0; j<(int)ThisIsBestSegment.size(); j++){
        std::cout<<"j = "<<j<<std::endl;
        for(int k=0; k<(int)ThisIsBestSegment.at(j).size(); k++){
        std::cout<<"k/strawhits/hitIndice = "<<k<<"/"<<ThisIsBestSegment.at(j).at(k).strawhits<<"/"<<ThisIsBestSegment.at(j).at(k).hitIndice<<std::endl;
        }
      }*/
      //if Segments >= 2, remove duplicate segments based on slope value and fraction of overlapped hits
      //ev5_select_best_segments_step_05(ThisIsBestSegment, ThisIsBestSegment_Diag, nHitInStation, thre_residual);
      //plot_PhiVsZ_forEachStep(ThisIsBestSegment, "step_05", tc, n);
      _data->segmentHits = ThisIsBestSegment;
      /*std::cout<<"kimo_step5"<<std::endl;
      for(int j=0; j<(int)ThisIsBestSegment.size(); j++){
        std::cout<<"j = "<<j<<std::endl;
        for(int k=0; k<(int)ThisIsBestSegment.at(j).size(); k++){
        std::cout<<"k/strawhits/hitIndice = "<<k<<"/"<<ThisIsBestSegment.at(j).at(k).strawhits<<"/"<<ThisIsBestSegment.at(j).at(k).hitIndice<<std::endl;
        }
      }*/
      //-------------------------------
      // Fill best candidate
      //-------------------------------
      if (!all_ThisIsBestSegment.empty()) all_ThisIsBestSegment.clear();
      for(int j=0; j<(int)ThisIsBestSegment.size(); j++){
        all_ThisIsBestSegment.push_back(ThisIsBestSegment.at(j));
      }
      std::cout<<"Fill best size = "<<all_ThisIsBestSegment.size()<<std::endl;
      for(int j=0; j<(int)all_ThisIsBestSegment.size(); j++){
        std::cout<<"j = "<<j<<std::endl;
        for(int k=0; k<(int)all_ThisIsBestSegment.at(j).size(); k++){
        //std::cout<<"k/strawhits/hitIndice = "<<k<<"/"<<all_ThisIsBestSegment.at(j).at(k).strawhits<<"/"<<all_ThisIsBestSegment.at(j).at(k).hitIndice<<std::endl;
        }
      }
      //break;
      }
      //-------------------------------
      // End loop on stations
      //-------------------------------

      _data->segmentHits.clear();
      _data->segmentHits = all_ThisIsBestSegment;
      recordStep("step04" , -1, -1, all_ThisIsBestSegment);   // display only
      std::cout<<"End loop on stations"<<std::endl;
      for(int j=0; j<(int)_data->segmentHits.size(); j++){
        std::cout<<"j = "<<j<<std::endl;
        for(int k=0; k<(int)_data->segmentHits.at(j).size(); k++){
        std::cout<<"k/hitIndice = "<<k<<"/"<<_data->segmentHits.at(j).at(k).hitIndice<<std::endl;
        }
      }
      //plot_PhiVsZ_forEachStep(_segmentHits, "step_06", tc, 999);
      /*std::cout<<"kimo_step6_before"<<std::endl;
      for(int j=0; j<(int)_segmentHits.size(); j++){
        std::cout<<"j = "<<j<<std::endl;
        for(int k=0; k<(int)_segmentHits.at(j).size(); k++){
        std::cout<<"k/hitIndice = "<<k<<"/"<<_segmentHits.at(j).at(k).hitIndice<<std::endl;
        }
      }*/
      std::cout<<"step04 size = "<<_data->segmentHits.size()<<std::endl;
      // falg hits as used and removed used hits in other segments to protect hits already used for other station cycle
      //std::cout<<" Here ThisIsBestSegment.size() = "<<ThisIsBestSegment.size()<<std::endl;
      step05_resolveSharedHits(all_ThisIsBestSegment);
      _data->segmentHits.clear();
      _data->segmentHits = all_ThisIsBestSegment;
      recordStep("step05" , -1, -1, all_ThisIsBestSegment);   // display only
      //std::cout<<"kimo_step6A"<<std::endl;
      //std::cout<<"ThisIsBestSegment size = "<<ThisIsBestSegment.size()<<std::endl;
      /*for(int j=0; j<(int)ThisIsBestSegment.size(); j++){
        std::cout<<"j = "<<j<<std::endl;
        for(int k=0; k<(int)ThisIsBestSegment.at(j).size(); k++){
        std::cout<<"k/strawhits/hitIndice = "<<k<<"/"<<ThisIsBestSegment.at(j).at(k).strawhits<<"/"<<ThisIsBestSegment.at(j).at(k).hitIndice<<std::endl;
        }
      }*/
      std::cout<<"step05_resolveSharedHits size = "<<_data->segmentHits.size()<<std::endl;
      // remove duplicate segments based on hitID. remove segments based on slope value, fraction of overlapped hits, and Chi2/NDF
      step06_removeOverlappingSegments(all_ThisIsBestSegment, thre_residual);
      _data->segmentHits.clear();
      _data->segmentHits = all_ThisIsBestSegment;
      recordStep("step06" , -1, -1, all_ThisIsBestSegment);   // display only
      std::cout<<"step06_removeOverlappingSegments size = "<<_data->segmentHits.size()<<std::endl;
      for(int j=0; j<(int)_data->segmentHits.size(); j++){
        std::cout<<"size = "<<all_ThisIsBestSegment.at(j).size()<<std::endl;
        //for(int k=0; k<(int)_segmentHits.at(j).size(); k++){
        //std::cout<<"k/hitIndice = "<<k<<"/"<<_segmentHits.at(j).at(k).hitIndice<<std::endl;
        //}
      }
      // ------------------------------------------------------------
      // Remove redundant or overlapping segments from the list of candidate "best segments".
      // If two segments share many of the same hits, keep only the better one (based on #hits or chi2).
      // This operates at the "segment" level, not the "hit" level.
      // Steps:
//   1. Loop over all pairs of segments.
//   2. Compare each pair with compareSegments().
//   3. If they are unique (little/no overlap) -> keep both.
//   4. If they overlap strongly:
//        - Prefer the one with more hits (if difference > threshold).
//        - If similar #hits, choose the one with lower chi2.
//   5. Remove the worse segment from the vectors.
// ------------------------------------------------------------
      removeRedundantSegments(all_ThisIsBestSegment, thre_residual);
      _data->segmentHits.clear();
      _data->segmentHits = all_ThisIsBestSegment;
      recordStep("cleanup", -1, -1, all_ThisIsBestSegment);   // display only
      //plot_PhiVsZ_forEachStep(_segmentHits, "step_06", tc, 999);
      // (the re-synchronization of the former diag segments with the hit segments is
      //  no longer needed: the fit information now travels with each hit)

      _data->segmentHits.clear();
      _data->segmentHits = all_ThisIsBestSegment;
      std::cout<<"merge segments based on slope value size = "<<_data->segmentHits.size()<<std::endl;
      for(int j=0; j<(int)_data->segmentHits.size(); j++){
        std::cout<<"size = "<<all_ThisIsBestSegment.at(j).size()<<std::endl;
        //for(int k=0; k<(int)_segmentHits.at(j).size(); k++){
        //std::cout<<"k/hitIndice = "<<k<<"/"<<_segmentHits.at(j).at(k).hitIndice<<std::endl;
        //}
      }

      //ckeck if segment has hits > 5
      const size_t minHits = 5;

        for (int j = (int)all_ThisIsBestSegment.size() - 1; j >= 0; --j) {
          if (all_ThisIsBestSegment.at(j).size() < minHits) {
            all_ThisIsBestSegment.erase(all_ThisIsBestSegment.begin() + j);
          }
        }
        _data->segmentHits.clear();
              _data->segmentHits = all_ThisIsBestSegment;
      recordStep("minHits", -1, -1, all_ThisIsBestSegment);   // display only
      // pre-merge segments (helixSplitMerged): mergeSegmentsAll sets segmentIndex = index in this list
      _preMergeSegments = all_ThisIsBestSegment;
      for (size_t s = 0; s < _preMergeSegments.size(); ++s)
        for (auto& h : _preMergeSegments[s]) { h.nturn = 0; h.segmentIndex = (int) s; h.used = true; }


      // merge segments based on slope value, phi range. remove overlapped hits in the segments based on hitID
      //int number_of_merged_segments = 0;
      //ev5_select_best_segments_step_07(all_BestSegmentInfo, all_ThisIsBestSegment, all_ThisIsBestSegment_Diag, thre_residual, number_of_merged_segments);
      //_segmentHits.clear();
      //_segmentHits = all_ThisIsBestSegment;
      // merge segments based on slope value, phi range. remove overlapped hits in the segments based on hitID
      //int number_of_merged_segments = 0;
      //mergeSegmentsAll(all_BestSegmentInfo, all_ThisIsBestSegment, all_ThisIsBestSegment_Diag, thre_residual, number_of_merged_segments);
      double cut_thre_residual = 2.0;//[rad]
      mergeSegmentsAll(all_ThisIsBestSegment, cut_thre_residual);
      // safety check: at most one hit per face in every segment (see PhiZSegment)
      for (size_t j = 0; j < all_ThisIsBestSegment.size(); ++j) {
        int ns = PhiZSegment::nSharedFaces(all_ThisIsBestSegment[j]);
        if (ns > 0) std::cout << "[WARN] PhiZSeedFinder: segment " << j << " has "
                              << ns << " face(s) with more than one hit\n";
      }
      _data->segmentHits.clear();
      _data->segmentHits = all_ThisIsBestSegment;
      recordStep("final"  , -1, -1, all_ThisIsBestSegment);   // display only
      std::cout<<"mergeSegmentsAll size = "<<_data->segmentHits.size()<<std::endl;


// Print header once
// Column widths (adjust as needed)
const int W1 = 12;
const int W = 14;

// Print header once
std::cout
  << "-------------------------------------------------------------------------------------------------------------\n"
  << std::left
  << std::setw(W1) << "#Segment"
  << std::setw(W1) << "k"
  << std::setw(W)  << "hitIndice"
  << std::setw(W)  << "hitID"
  << std::setw(W)  << "station"
  << std::setw(W)  << "plane"
  << std::setw(W)  << "face"
  << std::setw(W)  << "panel"
  << std::setw(W)  << "segmentIndex"
  << std::setw(W)  << "used"
  << std::setw(W)  << "nturn"
  << std::setw(W)  << "strawhits"
  << std::setw(W)  << "x"
  << std::setw(W)  << "y"
  << std::setw(W)  << "z"
  << std::setw(W)  << "phi"
  << std::setw(W)  << "phiDiag"
  << std::setw(W)  << "helixPhi"
  << std::setw(W)  << "circleError2"
  << std::setw(W)  << "helixPhiError2"
  << "\n"
  << "-------------------------------------------------------------------------------------------------------------\n";

for (size_t j = 0; j < _data->segmentHits.size(); ++j) {
  for (size_t k = 0; k < _data->segmentHits[j].size(); ++k) {

    const auto& h = _data->segmentHits[j][k];

    // For x, y, z: print with 2 decimal places
std::cout << std::left
    << std::setw(W1) << j
    << std::setw(W1) << k
    << std::setw(W)  << h.hitIndice
    << std::setw(W)  << h.hitID
    << std::setw(W)  << h.station
    << std::setw(W)  << h.plane
    << std::setw(W)  << h.face
    << std::setw(W)  << h.panel
    << std::setw(W)  << h.segmentIndex
    << std::setw(W)  << h.used
    << std::setw(W)  << h.nturn
    << std::setw(W)  << h.strawhits
    << std::setw(W)  << std::fixed << std::setprecision(2) << h.x
    << std::setw(W)  << std::fixed << std::setprecision(2) << h.y
    << std::setw(W)  << std::fixed << std::setprecision(2) << h.z
    << std::setw(W)  << h.phi
    << std::setw(W)  << h.phiDiag
    << std::setw(W)  << h.helixPhi
    << std::setw(W)  << h.circleError2
    << std::setw(W)  << h.helixPhiError2
    << "\n";
  }
}


      //std::cout<<"number_of_merged_segments = "<<number_of_merged_segments<<std::endl;
      //std::cout<<"number_of_merged_segments = "<<_segmentHits.size()<<std::endl;
/*      // remove duplicate merged segments (in case)
      std::cout<<"ev5_select_best_segments_step_07"<<std::endl;
      std::cout<<"all_ThisIsBestSegment.size() = "<<all_ThisIsBestSegment.size()<<std::endl;
      for(int j=0; j<(int)all_ThisIsBestSegment.size(); j++){
        for(int k=0; k<(int)all_ThisIsBestSegment.at(j).size(); k++){
          std::cout<<"all_ThisIsBestSegment.at(j).hitIndice = "<<all_ThisIsBestSegment.at(j).at(k).hitIndice<<std::endl;
        }
      }
      ev5_select_best_segments_step_08(all_ThisIsBestSegment, all_ThisIsBestSegment_Diag, thre_residual, number_of_merged_segments);
*/


      //fill
      _data->segmentHits.clear();
      _data->segmentHits = all_ThisIsBestSegment;

      //print



}//end findSegments


//-----------------------------------------------------------------------------
// helix seed of a fitted segment (moved from PhiZSeedFinder::produce)
//-----------------------------------------------------------------------------
//-----------------------------------------------------------------------------
// (e) physical range check and (f) tracker-phi slope check of the helix circle.
// (e) a particle with enough hits loops inside the tracker, so the circle must stay inside the
//     outer wall (d+R <= helixMaxDplusR), and it comes from the target region or from a decay
//     near the axis, so the circle must come close to the axis (d-R <= helixMaxDminusR).
// (f) on a circle, the azimuth about the axis advances in the same sense as the phase about the
//     centre for points at r^2 > d^2 - R^2; the hits of a segment are compared: the sign of their
//     phase slope (about the circle centre) must agree with the sign of their tracker-phi slope.
// A failing circle is refitted to the used hits (weights 1/circleError2 of the helix fit), with
// the centre restricted to the region where both checks pass (grid scan, then refinement).
// (g) target constraint, following the stopping-target point of AgnosticHelixFinder
//     (useStoppingTarget: the point (0, 0) is used as a triplet point of the seed circle, see
//     AgnosticHelixFinder::tcHitsFill and initSeedCircle). Here the point (0, 0) is added to the
//     circle fit of the helix as a pseudo-hit with error helixTargetSigma (residual d - R), and
//     every helix passing passHelixCuts is refitted. It decides the circle of a short arc, where
//     the hits alone allow both senses of curvature (wrong helicity). helixTargetSigma = 200 mm
//     keeps particles not coming from the target (d - R of several 100 mm) almost unaffected.
//-----------------------------------------------------------------------------
  bool PhiZSeedFinderAlg::checkHelixCircle(double& xC, double& yC, double& rC) {
    if (!_p.helixRangeCheck && !_p.helixPhiSlopeCheck && !_p.helixTargetConstraint) return false;
    if (_circleCheckFirstPass) return false;
    // (g) target constraint: the axis point (0, 0) is added to the circle fit as a pseudo-hit
    //     with error helixTargetSigma; its residual is d - R
    const bool   useTarget = _p.helixTargetConstraint;
    const double wT        = useTarget ? 1./(_p.helixTargetSigma*_p.helixTargetSigma) : 0.;

    std::vector<const cHit*> hits;
    for (const auto& h : _data->tcHits) if (h.used) hits.push_back(&h);
    if (hits.size() < 3) return false;

    // unweighted slope of the phase about (cx, cy) vs z, hits sorted in z, sequential unwrapping
    auto slopeOf = [](const std::vector<const cHit*>& hs, double cx, double cy) {
      double prev = 0, sz = 0, sp = 0, szz = 0, szp = 0;
      int n = 0;
      for (auto h : hs) {
        double p = std::atan2(h->y - cy, h->x - cx);
        if (n > 0) { double d = p - prev; d -= 2*M_PI*std::round(d/(2*M_PI)); p = prev + d; }
        prev = p; sz += h->z; sp += p; szz += h->z*h->z; szp += h->z*p; n++;
      }
      const double D = n*szz - sz*sz;
      return D > 0 ? (n*szp - sz*sp)/D : 0.;
    };

    // (f) segments with a significant tracker-phi slope
    struct SegSlope { std::vector<const cHit*> hits; int trkSign; };
    std::vector<SegSlope> segs;
    if (_p.helixPhiSlopeCheck) {
      std::map<int, std::vector<const cHit*>> bySeg;
      for (auto h : hits) bySeg[h->segmentIndice].push_back(h);
      for (auto& kv : bySeg) {
        if (kv.second.size() < 3) continue;
        std::sort(kv.second.begin(), kv.second.end(), [](const cHit* a, const cHit* b) { return a->z < b->z; });
        const double s = slopeOf(kv.second, 0., 0.);
        if (std::fabs(s) < _p.helixPhiSlopeMin) continue;
        segs.push_back({kv.second, s > 0 ? 1 : -1});
      }
    }
    // hits of the agreeing segments minus hits of the disagreeing ones
    auto slopeVote = [&](double cx, double cy) {
      int v = 0;
      for (const auto& sg : segs) {
        const int hs = slopeOf(sg.hits, cx, cy) > 0 ? 1 : -1;
        v += (hs == sg.trkSign ? 1 : -1) * (int) sg.hits.size();
      }
      return v;
    };
    auto inRange = [&](double cx, double cy, double r) {
      if (!_p.helixRangeCheck) return true;
      const double d = std::hypot(cx, cy);
      return d + r <= _p.helixMaxDplusR && d - r <= _p.helixMaxDminusR;
    };
    auto allowed = [&](double cx, double cy, double r) {
      if (!inRange(cx, cy, r)) return false;
      if (!segs.empty() && slopeVote(cx, cy) < 0) return false;
      return true;
    };
    if (!useTarget && allowed(xC, yC, rC)) return false;

    // refit: for a given centre, R = weighted mean distance; minimise sum w (dist - R)^2
    auto bestR = [&](double cx, double cy) {
      double sw = 0, swd = 0;
      for (auto h : hits) { const double w = 1./h->circleError2; sw += w; swd += w*std::hypot(h->x - cx, h->y - cy); }
      sw += wT; swd += wT*std::hypot(cx, cy);
      return swd/sw;
    };
    auto chi2 = [&](double cx, double cy, double r) {
      double c = 0;
      for (auto h : hits) { const double dr = std::hypot(h->x - cx, h->y - cy) - r; c += dr*dr/h->circleError2; }
      const double dT = std::hypot(cx, cy) - r;
      c += wT*dT*dT;
      return c;
    };
    bool   found = false;
    double bx = 0, by = 0, br = 0, bc = 0;
    auto test = [&](double cx, double cy) {
      const double r = bestR(cx, cy);
      if (!allowed(cx, cy, r)) return;
      const double c = chi2(cx, cy, r);
      if (!found || c < bc) { found = true; bx = cx; by = cy; br = r; bc = c; }
    };
    const double lim = _p.helixRangeCheck ? _p.helixMaxDplusR : 1500.;
    for (double cx = -lim; cx <= lim; cx += 10.)
      for (double cy = -lim; cy <= lim; cy += 10.) test(cx, cy);
    if (found) {
      for (double step : {1.0, 0.1}) {
        const double x0 = bx, y0 = by;
        for (int i = -10; i <= 10; i++)
          for (int j = -10; j <= 10; j++) test(x0 + i*step, y0 + j*step);
      }
    }

    const double d0 = std::hypot(xC, yC);
    if (!found) {
      std::cout << std::format("checkHelixCircle: circle ({:.1f}, {:.1f}) R {:.1f} d+R {:.1f} d-R {:.1f} vote {} fails, no allowed circle\n",
                               xC, yC, rC, d0 + rC, d0 - rC, segs.empty() ? 0 : slopeVote(xC, yC));
      return false;
    }
    const double d1 = std::hypot(bx, by);
    std::cout << std::format("checkHelixCircle: circle ({:.1f}, {:.1f}) R {:.1f} d+R {:.1f} d-R {:.1f} vote {} -> "
                             "({:.1f}, {:.1f}) R {:.1f} d+R {:.1f} d-R {:.1f} vote {} chi2/n {:.3f} nhits {} target {}\n",
                             xC, yC, rC, d0 + rC, d0 - rC, segs.empty() ? 0 : slopeVote(xC, yC),
                             bx, by, br, d1 + br, d1 - br, segs.empty() ? 0 : slopeVote(bx, by), bc/hits.size(), hits.size(), useTarget);
    xC = bx; yC = by; rC = br;
    _circleOverride = true;
    _ovX0 = bx; _ovY0 = by; _ovR = br; _ovChi2Dof = bc/hits.size();
    return true;
  }

  void PhiZSeedFinderAlg::setHelixParameters(HelixSeed& Hs, double& DPhiDZ, bool& Wrapped) {
        double xC = _circleOverride ? _ovX0 : _circleFitter.x0();
        double yC = _circleOverride ? _ovY0 : _circleFitter.y0();
        double rC = _circleOverride ? _ovR  : _circleFitter.radius();
        Hs._helix._radius   = rC;
        Hs._helix._rcent    = sqrt(xC*xC + yC*yC);
        Hs._helix._fcent    = polyAtan2(yC, xC);

        // --- Z-Phi Line Fit Parameters ---
        DPhiDZ = _lineFitter.dydx();
        Hs._helix._fz0 = _lineFitter.y0();

        // Apply 2*Pi wrapping to fz0
        Wrapped = false;
        if (Hs._helix._fz0 >  M_PI) { Hs._helix._fz0 -= 2 * M_PI; Wrapped = true; }
        if (Hs._helix._fz0 < -M_PI) { Hs._helix._fz0 += 2 * M_PI; Wrapped = true; }

        // Hs._helix._lambda = 1.0 / _lineFitter.dydx(); // Preserved comment
        // Hs._helix._fz0    = fz0;                     // Preserved comment

        Hs._helix._lambda    = 1.0 / DPhiDZ;
        Hs._helix._chi2dZPhi = _lineFitter.chi2Dof();
        Hs._helix._chi2dXY   = _circleOverride ? _ovChi2Dof : _circleFitter.chi2DofCircle();
        Hs._helix._helicity  = (Hs._helix._lambda > 0) ? Helicity::poshel : Helicity::neghel;
  }

  void PhiZSeedFinderAlg::setHelixHits(int Tc, HelixSeed& Hs) {
    const TimeCluster* tculster = &_data->tccol->at(Tc);
    Hs._t0 = tculster->_t0;
    Hs._hhits.setParent(_data->chcol->parent());
    ::LsqSums2 fitter;
    for (size_t m = 0; m < _data->tcHits.size(); m++) {
      if(_data->tcHits[m].used == false) continue;
      int hitIndice = _data->tcHits[m].hitIndice;
      const ComboHit* hit = &_data->chcol->at(hitIndice);
      fitter.addPoint(hit->pos().z(), hit->correctedTime(), 1 / (hit->timeRes() * hit->timeRes()));
      ComboHit hhit(*hit);
      //hhit._hphi = 33.33;
      hhit._hphi = _data->tcHits[m].helixPhi;
      Hs._hhits.push_back(hhit);
    }
    //float eDepAvg = Hs._hhits.eDepAvg();
    Hs._t0 = TrkT0(fitter.y0(), fitter.y0Err());
    // helixT0FixedSlope: the free fit of t(z) extrapolates the hits of a short segment to z = 0 and its slope
    // can be unphysical (even negative) with one early or late hit; fit only the offset, with dt/dz fixed
    // to 1/vz of the helix for a downstream particle with beta = 1: vz = c |lambda| / sqrt(R^2 + lambda^2)
    const double lam = std::fabs(Hs._helix._lambda);
    const double rad = Hs._helix._radius;
    // helixT0SlopeTol > 0: the fixed slope is used only when the free slope differs from it by more than
    // helixT0SlopeTol*dtdz (a free fit with a physical slope is kept)
    bool useFixed = _p.helixT0FixedSlope && lam > 0 && rad > 0;
    if (useFixed && _p.helixT0SlopeTol > 0) {
      const double dtdz = std::sqrt(rad*rad + lam*lam)/(lam*299.792458);
      useFixed = !(std::fabs(fitter.dydx() - dtdz) <= _p.helixT0SlopeTol*dtdz);
    }
    if (useFixed) {
      const double dtdz = std::sqrt(rad*rad + lam*lam)/(lam*299.792458);   // [ns/mm]
      double sw = 0, swt = 0;
      for (const auto& hhit : Hs._hhits) {
        const double w = 1./(hhit.timeRes()*hhit.timeRes());
        sw  += w;
        swt += w*(hhit.correctedTime() - dtdz*hhit.pos().z());
      }
      if (sw > 0) Hs._t0 = TrkT0(swt/sw, 1./std::sqrt(sw));
    }
    Hs._status.merge(TrkFitFlag::helixOK);
    Hs._status.merge(TrkFitFlag::APRHelix);
  }

  bool PhiZSeedFinderAlg::passHelixCuts(const HelixSeed& Hs) const {
    // written as in the original "if (chi2 > 5) continue;" (a NaN chi2 passes)
    if (Hs._helix._chi2dXY   > _p.helixMaxChi2XY  ) return false;
    if (Hs._helix._chi2dZPhi > _p.helixMaxChi2ZPhi) return false;
    if ((int) Hs.hits().size() < _p.helixMinHits  ) return false;   // final helix: >= helixMinHits ComboHits
    return true;
  }

//-----------------------------------------------------------------------------
// display only: keep the hits of the segments after a step of the segment
// search (when _data->recordSteps is set); does not change the segments
//-----------------------------------------------------------------------------
  void PhiZSeedFinderAlg::recordStep(const char* Step, int Iteration, int Pass,
                                     const std::vector<std::vector<PhiZHit>>& Segments) {
    if (! _data->recordSteps) return;
    PhiZSeedFinderTypes::PhiZStepSnapshot snap;
    snap.step      = Step;
    snap.tc        = _currentTC;
    snap.iteration = Iteration;
    snap.pass      = Pass;
    for (const auto& seg : Segments) {
      std::vector<int> hits;
      for (const auto& h : seg) hits.push_back(h.hitIndice);
      snap.segments.push_back(hits);
    }
    _data->stepSnapshots.push_back(snap);
  }
}
