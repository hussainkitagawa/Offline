//
// PhiZLeftoverSearch: step (a) of the leftover helix search of PhiZSeedFinder (see the header)
//
//   Step a.1 circle: votes for the circle center, mode 0: every pair of hits with the axis point (0, 0)
//            (stopping target) defines a circle; mode 1: every hit triplet. The center of the largest 3x3-bin
//            peak is the mean of its votes, the radius the median distance of the voting hits; all hits within
//            circleTol of the circle are kept.
//   Step a.2 phi-z: the slope dphi/dz is scanned (minSlope..maxSlope, both signs); for each slope the phases
//            phi - slope*z fill a histogram; the largest peak (most hits, then smallest residual sum) gives the
//            line; hits within phiTol of it are kept, one per face (smallest residual).
//   Step a.3 a candidate with >= minHits hits is returned with its line; its hits are removed and the search
//            restarts. A peak without a candidate is masked (at most maxFail), at most maxCand candidates.
//
#include "Offline/CalPatRec/inc/PhiZLeftoverSearch.hh"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>

namespace mu2e {

  using PhiZSeedFinderTypes::PhiZHit;
  using PhiZSeedFinderTypes::PhiZSegment;

//-----------------------------------------------------------------------------
PhiZLeftoverSearch::Params PhiZLeftoverSearch::fromConfig(const Config& c) {
  Params p;
  p.enable      = c.enable();
  p.mode        = c.mode();
  p.bin         = c.bin();
  p.minR        = c.minR();
  p.maxR        = c.maxR();
  p.minPairDist = c.minPairDist();
  p.circleTol   = c.circleTol();
  p.phiTol      = c.phiTol();
  p.minSlope    = c.minSlope();
  p.maxSlope    = c.maxSlope();
  p.slopeStep   = c.slopeStep();
  p.minHits     = c.minHits();
  p.maxCand     = c.maxCand();
  p.maxFail     = c.maxFail();
  p.phiHint     = c.phiHint();
  p.debugLevel  = c.debugLevel();
  return p;
}

//-----------------------------------------------------------------------------
std::vector<PhiZLeftoverSearch::Candidate> PhiZLeftoverSearch::find(const std::vector<PhiZHit>& hits) const {
  std::vector<Candidate> out;
  std::vector<PhiZHit> H(hits);

  const double B    = _p.bin;
  const double half = _p.maxR;                     // centers within |x|, |y| < maxR
  const int    NB   = (int) std::ceil(2*half/B);
  auto faceKey = [](const PhiZHit& h) { return PhiZSegment::faceIndex(h); };
  auto wrapPi  = [](double a) { a = std::fmod(a + M_PI, 2*M_PI); if (a < 0) a += 2*M_PI; return a - M_PI; };
  std::set<int> dead;                                 // masked center bins (ix*NB + iy)
  int nCand = 0, nFail = 0;

  while ((int) H.size() >= _p.minHits && nCand < _p.maxCand && nFail < _p.maxFail) {
    const int n = H.size();
    // Step a.1: circle-center votes
    struct Vote { int bin; double cx, cy; int a, b, c; };
    std::vector<Vote> votes;
    std::vector<int>  hist(NB*NB, 0);
    auto addVote = [&](double cx, double cy, int a, int b, int c) {
      const double R = std::hypot(cx, cy);
      if (_p.mode == 0 && (R < _p.minR || R > _p.maxR)) return;
      const int ix = (int) std::floor((cx + half)/B), iy = (int) std::floor((cy + half)/B);
      if (ix < 0 || iy < 0 || ix >= NB || iy >= NB) return;
      hist[ix*NB + iy]++;
      votes.push_back({ix*NB + iy, cx, cy, a, b, c});
    };
    for (int i = 0; i < n; ++i) {
      for (int j = i + 1; j < n; ++j) {
        if (faceKey(H[i]) == faceKey(H[j])) continue;
        const double x1 = H[i].x, y1 = H[i].y, x2 = H[j].x, y2 = H[j].y;
        if (std::hypot(x1 - x2, y1 - y2) < _p.minPairDist) continue;
        if (_p.mode == 0) {
          // circle through (0, 0), p1, p2: c.p1 = |p1|^2/2, c.p2 = |p2|^2/2
          const double det = 2*(x1*y2 - x2*y1);
          if (std::fabs(det) < 1e-6) continue;
          const double r1 = x1*x1 + y1*y1, r2 = x2*x2 + y2*y2;
          addVote((r1*y2 - r2*y1)/det, (x1*r2 - x2*r1)/det, i, j, -1);
        } else {
          for (int k = j + 1; k < n; ++k) {
            if (faceKey(H[k]) == faceKey(H[i]) || faceKey(H[k]) == faceKey(H[j])) continue;
            const double x3 = H[k].x, y3 = H[k].y;
            if (std::hypot(x1 - x3, y1 - y3) < _p.minPairDist || std::hypot(x2 - x3, y2 - y3) < _p.minPairDist) continue;
            const double d = 2*(x1*(y2 - y3) + x2*(y3 - y1) + x3*(y1 - y2));
            if (std::fabs(d) < 1e-6) continue;
            const double s1 = x1*x1 + y1*y1, s2 = x2*x2 + y2*y2, s3 = x3*x3 + y3*y3;
            const double cx = (s1*(y2 - y3) + s2*(y3 - y1) + s3*(y1 - y2))/d;
            const double cy = (s1*(x3 - x2) + s2*(x1 - x3) + s3*(x2 - x1))/d;
            const double R  = std::hypot(x1 - cx, y1 - cy);
            if (R < _p.minR || R > _p.maxR) continue;
            addVote(cx, cy, i, j, k);
          }
        }
      }
    }
    // peak of 3x3 bins (masked bins excluded as centers)
    int best = -1, bestSum = 0;
    for (int ix = 0; ix < NB; ++ix) for (int iy = 0; iy < NB; ++iy) {
      if (dead.count(ix*NB + iy)) continue;
      int sum = 0;
      for (int dx = -1; dx <= 1; ++dx) for (int dy = -1; dy <= 1; ++dy) {
        const int jx = ix + dx, jy = iy + dy;
        if (jx >= 0 && jy >= 0 && jx < NB && jy < NB) sum += hist[jx*NB + jy];
      }
      if (sum > bestSum) { bestSum = sum; best = ix*NB + iy; }
    }
    if (best < 0 || bestSum < 3) break;
    const int bx = best/NB, by = best%NB;
    double cx = 0, cy = 0; int nv = 0;
    std::set<int> voters;
    for (const auto& v : votes) {
      if (std::abs(v.bin/NB - bx) > 1 || std::abs(v.bin%NB - by) > 1) continue;
      cx += v.cx; cy += v.cy; ++nv;
      voters.insert(v.a); voters.insert(v.b); if (v.c >= 0) voters.insert(v.c);
    }
    cx /= nv; cy /= nv;
    std::vector<double> dv;
    for (int k : voters) dv.push_back(std::hypot(H[k].x - cx, H[k].y - cy));
    std::nth_element(dv.begin(), dv.begin() + dv.size()/2, dv.end());
    const double R = dv[dv.size()/2];
    std::vector<int> onCircle;
    for (int k = 0; k < n; ++k)
      if (std::fabs(std::hypot(H[k].x - cx, H[k].y - cy) - R) < _p.circleTol) onCircle.push_back(k);

    // Step a.2: phi-z line scan
    std::vector<int> cand;
    double bestS = 0, bestP = 0;
    if ((int) onCircle.size() >= _p.minHits) {
      std::vector<double> phi(onCircle.size());
      for (size_t m = 0; m < onCircle.size(); ++m) phi[m] = std::atan2(H[onCircle[m]].y - cy, H[onCircle[m]].x - cx);
      const int NP = std::max(8, (int) std::floor(2*M_PI/_p.phiTol));
      const double pb = 2*M_PI/NP;
      int bestN = 0; double bestRes = 1e30;
      std::vector<int> ph(NP);
      for (double sAbs = _p.minSlope; sAbs <= _p.maxSlope + 1e-12; sAbs += _p.slopeStep) {
        for (int sgn = -1; sgn <= 1; sgn += 2) {
          const double sl = sgn*sAbs;
          std::fill(ph.begin(), ph.end(), 0);
          for (size_t m = 0; m < onCircle.size(); ++m) {
            const double r = wrapPi(phi[m] - sl*H[onCircle[m]].z) + M_PI;
            ph[std::min(NP - 1, (int)(r/pb))]++;
          }
          for (int b = 0; b < NP; ++b) {
            const int cnt = ph[b] + ph[(b + 1)%NP];   // window of two bins: [b, b+2) * pb
            if (cnt < bestN || cnt < 3) continue;
            // phase: circular mean of the residuals in the window, residual sum for the tie
            const double lo = b*pb - M_PI;
            double ss = 0, cc = 0;
            for (size_t m = 0; m < onCircle.size(); ++m) {
              const double r = wrapPi(phi[m] - sl*H[onCircle[m]].z);
              if (std::fabs(wrapPi(r - (lo + pb))) < pb) { ss += std::sin(r); cc += std::cos(r); }
            }
            const double p0 = std::atan2(ss, cc);
            double res = 0; int nIn = 0;
            for (size_t m = 0; m < onCircle.size(); ++m) {
              const double d = std::fabs(wrapPi(phi[m] - sl*H[onCircle[m]].z - p0));
              if (d < _p.phiTol) { res += d; ++nIn; }
            }
            if (nIn > bestN || (nIn == bestN && res < bestRes)) { bestN = nIn; bestRes = res; bestS = sl; bestP = p0; }
          }
        }
      }
      // hits on the line, one per face
      std::map<int, std::pair<double,int>> perFace;
      for (size_t m = 0; m < onCircle.size(); ++m) {
        const double d = std::fabs(wrapPi(phi[m] - bestS*H[onCircle[m]].z - bestP));
        if (d >= _p.phiTol) continue;
        const int f = faceKey(H[onCircle[m]]);
        auto it = perFace.find(f);
        if (it == perFace.end() || d < it->second.first) perFace[f] = {d, onCircle[m]};
      }
      for (const auto& kv : perFace) cand.push_back(kv.second.second);
    }

    // Step a.3: return the candidate, or mask the peak
    if ((int) cand.size() < _p.minHits) {
      for (int dx = -1; dx <= 1; ++dx) for (int dy = -1; dy <= 1; ++dy) dead.insert((bx + dx)*NB + (by + dy));
      ++nFail;
      continue;
    }
    Candidate c;
    for (int k : cand) c.hits.push_back(H[k]);
    std::sort(c.hits.begin(), c.hits.end(), [](const PhiZHit& a, const PhiZHit& b) { return a.z < b.z; });
    c.cx = cx; c.cy = cy; c.R = R; c.slope = bestS; c.phi0 = bestP;
    c.nOnCircle = onCircle.size(); c.nLeft = n;
    out.push_back(c);
    std::set<int> rm(cand.begin(), cand.end());
    std::vector<PhiZHit> rest;
    for (int k = 0; k < n; ++k) if (!rm.count(k)) rest.push_back(H[k]);
    H.swap(rest);
    ++nCand;
  }
  return out;
}
}
