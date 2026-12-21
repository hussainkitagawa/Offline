//-----------------------------------------------------------------------------
// TEMP study (not to be committed): append the KinKal tracks (KalSeeds) of the event with
// their MC composition to the PhiZ MC dump file written by PhiZSeedFinder
// (PHIZ_MCDUMP_<run>_<subrun>_<event>.txt). Does nothing when PHIZ_MCDUMP is not set.
//
// line format:
//   TRACK k kalmanOK kalmanConverged chi2 ndof fitcon p_front t0 nactive nall best nbest : sim:count ...
// the MC particle of a straw hit is that of its earliest StrawGasStep (as in the PhiZ dump)
//-----------------------------------------------------------------------------
#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "fhiclcpp/ParameterSet.h"

#include "Offline/RecoDataProducts/inc/KalSeed.hh"
#include "Offline/RecoDataProducts/inc/TrkFitFlag.hh"
#include "Offline/MCDataProducts/inc/StrawDigiMC.hh"

#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>

namespace mu2e {
  class PhiZTrackDump : public art::EDAnalyzer {
  public:
    explicit PhiZTrackDump(fhicl::ParameterSet const& pset) :
      art::EDAnalyzer(pset),
      _kalSeedTag(pset.get<std::string>("kalSeedCollTag", "KKDmuPar")),
      _sdmcTag   (pset.get<std::string>("strawDigiMCCollTag", "compressDigiMCs")) {}

    void analyze(art::Event const& event) override {
      const char* base = getenv("PHIZ_MCDUMP");
      if (!base) return;
      FILE* fo = fopen(Form(event), "a");
      if (!fo) return;
      art::Handle<KalSeedCollection> ksH;
      event.getByLabel(art::InputTag(_kalSeedTag), ksH);
      art::Handle<StrawDigiMCCollection> sdmcH;
      event.getByLabel(art::InputTag(_sdmcTag), sdmcH);
      const StrawDigiMCCollection* sdmc = sdmcH.isValid() ? sdmcH.product() : nullptr;
      if (!ksH.isValid()) { fprintf(fo, "NOTRACKCOLL %s\n", _kalSeedTag.c_str()); fclose(fo); return; }
      for (size_t k = 0; k < ksH->size(); k++) {
        const KalSeed& ks = ksH->at(k);
        std::map<int, int> cnt;
        int nact = 0, nall = 0;
        for (auto const& h : ks.hits()) {
          nall++;
          if (!h.flag().hasAllProperties(StrawHitFlag::active)) continue;
          nact++;
          int id = -1;
          if (sdmc && h.index() < sdmc->size()) {
            auto const& step = (*sdmc)[h.index()].earlyStrawGasStep();
            if (step.isNonnull()) id = step->simParticle()->id().asInt();
          }
          cnt[id]++;
        }
        int best = -1, nb = 0;
        for (auto& kv : cnt) if (kv.second > nb) { best = kv.first; nb = kv.second; }
        double p = ks.segments().empty() ? 0 : ks.segments().front().mom();
        fprintf(fo, "TRACK %zu %d %d %.2f %d %.4g %.2f %.1f %d %d %d %d :", k,
                (int) ks.status().hasAllProperties(TrkFitFlag::kalmanOK),
                (int) ks.status().hasAllProperties(TrkFitFlag::kalmanConverged),
                ks.chisquared(), ks.nDOF(), ks.fitConsistency(), p, ks.t0Val(), nact, nall, best, nb);
        for (auto& kv : cnt) fprintf(fo, " %d:%d", kv.first, kv.second);
        fprintf(fo, "\n");
      }
      fclose(fo);
    }

  private:
    std::string Form(art::Event const& event) const {
      char buf[1024];
      snprintf(buf, sizeof(buf), "%s_%d_%d_%d.txt", getenv("PHIZ_MCDUMP"), (int) event.run(), (int) event.subRun(), (int) event.event());
      return buf;
    }
    FILE* fopen(const std::string& name, const char* mode) const { return std::fopen(name.c_str(), mode); }
    std::string _kalSeedTag, _sdmcTag;
  };
}

DEFINE_ART_MODULE(mu2e::PhiZTrackDump)
