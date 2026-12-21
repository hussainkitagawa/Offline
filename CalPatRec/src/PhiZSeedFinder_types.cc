///////////////////////////////////////////////////////////////////////////////
//
///////////////////////////////////////////////////////////////////////////////
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/CalPatRec/inc/ChannelID.hh"
#include "Offline/CalPatRec/inc/PhiZSeedFinder_types.hh"

using CalPatRec::ChannelID;

namespace mu2e {
  namespace PhiZSeedFinderTypes {

//-----------------------------------------------------------------------------
    Data_t::Data_t() {
        //        fListOfSeeds    [is].reserve(100);
    }
//-----------------------------------------------------------------------------
// only fListOfSeeds contains new'ed memory,
// the ManagedList destructor should handle that
//-----------------------------------------------------------------------------
    Data_t::~Data_t() {
    }

//-----------------------------------------------------------------------------
// do not deallocate memory used by fListOfSeeds, re-use it
//-----------------------------------------------------------------------------
    void Data_t::InitEvent(const art::Event* Evt, int DebugLevel) {
      event      = Evt;
      debugLevel = DebugLevel;

//-----------------------------------------------------------------------------
// in case of a vector, 'clear()' erases it
//-----------------------------------------------------------------------------
//      fListOfDeltaCandidates.clear();
//-----------------------------------------------------------------------------
// proton candidates will be reinitialized one by one, as needed
// just set the number of used ones to zero...
//-----------------------------------------------------------------------------
//      fListOfProtonCandidates.clear();

    }

  }
}
