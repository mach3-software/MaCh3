#include "Utils/IOUtils.h"
#ifdef __GLIBC__
#include <malloc.h>
#elif defined(__APPLE__)
#include <malloc/malloc.h>
#endif

_MaCh3_Safe_Include_Start_ //{
#include <ROOT/RDataFrame.hxx>
#include <ROOT/RConfig.hxx>
_MaCh3_Safe_Include_End_ //}

namespace M3 {
// **************************************************************************
TFile* Open(const std::string& Name, const std::string& Type, const std::string& File, const int Line) {
// **************************************************************************
  TFile* OutFile = new TFile(Name.c_str(), Type.c_str());

  // Check if the file is successfully opened and usable
  if (OutFile->IsZombie()) {
    MACH3LOG_ERROR("Failed to open file: {}", Name);
    std::string lowerType = Type;
    std::transform(lowerType.begin(), lowerType.end(), lowerType.begin(), ::tolower);
    if (lowerType == "recreate") {
      MACH3LOG_ERROR("Check if directory exist");
    }
    delete OutFile;
    throw MaCh3Exception(File, Line);
  }
  return OutFile;
}

// ***************************************************************************
void EnableROOTMultiThreading() {
// ***************************************************************************
  #ifdef MULTITHREAD
  auto nThreads = GetNThreads();
  const bool IMTWasEnabled = ROOT::IsImplicitMTEnabled();
  if(!IMTWasEnabled) ROOT::EnableImplicitMT(nThreads);
  #endif
}

// ***************************************************************************
void DisableROOTMultiThreading() {
// ***************************************************************************
  const bool IMTWasEnabled = ROOT::IsImplicitMTEnabled();
  if(IMTWasEnabled) ROOT::DisableImplicitMT();
}

// ***************************************************************************
void TrimMemory() {
// ***************************************************************************
  #ifdef __GLIBC__
  [[maybe_unused]] const int Released = malloc_trim(0);
  MACH3LOG_DEBUG("malloc_trim returned {}", Released);
  #elif defined(__APPLE__)
  [[maybe_unused]] const size_t Released = malloc_zone_pressure_relief(nullptr, 0);
  MACH3LOG_DEBUG("malloc_zone_pressure_relief released {:.2f} MB", Released / 1048576.0);
  #endif
}
} //end M3 namespace
