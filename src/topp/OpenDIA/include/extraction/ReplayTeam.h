// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Justin Sing $
// $Authors: Justin Sing $
// --------------------------------------------------------------------------

#pragma once

#include <cstddef>
#include <exception>

namespace OpenMS::OpenDIA
{
  // Only the producer advances RT cursors. Its tasks finish before a collector
  // reuses scratch space or the cache hands out the next spectrum.
  template<class Replay>
  void replayWithTeam(int threads, const Replay& replay)
  {
#if defined(_OPENMP) && _OPENMP >= 201511
    if (threads > 1)
    {
      std::exception_ptr error;
#pragma omp parallel num_threads(threads)
      {
#pragma omp single
        {
          try { replay(true); }
          catch (...) { error = std::current_exception(); }
        }
      }
      if (error) std::rethrow_exception(error);
      return;
    }
#endif
    replay(false);
  }

  template<int Chunk, class Body>
  void extractionLoop(std::ptrdiff_t count, int threads, bool in_replay, const Body& body)
  {
    if (threads <= 1 || count < 4 * Chunk)
    {
      for (std::ptrdiff_t i = 0; i < count; ++i) body(i);
      return;
    }
#if defined(_OPENMP) && _OPENMP >= 201511
    if (in_replay)
    {
#pragma omp taskloop grainsize(Chunk) shared(body)
      for (std::ptrdiff_t i = 0; i < count; ++i) body(i);
      return;
    }
#endif
#pragma omp parallel for num_threads(threads) schedule(dynamic, Chunk)
    for (std::ptrdiff_t i = 0; i < count; ++i) body(i);
  }
}
