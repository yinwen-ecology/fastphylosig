#ifndef FASTPHYLOSIG_FP_CONTROLS_H
#define FASTPHYLOSIG_FP_CONTROLS_H

#include <array>
#include <cfenv>
#include <cstdint>

namespace fastphylosig {

using FPControls = std::array<std::uint64_t, 2>;

inline bool read_fp_controls(FPControls& out) {
  out[0] = static_cast<std::uint64_t>(std::fegetround());
#if defined(__GNUC__) && (defined(__i386__) || defined(__x86_64__))
  unsigned short cw;
  __asm__ __volatile__("fnstcw %0" : "=m"(cw));
  unsigned int mxcsr = 0;
#if defined(__SSE__)
  __asm__ __volatile__("stmxcsr %0" : "=m"(mxcsr));
#endif
  // Exclude sticky exceptions. Keep x87 precision and SSE flush controls.
  out[1] = (static_cast<std::uint64_t>(cw) << 32) | (mxcsr & ~0x3fu);
  return true;
#elif defined(__GNUC__) && defined(__aarch64__)
  __asm__ __volatile__("mrs %0, fpcr" : "=r"(out[1]));
  return true;
#else
  return false;
#endif
}

} // namespace fastphylosig

#endif
