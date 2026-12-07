// Command-line driver of obdeect's local trigger kernel (obdeect/src/camera/cpp/include/obdeect/camera/trigger.hpp).
//
// The kernel is header-only and has no Python binding; this driver builds a CameraModel with the
// trigger parameters given on stdin, evaluates evaluate_trigger() on the given signal matrix and
// prints the result. Used by adapters/trigger_kernels.py (driver mode) and its tests.
//
// Input (whitespace separated, one record per line group, in this order):
//   kind <analog_sum|majority|digital_sum>
//   sampling_rate_ghz npix nsteps dt t0 pedestal
//   enabled <npix ints>
//   trigger_disabled <npix ints>
//   params threshold clipping gate_length hysteresis delay time_over_threshold sigsum_over_threshold
//          gate_strict output_amplitude rise fall multiplicity_offset min_time min_sigsum asum_offset
//   asum_shape <n> <n values>
//   dsum_pedsub dsum_pre_clipping dsum_shape_offset dsum_offset dsum_ignore_below dsum_zero_clip
//          prescale_num prescale_den presum_shift presum_max
//   dsum_shape <n> <n ints>
//   ngroups
//   per group: multiplicity npix <npix pixel ids> <npix required 0/1> presum <0|1>
//              if presum=1: per member: <k> <k source ids>
//   signal: npix rows of nsteps values (integers for digital_sum)
// Output:
//   triggered <0|1> time <ns or nan> first_group <g>
//   group <g> fired <0|1> time <ns or nan>   (one line per group)

#include "obdeect/camera/trigger.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <type_traits>
#include <iostream>
#include <limits>
#include <string>

using namespace obdeect::camera;

namespace {

std::string read_word() {
  std::string w;
  std::cin >> w;
  if (!std::cin) {
    std::fprintf(stderr, "driver: unexpected end of input\n");
    std::exit(2);
  }
  return w;
}

template <typename T> T read_num() {
  std::string w = read_word();
  if constexpr (std::is_floating_point_v<T>) {
    return static_cast<T>(std::stod(w));
  } else {
    return static_cast<T>(std::stoll(w));
  }
}

} // namespace

int main() {
  CameraModel m;
  m.name = "driver";
  Trigger &t = m.trigger;

  std::string kind = read_word();
  if (kind == "analog_sum") {
    t.kind = TriggerKind::analog_sum;
  } else if (kind == "majority") {
    t.kind = TriggerKind::majority;
  } else if (kind == "digital_sum") {
    t.kind = TriggerKind::digital_sum;
  } else {
    std::fprintf(stderr, "driver: unknown kind %s\n", kind.c_str());
    return 2;
  }

  m.electronics.sampling_rate = read_num<double>();
  const auto npix = read_num<std::size_t>();
  const auto nsteps = read_num<std::size_t>();
  const double dt = read_num<double>();
  const double t0 = read_num<double>();
  const double pedestal = read_num<double>();

  read_word(); // "enabled"
  m.pixels.x.assign(npix, 0.0);
  m.pixels.y.assign(npix, 0.0);
  m.pixels.enabled.assign(npix, 0);
  for (std::size_t p = 0; p < npix; ++p) {
    m.pixels.enabled[p] = static_cast<std::uint8_t>(read_num<int>());
  }
  read_word(); // "trigger_disabled"
  t.pixel_trigger_disabled.assign(npix, 0);
  for (std::size_t p = 0; p < npix; ++p) {
    t.pixel_trigger_disabled[p] = static_cast<std::uint8_t>(read_num<int>());
  }
  read_word(); // "params"
  t.threshold = read_num<double>();
  t.clipping = read_num<double>();
  t.gate_length = read_num<double>();
  t.hysteresis = read_num<double>();
  t.delay = read_num<double>();
  t.time_over_threshold = read_num<double>();
  t.sigsum_over_threshold = read_num<double>();
  t.gate_strict = read_num<int>() != 0;
  t.output_amplitude = read_num<double>();
  t.output_rise_time = read_num<double>();
  t.output_fall_time = read_num<double>();
  t.multiplicity_offset = read_num<double>();
  t.min_time = read_num<double>();
  t.min_sigsum = read_num<double>();
  t.asum_offset = read_num<double>();
  t.time_step = dt;

  read_word(); // "asum_shape"
  const auto n_asum = read_num<std::size_t>();
  t.asum_shape.resize(n_asum);
  for (auto &v : t.asum_shape) {
    v = read_num<double>();
  }

  read_word(); // "dsum_pedsub" ... header
  t.dsum_pedsub = read_num<int>() != 0;
  t.dsum_pre_clipping = read_num<std::int64_t>();
  t.dsum_shape_offset = read_num<std::int64_t>();
  t.dsum_offset = read_num<double>();
  t.dsum_ignore_below = read_num<std::int64_t>();
  t.dsum_zero_clip = read_num<std::int64_t>();
  t.dsum_prescale[0] = read_num<std::int64_t>();
  t.dsum_prescale[1] = read_num<std::int64_t>();
  t.dsum_presum_shift = read_num<std::int64_t>();
  t.dsum_presum_max = read_num<std::int64_t>();

  read_word(); // "dsum_shape"
  const auto n_dsum = read_num<std::size_t>();
  t.dsum_shape.resize(n_dsum);
  for (auto &v : t.dsum_shape) {
    v = read_num<std::int64_t>();
  }

  const auto ngroups = read_num<std::size_t>();
  t.groups.resize(ngroups);
  for (auto &g : t.groups) {
    g.multiplicity = read_num<std::uint32_t>();
    const auto np = read_num<std::size_t>();
    g.pixels.resize(np);
    for (auto &p : g.pixels) {
      p = read_num<std::uint32_t>();
    }
    g.required.resize(np);
    for (auto &r : g.required) {
      r = static_cast<std::uint8_t>(read_num<int>());
    }
    if (read_num<int>() != 0) {
      g.presum_from.resize(np);
      for (auto &list : g.presum_from) {
        const auto k = read_num<std::size_t>();
        list.resize(k);
        for (auto &q : list) {
          q = read_num<std::uint32_t>();
        }
      }
    }
  }

  // Trigger kinds read the same shaping field; the curve is only validated by CameraModel.
  t.pulse_shape.x = {0.0, 1.0};
  t.pulse_shape.y = {1.0, 1.0};

  std::vector<double> signal(npix * nsteps, 0.0);
  for (std::size_t p = 0; p < npix; ++p) {
    for (std::size_t k = 0; k < nsteps; ++k) {
      signal[p * nsteps + k] = read_num<double>();
    }
  }

  TriggerInput in;
  in.signal = signal.data();
  in.n_pixels = npix;
  in.n_steps = nsteps;
  in.t0 = t0;
  in.dt = dt;
  in.pedestal = pedestal;

  TriggerResult out;
  try {
    evaluate_trigger(m, in, out);
  } catch (const std::exception &e) {
    std::fprintf(stderr, "driver: %s\n", e.what());
    return 3;
  }
  std::printf("triggered %d time %.12g first_group %u\n", out.triggered ? 1 : 0,
              out.time, out.first_group);
  for (std::size_t g = 0; g < out.group_fired.size(); ++g) {
    std::printf("group %zu fired %d time %.12g\n", g, out.group_fired[g] ? 1 : 0,
                out.group_time[g]);
  }
  return 0;
}
