// The basalt-headers oracle (docs/PHASE1.md §7, docs/decisions/0116 decision 4): reads corpus JSONL
// and writes one answer file per spline id it answers. It never reads a reference and never scores;
// `cargo xtask conformance --oracle basalt` does, with the harness's exact metric.
//
//   basalt_runner --version                 the pin, one line: the result rows' subject_version
//   basalt_runner --out DIR FILE.jsonl…     DIR/<id>.jsonl for each FILE whose id is answered
//
// Binary64 only: `CeresSplineHelper`'s weights are `double` whatever its knots' scalar, and
// `So3Spline`'s Jacobians call `Sophus::SO3d`.
//
// Each id is one function of `spline.hpp`. A record off the integer-nanosecond grid, or one basalt
// refuses, is answered `nan`: answered, so no stratum is the runner's choice, and non-finite, so it
// never sets a bar (docs/decisions/0072 decision 5).
#include <gnu/libc-version.h>

#include <cmath>
#include <cstddef>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "convert.hpp"
#include "protocol.hpp"
#include "spline.hpp"

#ifndef ORACLE_BASALT
#error "ORACLE_BASALT (the pinned basalt-headers commit) is set by the Dockerfile"
#endif
#ifndef ORACLE_SOPHUS
#error "ORACLE_SOPHUS (the pinned Sophus version and commit) is set by the Dockerfile"
#endif

namespace oracle {
namespace {

// --- the ids -------------------------------------------------------------------------------------

struct Id {
  std::string name;
  std::function<Fields(const Fields&)> evaluate;
  // The answer's shape for this record, from its order.
  std::function<Shape(const Fields&)> shape;
};

const std::vector<Id>& table() {
  const auto fixed = [](Shape s) { return [s](const Fields&) { return s; }; };
  const auto per_control = [](const char* key, std::size_t per, const char* field, std::size_t each) {
    return [=](const Fields& in) { return Shape{{field, order_of(in, key, per) * each}}; };
  };
  static const std::vector<Id> ids = {
      {"so3_spline_value", so3_rate<0>, fixed({{"q", 4}})},
      {"so3_spline_vel", so3_rate<1>, fixed({{"omega", 3}})},
      {"so3_spline_acc", so3_rate<2>, fixed({{"alpha", 3}})},
      {"so3_spline_value_jac", so3_jacobian<0>, per_control("q", 4, "jac", 9)},
      {"so3_spline_vel_jac", so3_jacobian<1>, per_control("q", 4, "jac", 9)},
      {"so3_spline_acc_jac", so3_jacobian<2>, per_control("q", 4, "jac", 9)},
      {"rn_spline_value", rn_rate<0>, fixed({{"p", 3}})},
      {"rn_spline_vel", rn_rate<1>, fixed({{"v", 3}})},
      {"rn_spline_acc", rn_rate<2>, fixed({{"a", 3}})},
      {"rn_spline_value_jac", rn_jacobian<0>, per_control("p", 3, "k", 1)},
      {"rn_spline_vel_jac", rn_jacobian<1>, per_control("p", 3, "k", 1)},
      {"rn_spline_acc_jac", rn_jacobian<2>, per_control("p", 3, "k", 1)},
      {"se3_spline_value", se3_rate<0>, fixed({{"q", 4}, {"x", 3}})},
      {"se3_spline_vel", se3_rate<1>, fixed({{"twist", 6}})},
      {"se3_spline_acc", se3_rate<2>, fixed({{"twist", 6}})},
      {"rn_spline_gram", rn_gram,
       [](const Fields& in) {
         const auto k = static_cast<std::size_t>(scalar(in, "k"));
         return Shape{{"g", k * k}};
       }},
  };
  return ids;
}

const Id* find(const std::string& name) {
  for (const Id& id : table()) {
    if (id.name == name) return &id;
  }
  return nullptr;
}

// --- the files -----------------------------------------------------------------------------------

struct Counts {
  std::size_t off_grid = 0, refused = 0;
};

// The answer to one record: basalt's, its shape checked, or `nan` throughout where it is refused.
Fields answer(const Id& id, const Fields& in, Counts& counts) {
  const Shape shape = id.shape(in);
  Fields out;
  try {
    out = id.evaluate(in);
  } catch (const Refused& e) {
    ++(dynamic_cast<const OffGrid*>(&e) ? counts.off_grid : counts.refused);
    out = nan_fields(shape);
  }
  check_shape(id.name, shape, out);
  return out;
}

std::string pin() {
  std::ostringstream text;
  text << "basalt-headers@" << ORACLE_BASALT << " sophus@" << ORACLE_SOPHUS << " eigen@" << EIGEN_WORLD_VERSION
       << '.' << EIGEN_MAJOR_VERSION << '.' << EIGEN_MINOR_VERSION << " gcc@" << __GNUC__ << '.' << __GNUC_MINOR__
       << '.' << __GNUC_PATCHLEVEL__ << " glibc@" << gnu_get_libc_version();
  return text.str();
}

}  // namespace
}  // namespace oracle

int main(int argc, char** argv) {
  oracle::Counts counts;
  return oracle::run_main(
      argc, argv, "basalt_runner", false, oracle::pin(),
      [&](const std::string& stem, bool) -> oracle::EvalFn {
        const oracle::Id* id = oracle::find(stem);
        if (id == nullptr) return {};
        return [id, &counts](const oracle::Fields& in) { return oracle::answer(*id, in, counts); };
      },
      [&](std::size_t answered, std::size_t skipped, bool) {
        std::cerr << "answered " << answered << " ids in binary64; " << counts.off_grid
                  << " records off the integer-nanosecond grid and " << counts.refused << " refused (nan); " << skipped
                  << " files of other ids skipped\n";
      });
}
