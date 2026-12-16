// The Sophus C++ oracle (docs/PHASE1.md §7, docs/decisions/0072): reads corpus JSONL and writes one
// answer file per function id it answers. It never reads a reference and never scores;
// `cargo xtask conformance --oracle sophus` does, with the harness's exact metric.
//
//   sophus_runner --version                               the pin, one line: the result rows' subject_version
//   sophus_runner [--precision f32] --out DIR FILE.jsonl…  DIR/<id>.jsonl for each FILE whose id is answered
//
// An answer line is `{"id":N,"out":{"<field>":["<hex float>",…]}}`, fields flat in the reference's
// order (matrices column-major). In binary64 every record is answered with `Sophus::*<double>`;
// with `--precision f32` the `@f32` records alone, with `Sophus::*<float>` (docs/decisions/0077).
// `eig3` is the image's Eigen, `SelfAdjointEigenSolver<Matrix3<T>>` (docs/decisions/0083), and
// `eig_sym_n{4,9,16,24,40,64}` the same at N (docs/decisions/0111, 0118); `svd3`
// its `JacobiSVD<Matrix3<T>>` (docs/decisions/0101); `nearest_rotation` `SO3<T>::fitToSO3`
// (docs/decisions/0102); `rq3` its `HouseholderQR<Matrix3<T>>`, reversed (docs/decisions/0117).
// A record Sophus refuses (a failed `SOPHUS_ENSURE`, or Eigen's solver not converging) is answered
// with `nan` in every field: answered, so no stratum is the runner's choice, and non-finite, so it
// never sets a bar.
#include <gnu/libc-version.h>

#include <cstddef>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include <sophus/interpolate.hpp>

#include "convert.hpp"
#include "protocol.hpp"

#ifndef ORACLE_SOPHUS
#error "ORACLE_SOPHUS (the pinned Sophus version and commit) is set by the Dockerfile"
#endif

namespace oracle {
namespace {

// --- the ids -------------------------------------------------------------------------------------

// Which Jacobian an id asks for. Sophus has the left one and its inverse; the right ones are
// answered at the negated tangent, `J_r(τ) = J_l(−τ)` (docs/NUMERICS.md §1).
enum class Jacobian { Left, Right, LeftInverse, RightInverse };

template <class V>
V jacobian_tangent(Jacobian which, const V& tau) {
  return which == Jacobian::Right || which == Jacobian::RightInverse ? V(-tau) : tau;
}

bool is_inverse(Jacobian which) {
  return which == Jacobian::LeftInverse || which == Jacobian::RightInverse;
}

// The ids at the scalar `T`: every input narrowed to `T` (`convert.hpp`), every operation Sophus's
// at `T`.
template <class T>
struct At {
  using SO2 = Sophus::SO2<T>;
  using SE2 = Sophus::SE2<T>;
  using SO3 = Sophus::SO3<T>;
  using SE3 = Sophus::SE3<T>;
  using Sim3 = Sophus::Sim3<T>;

  static T number(const Fields& in, const std::string& key) { return narrow<T>(scalar(in, key)); }

  static Fields so3_jacobian(const Fields& in, Jacobian which) {
    const Eigen::Matrix<T, 3, 1> phi = jacobian_tangent(which, helicoid_to_sophus_vec3<T>(take(in, "phi", 3)));
    const Eigen::Matrix<T, 3, 3> j = is_inverse(which) ? SO3::leftJacobianInverse(phi) : SO3::leftJacobian(phi);
    return {{"J", sophus_to_helicoid_matrix3<T>(j)}};
  }

  static Fields se3_jacobian(const Fields& in, Jacobian which) {
    const typename SE3::Tangent tau =
        jacobian_tangent(which, helicoid_to_sophus_tangent<T>(take(in, "tau", 6), kSe3));
    const typename SE3::Adjoint j = is_inverse(which) ? SE3::leftJacobianInverse(tau) : SE3::leftJacobian(tau);
    return {{"J", sophus_to_helicoid_matrix<T>(j, kSe3)}};
  }

  static Fields se2_out(const SE2& g) {
    const Eigen::Matrix<T, 2, 1> t = g.translation();
    return {{"t", {static_cast<double>(t.x()), static_cast<double>(t.y())}}, {"z", sophus_to_helicoid_so2<T>(g.so2())}};
  }

  static Fields se3_out(const SE3& g) {
    return {{"q", sophus_to_helicoid_quat<T>(g.unit_quaternion())}, {"x", sophus_to_helicoid_vec3<T>(g.translation())}};
  }

  static SE2 se2_in(const Fields& in) { return helicoid_to_sophus_se2<T>(take(in, "z", 2), take(in, "t", 2)); }

  static SE3 se3_in(const Fields& in) { return helicoid_to_sophus_se3<T>(take(in, "q", 4), take(in, "x", 3)); }

  static Sim3 sim3_in(const Fields& in) {
    return helicoid_to_sophus_sim3<T>(take(in, "q", 4), take(in, "x", 3), scalar(in, "sigma"));
  }

  // Eigen's `SelfAdjointEigenSolver` at N, `eig3`'s answer at `eig_sym_n*`'s width.
  template <int N>
  static Fields eig_sym(const Fields& in) {
    const Eigen::SelfAdjointEigenSolver<Eigen::Matrix<T, N, N>> es(
        helicoid_to_eigen_matrix<T, N>(take(in, "A", static_cast<std::size_t>(N * N))));
    const HelicoidEig3 e = eigen_to_helicoid_eig<T, N>(es);
    return {{"V", e.v}, {"lambda", e.lambda}};
  }

  static Fields evaluate(const std::string& id, const Fields& in) {
    using J = Jacobian;
    if (id == "so2_exp") return {{"z", sophus_to_helicoid_so2<T>(SO2::exp(number(in, "theta")))}};
    if (id == "so2_log") return {{"theta", {static_cast<double>(helicoid_to_sophus_so2<T>(take(in, "z", 2)).log())}}};
    if (id == "se2_exp") return se2_out(SE2::exp(helicoid_to_sophus_tangent<T>(take(in, "tau", 3), kSe2)));
    if (id == "se2_log") return {{"tau", sophus_to_helicoid_tangent<T>(se2_in(in).log(), kSe2)}};
    if (id == "se2_ad") return {{"Ad", sophus_to_helicoid_matrix<T>(se2_in(in).Adj(), kSe2)}};
    if (id == "so3_exp") {
      return {{"q", sophus_to_helicoid_quat<T>(SO3::exp(helicoid_to_sophus_vec3<T>(take(in, "phi", 3))).unit_quaternion())}};
    }
    if (id == "so3_log") return {{"phi", sophus_to_helicoid_vec3<T>(helicoid_to_sophus_so3<T>(take(in, "q", 4)).log())}};
    if (id == "so3_act") {
      return {{"Rp", sophus_to_helicoid_vec3<T>(helicoid_to_sophus_so3<T>(take(in, "q", 4)) *
                                                 helicoid_to_sophus_vec3<T>(take(in, "p", 3)))}};
    }
    // `SO3(R)`: Eigen's quaternion of the matrix, after Sophus's orthogonality check.
    if (id == "so3_from_matrix") {
      const Vec r = take(in, "R", 9);
      Eigen::Matrix<T, 3, 3> m;
      for (int i = 0; i < 9; ++i) m.data()[i] = narrow<T>(r[static_cast<std::size_t>(i)]);
      return {{"q", sophus_to_helicoid_quat<T>(SO3(m).unit_quaternion())}};
    }
    if (id == "so3_jl") return so3_jacobian(in, J::Left);
    if (id == "so3_jr") return so3_jacobian(in, J::Right);
    if (id == "so3_jl_inv") return so3_jacobian(in, J::LeftInverse);
    if (id == "so3_jr_inv") return so3_jacobian(in, J::RightInverse);
    // `γ(X₀, X₁, t) = X₀ Exp(t Log(X₀⁻¹ X₁))` (docs/NUMERICS.md §10) is `Sophus::interpolate`.
    if (id == "so3_geodesic") {
      const SO3 q = Sophus::interpolate(helicoid_to_sophus_so3<T>(take(in, "q0", 4)),
                                        helicoid_to_sophus_so3<T>(take(in, "q1", 4)), number(in, "t"));
      return {{"q", sophus_to_helicoid_quat<T>(q.unit_quaternion())}};
    }
    if (id == "se3_geodesic") {
      return se3_out(Sophus::interpolate(helicoid_to_sophus_se3<T>(take(in, "q0", 4), take(in, "x0", 3)),
                                         helicoid_to_sophus_se3<T>(take(in, "q1", 4), take(in, "x1", 3)),
                                         number(in, "t")));
    }
    if (id == "sen3_exp_n1") return se3_out(SE3::exp(helicoid_to_sophus_tangent<T>(take(in, "tau", 6), kSe3)));
    if (id == "sen3_log_n1") return {{"tau", sophus_to_helicoid_tangent<T>(se3_in(in).log(), kSe3)}};
    if (id == "sen3_ad_n1") return {{"Ad", sophus_to_helicoid_matrix<T>(se3_in(in).Adj(), kSe3)}};
    if (id == "sen3_jl_n1") return se3_jacobian(in, J::Left);
    if (id == "sen3_jr_n1") return se3_jacobian(in, J::Right);
    if (id == "sen3_jl_inv_n1") return se3_jacobian(in, J::LeftInverse);
    if (id == "sen3_jr_inv_n1") return se3_jacobian(in, J::RightInverse);
    if (id == "sim3_exp") {
      const auto x = sophus_to_helicoid_sim3<T>(Sim3::exp(helicoid_to_sophus_tangent<T>(take(in, "tau", 7), kSim3)));
      return {{"q", x.q}, {"x", x.x}, {"sigma", {x.sigma}}};
    }
    if (id == "sim3_log") return {{"tau", sophus_to_helicoid_tangent<T>(sim3_in(in).log(), kSim3)}};
    if (id == "sim3_ad") return {{"Ad", sophus_to_helicoid_matrix<T>(sim3_in(in).Adj(), kSim3)}};
    if (id == "sim3_act") {
      return {{"Xp", sophus_to_helicoid_vec3<T>(sim3_in(in) * helicoid_to_sophus_vec3<T>(take(in, "p", 3)))}};
    }
    // Not Sophus's: the image's Eigen, the solver a Sophus user has (docs/decisions/0083).
    if (id == "eig3") {
      const Eigen::SelfAdjointEigenSolver<Eigen::Matrix<T, 3, 3>> es(helicoid_to_eigen_matrix3<T>(take(in, "A", 9)));
      const HelicoidEig3 e = eigen_to_helicoid_eig3<T>(es);
      return {{"V", e.v}, {"lambda", e.lambda}};
    }
    // `eig3`'s solver at N (docs/decisions/0111).
    if (id == "eig_sym_n4") return eig_sym<4>(in);
    if (id == "eig_sym_n9") return eig_sym<9>(in);
    if (id == "eig_sym_n16") return eig_sym<16>(in);
    if (id == "eig_sym_n24") return eig_sym<24>(in);
    if (id == "eig_sym_n40") return eig_sym<40>(in);
    if (id == "eig_sym_n64") return eig_sym<64>(in);
    // The image's Eigen too, signed by the runner (docs/decisions/0101).
    if (id == "svd3") {
      const Eigen::JacobiSVD<Eigen::Matrix<T, 3, 3>> svd(helicoid_to_eigen_matrix3<T>(take(in, "A", 9)),
                                                        Eigen::ComputeFullU | Eigen::ComputeFullV);
      const HelicoidSvd3 s = eigen_to_helicoid_svd3<T>(svd);
      return {{"U", s.u}, {"sigma", s.sigma}, {"V", s.v}};
    }
    if (id == "nearest_rotation") return {{"R", helicoid_nearest_rotation<T>(take(in, "M", 9))}};
    // The image's Eigen (docs/decisions/0117).
    if (id == "rq3") {
      const HelicoidRq3 f = helicoid_rq3<T>(take(in, "M", 9));
      return {{"U", f.u}, {"R", f.r}, {"valid", {f.valid}}};
    }
    throw std::logic_error("no evaluation of `" + id + "`");
  }
};

// One id: the fields and lengths it answers, which a refusal fills with `nan`, and whether it is
// answered in binary32: the ids whose corpus file has `@f32` strata (docs/decisions/0077).
struct Id {
  std::string name;
  std::vector<std::pair<std::string, std::size_t>> out;
  bool f32;
};

const std::vector<Id>& table() {
  static const std::vector<Id> ids = {
      {"so2_exp", {{"z", 2}}, false},
      {"so2_log", {{"theta", 1}}, false},
      {"se2_exp", {{"t", 2}, {"z", 2}}, false},
      {"se2_log", {{"tau", 3}}, false},
      {"se2_ad", {{"Ad", 9}}, false},
      {"so3_exp", {{"q", 4}}, false},
      {"so3_log", {{"phi", 3}}, false},
      {"so3_act", {{"Rp", 3}}, false},
      {"so3_from_matrix", {{"q", 4}}, true},
      {"so3_jl", {{"J", 9}}, false},
      {"so3_jr", {{"J", 9}}, false},
      {"so3_jl_inv", {{"J", 9}}, false},
      {"so3_jr_inv", {{"J", 9}}, false},
      {"so3_geodesic", {{"q", 4}}, false},
      {"se3_geodesic", {{"q", 4}, {"x", 3}}, false},
      {"sen3_exp_n1", {{"q", 4}, {"x", 3}}, false},
      {"sen3_log_n1", {{"tau", 6}}, false},
      {"sen3_ad_n1", {{"Ad", 36}}, false},
      {"sen3_jl_n1", {{"J", 36}}, false},
      {"sen3_jr_n1", {{"J", 36}}, false},
      {"sen3_jl_inv_n1", {{"J", 36}}, false},
      {"sen3_jr_inv_n1", {{"J", 36}}, false},
      {"sim3_exp", {{"q", 4}, {"x", 3}, {"sigma", 1}}, true},
      {"sim3_log", {{"tau", 7}}, true},
      {"sim3_ad", {{"Ad", 49}}, true},
      {"sim3_act", {{"Xp", 3}}, true},
      {"eig3", {{"V", 9}, {"lambda", 3}}, true},
      {"eig_sym_n4", {{"V", 16}, {"lambda", 4}}, true},
      {"eig_sym_n9", {{"V", 81}, {"lambda", 9}}, true},
      {"eig_sym_n16", {{"V", 256}, {"lambda", 16}}, true},
      {"eig_sym_n24", {{"V", 576}, {"lambda", 24}}, true},
      {"eig_sym_n40", {{"V", 1600}, {"lambda", 40}}, true},
      {"eig_sym_n64", {{"V", 4096}, {"lambda", 64}}, true},
      {"svd3", {{"U", 9}, {"sigma", 3}, {"V", 9}}, true},
      {"nearest_rotation", {{"R", 9}}, true},
      {"rq3", {{"U", 9}, {"R", 9}, {"valid", 1}}, true},
  };
  return ids;
}

// The id `name` answered at `f32` or not, or none.
const Id* find(const std::string& name, bool f32) {
  for (const Id& id : table()) {
    if (id.name == name && (id.f32 || !f32)) return &id;
  }
  return nullptr;
}

// --- the files -----------------------------------------------------------------------------------

// The answer to one record at `float` or `double`: Sophus's, its shape checked, or `nan`
// throughout if Sophus refuses.
Fields answer(const Id& id, const Fields& in, bool f32, std::size_t& refused) {
  Fields out;
  try {
    out = f32 ? At<float>::evaluate(id.name, in) : At<double>::evaluate(id.name, in);
  } catch (const Refused&) {
    ++refused;
    out = nan_fields(id.out);
  }
  check_shape(id.name, id.out, out);
  return out;
}

std::string pin() {
  std::ostringstream text;
  text << "sophus@" << ORACLE_SOPHUS << " eigen@" << EIGEN_WORLD_VERSION << '.' << EIGEN_MAJOR_VERSION << '.'
       << EIGEN_MINOR_VERSION << " gcc@" << __GNUC__ << '.' << __GNUC_MINOR__ << '.' << __GNUC_PATCHLEVEL__
       << " glibc@" << gnu_get_libc_version();
  return text.str();
}

}  // namespace
}  // namespace oracle

int main(int argc, char** argv) {
  std::size_t refused = 0;
  return oracle::run_main(
      argc, argv, "sophus_runner", true, oracle::pin(),
      [&](const std::string& stem, bool f32) -> oracle::EvalFn {
        const oracle::Id* id = oracle::find(stem, f32);
        if (id == nullptr) return {};
        return [id, f32, &refused](const oracle::Fields& in) { return oracle::answer(*id, in, f32, refused); };
      },
      [&](std::size_t answered, std::size_t skipped, bool f32) {
        std::cerr << "answered " << answered << " ids in " << (f32 ? "binary32" : "binary64") << "; " << refused
                  << " records refused (nan); " << skipped << " files of other ids skipped\n";
      });
}
