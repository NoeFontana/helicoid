// The manif oracle (docs/PHASE1.md §7, docs/decisions/0075): reads corpus JSONL and writes one answer
// file per function id it answers. It never reads a reference and never scores;
// `cargo xtask conformance --oracle manif` does, with the harness's exact metric.
//
//   manif_runner --version                                the pin, one line: the result rows' subject_version
//   manif_runner [--precision f32] --out DIR FILE.jsonl…  DIR/<id>.jsonl for each FILE whose id is answered
//
// with `--precision f32` the `@f32` records alone, with `manif::SE3<float>` (docs/decisions/0077):
// `se3_inv_act` (0103) is the one id it answers that has them.
//
// An answer line is `{"id":N,"out":{"<field>":["<hex float>",…]}}`, fields flat in the reference's
// order (matrices column-major). A record manif refuses (it throws `manif::invalid_argument` or
// `manif::runtime_error`) is answered with `nan` in every field: answered, so no stratum is the
// runner's choice, and non-finite, so it never sets a bar.
#include <gnu/libc-version.h>

#include <cstddef>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "convert.hpp"
#include "protocol.hpp"

#ifndef ORACLE_MANIF
#error "ORACLE_MANIF (the pinned manif version and commit) is set by the Dockerfile"
#endif

namespace oracle {
namespace {

// --- the ids -------------------------------------------------------------------------------------

// Which Jacobian an id asks for: manif has all four, each its own formula (`ljac`, `rjac`,
// `ljacinv`, `rjacinv`), so none is answered through another.
enum class Jacobian { Left, Right, LeftInverse, RightInverse };

template <class T>
auto jacobian(const T& tau, Jacobian which) -> decltype(tau.ljac()) {
  switch (which) {
    case Jacobian::Left:
      return tau.ljac();
    case Jacobian::Right:
      return tau.rjac();
    case Jacobian::LeftInverse:
      return tau.ljacinv();
    case Jacobian::RightInverse:
      return tau.rjacinv();
  }
  throw std::logic_error("no such Jacobian");
}

Fields so3_jacobian(const Fields& in, Jacobian which) {
  const manif::SO3Tangentd phi(helicoid_to_manif_vec3(take(in, "phi", 3)));
  return {{"J", manif_to_helicoid_matrix3(jacobian(phi, which))}};
}

Fields se2_jacobian(const Fields& in, Jacobian which) {
  const manif::SE2Tangentd tau(helicoid_to_manif_tangent(take(in, "tau", 3), kSe2));
  return {{"J", manif_to_helicoid_matrix(jacobian(tau, which), kSe2)}};
}

Fields se3_jacobian(const Fields& in, Jacobian which) {
  const manif::SE3Tangentd tau(helicoid_to_manif_tangent(take(in, "tau", 6), kSe3));
  return {{"J", manif_to_helicoid_matrix(jacobian(tau, which), kSe3)}};
}

Fields se23_jacobian(const Fields& in, Jacobian which) {
  const manif::SE_2_3Tangentd tau(helicoid_to_manif_tangent(take(in, "tau", 9), kSe23));
  return {{"J", manif_to_helicoid_matrix(jacobian(tau, which), kSe23)}};
}

Fields se2_out(const manif::SE2d& g) {
  const HelicoidSe2 x = manif_to_helicoid_se2(g);
  return {{"t", x.t}, {"z", x.z}};
}

Fields sen3_out(const HelicoidSen3& x) { return {{"q", x.q}, {"x", x.x}}; }

// A chart's `local` `[φ; ρ]`, held as two fields.
Fields local_out(const Vec& tau) { return {{"phi", {tau[0], tau[1], tau[2]}}, {"rho", {tau[3], tau[4], tau[5]}}}; }

manif::SE2d se2_in(const Fields& in) { return helicoid_to_manif_se2(take(in, "z", 2), take(in, "t", 2)); }

manif::SE3d se3_in(const Fields& in, const std::string& q, const std::string& x) {
  return helicoid_to_manif_se3(take(in, q, 4), take(in, x, 3));
}

manif::SE_2_3d se23_in(const Fields& in) { return helicoid_to_manif_se23(take(in, "q", 4), take(in, "x", 6)); }

SO3xR3 so3xr3_in(const Fields& in, const std::string& q, const std::string& x) {
  return helicoid_to_manif_so3xr3(take(in, q, 4), take(in, x, 3));
}

// The inverse action (docs/decisions/0103) as manif composes it: `X.inverse().act(p)`, the
// action's Jacobian chained with `inverse`'s, the composition helicoid's pair replaces. manif's
// Jacobians are right ones; the left one is the right one times manif's `adj()` of the inverse,
// `J_l = J_r Ad_{X⁻¹}`, since `Exp(τ) X = X Exp(Ad_{X⁻¹} τ)`.
Fields so3_inv_act(const Fields& in) {
  const manif::SO3d r = helicoid_to_manif_so3(take(in, "q", 4));
  manif::SO3d::Jacobian j_inv;
  const manif::SO3d ri = r.inverse(j_inv);
  Eigen::Matrix3d j_act, j_p;
  const Eigen::Vector3d x = ri.act(helicoid_to_manif_vec3(take(in, "p", 3)), j_act, j_p);
  const Eigen::Matrix3d jr = j_act * j_inv;
  const Eigen::Matrix3d jl = jr * ri.adj();
  return {{"Rinv_p", manif_to_helicoid_vec3(x)},
          {"Jr", manif_to_helicoid_matrix3(jr)},
          {"Jl", manif_to_helicoid_matrix3(jl)},
          {"Jp", manif_to_helicoid_matrix3(j_p)}};
}

// At `T`: `double`, or `float` for the `@f32` strata, whose inputs narrow exactly and whose
// outputs widen exactly (docs/decisions/0077).
template <class T>
Fields se3_inv_act(const Fields& in) {
  using V3 = Eigen::Matrix<T, 3, 1>;
  const Vec q = take(in, "q", 4), t = take(in, "x", 3), p = take(in, "p", 3);
  const auto at = [](const Vec& v, std::size_t i) { return static_cast<T>(v[i]); };
  const manif::SE3<T> g(V3(at(t, 0), at(t, 1), at(t, 2)), Eigen::Quaternion<T>(at(q, 0), at(q, 1), at(q, 2), at(q, 3)));
  typename manif::SE3<T>::Jacobian j_inv;
  const manif::SE3<T> gi = g.inverse(j_inv);
  Eigen::Matrix<T, 3, 6> j_act;
  Eigen::Matrix<T, 3, 3> j_p;
  const V3 x = gi.act(V3(at(p, 0), at(p, 1), at(p, 2)), j_act, j_p);
  const Eigen::Matrix<T, 3, 6> jr = j_act * j_inv;
  const Eigen::Matrix<T, 3, 6> jl = jr * gi.adj();
  return {{"Xinv_p", manif_to_helicoid_vec3(x.template cast<double>())},
          {"Jr", manif_to_helicoid_3x6(jr.template cast<double>())},
          {"Jl", manif_to_helicoid_3x6(jl.template cast<double>())},
          {"Jp", manif_to_helicoid_matrix3(j_p.template cast<double>())}};
}

// One id: its evaluation, and the fields and lengths it answers, which a refusal fills with `nan`;
// and its evaluation in binary32, for the ids whose corpus file has `@f32` strata (0077), or none.
struct Id {
  std::string name;
  std::function<Fields(const Fields&)> evaluate;
  std::vector<std::pair<std::string, std::size_t>> out;
  std::function<Fields(const Fields&)> evaluate_f32 = {};
};

const std::vector<Id>& table() {
  using J = Jacobian;
  static const std::vector<Id> ids = {
      {"so2_exp", [](const Fields& in) { return Fields{{"z", manif_to_helicoid_so2(manif::SO2Tangentd(scalar(in, "theta")).exp())}}; },
       {{"z", 2}}},
      {"so2_log", [](const Fields& in) { return Fields{{"theta", {helicoid_to_manif_so2(take(in, "z", 2)).log().angle()}}}; },
       {{"theta", 1}}},
      {"se2_exp", [](const Fields& in) { return se2_out(manif::SE2Tangentd(helicoid_to_manif_tangent(take(in, "tau", 3), kSe2)).exp()); },
       {{"t", 2}, {"z", 2}}},
      {"se2_log", [](const Fields& in) { return Fields{{"tau", manif_to_helicoid_tangent(se2_in(in).log().coeffs(), kSe2)}}; },
       {{"tau", 3}}},
      {"se2_ad", [](const Fields& in) { return Fields{{"Ad", manif_to_helicoid_matrix(se2_in(in).adj(), kSe2)}}; },
       {{"Ad", 9}}},
      {"se2_jl", [](const Fields& in) { return se2_jacobian(in, J::Left); }, {{"J", 9}}},
      {"se2_jr", [](const Fields& in) { return se2_jacobian(in, J::Right); }, {{"J", 9}}},
      {"se2_jl_inv", [](const Fields& in) { return se2_jacobian(in, J::LeftInverse); }, {{"J", 9}}},
      {"se2_jr_inv", [](const Fields& in) { return se2_jacobian(in, J::RightInverse); }, {{"J", 9}}},
      {"so3_exp", [](const Fields& in) { return Fields{{"q", manif_to_helicoid_quat(manif::SO3Tangentd(helicoid_to_manif_vec3(take(in, "phi", 3))).exp().quat())}}; },
       {{"q", 4}}},
      {"so3_log", [](const Fields& in) { return Fields{{"phi", manif_to_helicoid_vec3(helicoid_to_manif_so3(take(in, "q", 4)).log().coeffs())}}; },
       {{"phi", 3}}},
      {"so3_inv_act", so3_inv_act, {{"Rinv_p", 3}, {"Jr", 9}, {"Jl", 9}, {"Jp", 9}}},
      {"se3_inv_act", se3_inv_act<double>, {{"Xinv_p", 3}, {"Jr", 18}, {"Jl", 18}, {"Jp", 9}}, se3_inv_act<float>},
      {"so3_act", [](const Fields& in) { return Fields{{"Rp", manif_to_helicoid_vec3(helicoid_to_manif_so3(take(in, "q", 4)).act(helicoid_to_manif_vec3(take(in, "p", 3))))}}; },
       {{"Rp", 3}}},
      {"so3_jl", [](const Fields& in) { return so3_jacobian(in, J::Left); }, {{"J", 9}}},
      {"so3_jr", [](const Fields& in) { return so3_jacobian(in, J::Right); }, {{"J", 9}}},
      {"so3_jl_inv", [](const Fields& in) { return so3_jacobian(in, J::LeftInverse); }, {{"J", 9}}},
      {"so3_jr_inv", [](const Fields& in) { return so3_jacobian(in, J::RightInverse); }, {{"J", 9}}},
      // `γ(X₀, X₁, t) = X₀ Exp(t Log(X₀⁻¹ X₁))` (docs/NUMERICS.md §10) is `interpolate_slerp`,
      // `X₀.rplus(X₁.rminus(X₀) · t)`.
      {"so3_geodesic", [](const Fields& in) {
         const manif::SO3d q = manif::interpolate_slerp(helicoid_to_manif_so3(take(in, "q0", 4)),
                                                        helicoid_to_manif_so3(take(in, "q1", 4)), scalar(in, "t"));
         return Fields{{"q", manif_to_helicoid_quat(q.quat())}};
       },
       {{"q", 4}}},
      {"se3_geodesic", [](const Fields& in) {
         return sen3_out(manif_to_helicoid_se3(
             manif::interpolate_slerp(se3_in(in, "q0", "x0"), se3_in(in, "q1", "x1"), scalar(in, "t"))));
       },
       {{"q", 4}, {"x", 3}}},
      // The screw chart is SE(3)'s `rplus` and `rminus`: `X Exp(τ)`, `Log(X⁻¹ Y)`.
      {"se3_screw_retract", [](const Fields& in) {
         const manif::SE3Tangentd tau(helicoid_to_manif_tangent(take(in, "tau", 6), kSe3));
         return sen3_out(manif_to_helicoid_se3(se3_in(in, "q0", "x0").rplus(tau)));
       },
       {{"q", 4}, {"x", 3}}},
      {"se3_screw_local", [](const Fields& in) {
         return local_out(manif_to_helicoid_tangent(se3_in(in, "q1", "x1").rminus(se3_in(in, "q0", "x0")).coeffs(), kSe3));
       },
       {{"phi", 3}, {"rho", 3}}},
      // The world chart is `Bundle<SO3, R3>`'s `rplus` and `rminus`: `(q Exp φ, x + ρ)`,
      // `(Log(q₀* q₁), x₁ − x₀)`, its tangent `[φ; ρ]` already helicoid's order.
      {"se3_world_retract", [](const Fields& in) {
         const SO3xR3::Tangent tau(Eigen::Map<const SO3xR3::Tangent::DataType>(take(in, "tau", 6).data()));
         return sen3_out(manif_to_helicoid_so3xr3(so3xr3_in(in, "q0", "x0").rplus(tau)));
       },
       {{"q", 4}, {"x", 3}}},
      {"se3_world_local", [](const Fields& in) {
         const SO3xR3::Tangent::DataType tau = so3xr3_in(in, "q1", "x1").rminus(so3xr3_in(in, "q0", "x0")).coeffs();
         return local_out(Vec(tau.data(), tau.data() + 6));
       },
       {{"phi", 3}, {"rho", 3}}},
      {"sen3_exp_n1", [](const Fields& in) { return sen3_out(manif_to_helicoid_se3(manif::SE3Tangentd(helicoid_to_manif_tangent(take(in, "tau", 6), kSe3)).exp())); },
       {{"q", 4}, {"x", 3}}},
      {"sen3_log_n1", [](const Fields& in) { return Fields{{"tau", manif_to_helicoid_tangent(se3_in(in, "q", "x").log().coeffs(), kSe3)}}; },
       {{"tau", 6}}},
      {"sen3_ad_n1", [](const Fields& in) { return Fields{{"Ad", manif_to_helicoid_matrix(se3_in(in, "q", "x").adj(), kSe3)}}; },
       {{"Ad", 36}}},
      {"sen3_jl_n1", [](const Fields& in) { return se3_jacobian(in, J::Left); }, {{"J", 36}}},
      {"sen3_jr_n1", [](const Fields& in) { return se3_jacobian(in, J::Right); }, {{"J", 36}}},
      {"sen3_jl_inv_n1", [](const Fields& in) { return se3_jacobian(in, J::LeftInverse); }, {{"J", 36}}},
      {"sen3_jr_inv_n1", [](const Fields& in) { return se3_jacobian(in, J::RightInverse); }, {{"J", 36}}},
      {"sen3_exp_n2", [](const Fields& in) { return sen3_out(manif_to_helicoid_se23(manif::SE_2_3Tangentd(helicoid_to_manif_tangent(take(in, "tau", 9), kSe23)).exp())); },
       {{"q", 4}, {"x", 6}}},
      {"sen3_log_n2", [](const Fields& in) { return Fields{{"tau", manif_to_helicoid_tangent(se23_in(in).log().coeffs(), kSe23)}}; },
       {{"tau", 9}}},
      {"sen3_ad_n2", [](const Fields& in) { return Fields{{"Ad", manif_to_helicoid_matrix(se23_in(in).adj(), kSe23)}}; },
       {{"Ad", 81}}},
      {"sen3_jl_n2", [](const Fields& in) { return se23_jacobian(in, J::Left); }, {{"J", 81}}},
      {"sen3_jr_n2", [](const Fields& in) { return se23_jacobian(in, J::Right); }, {{"J", 81}}},
      {"sen3_jl_inv_n2", [](const Fields& in) { return se23_jacobian(in, J::LeftInverse); }, {{"J", 81}}},
      {"sen3_jr_inv_n2", [](const Fields& in) { return se23_jacobian(in, J::RightInverse); }, {{"J", 81}}},
  };
  return ids;
}

// The id `name` answered at `f32` or not, or none.
const Id* find(const std::string& name, bool f32) {
  for (const Id& id : table()) {
    if (id.name == name && (!f32 || id.evaluate_f32)) return &id;
  }
  return nullptr;
}

// --- the files -----------------------------------------------------------------------------------

// The answer to one record: manif's, its shape checked, or `nan` throughout if manif refuses.
Fields answer(const Id& id, const Fields& in, bool f32, std::size_t& refused) {
  Fields out;
  try {
    out = f32 ? id.evaluate_f32(in) : id.evaluate(in);
  } catch (const manif::invalid_argument&) {
    ++refused;
    out = nan_fields(id.out);
  } catch (const manif::runtime_error&) {
    ++refused;
    out = nan_fields(id.out);
  }
  check_shape(id.name, id.out, out);
  return out;
}

std::string pin() {
  std::ostringstream text;
  text << "manif@" << ORACLE_MANIF << " eigen@" << EIGEN_WORLD_VERSION << '.' << EIGEN_MAJOR_VERSION << '.'
       << EIGEN_MINOR_VERSION << " gcc@" << __GNUC__ << '.' << __GNUC_MINOR__ << '.' << __GNUC_PATCHLEVEL__
       << " glibc@" << gnu_get_libc_version();
  return text.str();
}

}  // namespace
}  // namespace oracle

int main(int argc, char** argv) {
  std::size_t refused = 0;
  return oracle::run_main(
      argc, argv, "manif_runner", true, oracle::pin(),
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
