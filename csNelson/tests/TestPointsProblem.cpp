// A small problem solved by csNelson: the positions of a few 2D points, from their exact distances to known anchors
// (unary edges, nonlinear) and the exact displacements between consecutive points (binary edges, linear), the first
// one measured from a fixed point. From a perturbed start, Gauss-Newton and Levenberg-Marquardt find the true
// positions, with each matrix layout of the Hessian and each solver.
#include <catch2/catch_template_test_macros.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <csNelson/EdgeBinary_impl.hpp>
#include <csNelson/EdgeUnary_impl.hpp>
#include <csNelson/GaussNewton_impl.hpp>
#include <csNelson/LevenbergMarquardt_impl.hpp>
#include <csNelson/OrderingTraits.hpp>
#include <csNelson/SingleSection_impl.hpp>
#include <csNelson/SolverTraits.hpp>

#include <Eigen/Core>

#include <array>
#include <cstddef>
#include <utility>
#include <vector>

namespace {

constexpr int kPointSize = 2;
constexpr double kTolerance = 1e-8;

/// @brief the points to find (variables), and the fixed point the first displacement starts from
template <int matTypeV>
class PointsSection : public csNelson::SingleSection<PointsSection<matTypeV>, Eigen::Vector2d, matTypeV, double,
                                                     kPointSize, csBlockMatrix::Dynamic> {
  using Base = csNelson::SingleSection<PointsSection<matTypeV>, Eigen::Vector2d, matTypeV, double, kPointSize,
                                       csBlockMatrix::Dynamic>;

  std::vector<Eigen::Vector2d> m_points;
  std::vector<Eigen::Vector2d> m_backup;
  Eigen::Vector2d m_fixed;

public:
  PointsSection(std::vector<Eigen::Vector2d> points, Eigen::Vector2d fixed)
      : m_points(std::move(points)), m_fixed(std::move(fixed)) {
    this->parametersReady();
  }

  const Eigen::Vector2d &parameter(csNelson::NodeId i) const override {
    return i.isVariable() ? m_points[static_cast<size_t>(i.id())] : m_fixed;
  }
  Eigen::Vector2d &parameter(csNelson::NodeId i) override {
    return i.isVariable() ? m_points[static_cast<size_t>(i.id())] : m_fixed;
  }

  int numParameters() const override { return static_cast<int>(m_points.size()); }
  int numFixedParameters() const override { return 1; }

  void oplus(const typename Base::HessianVecType &increment) {
    for (int i = 0; i < numParameters(); i++) {
      m_points[static_cast<size_t>(i)] += increment.segment(this->user2internalIndexes()(i));
    }
  }
  void backupSolution() { m_backup = m_points; }
  void rollbackSolution() { m_points = m_backup; }
};

/// @brief the distance of a point to an anchor: e = |p - a| - range, J = (p - a)^T / |p - a|
template <class Section> class RangeEdge : public Section::template EdgeUnary<RangeEdge<Section>> {
  Eigen::Vector2d m_anchor;
  double m_range;
  Eigen::Matrix2d m_h = Eigen::Matrix2d::Zero();
  Eigen::Vector2d m_b = Eigen::Vector2d::Zero();

public:
  RangeEdge(Eigen::Vector2d anchor, double range) : m_anchor(std::move(anchor)), m_range(range) {}

  void update(bool hessians) override {
    const Eigen::Vector2d delta = this->parameter() - m_anchor;
    const double distance = delta.norm();
    const double error = distance - m_range;
    this->setChi2(error * error);
    if (hessians) {
      const Eigen::Vector2d jacobian = delta / distance;
      m_h = jacobian * jacobian.transpose();
      m_b = jacobian * error;
    }
  }

  template <class DerivedH, class DerivedB>
  void updateHBlock(Eigen::MatrixBase<DerivedH> &h, Eigen::MatrixBase<DerivedB> &b) {
    h.noalias() += m_h;
    b.noalias() += m_b;
  }
};

/// @brief the displacement from point 1 to point 2: e = p2 - p1 - d, J1 = -I, J2 = I
template <class Section> class DisplacementEdge : public Section::template EdgeBinary<DisplacementEdge<Section>> {
  Eigen::Vector2d m_displacement;
  Eigen::Vector2d m_error = Eigen::Vector2d::Zero();

public:
  explicit DisplacementEdge(Eigen::Vector2d displacement) : m_displacement(std::move(displacement)) {}

  void update(bool /*hessians*/) override {
    m_error = this->parameter_2() - this->parameter_1() - m_displacement;
    this->setChi2(m_error.squaredNorm());
  }

  template <class DerivedH, class DerivedB>
  void updateH11Block(Eigen::MatrixBase<DerivedH> &h, Eigen::MatrixBase<DerivedB> &b) {
    h.diagonal().array() += 1.0;
    b.noalias() -= m_error;
  }
  template <class DerivedH> void updateH12Block(Eigen::MatrixBase<DerivedH> &h, bool /*transpose*/) {
    h.diagonal().array() -= 1.0;
  }
  template <class DerivedH, class DerivedB>
  void updateH22Block(Eigen::MatrixBase<DerivedH> &h, Eigen::MatrixBase<DerivedB> &b) {
    h.diagonal().array() += 1.0;
    b.noalias() += m_error;
  }
};

const Eigen::Vector2d kFixed(0.0, 0.0);
const std::vector<Eigen::Vector2d> kTruth{{1.0, 0.5}, {2.0, 1.5}, {0.5, 3.0}, {-1.0, 2.0}};
const std::array<Eigen::Vector2d, 3> kAnchors{Eigen::Vector2d(-5.0, -5.0), Eigen::Vector2d(5.0, -5.0),
                                              Eigen::Vector2d(0.0, 6.0)};

/// @brief the problem, its points moved from the truth, its edges exact; permuted by AMD when amd
template <class Section> void buildProblem(Section &section, bool amd) {
  const int count = static_cast<int>(kTruth.size());
  section.reserveEdges(count * static_cast<int>(kAnchors.size()) + count);
  for (size_t i = 0; i < kTruth.size(); i++) {
    for (const Eigen::Vector2d &anchor : kAnchors) {
      section.addEdge(static_cast<int>(i), new RangeEdge<Section>(anchor, (kTruth[i] - anchor).norm()));
    }
  }
  section.addEdge(csNelson::NodeId::fixed(0), 0, new DisplacementEdge<Section>(kTruth[0] - kFixed));
  for (size_t i = 1; i < kTruth.size(); i++) {
    section.addEdge(static_cast<int>(i - 1), static_cast<int>(i),
                    new DisplacementEdge<Section>(kTruth[i] - kTruth[i - 1]));
  }
  if (amd) {
    section.permuteAMD();
  }
  section.structureReady();
}

std::vector<Eigen::Vector2d> perturbedTruth() {
  std::vector<Eigen::Vector2d> start = kTruth;
  const std::array<Eigen::Vector2d, 4> offsets{Eigen::Vector2d(0.3, -0.2), Eigen::Vector2d(-0.25, 0.1),
                                               Eigen::Vector2d(0.2, 0.3), Eigen::Vector2d(-0.1, -0.3)};
  for (size_t i = 0; i < start.size(); i++) {
    start[i] += offsets[i];
  }
  return start;
}

template <class Section> void requireTruth(const Section &section) {
  REQUIRE(section.hessian().chi2() < kTolerance);
  for (size_t i = 0; i < kTruth.size(); i++) {
    REQUIRE((section.parameter(static_cast<int>(i)) - kTruth[i]).norm() < kTolerance);
  }
}

} // namespace

TEMPLATE_TEST_CASE_SIG("Points from ranges and displacements", "[csNelson][GaussNewton][LevenbergMarquardt]",
                       ((int matTypeV, int solverTypeV), matTypeV, solverTypeV),
                       (csBlockMatrix::BlockDense, csNelson::solverCholeskyDense),
                       (csBlockMatrix::BlockSparse, csNelson::solverCholeskyDense),
                       (csBlockMatrix::BlockDense, csNelson::solverCholeskySparse),
                       (csBlockMatrix::BlockSparse, csNelson::solverCholeskySparse),
                       (csBlockMatrix::BlockCoeffSparse, csNelson::solverCholeskySparse)) {
  using Section = PointsSection<matTypeV>;
  using Solver = typename csNelson::SolverTraits<solverTypeV>::template Solver<typename Section::Hessian::Traits,
                                                                               csNelson::choleskyAMDOrdering>;
  const bool amd = GENERATE(false, true);

  Section section(perturbedTruth(), kFixed);
  buildProblem(section, amd);
  REQUIRE(section.numParameters() == static_cast<int>(kTruth.size()));

  SECTION("Gauss-Newton") {
    csNelson::GaussNewton<Solver> gaussNewton;
    const auto reason = gaussNewton.solve(section);
    section.update(false);

    REQUIRE(csNelson::GaussNewtonUtils::success(reason));
    requireTruth(section);
  }

  SECTION("Levenberg-Marquardt") {
    csNelson::LevenbergMarquardt<Solver> levenbergMarquardt;
    const auto reason = levenbergMarquardt.solve(section);
    section.update(false);

    REQUIRE(csNelson::LevenbergMarquardtUtils::success(reason));
    requireTruth(section);
  }
}
