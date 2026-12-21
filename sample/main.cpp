// Where has a robot been? Its positions in the plane from the displacements it measured, from a known start, and from
// its distances to three beacons: the variables are a section, each kind of measure an edge. Levenberg-Marquardt and
// Gauss-Newton find them from a wrong guess. It ends with 0 when they are the true ones.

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
#include <iostream>
#include <memory>
#include <utility>
#include <vector>

namespace {

using Positions = std::vector<Eigen::Vector2d>;

/// @brief the variables: the positions; the start is known, a fixed parameter
class Path : public csNelson::SingleSection<Path, Eigen::Vector2d, csBlockMatrix::BlockCoeffSparse, double, 2,
                                            csBlockMatrix::Dynamic> {
  Positions m_positions;
  Positions m_backup;
  Eigen::Vector2d m_start;

public:
  Path(Positions guess, Eigen::Vector2d start) : m_positions(std::move(guess)), m_start(std::move(start)) {
    parametersReady();
  }

  const Eigen::Vector2d &parameter(csNelson::NodeId i) const override {
    return i.isVariable() ? m_positions[static_cast<std::size_t>(i.id())] : m_start;
  }
  Eigen::Vector2d &parameter(csNelson::NodeId i) override {
    return i.isVariable() ? m_positions[static_cast<std::size_t>(i.id())] : m_start;
  }
  int numParameters() const override { return static_cast<int>(m_positions.size()); }
  int numFixedParameters() const override { return 1; }

  void oplus(const HessianVecType &increment) {
    for (int i = 0; i < numParameters(); ++i) {
      m_positions[static_cast<std::size_t>(i)] += increment.segment(user2internalIndexes()(i));
    }
  }
  void backupSolution() { m_backup = m_positions; }
  void rollbackSolution() { m_positions = m_backup; }

  const Positions &positions() const { return m_positions; }
};

/// @brief the distance to a beacon: e = |p - beacon| - distance
class DistanceEdge : public Path::EdgeUnary<DistanceEdge> {
  Eigen::Vector2d m_beacon;
  double m_distance;
  Eigen::Vector2d m_jacobian = Eigen::Vector2d::Zero();
  double m_error = 0.0;

public:
  DistanceEdge(Eigen::Vector2d beacon, double distance) : m_beacon(std::move(beacon)), m_distance(distance) {}

  void update(bool /*hessians*/) override {
    const Eigen::Vector2d delta = parameter() - m_beacon;
    m_error = delta.norm() - m_distance;
    m_jacobian = delta.normalized();
    setChi2(m_error * m_error);
  }

  template <class DerivedH, class DerivedB>
  void updateHBlock(Eigen::MatrixBase<DerivedH> &h, Eigen::MatrixBase<DerivedB> &b) {
    h.noalias() += m_jacobian * m_jacobian.transpose();
    b.noalias() += m_jacobian * m_error;
  }
};

/// @brief the displacement between two positions: e = p2 - p1 - displacement
class DisplacementEdge : public Path::EdgeBinary<DisplacementEdge> {
  Eigen::Vector2d m_displacement;
  Eigen::Vector2d m_error = Eigen::Vector2d::Zero();

public:
  explicit DisplacementEdge(Eigen::Vector2d displacement) : m_displacement(std::move(displacement)) {}

  void update(bool /*hessians*/) override {
    m_error = parameter_2() - parameter_1() - m_displacement;
    setChi2(m_error.squaredNorm());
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

const Eigen::Vector2d kStart(0.0, 0.0);
const Positions kTruth{{1.0, 0.5}, {2.0, 1.5}, {0.5, 3.0}, {-1.0, 2.0}};
const std::array<Eigen::Vector2d, 3> kBeacons{Eigen::Vector2d(-5.0, -5.0), Eigen::Vector2d(5.0, -5.0),
                                              Eigen::Vector2d(0.0, 6.0)};

/// @brief the path with its measures, every position guessed at the start
std::unique_ptr<Path> makePath() {
  auto path = std::make_unique<Path>(Positions(kTruth.size(), Eigen::Vector2d(0.2, 0.1)), kStart);
  const int count = static_cast<int>(kTruth.size());
  path->reserveEdges(count * static_cast<int>(kBeacons.size() + 1));
  for (int i = 0; i < count; ++i) {
    const Eigen::Vector2d &position = kTruth[static_cast<std::size_t>(i)];
    // the section owns its edges
    for (const Eigen::Vector2d &beacon : kBeacons) {
      path->addEdge(i, new DistanceEdge(beacon, (position - beacon).norm()));
    }
    if (i == 0) {
      path->addEdge(csNelson::NodeId::fixed(0), 0, new DisplacementEdge(position - kStart));
    } else {
      path->addEdge(i - 1, i, new DisplacementEdge(position - kTruth[static_cast<std::size_t>(i - 1)]));
    }
  }
  path->structureReady();
  return path;
}

bool check(const char *what, bool converged, const Path &path) {
  std::cout << what << '\n';
  bool passed = converged;
  for (std::size_t i = 0; i < kTruth.size(); ++i) {
    std::cout << "  " << path.positions()[i].transpose() << '\n';
    passed = passed && (path.positions()[i] - kTruth[i]).norm() < 1e-6;
  }
  std::cout << what << (passed ? ": passed" : ": FAILED") << '\n';
  return passed;
}

} // namespace

int main() {
  using Solver = csNelson::SolverTraits<csNelson::solverCholeskySparse>::Solver<Path::Hessian::Traits,
                                                                                csNelson::choleskyAMDOrdering>;

  const auto first = makePath();
  csNelson::LevenbergMarquardt<Solver> levenbergMarquardt;
  bool passed = check("Levenberg-Marquardt",
                      csNelson::LevenbergMarquardtUtils::success(levenbergMarquardt.solve(*first)), *first);

  const auto second = makePath();
  csNelson::GaussNewton<Solver> gaussNewton;
  passed = check("Gauss-Newton", csNelson::GaussNewtonUtils::success(gaussNewton.solve(*second)), *second) && passed;

  std::cout << (passed ? "csNelson: passed" : "csNelson: FAILED") << '\n';
  return passed ? 0 : 1;
}
