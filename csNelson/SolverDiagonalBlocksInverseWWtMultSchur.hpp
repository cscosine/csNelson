#pragma once
#include <csNelson/Global.hpp>

#include <csNelson/MatrixDenseWrapper.hpp>
#include <csNelson/MatrixSparseWrapper.hpp>

#include <csBlockMatrix/MatrixTypeTraits.hpp>
#include <csBlockMatrix/VectorBlock.hpp>

#include <csNelson/DoubleSectionHessianMatrices.hpp>

#include <csNelson/SingleSectionHessian.hpp>
#include <csNelson/SolverCholeskyDense.hpp>
#include <csNelson/SolverCholeskySparse.hpp>

#include <csNelson/MatrixWrapperTraits.hpp>
#include <csNelson/SolverTraitsBase.hpp>

#include <Eigen/Dense>

#include <csNelson/ParallelExecHelper.hpp>

#include <csNelson/MatrixDiagInv.hpp>
#include <csNelson/MatrixWVinvMultiplier.hpp>
#include <csNelson/MatrixWWtMultiplier.hpp>
#include <csNelson/MatrixWtXMultiplier.hpp>

#include <chrono>

namespace csNelson {

struct SolverDiagonalBlocksInverseWWtMultSchurIterationTimeStat {
  std::chrono::steady_clock::time_point t0_startIteration;
  std::chrono::steady_clock::time_point t1_VInvComputed;
  std::chrono::steady_clock::time_point t2_WVinvComputed;
  std::chrono::steady_clock::time_point t3_bSComputed;
  std::chrono::steady_clock::time_point t4_SComputed;
  std::chrono::steady_clock::time_point t5_xUSolved;
  std::chrono::steady_clock::time_point t6_bVtildeComputed;
  std::chrono::steady_clock::time_point t7_bVComputed;
  std::string toString(const std::string &linePrefix = "") const;
};

struct SolverDiagonalBlocksInverseWWtMultSchurTimeStats {
  std::chrono::steady_clock::time_point startInit;
  std::chrono::steady_clock::time_point endInit;
  std::vector<SolverDiagonalBlocksInverseWWtMultSchurIterationTimeStat> iterations;
  SolverDiagonalBlocksInverseWWtMultSchurIterationTimeStat &lastIteration() { return iterations.back(); }
  void addIteration() { iterations.push_back(SolverDiagonalBlocksInverseWWtMultSchurIterationTimeStat()); }
  std::string toString(const std::string &linePrefix = "") const;
};

struct SolverDiagonalBlocksInverseWWtMultSchurIterationSettings {
  MatrixDiagInvSettings &Vinv;
  MatrixWVinvMultiplierSettings &WVinv;
  MatrixWWtMultiplierSettings &WVinvWt;
  MatrixWtXMultiplierSettings &WtX;

  SolverDiagonalBlocksInverseWWtMultSchurIterationSettings(MatrixDiagInvSettings &vinvSettings,
                                                           MatrixWVinvMultiplierSettings &wvinvSettings,
                                                           MatrixWWtMultiplierSettings &wvinvWtSettings,
                                                           MatrixWtXMultiplierSettings &wtXSettings)
      : Vinv(vinvSettings), WVinv(wvinvSettings), WVinvWt(wvinvWtSettings), WtX(wtXSettings) {}
};

template <int matTypeU, int matTypeV, int matTypeW, class T, int BU, int BV, int NBU, int NBV, int SType,
          int choleskyOrderingS>
class SolverDiagonalBlocksInverseWWtMultSchur {
public:
  using DoubleSectionHessianMatricesT = DoubleSectionHessianMatrices<matTypeU, matTypeV, matTypeW, T, BU, BV, NBU, NBV>;
  using DoubleSectionHessianVectorsT = DoubleSectionHessianVectors<T, BU, BV, NBU, NBV>;

  using Type = T;

  static constexpr bool hasSettings = true;
  using Settings = SolverDiagonalBlocksInverseWWtMultSchurIterationSettings;

private:
  DoubleSectionHessianVectorsT _incVector;

  typename DoubleSectionHessianVectorsT::VecTypeU _bS;
  typename DoubleSectionHessianVectorsT::VecTypeV _bVtilde;

  static constexpr int matSType = MatrixWrapperTraits<SType>::template Wrapper<matTypeU, T, csBlockMatrix::ColMajor, BU,
                                                                               BU, NBU, NBU>::matOutputType;

  MatrixDiagInv<matTypeV, double, BV, NBV, matTypeV> _Vinv;
  MatrixWVinvMultiplier<matTypeW, matTypeV, T, BU, BV, NBU, NBV> _WVinv;
  MatrixWWtMultiplier<matSType, T, BU, NBU> _wwtMult;
  MatrixWtXMultiplier<matTypeW, T, BU, BV, NBU, NBV> _WtX;

  typename SolverTraits<SType>::template SolverBase<SingleSectionHessianTraits<matSType, T, BU, NBU>, choleskyOrderingS>
      _solverS;

  T _uv_maxAbsHDiag;

  Settings _settings;
  SolverDiagonalBlocksInverseWWtMultSchurTimeStats _timeStats;

public:
  SolverDiagonalBlocksInverseWWtMultSchur();

  Settings &settings() { return _settings; }
  const Settings &settings() const { return _settings; }

  const SolverDiagonalBlocksInverseWWtMultSchurTimeStats &timingStats() const { return _timeStats; }

  void init(DoubleSectionHessianMatricesT &input, const DoubleSectionHessianVectorsT &b);

  T maxAbsHDiag() const;

  bool computeIncrement(DoubleSectionHessianMatricesT &input, const DoubleSectionHessianVectorsT &b, T relLambda,
                        T absLambda);

  const DoubleSectionHessianVectorsT &incrementVector() const { return _incVector; }

  T incrementVectorSquaredNorm() const {
    return _incVector.bU().mat().squaredNorm() + _incVector.bV().mat().squaredNorm();
  }
};

} // namespace csNelson
