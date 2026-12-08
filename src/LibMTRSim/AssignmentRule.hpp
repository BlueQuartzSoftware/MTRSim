#pragma once

#include "libmtrsim_export.h"
#include <Eigen/Dense>
#include <random>
#include <vector>

namespace mtrsim
{

/**
 * @brief Result of threshold selection for the plurigaussian assignment rule.
 */
struct LIBMTRSIM_EXPORT AssignmentRuleThresholds
{
  int num_gaussians = 0;

  // min_thresholds(component, gaussian)  — shape [numComponents x numGaussians]
  Eigen::MatrixXd min_thresholds;

  // max_thresholds(component, gaussian)  — shape [numComponents x numGaussians]
  Eigen::MatrixXd max_thresholds;
};

/**
 * @brief Selects and evaluates the plurigaussian assignment rule.
 *
 * Combines the logic of select_AR.m and eval_AR.m.
 */
class LIBMTRSIM_EXPORT AssignmentRule
{
public:
  explicit AssignmentRule(std::mt19937_64& rng);

  /**
   * @brief Determine Gaussian thresholds that yield the requested volume
   *        fractions P.
   *
   * @param volumeFractions  Target probability for each MTR component
   * @return Threshold matrices for use in Evaluate()
   */
  AssignmentRuleThresholds selectThresholds(const std::vector<double>& volumeFractions);

  /**
   * @brief Classify each voxel given realizations of the latent Gaussians.
   *
   * @param z           Matrix of latent field values, shape [N x numGaussians]
   * @param thresholds  Thresholds returned by selectThresholds()
   * @return            Integer component index (1-based) for each voxel, length
   * N
   */
  static Eigen::VectorXi Evaluate(const Eigen::MatrixXd& z, const AssignmentRuleThresholds& thresholds);

private:
  std::mt19937_64& m_Rng;
};

} // namespace mtrsim
