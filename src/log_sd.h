#ifndef GLMMPLANR_LOG_SD_H
#define GLMMPLANR_LOG_SD_H

#include <RcppEigen.h>
#include <algorithm>
#include <cmath>

namespace glmmplanr {

// Standardized covariance score for the uncorrelated, zero-floor path.
inline void update_score_norm(const Eigen::MatrixXd& moment, const Eigen::MatrixXd& Sigma,
                              const Eigen::VectorXd& rel_sum, int n, bool regularized,
                              double prior_tau_sd, double& covariance_score_norm) {
  for (int j = 0; j < Sigma.rows(); ++j) {
    double tau2 = std::max(Sigma(j, j), 1e-10);
    double score = moment(j, j) / tau2 - n;
    double info_prior = 0.0;
    if (regularized) {
      double r = tau2 / (3.0 * prior_tau_sd * prior_tau_sd);
      score += 1.0 - 4.0 * r / (1.0 + r);
      info_prior = 8.0 * r / ((1.0 + r) * (1.0 + r));
    }
    // Unpenalized zero-variance solutions use a one-sided boundary score.
    if (!regularized && tau2 <= 1e-10 && score < 0.0) score = 0.0;
    covariance_score_norm = std::max(covariance_score_norm,
      std::abs(score) / std::sqrt(std::max(rel_sum(j) + info_prior, 0.75)));
  }
}

// Diagonal log-SD uncertainty used in the native delta approximation.
inline Eigen::VectorXd log_sd_variance(const Eigen::MatrixXd& Sig,
                                       const Eigen::VectorXd& rel_sum,
                                       bool regularized, double prior_tau_sd) {
  double s0_sq = prior_tau_sd * prior_tau_sd;
  int q = Sig.rows();
  Eigen::VectorXd out(q);
  for (int j = 0; j < q; ++j) {
    double tau2 = std::max(Sig(j, j), 1e-10);
    double info_prior = 0.0;
    if (regularized && s0_sq > 0.0) {
      double r = tau2 / (3.0 * s0_sq);
      info_prior = (8.0 * r) / ((1.0 + r) * (1.0 + r));
    }
    double info_tot = std::max(rel_sum(j) + info_prior, 0.75);
    out(j) = 1.0 / info_tot;
  }
  return out;
}

} // namespace glmmplanr

#endif
