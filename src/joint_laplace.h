#ifndef GLMMPLANR_JOINT_LAPLACE_H
#define GLMMPLANR_JOINT_LAPLACE_H

#include <RcppEigen.h>
#include <cmath>

namespace glmmplanr {

inline int packed_size(int q) { return q * (q + 1) / 2; }

// One independent grouping factor. In regularized fits use log SDs and
// Fisher-transformed canonical partial correlations (in row order).
// In ML fits a free lower factor can reach a rank-deficient solution.
struct CovarianceBlock {
  using Mat = Eigen::MatrixXd;
  using Vec = Eigen::VectorXd;
  int q, n, start;
  bool corr, prior, matrix_density;
  double eta, scale;
  Mat factor, L, sigma;

  CovarianceBlock(int dim, int groups, int offset, int mode,
                  bool regularized, double shape, double sd)
    : q(dim), n(groups), start(offset), corr(mode == 1 || mode == 2), prior(regularized), matrix_density(mode == 2),
      eta(shape), scale(sd), factor(Mat::Zero(q,q)) {}

  int size() const { return corr ? packed_size(q) : q; }

  void initialize(const Mat& initial, Vec& x) const {
    int k = start + q;
    for (int i = 0; i < q; ++i) {
      double rest = initial.row(i).norm();
      x[start+i] = prior ? std::log(rest) : initial(i,i);
      if (corr) for (int j = 0; j < i; ++j) {
        if (prior) {
          const double r = initial(i,j) / rest;
          x[k++] = std::atanh(r);
          rest *= std::sqrt(1.0 - r*r);
        } else x[k++] = initial(i,j);
      }
    }
  }

  // The optimizer always uses Fisher coordinates. The reference measure
  // defining the mode can instead be the distinct entries of R. Then
  // log det(R) is simply the sum of log(1-r^2) over partial correlations.
  double weight(int j) const {
    return matrix_density ? eta - 1 : eta + 0.5*(q-j-2);
  }

  bool decode(const Vec& x, double& value) {
    int k = start + q;
    for (int i = 0; i < q; ++i) {
      double rest = x[start+i];
      if (prior) {
        rest = std::exp(rest);
        if (!(rest > 0.0 && std::isfinite(rest))) return false;
        // Half-t(3) with the log-SD Jacobian.
        value += x[start+i] - 2.0 * std::log1p(rest*rest / (3.0*scale*scale));
      }
      if (corr) for (int j = 0; j < i; ++j) {
        const double u = x[k++];
        if (!prior) { factor(i,j) = u; continue; }
        const double r = std::tanh(u);
        if (!(std::abs(r) < 1.0)) return false;
        factor(i,j) = rest*r;
        rest *= std::sqrt(1.0 - r*r);
        value += weight(j) * std::log1p(-r*r);
      }
      factor(i,i) = rest;
    }
    sigma.noalias() = factor * factor.transpose();
    if (!sigma.allFinite() || !std::isfinite(value)) return false;
    if (prior) {
      L = factor;
    } else {
      // Keep the triangular score solve stable on the ML boundary.
      sigma.diagonal().array() += 1e-8;
      Eigen::LLT<Mat> decomp(sigma);
      if (decomp.info() != Eigen::Success) return false;
      L = decomp.matrixL();
    }
    return true;
  }

  // S = 2 L' (d log Laplace / d Sigma) L.  The two shift terms
  // differentiate the log determinant through the conditional mode.
  void score(const Vec& x, const Vec& v, const Vec& shift, int off,
             const Mat& blocks, Vec& gradient, double& boundary) const {
    Mat S = -double(n) * Mat::Identity(q,q);
    for (int h = 0; h < n; ++h) {
      const auto a = v.segment(off+h*q,q);
      const auto b = shift.segment(off+h*q,q);
      S += blocks.middleCols(h*q,q);
      S.noalias() += (a+b)*a.transpose() + a*b.transpose();
    }
    Mat D = L.transpose().triangularView<Eigen::Upper>().solve(S);
    if (!prior) {
      Mat G = L.transpose().triangularView<Eigen::Upper>().solve(D.transpose());
      G = (0.5*(G+G.transpose())).eval();
      D.noalias() = G*factor;
      // A zero column of the factor has zero derivative even at a
      // non-optimal boundary. Check feasible positive variance directions.
      if (corr) {
        Eigen::SelfAdjointEigenSolver<Mat> es(G, Eigen::EigenvaluesOnly);
        boundary = std::max(boundary, es.info() == Eigen::Success ?
          es.eigenvalues().maxCoeff() : double(INFINITY));
      } else boundary = std::max(boundary, G.diagonal().maxCoeff());
    }
    int k = start + q;
    for (int i = 0; i < q; ++i) {
      if (!prior) {
        gradient[start+i] = D(i,i);
        if (corr) for (int j = 0; j < i; ++j) gradient[k++] = D(i,j);
        continue;
      }
      const double t2 = sigma(i,i);
      gradient[start+i] = D.row(i).dot(L.row(i)) + 1.0 -
        4.0*t2/(3.0*scale*scale+t2);
      double rest = std::exp(x[start+i]);
      if (corr) for (int j = 0; j < i; ++j) {
        const double r = std::tanh(x[k]);
        const double tail = D.row(i).segment(j+1,i-j).dot(L.row(i).segment(j+1,i-j));
        gradient[k++] = D(i,j)*rest*(1-r*r) - r*(tail + 2*weight(j));
        rest *= std::sqrt(1.0 - r*r);
      }
    }
  }

  void pack(Vec& out, int offset) const {
    for (int i = 0; i < q; ++i)
      for (int j = 0; j <= i; ++j) out[offset++] = sigma(i,j);
  }
};

} // namespace glmmplanr
#endif
