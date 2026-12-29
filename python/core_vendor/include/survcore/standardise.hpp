// survcore: standardised risks (g-formula) of a regression model of the risk at fixed times, with the standard errors of the influence function.
//
//     psi_k = sum_i h_i F(x_i(k)) / sum_i h_i,
// F(x_i(k)) the risk of subject i with the treatment set to its value k and the other covariates as observed, h_i the weight of the subject in the
// target population (1, the case weight, or the indicator of one treatment group). The influence of subject i on psi_k is
//     U_ik = h_i (F(x_i(k)) - psi_k) / sum_l h_l + g_k' D_i,      g_k = sum_i h_i dF(x_i(k)) / dbeta / sum_i h_i,
// D_i the influence of subject i on beta-hat (which includes the estimated censoring weights), and the variance is the sum over subjects, or over
// clusters, of U U'. The difference psi_k - psi_0 has the influence U_k - U_0 and log(psi_k / psi_0) has U_k / psi_k - U_0 / psi_0.
//
// Sources: standardisation: Robins (1986), Math. Model. 7:1393-1512; Hernan & Robins (2020), Causal Inference: What If, ch. 13. The influence
// function as the sum of the averaging over the covariates and of the model parameters: Ozenne, Scheike, Staerk & Gerds (2020), Biom. J. 62:751-763,
// the g-formula estimator, there for cause-specific Cox models; the same decomposition holds for every regular asymptotically linear beta-hat.
// EXTENSION (project rule 10(c)): the influence D of the direct binomial models (ADR-014) in its place; compared with mets::binregG() and with
// the bootstrap in validation/binjoint/standardise.R.
#pragma once
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace survcore {

class StandardisedRisk {
 public:
  // nq: number of (treatment value, time, cause) cells; P: number of parameters
  StandardisedRisk(std::size_t n, std::size_t nq, std::size_t P, const double* h) : n_(n), nq_(nq), P_(P), h_(h), F_(n * nq), G_(nq * P, 0.0), psi_(nq, 0.0) {
    for (std::size_t i = 0; i < n; ++i) total_ += h ? h[i] : 1.0;
  }
  double weight(std::size_t i) const { return h_ ? h_[i] : 1.0; }
  double total() const { return total_; }
  void risk(std::size_t i, std::size_t q, double f) { F_[i * nq_ + q] = f; psi_[q] += weight(i) * f / total_; }
  void gradient(std::size_t i, std::size_t q, std::size_t col, double d) { G_[q * P_ + col] += weight(i) * d / total_; }
  double psi(std::size_t q) const { return psi_[q]; }

  // infl: m x P (m rows: clusters when `cluster` holds the row of every subject, else m = n); U: m x nq
  std::vector<double> influence(std::size_t m, const double* infl, const int* cluster) const {
    std::vector<double> U(m * nq_, 0.0);
    for (std::size_t i = 0; i < n_; ++i) {
      double* u = &U[(cluster ? static_cast<std::size_t>(cluster[i]) : i) * nq_];
      const double w = weight(i) / total_;
      if (w > 0.0) for (std::size_t q = 0; q < nq_; ++q) u[q] += w * (F_[i * nq_ + q] - psi_[q]);
    }
    for (std::size_t l = 0; l < m; ++l)
      for (std::size_t q = 0; q < nq_; ++q) {
        double s = 0.0;
        for (std::size_t c = 0; c < P_; ++c) s += G_[q * P_ + c] * infl[l * P_ + c];
        U[l * nq_ + q] += s;
      }
    return U;
  }

  // K treatment values, nq = K r cells ordered by treatment value; se: K r, diff_se and lratio_se: (K - 1) r against value 0
  void errors(std::size_t K, std::size_t m, const double* infl, const int* cluster, double* se, double* diff_se, double* lratio_se) const {
    const std::vector<double> U = influence(m, infl, cluster);
    const std::size_t r = nq_ / K;
    std::vector<double> a(nq_, 0.0), b(nq_, 0.0), c(nq_, 0.0);
    for (std::size_t l = 0; l < m; ++l) {
      const double* u = &U[l * nq_];
      for (std::size_t q = 0; q < nq_; ++q) {
        a[q] += u[q] * u[q];
        if (q < r) continue;
        const std::size_t z = q % r;
        const double d = u[q] - u[z], e = u[q] / psi_[q] - u[z] / psi_[z];
        b[q] += d * d;
        c[q] += e * e;
      }
    }
    for (std::size_t q = 0; q < nq_; ++q) {
      se[q] = std::sqrt(a[q]);
      if (q < r) continue;
      diff_se[q - r] = std::sqrt(b[q]);
      lratio_se[q - r] = psi_[q] > 0.0 && psi_[q % r] > 0.0 ? std::sqrt(c[q]) : std::numeric_limits<double>::quiet_NaN();
    }
  }

 private:
  std::size_t n_, nq_, P_;
  const double* h_;
  double total_ = 0.0;
  std::vector<double> F_, G_, psi_;
};

}  // namespace survcore
