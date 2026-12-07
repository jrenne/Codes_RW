// ---- Enable C++11: ----
// [[Rcpp::plugins("cpp11")]]

// [[Rcpp::depends(RcppEigen)]]
#include <Rcpp.h>
#include <RcppEigen.h>
#include <cmath>
#include <limits>

using namespace Rcpp;
using namespace Eigen;

// [[Rcpp::export]]
Rcpp::List KF_filter_cpp(const Eigen::MatrixXd& Y,
                         const Rcpp::List& StateSpace) {
  
  // ----------------------------
  // Read state-space components
  // ----------------------------
  Eigen::MatrixXd nu_t = Rcpp::as<Eigen::MatrixXd>(StateSpace["nu_t"]);
  Eigen::MatrixXd H    = Rcpp::as<Eigen::MatrixXd>(StateSpace["H"]);
  Eigen::MatrixXd N    = Rcpp::as<Eigen::MatrixXd>(StateSpace["N"]);
  Eigen::MatrixXd mu_t = Rcpp::as<Eigen::MatrixXd>(StateSpace["mu_t"]);
  Eigen::MatrixXd G    = Rcpp::as<Eigen::MatrixXd>(StateSpace["G"]);
  Eigen::MatrixXd M    = Rcpp::as<Eigen::MatrixXd>(StateSpace["M"]);
  Eigen::MatrixXd P0   = Rcpp::as<Eigen::MatrixXd>(StateSpace["Sigma_0"]);
  Eigen::VectorXd W0   = Rcpp::as<Eigen::VectorXd>(StateSpace["rho_0"]);
  
  // ----------------------------
  // Basic dimensions
  // ----------------------------
  const int time  = Y.rows();
  const int n_obs = Y.cols();
  const int n_W   = H.rows();
  
  if (H.cols() != n_W || N.rows() != n_W ||
      P0.rows() != n_W || P0.cols() != n_W || W0.size() != n_W ||
      nu_t.rows() != time || nu_t.cols() != n_W) {
    stop("Incompatible Kalman transition or initial state dimensions.");
  }
  if (G.rows() != n_obs || G.cols() != n_W || M.rows() != n_obs ||
      mu_t.rows() != time || mu_t.cols() != n_obs) {
    stop("Incompatible Kalman measurement dimensions.");
  }
  
  constexpr double pi = 3.141592653589793238462643383279502884;
  
  // ----------------------------
  // Objects to store results
  // ----------------------------
  Eigen::MatrixXd W_updated      = Eigen::MatrixXd::Zero(n_W,  time);
  Eigen::MatrixXd W_predicted    = Eigen::MatrixXd::Zero(n_W,  time);
  Eigen::MatrixXd Obs_predicted  = Eigen::MatrixXd::Zero(n_obs, time);
  Eigen::MatrixXd Y_fitted       = Eigen::MatrixXd::Zero(n_obs, time);
  Eigen::MatrixXd residuals      = Eigen::MatrixXd::Constant(
    n_obs, time, std::numeric_limits<double>::quiet_NaN()
  );
  
  Rcpp::List P_updated(time);
  Rcpp::List P_predicted_list(time);
  Rcpp::List S_predicted_list(time);   // innovation covariance
  Rcpp::List Omega_t(time);            // restricted innovation covariance actually used
  
  Eigen::VectorXd loglik_vec = Eigen::VectorXd::Zero(time);
  
  // ----------------------------
  // Initialization
  // ----------------------------
  Eigen::VectorXd W = W0;
  Eigen::MatrixXd P = P0;
  
  // Measurement covariance
  const Eigen::MatrixXd R_full = M * M.transpose();
  
  // ----------------------------
  // Kalman filter recursion
  // ----------------------------
  for (int t = 0; t < time; ++t) {
    
    // Current intercepts / data
    const Eigen::VectorXd nu = nu_t.row(t).transpose();
    const Eigen::VectorXd mu = mu_t.row(t).transpose();
    const Eigen::VectorXd Yt = Y.row(t).transpose();
    
    // ------------------------
    // Prediction step
    // ------------------------
    Eigen::VectorXd W_pred = nu + H * W;
    Eigen::MatrixXd P_pred = H * P * H.transpose() + N * N.transpose();
    
    Eigen::VectorXd y_pred = mu + G * W_pred;
    Eigen::MatrixXd S_pred = G * P_pred * G.transpose() + R_full;
    
    // Symmetrize for numerical hygiene
    P_pred = 0.5 * (P_pred + P_pred.transpose());
    S_pred = 0.5 * (S_pred + S_pred.transpose());
    
    // Raw one-step-ahead residual
    Eigen::VectorXd resid = Yt - y_pred;
    
    // Observed entries: NaN != NaN, so equality detects non-NaN
    Array<bool, Dynamic, 1> observed = (Yt.array() == Yt.array());
    const int n_obs_eff = observed.count();
    
    // Store prediction objects
    W_predicted.col(t)   = W_pred;
    Obs_predicted.col(t) = y_pred;
    residuals.col(t)     = resid;
    P_predicted_list[t]  = P_pred;
    S_predicted_list[t]  = S_pred;
    
    // ------------------------
    // No observed data at time t
    // ------------------------
    if (n_obs_eff == 0) {
      W = W_pred;
      P = P_pred;
      
      W_updated.col(t) = W;
      Y_fitted.col(t)  = mu + G * W;   // fitted Y excluding measurement errors
      P_updated[t]     = P;
      Omega_t[t]       = Eigen::MatrixXd(0, 0);
      loglik_vec(t)    = 0.0;
      continue;
    }
    
    // ------------------------
    // Build restricted system
    // ------------------------
    Eigen::VectorXd resid_obs(n_obs_eff);
    Eigen::MatrixXd G_obs(n_obs_eff, n_W);
    Eigen::MatrixXd S_obs(n_obs_eff, n_obs_eff);
    
    int r = 0;
    for (int i = 0; i < n_obs; ++i) {
      if (observed(i)) {
        resid_obs(r) = resid(i);
        G_obs.row(r) = G.row(i);
        
        int c = 0;
        for (int j = 0; j < n_obs; ++j) {
          if (observed(j)) {
            S_obs(r, c) = S_pred(i, j);
            ++c;
          }
        }
        ++r;
      }
    }
    
    // Symmetrize restricted innovation covariance
    S_obs = 0.5 * (S_obs + S_obs.transpose());
    
    // ------------------------
    // Factorization of S_obs
    // ------------------------
    Eigen::LDLT<Eigen::MatrixXd> ldlt(S_obs);
    if (ldlt.info() != Eigen::Success) {
      stop("LDLT decomposition failed for innovation covariance at time index %d.", t + 1);
    }
    
    const Eigen::VectorXd D = ldlt.vectorD();
    for (int i = 0; i < D.size(); ++i) {
      if (!(D(i) > 0.0) || !std::isfinite(D(i))) {
        stop("Innovation covariance is not positive definite at time index %d.", t + 1);
      }
    }
    
    // ------------------------
    // Kalman gain without inverse
    // Gain = P_pred * G_obs' * S_obs^{-1}
    // ------------------------
    Eigen::MatrixXd PGt  = P_pred * G_obs.transpose();
    Eigen::MatrixXd Gain = ldlt.solve(PGt.transpose()).transpose();
    
    // ------------------------
    // Update step
    // ------------------------
    Eigen::VectorXd W_up = W_pred + Gain * resid_obs;
    Eigen::MatrixXd P_up = P_pred - Gain * G_obs * P_pred;
    
    // Symmetrize updated covariance
    P_up = 0.5 * (P_up + P_up.transpose());
    
    // Fitted observables excluding measurement errors
    Eigen::VectorXd y_fit = mu + G * W_up;
    
    // ------------------------
    // Log-likelihood contribution
    // ------------------------
    const double quadform = resid_obs.dot(ldlt.solve(resid_obs));
    const double logdet   = D.array().log().sum();
    
    const double ll_t =
      -0.5 * (static_cast<double>(n_obs_eff) * std::log(2.0 * pi) +
      logdet +
      quadform);
    
    // ------------------------
    // Save / iterate
    // ------------------------
    W = W_up;
    P = P_up;
    
    W_updated.col(t) = W_up;
    Y_fitted.col(t)  = y_fit;
    P_updated[t]     = P_up;
    Omega_t[t]       = S_obs;
    loglik_vec(t)    = ll_t;
  }
  
  const double loglik = loglik_vec.sum();
  
  return Rcpp::List::create(
    Named("loglik")         = loglik,
    Named("loglik.vector")  = loglik_vec,
    Named("W.updated")      = W_updated,
    Named("P.updated")      = P_updated,
    Named("W.predicted")    = W_predicted,
    Named("P.predicted")    = P_predicted_list,
    Named("Obs.predicted")  = Obs_predicted,
    Named("Y.fitted")       = Y_fitted,
    Named("M.predicted")    = S_predicted_list,
    Named("W.0")            = W0,
    Named("P.0")            = P0,
    Named("residual")       = residuals,
    Named("Omega_t")        = Omega_t
  );
}
