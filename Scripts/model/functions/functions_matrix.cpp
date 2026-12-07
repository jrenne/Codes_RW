#include <Rcpp.h>
#include <RcppEigen.h>
using namespace Rcpp;
using namespace Eigen;

// [[Rcpp::depends(RcppEigen)]]

// ============================================================
// Helpers
// ============================================================

// [[Rcpp::export]]
MatrixXd vecX2(const MatrixXd& X){
  int p = X.rows();
  int q = X.cols();
  MatrixXd out = MatrixXd::Zero(p * q, 1);
  for(int j=0; j<q; j++){
    for(int i=0; i<p; i++){
      out(j * p + i, 0) = X(i,j);
    }
  }
  return out;
}

// [[Rcpp::export]]
MatrixXd vec_1_mat(const MatrixXd& x, const int nrow, const int ncol){
  MatrixXd X = MatrixXd::Zero(nrow, ncol);
  for(int j=0; j<ncol; j++){
    for(int i=0; i<nrow; i++){
      X(i,j) = x(j * nrow + i, 0);
    }
  }
  return X;
}

// [[Rcpp::export]]
MatrixXd Kronecker_matmat2(const MatrixXd& A, const MatrixXd& B){
  MatrixXd total = MatrixXd::Zero(A.rows()*B.rows(), A.cols()*B.cols());
  for(int i=0; i<A.rows(); i++){
    for(int j=0; j<A.cols(); j++){
      total.block(i*B.rows(), j*B.cols(), B.rows(), B.cols()) = A(i,j) * B;
    }
  }
  return total;
}

// diag(X S X')
// [[Rcpp::export]]
MatrixXd vec_diag_quad_eigen(const MatrixXd& X, const MatrixXd& S){
  int N = X.rows();
  MatrixXd out = MatrixXd::Zero(N,1);
  MatrixXd XS = X * S;
  for(int i=0; i<N; i++){
    out(i,0) = XS.row(i).dot(X.row(i));
  }
  return out;
}

// Apply the maturity-aging operator without constructing its H x H matrix.
MatrixXd shift_maturities_down(const MatrixXd& X){
  MatrixXd out = MatrixXd::Zero(X.rows(), X.cols());
  if(X.rows() > 1){
    out.bottomRows(X.rows() - 1) = X.topRows(X.rows() - 1);
  }
  return out;
}

// Solve (Gamma_{-1} - I) X = rhs. The solution is the negative
// cumulative sum of the rows because the system is lower bidiagonal.
MatrixXd solve_maturity_difference(const MatrixXd& rhs){
  MatrixXd out(rhs.rows(), rhs.cols());
  out.row(0) = -rhs.row(0);
  for(int i=1; i<rhs.rows(); i++){
    out.row(i) = out.row(i-1) - rhs.row(i);
  }
  return out;
}

// Left multiplication by diag(weights), implemented in O(N n).
MatrixXd scale_rows(const MatrixXd& X, const MatrixXd& weights){
  MatrixXd out = X;
  for(int i=0; i<X.rows(); i++){
    out.row(i) *= weights(i,0);
  }
  return out;
}

// ============================================================
// Main solver
// ============================================================

// [[Rcpp::export]]
Rcpp::List initialize_ph_bonds_eh(const Rcpp::List& model){
  MatrixXd mu     = as<MatrixXd>(model["mu"]);
  MatrixXd Phi    = as<MatrixXd>(model["Phi"]);
  MatrixXd Sigma  = as<MatrixXd>(model["Sigma"]);
  double mu_pi0   = as<double>(model["mu_pi0"]);
  MatrixXd mu_pi1 = as<MatrixXd>(model["mu_pi1"]);
  int H           = as<int>(model["H"]);
  MatrixXd a1     = as<MatrixXd>(model["a1"]);
  double b1       = as<double>(model["b1"]);
  
  int n = mu.rows();
  
  if(mu.cols() != 1){
    stop("`mu` must be a numeric column vector.");
  }
  if(Phi.rows() != n || Phi.cols() != n){
    stop("`Phi` must be an n x n matrix.");
  }
  if(Sigma.rows() != n || Sigma.cols() != n){
    stop("`Sigma` must be an n x n matrix.");
  }
  if(mu_pi1.rows() != n || mu_pi1.cols() != 1){
    stop("`mu_pi1` must be a numeric column vector of length n.");
  }
  if(H < 1){
    stop("`H` must be a positive integer.");
  }
  if(a1.rows() != n || a1.cols() != 1){
    stop("`a1` must be a numeric column vector of length n.");
  }
  
  MatrixXd A_dollar = MatrixXd::Zero(H, n);
  MatrixXd B_dollar = MatrixXd::Zero(H, 1);
  MatrixXd A_pi     = MatrixXd::Zero(H, n);
  MatrixXd B_pi     = MatrixXd::Zero(H, 1);
  
  MatrixXd a_dollar_prev = MatrixXd::Zero(n, 1);
  double b_dollar_prev = 0.0;
  MatrixXd a_pi_prev = MatrixXd::Zero(n, 1);
  double b_pi_prev = 0.0;
  
  for(int h=0; h<H; h++){
    MatrixXd a_dollar_h = a1 + Phi.transpose() * a_dollar_prev;
    double b_dollar_h = b1 +
      b_dollar_prev +
      (a_dollar_prev.transpose() * mu)(0,0) +
      0.5 * (a_dollar_prev.transpose() * Sigma * a_dollar_prev)(0,0);
    
    A_dollar.row(h) = a_dollar_h.transpose();
    B_dollar(h,0) = b_dollar_h;
    
    MatrixXd a_pi_prev_tilt = a_pi_prev + mu_pi1;
    MatrixXd a_pi_h = a1 + Phi.transpose() * a_pi_prev_tilt;
    double b_pi_h = b1 +
      mu_pi0 +
      b_pi_prev +
      (a_pi_prev_tilt.transpose() * mu)(0,0) +
      0.5 * (a_pi_prev_tilt.transpose() * Sigma * a_pi_prev_tilt)(0,0);
    
    A_pi.row(h) = a_pi_h.transpose();
    B_pi(h,0) = b_pi_h;
    
    a_dollar_prev = a_dollar_h;
    b_dollar_prev = b_dollar_h;
    a_pi_prev = a_pi_h;
    b_pi_prev = b_pi_h;
  }
  
  return Rcpp::List::create(
    Rcpp::Named("A_dollar") = A_dollar,
    Rcpp::Named("B_dollar") = B_dollar,
    Rcpp::Named("A_pi") = A_pi,
    Rcpp::Named("B_pi") = B_pi
  );
}

// Combine recent fixed-point updates by minimizing their residual.
class AndersonPriceUpdates {
  static constexpr int memory = 8;
  MatrixXd updates, residuals;
  int count = 0;
  double best_error = R_PosInf;
  VectorXd best_update;

public:
  explicit AndersonPriceUpdates(int size)
      : updates(size, memory), residuals(size, memory), best_update(size) {}

  void clear() { count = 0; }

  VectorXd next(const VectorXd& current, const VectorXd& update, double error) {
    if (error < best_error) {
      best_error = error;
      best_update = update;
    }
    if (count > 0 && error > 5 * best_error) {
      clear();
      return best_update;
    }
    if (count == memory) {
      updates.leftCols(memory - 1) = updates.rightCols(memory - 1).eval();
      residuals.leftCols(memory - 1) = residuals.rightCols(memory - 1).eval();
      --count;
    }
    const VectorXd residual = update - current;
    updates.col(count) = update;
    residuals.col(count) = residual;
    ++count;
    if (count == 1) return update;

    const int previous = count - 1;
    MatrixXd differences = (-residuals.leftCols(previous)).colwise() + residual;
    const RowVectorXd norms = differences.colwise().norm().cwiseMax(1e-14);
    differences.array().rowwise() /= norms.array();
    ColPivHouseholderQR<MatrixXd> qr(differences);
    qr.setThreshold(1e-8);
    const VectorXd weights = qr.solve(residual).array() / norms.transpose().array();
    const VectorXd correction = ((-updates.leftCols(previous)).colwise() + update) * weights;
    if (correction.allFinite() && correction.cwiseAbs().maxCoeff() < 0.5)
      return update - correction;
    return update;
  }
};

// [[Rcpp::export]]
Rcpp::List solve_ph_bonds_cpp_eigen(const Rcpp::List& model,
                                    Nullable<Rcpp::List> init = R_NilValue,
                                    const double tol = 1e-10,
                                    const int max_iter = 1000,
                                    const double damping = 1.0,
                                    const bool verbose = true,
                                    const bool accelerate = false){
  
  MatrixXd mu       = as<MatrixXd>(model["mu"]);
  MatrixXd Phi      = as<MatrixXd>(model["Phi"]);
  MatrixXd Sigma    = as<MatrixXd>(model["Sigma"]);
  double mu_pi0     = as<double>(model["mu_pi0"]);
  MatrixXd mu_pi1   = as<MatrixXd>(model["mu_pi1"]);
  int H             = as<int>(model["H"]);
  
  MatrixXd mathcalA_dollar_G = as<MatrixXd>(model["mathcalA_dollar_G"]);
  MatrixXd mathcalA_dollar_P = as<MatrixXd>(model["mathcalA_dollar_P"]);
  MatrixXd mathcalA_pi_G     = as<MatrixXd>(model["mathcalA_pi_G"]);
  MatrixXd mathcalA_pi_P     = as<MatrixXd>(model["mathcalA_pi_P"]);
  
  MatrixXd mathcalB_dollar_G = as<MatrixXd>(model["mathcalB_dollar_G"]);
  MatrixXd mathcalB_dollar_P = as<MatrixXd>(model["mathcalB_dollar_P"]);
  MatrixXd mathcalB_pi_G     = as<MatrixXd>(model["mathcalB_pi_G"]);
  MatrixXd mathcalB_pi_P     = as<MatrixXd>(model["mathcalB_pi_P"]);
  
  double gamma = as<double>(model["gamma"]);
  double inflation_deflation = 1.0;
  if (model.containsElementNamed("inflation_deflation") &&
      !Rf_isNull(model["inflation_deflation"])) {
    SEXP weight = model["inflation_deflation"];
    if ((TYPEOF(weight) != REALSXP && TYPEOF(weight) != INTSXP) ||
        Rf_xlength(weight) != 1) {
      stop("inflation_deflation must be a finite scalar in [0, 1].");
    }
    inflation_deflation = as<double>(weight);
    if (!std::isfinite(inflation_deflation) ||
        inflation_deflation < 0.0 || inflation_deflation > 1.0) {
      stop("inflation_deflation must be a finite scalar in [0, 1].");
    }
  }
  MatrixXd a1  = as<MatrixXd>(model["a1"]);
  double b1    = as<double>(model["b1"]);
  const bool log_return_covariance = model.containsElementNamed("log_return_covariance") &&
    as<bool>(model["log_return_covariance"]);
  
  int n = mu.rows();
  int N = 2 * H;
  
  if (H < 1 || n < 1 || mu.cols() != 1 ||
      Phi.rows() != n || Phi.cols() != n || Sigma.rows() != n || Sigma.cols() != n ||
      mu_pi1.rows() != n || mu_pi1.cols() != 1 || a1.rows() != n || a1.cols() != 1) {
    stop("Incompatible state dimensions in the bond-pricing model.");
  }
  for (const MatrixXd* loadings : {&mathcalA_dollar_G, &mathcalA_dollar_P,
                                   &mathcalA_pi_G, &mathcalA_pi_P}) {
    if (loadings->rows() != H || loadings->cols() != n) {
      stop("Supply and demand loadings must have H rows and n columns.");
    }
  }
  for (const MatrixXd* intercepts : {&mathcalB_dollar_G, &mathcalB_dollar_P,
                                     &mathcalB_pi_G, &mathcalB_pi_P}) {
    if (intercepts->rows() != H || intercepts->cols() != 1) {
      stop("Supply and demand intercepts must be H-vector columns.");
    }
  }

  MatrixXd mathcalB = MatrixXd::Zero(N,1);
  mathcalB.block(0,0,H,1) = mathcalB_dollar_G - mathcalB_dollar_P;
  mathcalB.block(H,0,H,1) = mathcalB_pi_G     - mathcalB_pi_P;
  
  MatrixXd mathcalA = MatrixXd::Zero(N,n);
  mathcalA.block(0,0,H,n) = mathcalA_dollar_G - mathcalA_dollar_P;
  mathcalA.block(H,0,H,n) = mathcalA_pi_G     - mathcalA_pi_P;

  MatrixXd base_mathcalA = mathcalA;
  MatrixXd base_mathcalB = mathcalB;
  MatrixXd price_slopes = MatrixXd::Zero(N, 1);
  if (model.containsElementNamed("private_price_slopes") &&
      !Rf_isNull(model["private_price_slopes"])) {
    NumericVector slopes = as<NumericVector>(model["private_price_slopes"]);
    if (slopes.size() != N) stop("private_price_slopes must have length 2H.");
    for (int i = 0; i < N; ++i) {
      if (!R_finite(slopes[i]) || slopes[i] < 0)
        stop("private_price_slopes must be finite and nonnegative.");
      price_slopes(i, 0) = slopes[i];
    }
  }
  bool elastic = price_slopes.maxCoeff() > 0;

  
  if(damping <= 0.0 || damping > 1.0){
    stop("`damping` must belong to (0,1].");
  }
  if(tol <= 0.0){
    stop("`tol` must be a strictly positive scalar.");
  }
  if(max_iter < 1){
    stop("`max_iter` must be a positive integer.");
  }
  
  // ============================================================
  // 1. Unconditional moments of the state vector
  // ============================================================
  MatrixXd Id_n  = MatrixXd::Identity(n,n);
  MatrixXd Id_n2 = MatrixXd::Identity(n*n,n*n);
  
  MatrixXd Ew = (Id_n - Phi).inverse() * mu;
  
  MatrixXd kronPP = Kronecker_matmat2(Phi, Phi);
  MatrixXd vecSigma = vecX2(Sigma);
  MatrixXd vecVw = (Id_n2 - kronPP).inverse() * vecSigma;
  MatrixXd Vw = vec_1_mat(vecVw, n, n);
  
  // ============================================================
  // 2. Constant objects
  // ============================================================
  MatrixXd ones_H1 = MatrixXd::Ones(H,1);
  MatrixXd ones_N1 = MatrixXd::Ones(N,1);

  const double deflation_intercept = inflation_deflation * mu_pi0;
  const MatrixXd deflation_loading = inflation_deflation * ones_N1 * mu_pi1.transpose();
  
  // ============================================================
  // 3. Initialization
  // ============================================================
  const Rcpp::List initial = init.isNull() ?
    initialize_ph_bonds_eh(model) : Rcpp::List(init.get());
  MatrixXd A_dollar = as<MatrixXd>(initial["A_dollar"]);
  MatrixXd B_dollar = as<MatrixXd>(initial["B_dollar"]);
  MatrixXd A_pi = as<MatrixXd>(initial["A_pi"]);
  MatrixXd B_pi = as<MatrixXd>(initial["B_pi"]);

  if(A_dollar.rows() != H || A_dollar.cols() != n){
    stop("`init$A_dollar` must be an H x n matrix.");
  }
  if(B_dollar.rows() != H || B_dollar.cols() != 1){
    stop("`init$B_dollar` must be a numeric vector of length H.");
  }
  if(A_pi.rows() != H || A_pi.cols() != n){
    stop("`init$A_pi` must be an H x n matrix.");
  }
  if(B_pi.rows() != H || B_pi.cols() != 1){
    stop("`init$B_pi` must be a numeric vector of length H.");
  }
  
  // ============================================================
  // 4. Fixed-point iteration
  // ============================================================
  int iter = 0;
  double err = R_PosInf;
  bool converged = false;
  const bool use_fast_update = accelerate && !elastic && damping == 1 && max_iter > 1;
  bool verify = false;
  const int n_prices = H * (n + 1);
  AndersonPriceUpdates anderson(use_fast_update ? 2 * n_prices : 0);
  auto flatten = [&](const MatrixXd& A_nom, const MatrixXd& B_nom,
                     const MatrixXd& A_real, const MatrixXd& B_real) {
    VectorXd result(2 * n_prices);
    result << Map<const VectorXd>(A_nom.data(), H * n), B_nom.col(0),
              Map<const VectorXd>(A_real.data(), H * n), B_real.col(0);
    return result;
  };
  const RowVectorXd deflation = deflation_loading.row(0);
  const double short_variance = (deflation * Sigma).dot(deflation);
  NumericVector err_path(max_iter);
  
  MatrixXd C(N, 1), D(N, n), Theta(N, n);
  auto update_return_coefficients = [&]() {
    C.topRows(H) = shift_maturities_down(B_dollar) - B_dollar;
    C.bottomRows(H) = shift_maturities_down(B_pi) - B_pi + mu_pi0 * ones_H1;
    D.topRows(H) = -A_dollar;
    D.bottomRows(H) = -A_pi;
    Theta.topRows(H) = shift_maturities_down(A_dollar);
    Theta.bottomRows(H) = shift_maturities_down(A_pi) + ones_H1 * mu_pi1.transpose();
  };

  auto gross_return_means = [&](const MatrixXd& adjusted_exposure) {
    const MatrixXd X = D + adjusted_exposure * Phi;
    const MatrixXd log_mean =
      C - deflation_intercept * ones_N1 + adjusted_exposure * mu + X * Ew +
      0.5 * vec_diag_quad_eigen(X, Vw) + 0.5 * vec_diag_quad_eigen(adjusted_exposure, Sigma);
    MatrixXd means(N, 1);
    for (int i = 0; i < N; ++i) means(i, 0) = std::exp(log_mean(i, 0));
    return means;
  };

  MatrixXd covariance_weights = MatrixXd::Ones(N, 1);
  while (iter < max_iter && err > tol) {
    ++iter;
    update_return_coefficients();
    const MatrixXd Theta_star = Theta - deflation_loading;
    if (!log_return_covariance) covariance_weights = gross_return_means(Theta_star);

    // ----------------------------------------------------------
    // update_CD
    // ----------------------------------------------------------
    if (elastic) {
      MatrixXd price_A(N, n), price_B(N, 1);
      price_A.topRows(H) = A_dollar;
      price_A.bottomRows(H) = A_pi;
      price_B.topRows(H) = B_dollar;
      price_B.bottomRows(H) = B_pi;
      mathcalA = base_mathcalA + scale_rows(price_A, price_slopes);
      mathcalB = base_mathcalB + scale_rows(price_B, price_slopes);
    }
    // Subtract the short nominal bond's exposure when forming excess returns.
    // Factor M times the two exposure objects to avoid a dense N x N matrix.
    MatrixXd weighted_mathcalB = scale_rows(mathcalB, covariance_weights);
    MatrixXd weighted_mathcalA = scale_rows(mathcalA, covariance_weights);
    MatrixXd A_dollar_new(H,n), A_pi_new(H,n), B_dollar_new(H,1), B_pi_new(H,1);
    if (use_fast_update && !verify) {
      // Hold aggregate risk terms fixed and update from short to long maturity.
      MatrixXd risk(n,n+1);
      risk.leftCols(n) = (gamma * Sigma) * (Theta_star.transpose() * weighted_mathcalA);
      risk.col(n) = (gamma * Sigma) * (Theta_star.transpose() * weighted_mathcalB);
      const RowVectorXd short_exposure = covariance_weights(0,0) * deflation;
      for (int type = 0; type < 2; ++type) {
        MatrixXd& A = type == 0 ? A_dollar_new : A_pi_new;
        MatrixXd& B = type == 0 ? B_dollar_new : B_pi_new;
        const RowVectorXd indexation = type * mu_pi1.transpose();
        const double inflation = type * mu_pi0;
        RowVectorXd theta = indexation;
        double previous_B = 0;
        for (int h = 0; h < H; ++h) {
          const RowVectorXd exposure = theta - deflation;
          const RowVectorXd premium = (covariance_weights(type * H + h,0) * exposure + short_exposure) * risk;
          A.row(h) = a1.transpose() + theta * Phi - premium.head(n);
          B(h,0) = previous_B + inflation + b1 + theta.dot(mu.col(0)) +
            0.5 * ((exposure * Sigma).dot(exposure) - short_variance) - premium(n);
          theta = A.row(h) + indexation;
          previous_B = B(h,0);
        }
      }
    } else {
      MatrixXd weighted_Theta = scale_rows(Theta_star, covariance_weights);
      MatrixXd risk_left =
        (weighted_Theta.rowwise() - weighted_Theta.row(0)) * Sigma;
      MatrixXd risk_mathcalB =
        risk_left * (Theta_star.transpose() * weighted_mathcalB);
      MatrixXd risk_mathcalA =
        risk_left * (Theta_star.transpose() * weighted_mathcalA);

      MatrixXd diag_term = vec_diag_quad_eigen(Theta_star, Sigma);

      const MatrixXd C_new =
        (-b1) * ones_N1 -
        Theta * mu -
        0.5 * (diag_term - diag_term(0,0) * ones_N1) +
        gamma * risk_mathcalB;

      const MatrixXd D_new =
        -(ones_N1 * a1.transpose()) -
        Theta * Phi +
        gamma * risk_mathcalA;

      MatrixXd C_dollar_new = C_new.block(0,0,H,1);
      MatrixXd C_pi_new     = C_new.block(H,0,H,1);

      MatrixXd D_dollar_new = D_new.block(0,0,H,n);
      MatrixXd D_pi_new     = D_new.block(H,0,H,n);

      A_dollar_new = -D_dollar_new;
      A_pi_new     = -D_pi_new;

      B_dollar_new = solve_maturity_difference(C_dollar_new);
      B_pi_new =
        solve_maturity_difference(C_pi_new - mu_pi0 * ones_H1);

    }

    if (!A_dollar_new.allFinite() || !B_dollar_new.allFinite() ||
        !A_pi_new.allFinite() || !B_pi_new.allFinite()) {
      if (elastic) stop("Non-finite price-sensitive equilibrium iteration.");
      err = R_PosInf;
      err_path(iter-1) = err;
      break;
    }
    // Convergence is determined by the residual of the undamped equation.
    err = (A_dollar_new - A_dollar).cwiseAbs().maxCoeff();
    err = std::max(err, (B_dollar_new - B_dollar).cwiseAbs().maxCoeff());
    err = std::max(err, (A_pi_new - A_pi).cwiseAbs().maxCoeff());
    err = std::max(err, (B_pi_new - B_pi).cwiseAbs().maxCoeff());
    err_path(iter-1) = err;
    
    if (use_fast_update) {
      if (verify && err <= tol) break;
      if (!verify && err <= tol) {
        // Check the returned coefficients with the simultaneous pricing update.
        verify = true;
        err = R_PosInf;
        continue;
      }
      if (verify) anderson.clear();
      const VectorXd next = anderson.next(
        flatten(A_dollar, B_dollar, A_pi, B_pi),
        flatten(A_dollar_new, B_dollar_new, A_pi_new, B_pi_new), err);
      A_dollar = Map<const MatrixXd>(next.data(), H, n);
      B_dollar = next.segment(H * n, H);
      A_pi = Map<const MatrixXd>(next.data() + n_prices, H, n);
      B_pi = next.tail(H);
      verify = false;
    } else {
      A_dollar = damping * A_dollar_new + (1.0 - damping) * A_dollar;
      B_dollar = damping * B_dollar_new + (1.0 - damping) * B_dollar;
      A_pi     = damping * A_pi_new     + (1.0 - damping) * A_pi;
      B_pi     = damping * B_pi_new     + (1.0 - damping) * B_pi;
    }

    if(verbose && (iter == 1 || iter % 10 == 0 || err <= tol)){
      Rcout << "Iteration: " << iter << " | error: " << err << "\n";
    }
  }
  
  converged = (err <= tol);
  
  // ============================================================
  // 5. Final objects
  // ============================================================
  update_return_coefficients();
  const MatrixXd Theta_star = Theta - deflation_loading;
  const MatrixXd mean_gross_return = gross_return_means(Theta_star);
  if (!log_return_covariance) covariance_weights = mean_gross_return;

  // Materialize M once for the public return object. The fixed point above
  // avoids this dense N x N construction.
  MatrixXd weighted_Theta = scale_rows(Theta_star, covariance_weights);
  MatrixXd risk_left =
    (weighted_Theta.rowwise() - weighted_Theta.row(0)) * Sigma;
  MatrixXd M = risk_left * weighted_Theta.transpose();
  
  NumericVector err_path_out(iter);
  for(int i=0; i<iter; i++){
    err_path_out(i) = err_path(i);
  }
  
  return List::create(
    Named("A_dollar")     = A_dollar,
    Named("B_dollar")     = B_dollar,
    Named("A_pi")         = A_pi,
    Named("B_pi")         = B_pi,
    Named("C")            = C,
    Named("D")            = D,
    Named("Theta")        = Theta,
    Named("C_dollar")     = C.topRows(H).eval(),
    Named("C_pi")         = C.bottomRows(H).eval(),
    Named("D_dollar")     = D.topRows(H).eval(),
    Named("D_pi")         = D.bottomRows(H).eval(),
    Named("Theta_dollar") = Theta.topRows(H).eval(),
    Named("Theta_pi")     = Theta.bottomRows(H).eval(),
    Named("kappa")        = covariance_weights,
    Named("mean_gross_return") = mean_gross_return,
    Named("M")            = M,
    Named("Ew")           = Ew,
    Named("Vw")           = Vw,
    Named("iter")         = iter,
    Named("error")        = err,
    Named("error_path")   = err_path_out,
    Named("converged")    = converged,
    Named("model")        = model
  );
}

MatrixXd get_mat_init(SEXP x){
  if (Rf_isMatrix(x)) {
    return as<MatrixXd>(x);
  } else {
    NumericVector v(x);
    int n = v.size();
    MatrixXd out(n,1);
    for(int i=0; i<n; i++){
      out(i,0) = v[i];
    }
    return out;
  }
}

// [[Rcpp::export]]
Rcpp::List initialize_ph_bonds_eh_cpp(const Rcpp::List& model) {
  List inputs = clone(model);
  for (const char* name : {"mu", "mu_pi1", "a1"}) {
    inputs[name] = wrap(get_mat_init(model[name]));
  }
  return initialize_ph_bonds_eh(inputs);
}


MatrixXd get_mat_iota_ncol(SEXP x, Eigen::Index columns) {
  if (Rf_isMatrix(x)) return as<MatrixXd>(x);
  NumericVector values(x);
  if (columns < 1 || values.size() % columns != 0) {
    stop("Vector length is incompatible with the issuance coefficients.");
  }
  return Eigen::Map<MatrixXd>(values.begin(), values.size() / columns, columns);
}


// [[Rcpp::export]]
MatrixXd vecX_iota(const MatrixXd& X) {
  return vecX2(X);
}

// [[Rcpp::export]]
MatrixXd vec_1_iota(const MatrixXd& x, const int nrow, const int ncol) {
  return vec_1_mat(x, nrow, ncol);
}

// [[Rcpp::export]]
MatrixXd Kronecker_matmat_iota(const MatrixXd& A, const MatrixXd& B) {
  return Kronecker_matmat2(A, B);
}

// [[Rcpp::export]]
Rcpp::List compute_iota_specs_cpp(Rcpp::List model_solved) {
  List model = model_solved["model"];
  const MatrixXd Phi = as<MatrixXd>(model["Phi"]);
  const Eigen::Index n = Phi.cols();
  const MatrixXd growth = get_mat_init(model["mu_y1"]);
  const MatrixXd inflation = get_mat_init(model["mu_pi1"]);
  const double growth_mean = as<double>(model["mu_y0"]);
  const double inflation_mean = as<double>(model["mu_pi0"]);

  MatrixXd Ew;
  if (model_solved.containsElementNamed("Ew")) {
    Ew = get_mat_init(model_solved["Ew"]);
  } else {
    Ew = (MatrixXd::Identity(n, n) - Phi).inverse() * get_mat_init(model["mu"]);
  }

  auto issuance = [&](const std::string& suffix, double g0, const MatrixXd& g1) {
    const MatrixXd supply_loadings = as<MatrixXd>(model["mathcalA_" + suffix + "_G"]);
    const MatrixXd supply_intercepts = get_mat_init(model["mathcalB_" + suffix + "_G"]);
    const MatrixXd A = get_mat_iota_ncol(model_solved["A_" + suffix], n);
    const MatrixXd B = get_mat_init(model_solved["B_" + suffix]);
    const Eigen::Index H = supply_intercepts.rows();
    if (H < 1 || supply_intercepts.cols() != 1 || B.rows() != H || B.cols() != 1 ||
        supply_loadings.rows() != H || supply_loadings.cols() != n ||
        A.rows() != H || A.cols() != n ||
        g1.rows() != n || g1.cols() != 1 || Ew.rows() != n || Ew.cols() != 1) {
      stop("Incompatible dimensions in the issuance equations.");
    }
    // Log adjustment for the bond that ages into each maturity.
    MatrixXd aging = MatrixXd::Zero(H, H);
    for (Eigen::Index h = 0; h < H - 1; ++h) aging(h, h + 1) = 1;
    const MatrixXd mean_supply = supply_intercepts + supply_loadings * Ew;
    const MatrixXd ones = MatrixXd::Ones(H, 1);
    const MatrixXd mean_log_adjustment =
      (MatrixXd::Identity(H, H) - aging) * (B + A * Ew) -
      ones * (g0 + (g1.transpose() * Ew)(0, 0));
    const VectorXd carry = mean_log_adjustment.array().exp();
    const VectorXd weight = carry.array() * (aging * mean_supply).array();

    const MatrixXd intercept = supply_intercepts -
      (carry.array() * ((aging * supply_intercepts).array() +
        (aging * mean_supply).array() *
        (B - ones * g0 - aging * B - mean_log_adjustment).array())).matrix();
    const MatrixXd current =
      supply_loadings - weight.asDiagonal() * (A - ones * g1.transpose());
    const MatrixXd lagged =
      -(carry.asDiagonal() * aging * supply_loadings) + weight.asDiagonal() * aging * A;

    List result = List::create(intercept, current, lagged, mean_log_adjustment, mean_supply);
    const std::string label = "_iota_" + suffix + "_G";
    result.attr("names") = CharacterVector::create(
      "B" + label, "C" + label, "D" + label, "E_" + suffix, "sbar_" + suffix + "_G");
    return result;
  };
  model_solved["iota_specs"] = List::create(
    Named("nominal") = issuance("dollar", growth_mean + inflation_mean, growth + inflation),
    Named("ilb") = issuance("pi", growth_mean, growth));
  return model_solved;
}


MatrixXd get_mat_re(SEXP x){
  if (Rf_isMatrix(x)) {
    return as<MatrixXd>(x);
  } else {
    NumericVector v(x);
    int n = v.size();
    MatrixXd out(n,1);
    for(int i=0; i<n; i++){
      out(i,0) = v[i];
    }
    return out;
  }
}

MatrixXd cbind2_re(const MatrixXd& A, const MatrixXd& B){
  if(A.rows() != B.rows()) stop("cbind2_re: incompatible numbers of rows.");
  MatrixXd out(A.rows(), A.cols() + B.cols());
  out.block(0,0,A.rows(),A.cols()) = A;
  out.block(0,A.cols(),B.rows(),B.cols()) = B;
  return out;
}

MatrixXd rbind2_re(const MatrixXd& A, const MatrixXd& B){
  if(A.cols() != B.cols()) stop("rbind2_re: incompatible numbers of columns.");
  MatrixXd out(A.rows() + B.rows(), A.cols());
  out.block(0,0,A.rows(),A.cols()) = A;
  out.block(A.rows(),0,B.rows(),B.cols()) = B;
  return out;
}

// [[Rcpp::export]]
Rcpp::List solve_RE_cpp(const Rcpp::List& model) {
  
  // ---- Dimensions and checks ----
  MatrixXd mu      = get_mat_re(model["mu"]);
  MatrixXd Phi     = as<MatrixXd>(model["Phi"]);
  MatrixXd Sigma12 = as<MatrixXd>(model["Sigma12"]);
  MatrixXd Psi0    = as<MatrixXd>(model["Psi0"]);
  MatrixXd Psi1    = as<MatrixXd>(model["Psi1"]);
  
  int n = Phi.rows();
  
  if(Phi.rows() != n || Phi.cols() != n) stop("Phi must be n x n.");
  if(Psi0.rows() != n || Psi0.cols() != n) stop("Psi0 must be n x n.");
  if(Psi1.rows() != n || Psi1.cols() != n) stop("Psi1 must be n x n.");
  if(mu.rows() != n || mu.cols() != 1) stop("mu must be n x 1.");
  if(Sigma12.rows() != n) stop("Sigma12 must have n rows.");
  
  MatrixXd Id_n = MatrixXd::Identity(n,n);
  
  // ---- Build the companion pencil ----
  // A * s_t = B * s_{t-1}
  // Characteristic polynomial: Psi0*lambda^2 - Id_n*lambda + Phi = 0
  
  MatrixXd zero_nn = MatrixXd::Zero(n,n);
  
  MatrixXd A_top = cbind2_re(Id_n, -Psi0);
  MatrixXd A_bot = cbind2_re(Id_n, zero_nn);
  MatrixXd A = rbind2_re(A_top, A_bot);
  
  MatrixXd B_top = cbind2_re(Phi, Psi1);
  MatrixXd B_bot = cbind2_re(zero_nn, Id_n);
  MatrixXd B = rbind2_re(B_top, B_bot);
  
  A = A + 1e-8 * MatrixXd::Identity(2*n, 2*n);
  B = B + 1e-8 * MatrixXd::Identity(2*n, 2*n);
  
  // ---- QZ decomposition via geigen::gqz ----
  Environment geigen = Environment::namespace_env("geigen");
  Function gqz = geigen["gqz"];
  
  List qz = gqz(_["A"] = A,
                _["B"] = B,
                _["sort"] = "B");
  
  // geigen may return complex matrices even when the final solution is real
  ComplexMatrix S_r = qz["S"];
  ComplexMatrix T_r = qz["T"];
  ComplexMatrix Q_r = qz["Q"];
  ComplexMatrix Z_r = qz["Z"];
  
  int nn = 2*n;
  
  MatrixXcd S(nn, nn), T(nn, nn), Q(nn, nn), Z(nn, nn);
  for(int j=0; j<nn; j++){
    for(int i=0; i<nn; i++){
      Rcomplex cs = S_r(i,j);
      Rcomplex ct = T_r(i,j);
      Rcomplex cq = Q_r(i,j);
      Rcomplex cz = Z_r(i,j);
      S(i,j) = std::complex<double>(cs.r, cs.i);
      T(i,j) = std::complex<double>(ct.r, ct.i);
      Q(i,j) = std::complex<double>(cq.r, cq.i);
      Z(i,j) = std::complex<double>(cz.r, cz.i);
    }
  }
  
  // ---- Check QZ decomposition ----
  MatrixXcd A_c = A.cast<std::complex<double> >();
  MatrixXcd B_c = B.cast<std::complex<double> >();
  
  double errA = (A_c - Q * S * Z.adjoint()).cwiseAbs().maxCoeff();
  double errB = (B_c - Q * T * Z.adjoint()).cwiseAbs().maxCoeff();
  
  // ---- Stable block extraction ----
  MatrixXcd Z_s = Z.block(0, 0, 2*n, n);
  
  // Partition: Z_s = [ Z1 ; Z2 ]
  MatrixXcd Z1 = Z_s.block(0,   0, n, n);
  MatrixXcd Z2 = Z_s.block(n,   0, n, n);
  
  // ---- Compute Phi_tilde ----
  MatrixXcd Phi_tilde_c = Z2 * Z1.inverse();
  
  // ---- Shock loading and constant term ----
  MatrixXcd Id_n_c = Id_n.cast<std::complex<double> >();
  MatrixXcd Psi0_c = Psi0.cast<std::complex<double> >();
  MatrixXcd Psi1_c = Psi1.cast<std::complex<double> >();
  MatrixXcd Sigma12_c = Sigma12.cast<std::complex<double> >();
  MatrixXcd mu_c = mu.cast<std::complex<double> >();
  
  MatrixXcd Sigma12_tilde_c =
    (Id_n_c - Psi0_c * Phi_tilde_c).inverse() * Sigma12_c;
  
  MatrixXcd mu_tilde_c =
    (Id_n_c - Psi1_c - Psi0_c * (Id_n_c + Phi_tilde_c)).inverse() * mu_c;
  
  // ---- Check solution ----
  MatrixXcd resid =
    Id_n_c * Phi_tilde_c - Phi.cast<std::complex<double> >() -
    Psi0_c * Phi_tilde_c * Phi_tilde_c -
    Psi1_c * Phi_tilde_c;
  
  double max_error = resid.cwiseAbs().maxCoeff();
  
  // Return real parts
  MatrixXd Phi_tilde = Phi_tilde_c.real();
  MatrixXd Sigma12_tilde = Sigma12_tilde_c.real();
  MatrixXd mu_tilde = mu_tilde_c.real();
  
  return List::create(
    Named("Phi_tilde") = Phi_tilde,
    Named("Sigma12_tilde") = Sigma12_tilde,
    Named("mu_tilde") = mu_tilde,
    Named("max_error") = max_error,
    Named("qz_error_A") = errA,
    Named("qz_error_B") = errB
  );
}


// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>

using namespace Rcpp;
using namespace Eigen;

// [[Rcpp::export]]
Rcpp::List calc_mu_Phi_h_cpp(const Eigen::Map<Eigen::MatrixXd>& mu,
                             const Eigen::Map<Eigen::MatrixXd>& Phi,
                             const Rcpp::IntegerVector& Hvector) {
  
  // ------------------------------------------------------------
  // For each h in Hvector, computes
  //
  //   E_t(w_{t+1} + ... + w_{t+h}) = mu_h + Phi_h w_t
  //
  // under
  //
  //   w_t = mu + Phi w_{t-1} + Sigma^{1/2} eps_t.
  //
  // Returns:
  //   - mu_h  : n x m matrix, column j corresponds to Hvector[j]
  //   - Phi_h : n x n x m array, slice [,,j] corresponds to Hvector[j]
  //
  // Hvector can be something like c(1, 4, 8).
  // ------------------------------------------------------------
  
  const int n = Phi.rows();
  const int m = Hvector.size();
  
  if (Phi.cols() != n) {
    stop("Phi must be square.");
  }
  if (mu.rows() != n || mu.cols() != 1) {
    stop("mu must be an n x 1 matrix.");
  }
  if (m == 0) {
    stop("Hvector must contain at least one horizon.");
  }
  
  int maxH = 0;
  for (int j = 0; j < m; ++j) {
    if (Hvector[j] < 1) {
      stop("All elements of Hvector must be >= 1.");
    }
    if (Hvector[j] > maxH) {
      maxH = Hvector[j];
    }
  }
  
  // Store all horizons up to maxH
  std::vector<MatrixXd> mu_store(maxH + 1);
  std::vector<MatrixXd> Phi_store(maxH + 1);
  
  // h = 1
  MatrixXd c_h = mu;   // E_t(w_{t+1}) constant part
  MatrixXd P_h = Phi;  // Phi^1
  MatrixXd A_h = mu;   // mu^(1)
  MatrixXd S_h = Phi;  // Phi^(1)
  
  mu_store[1] = A_h;
  Phi_store[1] = S_h;
  
  // Recursion for h >= 2
  for (int h = 2; h <= maxH; ++h) {
    c_h = mu + Phi * c_h; // constant in E_t(w_{t+h})
    P_h = P_h * Phi;      // Phi^h
    A_h += c_h;           // mu^(h)
    S_h += P_h;           // Phi^(h)
    
    mu_store[h] = A_h;
    Phi_store[h] = S_h;
  }
  
  // Output containers
  NumericMatrix mu_h_out(n, m);
  NumericVector Phi_h_out(n * n * m);
  Phi_h_out.attr("dim") = IntegerVector::create(n, n, m);
  
  CharacterVector dimnames_h(m);
  for (int j = 0; j < m; ++j) {
    dimnames_h[j] = "h" + std::to_string(Hvector[j]);
  }
  
  // Fill outputs in the order of Hvector
  for (int j = 0; j < m; ++j) {
    const int h = Hvector[j];
    const MatrixXd& mu_h = mu_store[h];
    const MatrixXd& Phi_h = Phi_store[h];
    
    // mu_h matrix
    for (int i = 0; i < n; ++i) {
      mu_h_out(i, j) = mu_h(i, 0);
    }
    
    // Phi_h array
    for (int col = 0; col < n; ++col) {
      for (int row = 0; row < n; ++row) {
        Phi_h_out[row + n * col + n * n * j] = Phi_h(row, col);
      }
    }
  }
  
  colnames(mu_h_out) = dimnames_h;
  Phi_h_out.attr("dimnames") = List::create(R_NilValue, R_NilValue, dimnames_h);
  
  return List::create(
    Named("Hvector") = Hvector,
    Named("mu_h") = mu_h_out,
    Named("Phi_h") = Phi_h_out
  );
}
