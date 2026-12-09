// Multivariate sparse group lasso (Li, Nan and Zhu, 2015) for HDMVMed.
//
// Minimizes
//   (1/2n) ||Y - X B||_F^2 + sum_{jk} lam1 * W_jk |B_jk| + sum_b lamG * v_b ||B_b||_F
// over B (P x q), where the blocks b partition the penalized coefficients (non-overlapping
// groups: a set of predictor columns J_b times a set of outcomes K_b) and the
// columns in `ucols` are unpenalized and belong to no block.
//
// Implemented via block coordinate descent over blocks (converges by Tseng (2001))
// Each block subproblem is solved exactly:
//   * single-column blocks have a diagonal Hessian, so the block minimizer is
//     the sparse-group proximal map in closed form;
//   * multi-column blocks are solved by accelerated proximal gradient 
//	   on the block, which needs only the |J| x |J| Gram matrix;
//   * the unpenalized columns are updated jointly by least squares.
// An active-set strategy cycles over the nonzero blocks until convergence and
// then performs a full sweep to check the optimality conditions of every
// block. Paths over a decreasing sequence of penalties use warm starts.
//
// Infinite penalty factors (W_jk = Inf or v_b = Inf) force the corresponding
// coefficient or block to zero.

#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <limits>
#include <algorithm>

using namespace Rcpp;

namespace{

const double INF = std::numeric_limits<double>::infinity();

inline double pen(double lam, double w){
  if(std::isinf(w)) return INF;
  return lam * w;
}

inline double soft(double z, double t){
  if(z > t) return z - t;
  if(z < -t) return z + t;
  return 0.0;
}

struct Problem{
  int n, P, q, nb, nu;
  const double* X; // n x P, column major
  const double* W; // P x q penalty factors
  const double* v; // nb block factors
  std::vector<int> ucols;
  std::vector<double> Uinv;  // nu x nu, inverse of X_U' X_U
  std::vector<int> bc, bcs, bo, bos;  // block columns / outcomes (0-based) with starts
  std::vector<double> h; // ||x_j||^2 / n
  std::vector<double> Hcat; // concatenated |J| x |J| Gram matrices / n (multi-column blocks)
  std::vector<int> Hoff; // offset of each block's Gram matrix in Hcat (-1 if single column)
  std::vector<double> Lb; // largest eigenvalue of each block's Gram matrix / n
  int maxinner;
};

// Unpenalized least-squares update. Returns max h_j * delta^2.
double update_unpen(const Problem& pr, double* B, double* R, std::vector<double>& G,
                    std::vector<double>& D){
  const int nu = pr.nu, n = pr.n, q = pr.q, P = pr.P;
  if(nu == 0) return 0.0;
  // G = X_U' R  (nu x q)
  for (int k = 0; k < q; ++k){
    const double* Rk = R + (size_t)n * k;
    for (int a = 0; a < nu; ++a){
      const double* xj = pr.X + (size_t)n * pr.ucols[a];
      double s = 0.0;
      for (int i = 0; i < n; ++i) s += xj[i] * Rk[i];
      G[a + nu * k] = s;
    }
  }
  // D = Uinv G
  double dlx = 0.0;
  for (int k = 0; k < q; ++k){
    for (int a = 0; a < nu; ++a){
      double s = 0.0;
      for (int c = 0; c < nu; ++c) s += pr.Uinv[a + nu * c] * G[c + nu * k];
      D[a + nu * k] = s;
    }
  }
  for (int k = 0; k < q; ++k){
    double* Rk = R + (size_t)n * k;
    for (int a = 0; a < nu; ++a){
      const double d = D[a + nu * k];
      if(d == 0.0) continue;
      const int j = pr.ucols[a];
      const double* xj = pr.X + (size_t)n * j;
      for (int i = 0; i < n; ++i) Rk[i] -= d * xj[i];
      B[j + (size_t)P * k] += d;
      dlx = std::max(dlx, pr.h[j] * d * d);
    }
  }
  return dlx;
}

// Update one block. Returns max h_j * delta^2; sets `nonzero`.
double update_block(const Problem& pr, int b, double lam1, double lamG, double* B,
                    double* R, std::vector<double>& work, bool& nonzero, double* zst){
  const int n = pr.n, P = pr.P;
  const int c0 = pr.bcs[b], m = pr.bcs[b + 1] - c0;
  const int o0 = pr.bos[b], K = pr.bos[b + 1] - o0;
  const double tg = pen(lamG, pr.v[b]);
  const double invn = 1.0 / n;
  double dlx = 0.0;
  nonzero = false;

  if(m == 1){
    const int j = pr.bc[c0];
    const double hj = pr.h[j];
    const double* xj = pr.X + (size_t)n * j;
    double* u = work.data();
    double nrm2 = 0.0;
    for (int kk = 0; kk < K; ++kk){
      const int k = pr.bo[o0 + kk];
      const double* Rk = R + (size_t)n * k;
      double s = 0.0;
      for (int i = 0; i < n; ++i) s += xj[i] * Rk[i];
      const double z = s * invn + hj * B[j + (size_t)P * k];
      zst[kk] = z;
      u[kk] = soft(z, pen(lam1, pr.W[j + (size_t)P * k]));
      nrm2 += u[kk] * u[kk];
    }
    const double nrm = std::sqrt(nrm2);
    const double scale = (nrm <= tg || nrm == 0.0) ? 0.0 : (1.0 - tg / nrm) / hj;
    for (int kk = 0; kk < K; ++kk){
      const int k = pr.bo[o0 + kk];
      const double bnew = u[kk] * scale;
      const double d = bnew - B[j + (size_t)P * k];
      if(bnew != 0.0) nonzero = true;
      if(d == 0.0) continue;
      double* Rk = R + (size_t)n * k;
      for (int i = 0; i < n; ++i) Rk[i] -= d * xj[i];
      B[j + (size_t)P * k] = bnew;
      dlx = std::max(dlx, hj * d * d);
    }
    return dlx;
  }

  // Multi-column block: work layout [G0 | Bold | Bcur | Yt | Bnew | tmp], each m*K.
  const int mk = m * K;
  double* G0 = work.data();
  double* Bold = G0 + mk;
  double* Bcur = Bold + mk;
  double* Yt = Bcur + mk;
  double* Bnew = Yt + mk;
  double* tmp = Bnew + mk;
  const double* H = pr.Hcat.data() + pr.Hoff[b];
  const double L = pr.Lb[b];

  for (int kk = 0; kk < K; ++kk){
    const int k = pr.bo[o0 + kk];
    const double* Rk = R + (size_t)n * k;
    for (int a = 0; a < m; ++a){
      const int j = pr.bc[c0 + a];
      const double* xj = pr.X + (size_t)n * j;
      double s = 0.0;
      for (int i = 0; i < n; ++i) s += xj[i] * Rk[i];
      G0[a + m * kk] = s * invn;
      Bold[a + m * kk] = B[j + (size_t)P * k];
    }
  }
  // Optimality of B_b = 0: || S(G0 + H Bold, lam1 W) || <= lamG v_b
  double nrm2 = 0.0;
  bool bold_zero = true;
  for (int kk = 0; kk < K; ++kk){
    const int k = pr.bo[o0 + kk];
    for (int a = 0; a < m; ++a){
      double z = G0[a + m * kk];
      for (int c = 0; c < m; ++c) z += H[a + m * c] * Bold[c + m * kk];
      const int j = pr.bc[c0 + a];
      zst[a + m * kk] = z;
      const double s = soft(z, pen(lam1, pr.W[j + (size_t)P * k]));
      nrm2 += s * s;
      if(Bold[a + m * kk] != 0.0) bold_zero = false;
    }
  }
  if(std::sqrt(nrm2) <= tg){
    for (int i = 0; i < mk; ++i) Bcur[i] = 0.0;
  } else{
    // FISTA on the block with gradient restart.
    for (int i = 0; i < mk; ++i){ Bcur[i] = Bold[i]; Yt[i] = Bold[i]; }
    double t = 1.0;
    for (int it = 0; it < pr.maxinner; ++it){
      // tmp = Yt - Bold ; grad step V = Yt + (G0 - H tmp)/L
      for (int i = 0; i < mk; ++i) tmp[i] = Yt[i] - Bold[i];
      double unrm2 = 0.0;
      for (int kk = 0; kk < K; ++kk){
        const int k = pr.bo[o0 + kk];
        for (int a = 0; a < m; ++a){
          double hv = 0.0;
          for (int c = 0; c < m; ++c) hv += H[a + m * c] * tmp[c + m * kk];
          const double vv = Yt[a + m * kk] + (G0[a + m * kk] - hv) / L;
          const int j = pr.bc[c0 + a];
          const double s = soft(vv, pen(lam1, pr.W[j + (size_t)P * k]) / L);
          Bnew[a + m * kk] = s;
          unrm2 += s * s;
        }
      }
      const double unrm = std::sqrt(unrm2);
      const double sc = (unrm <= tg / L || unrm == 0.0) ? 0.0 : 1.0 - tg / (L * unrm);
      double maxd = 0.0, maxb = 0.0, restart = 0.0;
      for (int i = 0; i < mk; ++i){
        Bnew[i] *= sc;
        maxd = std::max(maxd, std::fabs(Bnew[i] - Bcur[i]));
        maxb = std::max(maxb, std::fabs(Bnew[i]));
        restart += (Yt[i] - Bnew[i]) * (Bnew[i] - Bcur[i]);
      }
      if(restart > 0.0) t = 1.0;
      const double tn = 0.5 * (1.0 + std::sqrt(1.0 + 4.0 * t * t));
      const double mom = (t - 1.0) / tn;
      for (int i = 0; i < mk; ++i){
        Yt[i] = Bnew[i] + mom * (Bnew[i] - Bcur[i]);
        Bcur[i] = Bnew[i];
      }
      t = tn;
      if(maxd <= 1e-12 * (1.0 + maxb)) break;
    }
  }
  (void)bold_zero;
  for (int kk = 0; kk < K; ++kk){
    const int k = pr.bo[o0 + kk];
    double* Rk = R + (size_t)n * k;
    for (int a = 0; a < m; ++a){
      const int j = pr.bc[c0 + a];
      const double bnew = Bcur[a + m * kk];
      const double d = bnew - Bold[a + m * kk];
      if(bnew != 0.0) nonzero = true;
      if(d == 0.0) continue;
      const double* xj = pr.X + (size_t)n * j;
      for (int i = 0; i < n; ++i) Rk[i] -= d * xj[i];
      B[j + (size_t)P * k] = bnew;
      dlx = std::max(dlx, pr.h[j] * d * d);
    }
  }
  return dlx;
}

// Fit at one (lam1, lamG) from the current B, R. Returns number of passes.
//
// Sequential strong rule (Tibshirani et al., 2012, adapted to the SGLasso): 
// a block that was zero at the previous penalty enters the working set
// only if || S(z_b, (2 lam1 - lam1_prev) W_b) || > (2 lamG - lamG_prev) v_b,
// where z_b is its gradient at the previous solution. The working set is solved
// by active-set cycling; then every block outside it is checked against the
// exact optimality condition (which also refreshes its stored gradient), and
// any violator is added and the working set re-solved. The result is exact.
int fit_one(const Problem& pr, double lam1, double lamG, double lam1_prev, double lamG_prev,
            bool screen, double* B, double* R, double thr, int maxit, bool& converged,
            std::vector<char>& inset, std::vector<double>& zst, const std::vector<int>& zoff){
  std::vector<double> G(std::max(1, pr.nu * pr.q)), D(std::max(1, pr.nu * pr.q));
  int maxwork = 1;
  for (int b = 0; b < pr.nb; ++b){
    const int m = pr.bcs[b + 1] - pr.bcs[b], K = pr.bos[b + 1] - pr.bos[b];
    maxwork = std::max(maxwork, (m == 1) ? K : 6 * m * K);
  }
  std::vector<double> work(maxwork);
  const int P = pr.P;

  // Strong-rule screening of the blocks outside the working set.
  if(screen){
    const double t1 = std::max(0.0, 2.0 * lam1 - lam1_prev);
    const double tG = std::max(0.0, 2.0 * lamG - lamG_prev);
    for (int b = 0; b < pr.nb; ++b){
      if(inset[b]) continue;
      const int c0 = pr.bcs[b], m = pr.bcs[b + 1] - c0;
      const int o0 = pr.bos[b], K = pr.bos[b + 1] - o0;
      const double* z = zst.data() + zoff[b];
      double s2 = 0.0;
      for (int kk = 0; kk < K; ++kk)
        for (int a = 0; a < m; ++a){
          const double w = pr.W[pr.bc[c0 + a] + (size_t)P * pr.bo[o0 + kk]];
          const double sv = soft(z[a + m * kk], pen(t1, w));
          s2 += sv * sv;
        }
      if(std::sqrt(s2) > pen(tG, pr.v[b])) inset[b] = 1;
    }
  } else{
    std::fill(inset.begin(), inset.end(), (char)1);
  }

  std::vector<int> work_set, active;
  work_set.reserve(pr.nb); active.reserve(pr.nb);
  int it = 0;
  converged = false;
  while (it < maxit){
    work_set.clear();
    for (int b = 0; b < pr.nb; ++b) if(inset[b]) work_set.push_back(b);
    // Solve on the working set: sweep it, then cycle over its nonzero blocks.
    while (it < maxit){
      double dlx = update_unpen(pr, B, R, G, D);
      active.clear();
      for (size_t a = 0; a < work_set.size(); ++a){
        bool nz;
        const int b = work_set[a];
        dlx = std::max(dlx, update_block(pr, b, lam1, lamG, B, R, work, nz, zst.data() + zoff[b]));
        if(nz) active.push_back(b);
      }
      ++it;
      if(dlx < thr) break;
      while (it < maxit){
        double d2 = update_unpen(pr, B, R, G, D);
        for (size_t a = 0; a < active.size(); ++a){
          bool nz;
          const int b = active[a];
          d2 = std::max(d2, update_block(pr, b, lam1, lamG, B, R, work, nz, zst.data() + zoff[b]));
        }
        ++it;
        if(d2 < thr) break;
      }
    }
    // Optimality check of every block outside the working set.
    bool violated = false;
    for (int b = 0; b < pr.nb; ++b){
      if(inset[b]) continue;
      bool nz;
      const double d = update_block(pr, b, lam1, lamG, B, R, work, nz, zst.data() + zoff[b]);
      if(nz || d > 0.0){ inset[b] = 1; violated = true; }
    }
    ++it;
    if(!violated){ converged = (it < maxit); break; }
  }
  return it;
}

Problem make_problem(const NumericMatrix& X, const IntegerVector& ucols, const NumericMatrix& Uinv,
                     const IntegerVector& bc, const IntegerVector& bcs, const IntegerVector& bo,
                     const IntegerVector& bos, const NumericVector& h, const NumericVector& Hcat,
                     const IntegerVector& Hoff, const NumericVector& Lb, const NumericMatrix& W,
                     const NumericVector& v, int q, int maxinner){
  Problem pr;
  pr.n = X.nrow(); pr.P = X.ncol(); pr.q = q;
  pr.nb = bcs.size() - 1; pr.nu = ucols.size();
  pr.X = X.begin(); pr.W = W.begin(); pr.v = v.begin();
  pr.ucols.assign(ucols.begin(), ucols.end());
  pr.Uinv.assign(Uinv.begin(), Uinv.end());
  pr.bc.assign(bc.begin(), bc.end()); pr.bcs.assign(bcs.begin(), bcs.end());
  pr.bo.assign(bo.begin(), bo.end()); pr.bos.assign(bos.begin(), bos.end());
  pr.h.assign(h.begin(), h.end());
  pr.Hcat.assign(Hcat.begin(), Hcat.end()); pr.Hoff.assign(Hoff.begin(), Hoff.end());
  pr.Lb.assign(Lb.begin(), Lb.end());
  pr.maxinner = maxinner;
  return pr;
}

}  // namespace

// [[Rcpp::export(name = ".msg_path_cpp")]]
List msg_path_cpp(NumericMatrix X, NumericMatrix Y, IntegerVector ucols, NumericMatrix Uinv,
                  IntegerVector bc, IntegerVector bcs, IntegerVector bo, IntegerVector bos,
                  NumericVector h, NumericVector Hcat, IntegerVector Hoff, NumericVector Lb,
                  NumericMatrix W, NumericVector v, NumericVector lam1, NumericVector lamG,
                  NumericMatrix B0, double tol, int maxit, int maxinner, bool return_coef,
                  NumericMatrix Xtest, NumericMatrix Ytest, bool early_stop, int dfmax){
  const int n = X.nrow(), P = X.ncol(), q = Y.ncol(), L = lam1.size();
  Problem pr = make_problem(X, ucols, Uinv, bc, bcs, bo, bos, h, Hcat, Hoff, Lb, W, v, q, maxinner);

  std::vector<double> B(B0.begin(), B0.end());
  std::vector<double> R(Y.begin(), Y.end());
  // R = Y - X B0
  for (int k = 0; k < q; ++k)
    for (int j = 0; j < P; ++j){
      const double bjk = B[j + (size_t)P * k];
      if(bjk == 0.0) continue;
      const double* xj = X.begin() + (size_t)n * j;
      double* Rk = R.data() + (size_t)n * k;
      for (int i = 0; i < n; ++i) Rk[i] -= bjk * xj[i];
    }
  double ss = 0.0;
  for (size_t i = 0; i < R.size(); ++i) ss += Y[i] * Y[i];
  const double thr = tol * std::max(ss / ((double)n * q), 1e-300);

  const int nt = Xtest.nrow();
  NumericVector test_rss(nt > 0 ? L : 0);
  NumericVector coef(return_coef ? (R_xlen_t)P * q * L : 0);
  IntegerVector iters(L);
  LogicalVector conv(L);
  NumericVector dev(L, NA_REAL);
  if(nt > 0) std::fill(test_rss.begin(), test_rss.end(), NA_REAL);
  int nfit = 0, stop_reason = 0;  // 1: too many active predictors, 2: deviance saturated
  double devprev = 0.0;

  // Working-set flags and stored block gradients persist along the path.
  std::vector<char> inset(pr.nb, 0);
  std::vector<int> zoff(pr.nb);
  int ztot = 0;
  for (int b = 0; b < pr.nb; ++b){
    zoff[b] = ztot;
    ztot += (pr.bcs[b + 1] - pr.bcs[b]) * (pr.bos[b + 1] - pr.bos[b]);
  }
  std::vector<double> zst(std::max(1, ztot), 0.0);
  // Blocks that are nonzero at the start (warm start) begin in the working set.
  for (int b = 0; b < pr.nb; ++b)
    for (int a = pr.bcs[b]; a < pr.bcs[b + 1]; ++a)
      for (int kk = pr.bos[b]; kk < pr.bos[b + 1]; ++kk)
        if(B[pr.bc[a] + (size_t)P * pr.bo[kk]] != 0.0) inset[b] = 1;

  for (int l = 0; l < L; ++l){
    bool cv;
    // At l == 0, the stored gradients are zero, so screening admits nothing and
    // the optimality check over all blocks computes them.
    iters[l] = fit_one(pr, lam1[l], lamG[l], l > 0 ? lam1[l - 1] : lam1[l],
                       l > 0 ? lamG[l - 1] : lamG[l], true, B.data(), R.data(),
                       thr, maxit, cv, inset, zst, zoff);
    conv[l] = cv;
    if(return_coef) std::copy(B.begin(), B.end(), coef.begin() + (size_t)P * q * l);
    if(nt > 0){
      double rss = 0.0;
      std::vector<double> pred(nt);
      for (int k = 0; k < q; ++k){
        std::fill(pred.begin(), pred.end(), 0.0);
        for (int j = 0; j < P; ++j){
          const double bjk = B[j + (size_t)P * k];
          if(bjk == 0.0) continue;
          const double* xj = Xtest.begin() + (size_t)nt * j;
          for (int i = 0; i < nt; ++i) pred[i] += bjk * xj[i];
        }
        const double* yk = Ytest.begin() + (size_t)nt * k;
        for (int i = 0; i < nt; ++i){ const double e = yk[i] - pred[i]; rss += e * e; }
      }
      test_rss[l] = rss;
    }
    nfit = l + 1;
    // Deviance ratio on the training data, for glmnet-style early stopping.
    double rssl = 0.0;
    for (size_t i = 0; i < R.size(); ++i) rssl += R[i] * R[i];
    dev[l] = 1.0 - rssl / std::max(ss, 1e-300);
    Rcpp::checkUserInterrupt();
    if(early_stop){
      // Number of penalized predictors with any nonzero coefficient.
      int nzrows = 0;
      std::vector<char> seen(P, 0);
      for (int b = 0; b < pr.nb; ++b)
        for (int a = pr.bcs[b]; a < pr.bcs[b + 1]; ++a){
          const int j = pr.bc[a];
          if(seen[j]) continue;
          for (int k = 0; k < q; ++k)
            if(B[j + (size_t)P * k] != 0.0){ seen[j] = 1; ++nzrows; break; }
        }
      if(nzrows > dfmax){ stop_reason = 1; break; }
      if(l >= 5 && nzrows > 0 && (dev[l] > 0.999 || dev[l] - devprev < 1e-5 * dev[l])){
        stop_reason = 2; break;
      }
    }
    devprev = dev[l];
  }
  if(return_coef) coef.attr("dim") = IntegerVector::create(P, q, L);
  return List::create(_["coef"] = coef, _["test_rss"] = test_rss,
                      _["iters"] = iters, _["converged"] = conv, _["dev"] = dev,
                      _["nfit"] = nfit, _["stop_reason"] = stop_reason,
                      _["B"] = NumericMatrix(P, q, B.begin()));
}

// Smallest common scale lambda at which every block is zero, for penalties
// lambda * W_jk (entries) and lambda * rho * v_b (blocks), given the residual
// R0 of Y on the unpenalized columns.
// [[Rcpp::export(name = ".msg_lambda_max_cpp")]]
double msg_lambda_max_cpp(NumericMatrix X, NumericMatrix R0, IntegerVector bc, IntegerVector bcs,
                          IntegerVector bo, IntegerVector bos, NumericMatrix W, NumericVector v,
                          double rho){
  const int n = X.nrow(), P = X.ncol();
  const int nb = bcs.size() - 1;
  double lmax = 0.0;
  std::vector<double> z, w;
  for (int b = 0; b < nb; ++b){
    z.clear(); w.clear();
    for (int a = bcs[b]; a < bcs[b + 1]; ++a){
      const int j = bc[a];
      const double* xj = X.begin() + (size_t)n * j;
      for (int kk = bos[b]; kk < bos[b + 1]; ++kk){
        const int k = bo[kk];
        const double* rk = R0.begin() + (size_t)n * k;
        double s = 0.0;
        for (int i = 0; i < n; ++i) s += xj[i] * rk[i];
        z.push_back(s / n);
        w.push_back(W[j + (size_t)P * k]);
      }
    }
    const double tv = std::isinf(v[b]) ? INF : rho * v[b];
    if(std::isinf(tv)) continue;
    double hi = 0.0;
    bool unbounded = false;
    for (size_t i = 0; i < z.size(); ++i){
      if(std::isinf(w[i])) continue;
      if(w[i] <= 0.0){ if(std::fabs(z[i]) > 0.0) unbounded = true; continue; }
      hi = std::max(hi, std::fabs(z[i]) / w[i]);
    }
    if(unbounded && tv <= 0.0) return INF;
    if(unbounded){
      // entries with zero weight: block zero iff ||S|| <= lambda * tv; grow hi
      double nz = 0.0;
      for (size_t i = 0; i < z.size(); ++i) nz += z[i] * z[i];
      hi = std::max(hi, std::sqrt(nz) / tv);
    }
    if(hi <= lmax) continue;
    auto f = [&](double lam){
      double s2 = 0.0;
      for (size_t i = 0; i < z.size(); ++i){
        const double s = soft(z[i], pen(lam, w[i]));
        s2 += s * s;
      }
      return std::sqrt(s2) - lam * tv;
    };
    double lo = lmax;
    if(f(lo) <= 0.0) continue;
    for (int it = 0; it < 100; ++it){
      const double mid = 0.5 * (lo + hi);
      if(f(mid) <= 0.0) hi = mid; else lo = mid;
      if(hi - lo <= 1e-12 * hi) break;
    }
    lmax = std::max(lmax, hi);
  }
  return lmax;
}
