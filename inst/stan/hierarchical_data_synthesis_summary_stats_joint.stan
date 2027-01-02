// hierarchical_data_synthesis_summary_stats_joint.stan
//
// Identical to hierarchical_data_synthesis_summary_stats.stan except that
// summary types 1 (median+range) and 2 (median+IQR) use the joint density of
// three order statistics rather than the product of their marginals.
//
// The joint density of order statistics X_(i1) < X_(i2) < X_(i3) from n IID
// observations with CDF F and density f is:
//
//   f(x1,x2,x3) = n! / [(i1-1)! (i2-i1-1)! (i3-i2-1)! (n-i3)!]
//                 * F(x1)^{i1-1} * f(x1)
//                 * [F(x2)-F(x1)]^{i2-i1-1} * f(x2)
//                 * [F(x3)-F(x2)]^{i3-i2-1} * f(x3)
//                 * [1-F(x3)]^{n-i3}
//
// Gap terms with zero exponent are omitted to avoid 0*(-Inf) = NaN.
// Gaps are computed via log_diff_exp for numerical stability.

functions {
  // Regularised incomplete gamma functions on the log scale, written out so
  // that the shape gradient is exact (POINT1_LIKELIHOOD_MATHS.md Part K).
  // log P(a, z) for z < a + 1, by the power series.
  real log_gamma_p_series(real a, real z) {
    real term = 1;
    real total = 1;
    int k = 0;
    while (term > 1e-13 * total && k < 10000) {
      k += 1;
      term *= z / (a + k);
      total += term;
    }
    return a * log(z) - z - lgamma(a + 1) + log(total);
  }
  // log Q(a, z) for z >= a + 1, by Legendre's continued fraction evaluated
  // backwards. The term count is fixed in advance so the gradient converges,
  // and capped so an absurd shape cannot exhaust memory.
  real log_gamma_q_cf(real a, real z) {
    real n_need = fmin(12 + 80 / z + 3 * sqrt(a), 4000);
    int n = 12;
    real f;
    while (n < n_need) n += 1;
    f = z + 2 * n + 1 - a;
    for (j in 1:n) {
      int i = n + 1 - j;
      f = z + 2 * i - 1 - a - i * (i - a) / f;
    }
    return a * log(z) - z - lgamma(a) - log(f);
  }
  // (log P, log Q) from one evaluation. P = 0 at z <= 0 and 1 at z = Inf.
  vector log_gamma_pq(real a, real z) {
    vector[2] out;
    if (z <= 0 || is_inf(z)) {
      out[1] = z <= 0 ? negative_infinity() : 0;
      out[2] = z <= 0 ? 0 : negative_infinity();
      return out;
    }
    if (z < a + 1) {
      out[1] = log_gamma_p_series(a, z);
      out[2] = log1m_exp(out[1]);
    } else {
      out[2] = log_gamma_q_cf(a, z);
      out[1] = log1m_exp(out[2]);
    }
    return out;
  }
  real log_gamma_p(real a, real z) {
    if (z <= 0) return negative_infinity();
    if (is_inf(z)) return 0;
    if (z < a + 1) return log_gamma_p_series(a, z);
    return log1m_exp(log_gamma_q_cf(a, z));
  }
  real log_gamma_q(real a, real z) {
    if (z <= 0) return 0;
    if (is_inf(z)) return negative_infinity();
    if (z < a + 1) return log1m_exp(log_gamma_p_series(a, z));
    return log_gamma_q_cf(a, z);
  }

  // CDF for each distribution
  real dist_cdf_fun(real x, int dist_type, real loc, real phi, real kappa) {
    if (dist_type == 1) {  // lognormal
      return lognormal_cdf(x | loc, phi);
    } else if (dist_type == 2) {  // gamma
      real mean_d = exp(loc);
      real shape = phi;
      real rate = shape / mean_d;
      return exp(log_gamma_p(shape, x * rate));
    } else if (dist_type == 3) {  // weibull
      real scale = exp(loc);
      real shape = phi;
      return weibull_cdf(x | shape, scale);
    } else if (dist_type == 4) {  // burr XII: lambda=exp(loc), c=phi, k=kappa
      real u = log(x) - loc;
      return -expm1(-kappa * log1p_exp(phi * u));
    } else if (dist_type == 5) {  // generalised gamma (Prentice): mu=loc, sigma=phi, Q=kappa
      real gamma_shape = 1.0 / (kappa * kappa);
      real w = (log(x) - loc) / phi;
      return exp(log_gamma_p(gamma_shape, gamma_shape * exp(kappa * w)));
    }
    return 0;
  }

  // "log pdf" for each distribution
  real dist_logpdf_fun(real x, int dist_type, real loc, real phi, real kappa) {
    if (dist_type == 1) {  // lognormal
      return lognormal_lpdf(x | loc, phi);
    } else if (dist_type == 2) {  // gamma
      real mean_d = exp(loc);
      real shape = phi;
      real rate = shape / mean_d;
      return gamma_lpdf(x | shape, rate);
    } else if (dist_type == 3) {  // weibull
      real scale = exp(loc);
      real shape = phi;
      return weibull_lpdf(x | shape, scale);
    } else if (dist_type == 4) {  // burr XII: lambda=exp(loc), c=phi, k=kappa
      real u = log(x) - loc;
      real log_term = log1p_exp(phi * u);  // log(1 + (x/lambda)^c)
      return log(phi) + log(kappa) + (phi - 1) * u - loc - (kappa + 1) * log_term;
    } else if (dist_type == 5) {  // generalised gamma (Prentice): mu=loc, sigma=phi, Q=kappa
      real gamma_shape = 1.0 / (kappa * kappa);
      real w = (log(x) - loc) / phi;
      return log(kappa) - log(phi) - log(x)
             + gamma_shape * log(gamma_shape)
             + gamma_shape * kappa * w
             - gamma_shape * exp(kappa * w)
             - lgamma(gamma_shape);
    }
    return 0;
  }

  // Log-scale CDF for each distribution.
  real dist_log_cdf_fun(real x, int dist_type, real loc, real phi, real kappa) {
    // F_D(0) = 0 for every family here (support starts at 0), handled as an
    // exact special case rather than the general per-family formula below.
    // For Burr XII/generalised gamma (and empirically, Weibull's own
    // weibull_lcdf), that formula involves u = exp(shape * log(x/scale));
    // differentiating w.r.t. shape gives a factor of log(x/scale), which at
    // x=0 is -Inf * 0 = NaN even though the true limit is 0 (a removable
    // singularity). Verified this bypass leaves log-likelihood values
    // unchanged on non-zero x, while giving finite gradients at x=0 for all
    // 5 families.
    if (x <= 0) return negative_infinity();
    if (dist_type == 1) {  // lognormal
      return lognormal_lcdf(x | loc, phi);
    } else if (dist_type == 2) {  // gamma
      real mean_d = exp(loc);
      real rate   = phi / mean_d;
      return log_gamma_p(phi, x * rate);
    } else if (dist_type == 3) {  // weibull
      real scale = exp(loc);
      return weibull_lcdf(x | phi, scale);
    } else if (dist_type == 4) {  // burr XII: lambda=exp(loc), c=phi, k=kappa
      real u = log(x) - loc;
      return log1m_exp(-kappa * log1p_exp(phi * u));
    } else if (dist_type == 5) {  // generalised gamma (Prentice): mu=loc, sigma=phi, Q=kappa
      real gamma_shape = 1.0 / (kappa * kappa);
      real w = (log(x) - loc) / phi;
      return log_gamma_p(gamma_shape, gamma_shape * exp(kappa * w));
    }
    return negative_infinity();
  }

  // Log-scale CCDF (log survivor function) for each distribution.
  real dist_log_ccdf_fun(real x, int dist_type, real loc, real phi, real kappa) {
    // 1 - F_D(0) = 1 for every family here; see dist_log_cdf_fun for why this
    // must be special-cased rather than left to the general formula.
    if (x <= 0) return 0;
    if (dist_type == 1) {  // lognormal
      return lognormal_lccdf(x | loc, phi);
    } else if (dist_type == 2) {  // gamma
      real mean_d = exp(loc);
      real rate   = phi / mean_d;
      return log_gamma_q(phi, x * rate);
    } else if (dist_type == 3) {  // weibull
      real scale = exp(loc);
      return weibull_lccdf(x | phi, scale);
    } else if (dist_type == 4) {  // burr XII: log CCDF = -k * log(1 + (x/lambda)^c)
      real u = log(x) - loc;
      return -kappa * log1p_exp(phi * u);
    } else if (dist_type == 5) {  // generalised gamma (Prentice)
      real gamma_shape = 1.0 / (kappa * kappa);
      real w = (log(x) - loc) / phi;
      return log_gamma_q(gamma_shape, gamma_shape * exp(kappa * w));
    }
    return negative_infinity();
  }

  // Composite 7-node Gauss-Legendre nodes on [a, b] with np panels.
  vector gl7_nodes(real a, real b, int np) {
    vector[7] t = [-0.9491079123427585, -0.7415311855993945, -0.4058451513773832, 0.0,
                    0.4058451513773832,  0.7415311855993945,  0.9491079123427585]';
    real pw = (b - a) / np;
    vector[7 * np] x;
    for (q in 1:np) x[(7 * q - 6):(7 * q)] = a + (q - 0.5) * pw + 0.5 * pw * t;
    return x;
  }

  // Log weights matching gl7_nodes().
  vector gl7_log_weights(real a, real b, int np) {
    vector[7] w = [0.1294849661688697, 0.2797053914892766, 0.3818300505051189,
                   0.4179591836734694, 0.3818300505051189, 0.2797053914892766,
                   0.1294849661688697]';
    vector[7 * np] lw;
    for (q in 1:np) lw[(7 * q - 6):(7 * q)] = log(w) + log(0.5 * (b - a) / np);
    return lw;
  }

  // log P(lo < X_(i1) <= hi | X_(i2) = x2) for hi <= x2, where F(X_(i1)) / F(x2)
  // is Beta(i1, gap) and lF2 = log F(x2). Ranks are real, see
  // POINT1_LIKELIHOOD_MATHS.md Part I.
  real lower_stat_cond_lprob(real lo, real hi, real i1, real gap, real lF2, int np,
                             int dist_type, real loc, real phi, real kappa) {
    vector[7 * np] x = gl7_nodes(lo, hi, np);
    vector[7 * np] lt = gl7_log_weights(lo, hi, np);
    for (j in 1:(7 * np)) {
      real lF1 = dist_log_cdf_fun(x[j], dist_type, loc, phi, kappa);
      lt[j] += dist_logpdf_fun(x[j], dist_type, loc, phi, kappa);
      if (i1 != 1)  lt[j] += (i1 - 1) * lF1;
      if (gap != 1) lt[j] += (gap - 1) * log_diff_exp(lF2, lF1);
    }
    return log_sum_exp(lt) - (i1 + gap - 1) * lF2 - lbeta(i1, gap);
  }

  // log P(lo < X_(i3) <= hi | X_(i2) = x2) for lo >= x2, where
  // (F(X_(i3)) - F(x2)) / S(x2) is Beta(gap, b3), b3 = n + 1 - i3, lS2 = log S(x2).
  real upper_stat_cond_lprob(real lo, real hi, real gap, real b3, real lS2, int np,
                             int dist_type, real loc, real phi, real kappa) {
    vector[7 * np] x = gl7_nodes(lo, hi, np);
    vector[7 * np] lt = gl7_log_weights(lo, hi, np);
    for (j in 1:(7 * np)) {
      real lS3 = dist_log_ccdf_fun(x[j], dist_type, loc, phi, kappa);
      lt[j] += dist_logpdf_fun(x[j], dist_type, loc, phi, kappa);
      if (b3 != 1)  lt[j] += (b3 - 1) * lS3;
      if (gap != 1) lt[j] += (gap - 1) * log_diff_exp(lS2, lS3);
    }
    return log_sum_exp(lt) - (gap + b3 - 1) * lS2 - lbeta(gap, b3);
  }

  // Log probability that three order statistics with ranks i1 < i2 < i3 round
  // to (v1, v2, v3). Integrates the Beta(i2, n+1-i2) density of the middle
  // statistic over its window, times the two conditional window probabilities,
  // with the ordering x1 <= x2 <= x3 kept in the limits. Derivation and checks
  // in POINT1_LIKELIHOOD_MATHS.md Part J.
  real joint_3_order_stat_rounded_loglik(
      real v1, real v2, real v3,
      real i1, real i2, real i3,
      int n, int dist_type, real loc, real phi, real kappa, real resolution,
      int np1, int np2, int np3
  ) {
    real half_res = resolution / 2;
    real v1_lo = fmax(v1 - half_res, 0); real v1_hi = v1 + half_res;
    real v2_lo = fmax(v2 - half_res, 0); real v2_hi = v2 + half_res;
    real v3_lo = fmax(v3 - half_res, 0); real v3_hi = v3 + half_res;

    // x2 must lie above the lowest x1 and below the highest x3. The inner
    // limits change form where x2 crosses v1_hi and v3_lo, so split there.
    real a = fmax(v2_lo, v1_lo);
    real b = fmin(v2_hi, v3_hi);
    if (b <= a) return negative_infinity();
    real c1 = fmin(fmax(fmin(v1_hi, v3_lo), a), b);
    real c2 = fmin(fmax(fmax(v1_hi, v3_lo), a), b);
    array[4] real cut = {a, c1, c2, b};
    real tol = 1e-9 * (b - a);
    int n_seg = 0;
    for (s in 1:3) if (cut[s + 1] - cut[s] > tol) n_seg += 1;
    // share the outer panels between segments, so ties stay within the node budget
    int np_o = 1;
    while (np_o * n_seg < np2) np_o += 1;

    real lnc2 = -lbeta(i2, n + 1 - i2);
    vector[n_seg * 7 * np_o] log_terms;
    int idx = 1;
    for (s in 1:3) {
      if (cut[s + 1] - cut[s] > tol) {
        vector[7 * np_o] x2 = gl7_nodes(cut[s], cut[s + 1], np_o);
        vector[7 * np_o] lw = gl7_log_weights(cut[s], cut[s + 1], np_o);
        for (j in 1:(7 * np_o)) {
          real lF2 = dist_log_cdf_fun(x2[j], dist_type, loc, phi, kappa);
          real lS2 = dist_log_ccdf_fun(x2[j], dist_type, loc, phi, kappa);
          log_terms[idx] = lw[j] + lnc2
            + dist_logpdf_fun(x2[j], dist_type, loc, phi, kappa)
            + (i2 - 1) * lF2 + (n - i2) * lS2
            + lower_stat_cond_lprob(v1_lo, fmin(v1_hi, x2[j]), i1, i2 - i1, lF2, np1,
                                    dist_type, loc, phi, kappa)
            + upper_stat_cond_lprob(fmax(v3_lo, x2[j]), v3_hi, i3 - i2, n + 1 - i3, lS2, np3,
                                    dist_type, loc, phi, kappa);
          idx += 1;
        }
      }
    }
    return log_sum_exp(log_terms);
  }

  // Log-likelihood contribution for a raw frequency-table count that has
  // been rounded to the nearest multiple of `resolution` days: log P(v -
  // resolution/2 <= X < v + resolution/2), rather than treating v as an
  // exact continuous observation (summary_type 4's freq_value, and
  // summary_type 5's degenerate freq_lower==freq_upper point entries).
  // This is the same rounding treatment already applied to reported order
  // statistics, for consistency across every summary type where a single
  // reported value stands in for an underlying continuous, day-rounded
  // observation.
  //
  // No explicit clamp is needed on the lower bound, even when it goes
  // negative (v < resolution/2): unlike the order statistic case, this uses
  // a CDF *difference*, never the point density, so dist_log_cdf_fun's own
  // x<=0 special case (identical for any x<=0, negative or not) already
  // gives the correct result directly.
  // log P(lo < X <= hi), computed from whichever tail is better conditioned.
  //
  // Stan's *_lcdf evaluate F on the linear scale and then take the log, so in
  // the upper tail both bounds round to exactly log(1) = 0 once 1 - F falls
  // below ~1e-16 and log_diff_exp(0, 0) returns -Inf. Silent precision loss
  // sets in earlier still. Above the median the complement S = 1 - F carries
  // the same information with no cancellation, so switch to it there. Same
  // failure class as the beta_lcdf underflow in POINT1_LIKELIHOOD_MATHS.md
  // Part B.3.
  real interval_log_prob_fun(real lo, real hi, int dist_type, real loc, real phi, real kappa) {
    real log_F_hi = dist_log_cdf_fun(hi, dist_type, loc, phi, kappa);
    if (log_F_hi > -0.6931471805599453) {  // F(hi) > 0.5: use the complement
      return log_diff_exp(
        dist_log_ccdf_fun(lo, dist_type, loc, phi, kappa),
        dist_log_ccdf_fun(hi, dist_type, loc, phi, kappa)
      );
    }
    return log_diff_exp(
      log_F_hi,
      dist_log_cdf_fun(lo, dist_type, loc, phi, kappa)
    );
  }

  real rounded_freq_loglik_fun(real v, int dist_type, real loc, real phi, real kappa, real resolution) {
    real half_res = resolution / 2;
    return interval_log_prob_fun(v - half_res, v + half_res, dist_type, loc, phi, kappa);
  }

  // (log F, log S) at x for the gamma families, from one incomplete gamma.
  vector gamma_family_log_pq(real x, int dist_type, real loc, real phi, real kappa) {
    if (x <= 0) return [negative_infinity(), 0]';
    if (dist_type == 2) return log_gamma_pq(phi, x * (phi / exp(loc)));
    return log_gamma_pq(1.0 / (kappa * kappa), 1.0 / (kappa * kappa) * exp(kappa * ((log(x) - loc) / phi)));
  }

  // Log-likelihood of a frequency or interval table for the gamma families.
  // Each distinct endpoint is evaluated once (POINT1_LIKELIHOOD_MATHS.md Part M).
  real shared_endpoint_loglik(array[] real ep, array[] int lo, array[] int hi, array[] int count,
                              int dist_type, real loc, real phi, real kappa) {
    int E = num_elements(ep);
    array[E] vector[2] pq;
    real out = 0;
    for (e in 1:E) pq[e] = gamma_family_log_pq(ep[e], dist_type, loc, phi, kappa);
    for (i in 1:num_elements(count)) {
      // the tail rule of interval_log_prob_fun
      if (pq[hi[i]][1] > -0.6931471805599453) {
        out += count[i] * log_diff_exp(pq[lo[i]][2], pq[hi[i]][2]);
      } else {
        out += count[i] * log_diff_exp(pq[hi[i]][1], pq[lo[i]][1]);
      }
    }
    return out;
  }

  // Log-density of a bivariate normal with mean (mx, my), variances (vx, vy)
  // and covariance cxy. Used for the joint mean/SD likelihood (summary_type
  // 3), which needs a nonzero covariance term for every right-skewed family
  // used here.
  //
  // Guards against a non-positive-definite or non-finite covariance (which
  // can arise from floating-point cancellation, or from the 3rd/4th central
  // moments overflowing at extreme parameter draws explored during warmup)
  // by treating it as a rejected region of parameter space (-Inf) rather
  // than propagating a NaN into target.
  real bvn_log_dens(real x, real y, real mx, real my, real vx, real vy, real cxy) {
    real det  = vx * vy - cxy * cxy;
    if (!(vx > 0) || !(vy > 0) || !(det > 0) || !(det < positive_infinity())) {
      return negative_infinity();
    }
    real dx   = x - mx;
    real dy   = y - my;
    real quad = (dx * dx * vy - 2 * dx * dy * cxy + dy * dy * vx) / det;
    return -log(2 * pi()) - 0.5 * log(det) - 0.5 * quad;
  }

  // Helper function to compute gamma quantile approximation
  real gamma_quantile_approx(real p, real shape, real scale) {
    real z = inv_Phi(p);
    if (shape > 1) {
      return shape * scale * pow(1 - 1.0/(9*shape) + z/(3*sqrt(shape)), 3);
    } else {
      return shape * scale * (1 + z / sqrt(shape));
    }
  }

  // Log of integral_{ex_l}^{ex_r} F_D(T - e) de: truncation denominator
  // for type 7 (right-truncated, doubly censored).  Uses 7-point GL quadrature.
  // Degenerates to log F_D(T - ex_l) when ex_l == ex_r (point exposure).
  real trunc_denom_log(real ex_l, real ex_r, real T,
                       int dist_type, real loc, real phi, real kappa) {
    if (ex_l == ex_r) {
      return dist_log_cdf_fun(T - ex_l, dist_type, loc, phi, kappa);
    }
    array[7] real t = {-0.9491079123427585, -0.7415311855993945,
                       -0.4058451513773832,  0.0,
                        0.4058451513773832,  0.7415311855993945,
                        0.9491079123427585};
    array[7] real w = { 0.1294849661688697,  0.2797053914892767,
                        0.3818300505051189,  0.4179591836734694,
                        0.3818300505051189,  0.2797053914892767,
                        0.1294849661688697};
    real mid  = 0.5 * (ex_r + ex_l);
    real half = 0.5 * (ex_r - ex_l);
    array[7] real log_terms;
    for (k in 1:7) {
      real e_k      = mid + half * t[k];
      real max_del  = T - e_k;
      log_terms[k]  = log(w[k]) + dist_log_cdf_fun(max_del, dist_type, loc, phi, kappa);
    }
    return log_sum_exp(log_terms);
  }

  // Log of integral_{ex_l}^{ex_r} [1 - F_D(T - e)] de: right-censored contribution
  // for type 7 (onset not yet observed by T).  Uses 7-point GL quadrature.
  real right_censor_log_lik(real ex_l, real ex_r, real T,
                             int dist_type, real loc, real phi, real kappa) {
    if (ex_l == ex_r) {
      return log1m_exp(dist_log_cdf_fun(T - ex_l, dist_type, loc, phi, kappa));
    }
    array[7] real t = {-0.9491079123427585, -0.7415311855993945,
                       -0.4058451513773832,  0.0,
                        0.4058451513773832,  0.7415311855993945,
                        0.9491079123427585};
    array[7] real w = { 0.1294849661688697,  0.2797053914892767,
                        0.3818300505051189,  0.4179591836734694,
                        0.3818300505051189,  0.2797053914892767,
                        0.1294849661688697};
    real mid  = 0.5 * (ex_r + ex_l);
    real half = 0.5 * (ex_r - ex_l);
    array[7] real log_terms;
    for (k in 1:7) {
      real e_k     = mid + half * t[k];
      real max_del = T - e_k;
      log_terms[k] = log(w[k]) + log1m_exp(dist_log_cdf_fun(max_del, dist_type, loc, phi, kappa));
    }
    return log_sum_exp(log_terms);
  }

  // Double-censored log-likelihood for one observation (summary type 6).
  // Identical to the version in hierarchical_data_synthesis_summary_stats.stan.
  real dc_log_lik(real ex_l, real ex_r, real ev_l, real ev_r,
                  int dist_type, real loc, real phi, real kappa, real resolution) {
    // 7-point Gauss-Legendre nodes/weights on [-1, 1] (Abramowitz & Stegun
    // table 25.4), shared by every case below. Every case quadratures over
    // the exposure side (its genuinely reported window in Cases 2-4, or a
    // resolution-wide window standing in for a point report in Cases 1/3),
    // treating the event side as a closed-form probability at each exposure
    // node: dist_log_cdf_fun's CDF-difference when event is a genuine
    // window (Cases 2, 4), or rounded_freq_loglik_fun's resolution-wide
    // probability when event is itself a point report (Cases 1, 3). This
    // keeps every case's Jacobian-dropping convention identical to Case 4's
    // pre-existing one: calling this function with a point widened to its
    // own resolution window gives the exact same result, node for node, as
    // calling Case 4 directly with that window as an explicit interval.
    array[7] real t = {-0.9491079123427585, -0.7415311855993945,
                       -0.4058451513773832,  0.0,
                        0.4058451513773832,  0.7415311855993945,
                        0.9491079123427585};
    array[7] real w = { 0.1294849661688697,  0.2797053914892767,
                        0.3818300505051189,  0.4179591836734694,
                        0.3818300505051189,  0.2797053914892767,
                        0.1294849661688697};
    real half_res = resolution / 2;

    // Case 1: both endpoints point-observed. Exposure and event are each
    // independently day-rounded, so the delay's implied distribution is the
    // convolution of two independent Uniform(-resolution/2, resolution/2)
    // rounding errors: a triangular kernel of half-width `resolution`, not
    // the single rounded_freq_loglik_fun evaluation used before. Integrating
    // out the exposure side analytically collapses the general double
    // integral to this 1D quadrature over rounded_freq_loglik_fun exactly,
    // no approximation in that reduction step.
    if (ex_l == ex_r && ev_l == ev_r) {
      real d = ev_l - ex_l;
      array[7] real log_terms;
      for (k in 1:7) {
        real v_k = half_res * t[k];
        log_terms[k] = log(w[k]) + rounded_freq_loglik_fun(d - v_k, dist_type, loc, phi, kappa, resolution);
      }
      return log_sum_exp(log_terms);
    }
    // Case 2: point exposure, interval event. Exposure is day-rounded; event
    // stays exactly as reported (a genuine censoring window, not itself
    // rounded further). Quadrature averages the point-exposure formula over
    // exposure's own rounding window instead of evaluating it once at the
    // exact reported value.
    if (ex_l == ex_r) {
      array[7] real log_terms;
      for (k in 1:7) {
        real e_k = ex_l + half_res * t[k];
        log_terms[k] = log(w[k]) + interval_log_prob_fun(
          ev_l - e_k, ev_r - e_k, dist_type, loc, phi, kappa);
      }
      return log_sum_exp(log_terms);
    }
    // Case 3: interval exposure, point event. Quadrature over the genuinely
    // reported exposure window, exactly like Case 4, but with the event
    // side's closed-form CDF-difference replaced by rounded_freq_loglik_fun
    // (event is itself a point report, standing in for its own resolution
    // window) instead of the exact reported event window Case 4 uses.
    if (ev_l == ev_r) {
      real mid = 0.5 * (ex_r + ex_l);
      real half = 0.5 * (ex_r - ex_l);
      array[7] real log_terms;
      for (k in 1:7) {
        real e_k = mid + half * t[k];
        log_terms[k] = log(w[k]) + rounded_freq_loglik_fun(ev_l - e_k, dist_type, loc, phi, kappa, resolution);
      }
      return log_sum_exp(log_terms);
    }
    // Case 4: both interval-censored (quadrature on [ex_l, ex_r]).
    // The Jacobian factor (ex_r - ex_l)/2 is constant in theta and is dropped.
    real mid  = 0.5 * (ex_r + ex_l);
    real half = 0.5 * (ex_r - ex_l);
    array[7] real log_terms;
    for (k in 1:7) {
      real e_k = mid + half * t[k];
      log_terms[k] = log(w[k]) + interval_log_prob_fun(
        ev_l - e_k, ev_r - e_k, dist_type, loc, phi, kappa);
    }
    return log_sum_exp(log_terms);
  }
}

data {
  int<lower=1> n_datasets;
  array[n_datasets] int<lower=1> n_obs;
  array[n_datasets] int<lower=1,upper=7> summary_type; // 1=median+range, 2=median+IQR, 3=mean+sd, 4=raw freq table, 5=interval-censored freq table, 6=double interval-censored freq table, 7=double interval-censored with right truncation/censoring
  int<lower=1,upper=5> dist_type;

  array[n_datasets] real<lower=0> obs_stat1;
  array[n_datasets] real<lower=0> obs_stat2;
  array[n_datasets] real<lower=0> obs_stat3;

  // Day-fraction rounding resolution (e.g. 1 = whole day, 1/24 = hourly); see
  // detect_resolution() in R/utils.R. Used by summary_type 1/2 (reported
  // order statistics), summary_type 4/5 (raw/degenerate frequency-table
  // counts), and summary_type 6/7's dc_log_lik whenever exposure and/or
  // event is point-observed (Cases 1-3), all treated as rounded values.
  // Ignored for summary_type 3 (populate with 1, unused).
  array[n_datasets] real<lower=0> resolution;

  // Composite-quadrature panel counts for the joint order-statistic rule,
  // indexed by STATISTIC (1 = median, 2 = min/q25, 3 = max/q75), matching the
  // factorised model's n_panels_stat* convention. Derived from the same rho
  // rule but capped so the nested rule stays within a node budget; see
  // .joint_panel_counts() in R/utils.R.
  array[n_datasets] int<lower=1> n_panels_joint1;
  array[n_datasets] int<lower=1> n_panels_joint2;
  array[n_datasets] int<lower=1> n_panels_joint3;

  int<lower=0> n_freq_total;
  array[n_freq_total] real<lower=0> freq_value;
  array[n_freq_total] int<lower=1>  freq_count;
  array[n_datasets]   int<lower=0>  freq_start;
  array[n_datasets]   int<lower=0>  freq_len;

  array[n_freq_total] real<lower=0> freq_lower;
  array[n_freq_total] real<lower=0> freq_upper;

  // Event window bounds for summary_type == 6 and 7 (double interval-censored).
  // For all other summary types these arrays are populated with zeros.
  // For types 6 and 7, freq_lower / freq_upper carry the exposure window (expo_lower, expo_upper).
  array[n_freq_total] real<lower=0> event_lower;   // lower bound of event window; 0 for right-censored (type 7)
  array[n_freq_total] real<lower=0> event_upper;   // upper bound of event window; 0 for right-censored (type 7)

  // Type 7: right truncation / right censoring.
  // event_observed[i] = 1 if onset was recorded, 0 if right-censored (onset not yet seen).
  // truncation_time[d] = analysis date T in days from the reference date; ignored for other types.
  // T is a study-design cutoff, not a rounded observation of a random event
  // time, so it is never treated as day-rounded the way exposure/event
  // windows are (see resolution, above). Set it using the same
  // time-encoding convention as that dataset's own windows.
  array[n_freq_total] int<lower=0, upper=1> event_observed;  // 1=onset seen, 0=right-censored
  array[n_datasets]   real<lower=0>         truncation_time; // analysis date T per dataset

  real mu0_mean;
  real<lower=0> mu0_sd;

  real log_tau_mean;
  real<lower=0> log_tau_sd;
  // If positive, tau ~ half-normal(0, tau_half_normal_scale) replaces the prior above.
  real<lower=0> tau_half_normal_scale;

  // log_phi0 is the population-mean log dispersion; per-study dispersion
  // phi_d is hierarchical (see log_omega below), not a shared scalar.
  real log_phi_mean;
  real<lower=0> log_phi_sd;

  // omega is the between-study SD of log dispersion (log_phi_d), analogous
  // to tau for location. See hierarchical_data_synthesis_summary_stats.stan
  // for the default value and how it was chosen.
  real log_omega_mean;
  real<lower=0> log_omega_sd;

  real log_kappa_mean;
  real<lower=0> log_kappa_sd;

  // Study-level covariates (zero columns switches them off); see
  // POINT6_FORMAT_COVARIATE_PLAN.md. mu0 and phi0 refer to a study with X = 0.
  int<lower=0> n_cov_loc;
  matrix[n_datasets, n_cov_loc] X_loc;
  real<lower=0> beta_loc_sd;
  int<lower=0> n_cov_disp;
  matrix[n_datasets, n_cov_disp] X_disp;
  real<lower=0> gamma_disp_sd;
}

transformed data {
  // Distinct interval endpoints of each type 4 and 5 table, for the gamma
  // families. ep_lo and ep_hi index a row's endpoints within its dataset.
  int share_ep = (dist_type == 2 || dist_type == 5);
  array[share_ep ? 2 * n_freq_total : 0] real ep_value;
  array[n_freq_total] int ep_lo = rep_array(0, n_freq_total);
  array[n_freq_total] int ep_hi = rep_array(0, n_freq_total);
  array[n_datasets] int ep_start = rep_array(1, n_datasets);
  array[n_datasets] int ep_len = rep_array(0, n_datasets);
  real z_q25 = -0.6745;
  real z_q75 = 0.6745;
  real z_q90 = 1.28155;
  real z_q95 = 1.64485;

  // Non-strict (<=), matching the factorised model: day-rounding a
  // short-incubation dataset routinely produces exact ties between
  // reported statistics (e.g. Q1 == median), which a strict check would
  // reject and abort the entire fit on. joint_3_order_stat_rounded_loglik
  // keeps the ordering in its integration limits, so ties are handled exactly.
  for (d in 1:n_datasets) {
    if (summary_type[d] == 1) {
      if (obs_stat2[d] > obs_stat1[d] || obs_stat1[d] > obs_stat3[d]) {
        reject("For summary_type=1, must have min <= median <= max");
      }
      if (resolution[d] <= 0) {
        reject("For summary_type=1, resolution must be > 0");
      }
    } else if (summary_type[d] == 2) {
      if (obs_stat2[d] > obs_stat1[d] || obs_stat1[d] > obs_stat3[d]) {
        reject("For summary_type=2, must have q25 <= median <= q75");
      }
      if (resolution[d] <= 0) {
        reject("For summary_type=2, resolution must be > 0");
      }
    } else if (summary_type[d] == 3) {
      // A sample SD is undefined for a single observation; the mean/SD
      // likelihood also divides by (n-1), which is degenerate at n=1.
      if (n_obs[d] < 2) {
        reject("For summary_type=3, n_obs must be >= 2 (a sample SD requires at least 2 observations)");
      }
    } else if (summary_type[d] == 4) {
      if (freq_len[d] == 0) {
        reject("For summary_type=4, freq_len must be > 0");
      }
      if (resolution[d] <= 0) {
        reject("For summary_type=4, resolution must be > 0");
      }
    } else if (summary_type[d] == 5) {
      if (freq_len[d] == 0) {
        reject("For summary_type=5, freq_len must be > 0");
      }
      if (resolution[d] <= 0) {
        reject("For summary_type=5, resolution must be > 0");
      }
    } else if (summary_type[d] == 6) {
      if (freq_len[d] == 0) {
        reject("For summary_type=6, freq_len must be > 0");
      }
      if (resolution[d] <= 0) {
        reject("For summary_type=6, resolution must be > 0");
      }
    } else if (summary_type[d] == 7) {
      if (freq_len[d] == 0) {
        reject("For summary_type=7, freq_len must be > 0");
      }
      if (truncation_time[d] <= 0) {
        reject("For summary_type=7, truncation_time must be > 0");
      }
      if (resolution[d] <= 0) {
        reject("For summary_type=7, resolution must be > 0");
      }
    }
  }

  if (share_ep) {
    int pos = 0;
    for (j in 1:(2 * n_freq_total)) ep_value[j] = 0;
    for (d in 1:n_datasets) {
      if (summary_type[d] == 4 || summary_type[d] == 5) {
        int first = pos + 1;
        ep_start[d] = first;
        for (i in freq_start[d]:(freq_start[d] + freq_len[d] - 1)) {
          array[2] real x;
          if (summary_type[d] == 4) {
            x = {freq_value[i] - resolution[d] / 2, freq_value[i] + resolution[d] / 2};
          } else if (freq_lower[i] == freq_upper[i]) {
            x = {freq_lower[i] - resolution[d] / 2, freq_lower[i] + resolution[d] / 2};
          } else {
            x = {freq_lower[i], freq_upper[i]};
          }
          for (side in 1:2) {
            int found = 0;
            for (j in first:pos) {
              if (found == 0 && (ep_value[j] == x[side] ||
                                 abs(ep_value[j] - x[side]) <= 1e-12 * fmax(1, abs(x[side])))) found = j;
            }
            if (found == 0) {
              pos += 1;
              ep_value[pos] = x[side];
              found = pos;
            }
            if (side == 1) ep_lo[i] = found - first + 1; else ep_hi[i] = found - first + 1;
          }
        }
        ep_len[d] = pos - first + 1;
      }
    }
  }
}

parameters {
  real mu0;
  real log_tau;
  real log_phi0;
  real log_omega;
  real log_kappa;
  vector[n_datasets] loc_d_raw;
  vector[n_datasets] log_phi_d_raw;
  vector[n_cov_loc] beta_loc;      // Covariate effects on location
  vector[n_cov_disp] gamma_disp;   // Covariate effects on log dispersion
}

transformed parameters {
  real<lower=0> tau    = exp(log_tau);
  real<lower=0> phi0   = exp(log_phi0);
  real<lower=0> omega  = exp(log_omega);
  real<lower=0> kappa  = exp(log_kappa);
  vector[n_datasets] loc_d = mu0 + tau * loc_d_raw;
  // Per-study dispersion. kappa stays shared: see Appendix B of
  // vignettes/gg_identifiability.Rmd (rank-1 type-3 profile Fisher
  // information for the shape pair).
  vector<lower=0>[n_datasets] phi_d = exp(log_phi0 + omega * log_phi_d_raw);
  if (n_cov_loc > 0) loc_d += X_loc * beta_loc;
  if (n_cov_disp > 0) phi_d = phi_d .* exp(X_disp * gamma_disp);
}

model {
  mu0           ~ normal(mu0_mean, mu0_sd);
  if (tau_half_normal_scale > 0) {
    tau ~ normal(0, tau_half_normal_scale);
    target += log_tau;  // Jacobian of tau = exp(log_tau)
  } else {
    log_tau ~ normal(log_tau_mean, log_tau_sd);
  }
  log_phi0      ~ normal(log_phi_mean, log_phi_sd);
  log_omega     ~ normal(log_omega_mean, log_omega_sd);
  log_kappa     ~ normal(log_kappa_mean, log_kappa_sd);
  log_phi_d_raw ~ std_normal();

  loc_d_raw ~ std_normal();
  beta_loc ~ normal(0, beta_loc_sd);
  gamma_disp ~ normal(0, gamma_disp_sd);

  for (d in 1:n_datasets) {
    real loc = loc_d[d];
    real phi = phi_d[d];
    int n = n_obs[d];

    if (summary_type[d] == 1) {  // median + range: joint density of (min, median, max), rounded
      real k_median = (n + 1) / 2.0;
      target += joint_3_order_stat_rounded_loglik(
          obs_stat2[d], obs_stat1[d], obs_stat3[d],  // x1=min, x2=median, x3=max
          1, k_median, n,                             // i1=1, i2=k_median, i3=n
          n, dist_type, loc, phi, kappa, resolution[d],
          n_panels_joint2[d], n_panels_joint1[d], n_panels_joint3[d]);
    }

    else if (summary_type[d] == 2) {  // median + IQR: joint density of (q25, median, q75), rounded
      real k_median = (n + 1) / 2.0;
      real k_q25 = fmax((n + 1) / 4.0, 1);
      real k_q75 = fmin(3 * (n + 1) / 4.0, n);
      target += joint_3_order_stat_rounded_loglik(
          obs_stat2[d], obs_stat1[d], obs_stat3[d],  // x1=q25, x2=median, x3=q75
          k_q25, k_median, k_q75,
          n, dist_type, loc, phi, kappa, resolution[d],
          n_panels_joint2[d], n_panels_joint1[d], n_panels_joint3[d]);
    }

    else if (summary_type[d] == 3) {  // mean + sd (identical to factorised model, see there for derivation)
      real mean_d;
      real var_d;  // sigma_d^2
      real mu3;
      real mu4;
      int  moments_ok = 1;

      if (dist_type == 1) {  // lognormal
        real w_ln = exp(phi^2);  // named w_ln, not omega, to avoid shadowing the
                                  // model-level between-study dispersion SD
        mean_d = exp(loc + phi^2 / 2);
        var_d  = mean_d^2 * (w_ln - 1);
        mu3    = (w_ln + 2) * (w_ln - 1)^2 * mean_d^3;
        mu4    = (w_ln^4 + 2*w_ln^3 + 3*w_ln^2 - 3) * (w_ln - 1)^2 * mean_d^4;

      } else if (dist_type == 2) {  // gamma
        real shape = phi;
        mean_d = exp(loc);
        var_d  = mean_d^2 / shape;
        mu3    = 2 * mean_d^3 / shape^2;
        mu4    = (3 + 6 / shape) * var_d^2;

      } else if (dist_type == 3) {  // weibull
        real shape = phi;
        real scale = exp(loc);
        real g1 = tgamma(1 + 1.0/shape);
        real g2 = tgamma(1 + 2.0/shape);
        real g3 = tgamma(1 + 3.0/shape);
        real g4 = tgamma(1 + 4.0/shape);
        mean_d = scale * g1;
        var_d  = scale^2 * (g2 - g1^2);
        mu3    = scale^3 * (g3 - 3*g1*g2 + 2*g1^3);
        mu4    = scale^4 * (g4 - 4*g1*g3 + 6*g1^2*g2 - 3*g1^4);

      } else if (dist_type == 4) {  // burr XII: lambda=exp(loc), c=phi, k=kappa
        // 4th moment (needed for Var(S^2)) requires k*c > 4, stricter than
        // the k*c > 2 needed for the variance alone.
        real kc = kappa * phi;
        if (kc <= 4.0) {
          moments_ok = 0;
          target += negative_infinity();
        } else {
          // Smooth log-barrier just above the true boundary (see
          // hierarchical_data_synthesis_summary_stats.stan for the full
          // rationale): fades to exactly 0 by kc=4+KC_MARGIN, leaving
          // every configuration outside this small margin unchanged.
          // a prior on this study's own dispersion, so it enters once per study
          if (kc < 4.0 + 0.5) {
            target += log(kc - 4.0) - log(0.5);
          }
          real lam = exp(loc);
          real m1 = lam   * kappa * exp(lbeta(kappa - 1.0/phi, 1 + 1.0/phi));
          real m2 = lam^2 * kappa * exp(lbeta(kappa - 2.0/phi, 1 + 2.0/phi));
          real m3 = lam^3 * kappa * exp(lbeta(kappa - 3.0/phi, 1 + 3.0/phi));
          real m4 = lam^4 * kappa * exp(lbeta(kappa - 4.0/phi, 1 + 4.0/phi));
          mean_d = m1;
          var_d  = abs(m2 - m1^2);
          mu3    = m3 - 3*m1*m2 + 2*m1^3;
          mu4    = m4 - 4*m1*m3 + 6*m1^2*m2 - 3*m1^4;
        }

      } else if (dist_type == 5) {  // generalised gamma (Prentice): mu=loc, sigma=phi, Q=kappa
        real gamma_shape = 1.0 / (kappa * kappa);
        real m1 = exp(loc     + 2.0*phi/kappa * log(kappa) + lgamma(gamma_shape + phi/kappa)   - lgamma(gamma_shape));
        real m2 = exp(2.0*loc + 4.0*phi/kappa * log(kappa) + lgamma(gamma_shape + 2.0*phi/kappa) - lgamma(gamma_shape));
        real m3 = exp(3.0*loc + 6.0*phi/kappa * log(kappa) + lgamma(gamma_shape + 3.0*phi/kappa) - lgamma(gamma_shape));
        real m4 = exp(4.0*loc + 8.0*phi/kappa * log(kappa) + lgamma(gamma_shape + 4.0*phi/kappa) - lgamma(gamma_shape));
        mean_d = m1;
        var_d  = abs(m2 - m1^2);
        mu3    = m3 - 3*m1*m2 + 2*m1^3;
        mu4    = m4 - 4*m1*m3 + 6*m1^2*m2 - 3*m1^4;
      }

      if (moments_ok == 1) {
        real var_mean = var_d / n;
        real var_var2 = (mu4 - ((n - 3.0) / (n - 1.0)) * var_d^2) / n;
        real cov_mv2  = mu3 / n;
        target += bvn_log_dens(obs_stat1[d], obs_stat2[d]^2, mean_d, var_d, var_mean, var_var2, cov_mv2);
      }
    }

    else if (summary_type[d] == 4) {  // raw frequency table
      // Each distinct observed value is treated as rounded to the nearest
      // multiple of `resolution` days, not as an exact continuous observation.
      int s = freq_start[d];
      int len = freq_len[d];
      if (share_ep) {
        target += shared_endpoint_loglik(ep_value[ep_start[d]:(ep_start[d] + ep_len[d] - 1)], ep_lo[s:(s + len - 1)],
                                         ep_hi[s:(s + len - 1)], freq_count[s:(s + len - 1)], dist_type, loc, phi, kappa);
      } else {
        for (i in s:(s + len - 1)) {
          target += freq_count[i] * rounded_freq_loglik_fun(freq_value[i], dist_type, loc, phi, kappa, resolution[d]);
        }
      }
    }

    else if (summary_type[d] == 5) {  // interval-censored frequency table
      // When lower == upper (no reported range), the value is treated as a
      // rounded point observation, like summary_type 4.
      int s = freq_start[d];
      int len = freq_len[d];
      if (share_ep) {
        target += shared_endpoint_loglik(ep_value[ep_start[d]:(ep_start[d] + ep_len[d] - 1)], ep_lo[s:(s + len - 1)],
                                         ep_hi[s:(s + len - 1)], freq_count[s:(s + len - 1)], dist_type, loc, phi, kappa);
      } else {
        for (i in s:(s + len - 1)) {
          if (freq_lower[i] == freq_upper[i]) {
            target += freq_count[i] * rounded_freq_loglik_fun(freq_lower[i], dist_type, loc, phi, kappa, resolution[d]);
          } else {
            target += freq_count[i] * interval_log_prob_fun(
              freq_lower[i], freq_upper[i], dist_type, loc, phi, kappa);
          }
        }
      }
    }

    else if (summary_type[d] == 6) {  // double interval-censored frequency table
      int s = freq_start[d];
      int len = freq_len[d];
      for (i in s:(s + len - 1)) {
        target += freq_count[i] * dc_log_lik(
          freq_lower[i], freq_upper[i],
          event_lower[i], event_upper[i],
          dist_type, loc, phi, kappa, resolution[d]
        );
      }
    }

    else if (summary_type[d] == 7) {  // double interval-censored + right truncation/censoring
      int s = freq_start[d];
      int len = freq_len[d];
      real T = truncation_time[d];
      for (i in s:(s + len - 1)) {
        if (event_observed[i] == 1) {
          target += freq_count[i] * (
            dc_log_lik(freq_lower[i], freq_upper[i],
                       event_lower[i], event_upper[i],
                       dist_type, loc, phi, kappa, resolution[d])
            - trunc_denom_log(freq_lower[i], freq_upper[i], T,
                              dist_type, loc, phi, kappa)
          );
        } else {
          target += freq_count[i] * right_censor_log_lik(
            freq_lower[i], freq_upper[i], T,
            dist_type, loc, phi, kappa
          );
        }
      }
    }
  }
}

generated quantities {
  real pred_mean;
  real pred_median;
  real pred_q25;
  real pred_q75;
  real pred_q90;
  real pred_q95;
  real pred_sd;
  // Joint log-likelihood per dataset (3 slots each for interface compatibility;
  // for types 1 and 2 the joint value is stored in slot idx and slots idx+1,
  // idx+2 are set to 0, since the joint density cannot be decomposed per statistic).
  vector[n_datasets * 3] log_lik;

  // TODO(point 4, task 17): phi is currently evaluated at the population
  // mean phi0 only; these predictive quantities do not yet marginalize over
  // between-study dispersion heterogeneity (omega). A per-draw
  // lognormal_rng(log_phi0, omega) sampling attempt was tried and reverted
  // - see the full explanation in the matching comment in
  // hierarchical_data_synthesis_summary_stats.stan (task 17/68): phi enters
  // multiplicatively inside exp(), so mean() aggregation over L Monte Carlo
  // draws is not numerically stable (confirmed catastrophic outliers on
  // real fits). Table 1 sources predictive median/p95 from R's
  // compute_predictive_cdf() instead.
  {
    real phi = phi0;
    if (n_datasets < 5) {
      real loc_pred = mean(loc_d);

      if (dist_type == 1) {  // lognormal
        pred_mean   = exp(loc_pred + phi^2 / 2);
        pred_median = exp(loc_pred);
        pred_q25    = exp(loc_pred - 0.6745  * phi);
        pred_q75    = exp(loc_pred + 0.6745  * phi);
        pred_q90    = exp(loc_pred + 1.28155 * phi);
        pred_q95    = exp(loc_pred + 1.64485 * phi);
        pred_sd     = sqrt((exp(phi^2) - 1) * exp(2 * loc_pred + phi^2));

      } else if (dist_type == 2) {  // gamma
        real mean_d      = exp(loc_pred);
        real scale_param = mean_d / phi;
        pred_mean   = mean_d;
        pred_sd     = sqrt(mean_d * scale_param);
        pred_median = gamma_quantile_approx(0.5,  phi, scale_param);
        pred_q25    = gamma_quantile_approx(0.25, phi, scale_param);
        pred_q75    = gamma_quantile_approx(0.75, phi, scale_param);
        pred_q90    = gamma_quantile_approx(0.90, phi, scale_param);
        pred_q95    = gamma_quantile_approx(0.95, phi, scale_param);

      } else if (dist_type == 3) {  // weibull
        real scale  = exp(loc_pred);
        pred_mean   = scale * tgamma(1 + 1.0 / phi);
        pred_median = scale * pow(log(2),         1.0 / phi);
        pred_q25    = scale * pow(log(4.0 / 3.0), 1.0 / phi);
        pred_q75    = scale * pow(log(4.0),       1.0 / phi);
        pred_q90    = scale * pow(log(10.0),      1.0 / phi);
        pred_q95    = scale * pow(log(20.0),      1.0 / phi);
        pred_sd     = sqrt(scale^2 * (tgamma(1 + 2.0/phi) - pow(tgamma(1 + 1.0/phi), 2)));

      } else if (dist_type == 4) {  // burr XII
        real lam    = exp(loc_pred);
        pred_median = lam * pow(pow(0.5,  -1.0/kappa) - 1.0, 1.0/phi);
        pred_q25    = lam * pow(pow(0.75, -1.0/kappa) - 1.0, 1.0/phi);
        pred_q75    = lam * pow(pow(0.25, -1.0/kappa) - 1.0, 1.0/phi);
        pred_q90    = lam * pow(pow(0.10, -1.0/kappa) - 1.0, 1.0/phi);
        pred_q95    = lam * pow(pow(0.05, -1.0/kappa) - 1.0, 1.0/phi);
        if (kappa * phi > 1.0) {
          pred_mean = lam * kappa * exp(lbeta(kappa - 1.0/phi, 1.0 + 1.0/phi));
        } else {
          pred_mean = positive_infinity();
        }
        if (kappa * phi > 2.0) {
          real e2 = lam^2 * kappa * exp(lbeta(kappa - 2.0/phi, 1.0 + 2.0/phi));
          pred_sd = sqrt(abs(e2 - pred_mean^2));
        } else {
          pred_sd = positive_infinity();
        }

      } else if (dist_type == 5) {  // generalised gamma: Monte Carlo via gamma_rng
        int L_gg = 200;
        vector[L_gg] gg_samples;
        real gs = 1.0 / (kappa * kappa);
        for (l in 1:L_gg) {
          real y = gamma_rng(gs, 1);
          gg_samples[l] = exp(loc_pred + phi / kappa * log(kappa * kappa * y));
        }
        gg_samples  = sort_asc(gg_samples);
        pred_mean   = mean(gg_samples);
        pred_sd     = sd(gg_samples);
        pred_median = gg_samples[100];
        pred_q25    = gg_samples[50];
        pred_q75    = gg_samples[150];
        pred_q90    = gg_samples[180];
        pred_q95    = gg_samples[190];
      }

    } else {
      int L = 2000;

      if (dist_type == 5) {
        int L_gg = 200;
        vector[L_gg] gg_t_samples;
        real gs = 1.0 / (kappa * kappa);
        for (l in 1:L_gg) {
          real loc_sample = normal_rng(mu0, tau);
          real y = gamma_rng(gs, 1);
          gg_t_samples[l] = exp(loc_sample + phi / kappa * log(kappa * kappa * y));
        }
        gg_t_samples = sort_asc(gg_t_samples);
        pred_mean   = mean(gg_t_samples);
        pred_sd     = sd(gg_t_samples);
        pred_median = gg_t_samples[100];
        pred_q25    = gg_t_samples[50];
        pred_q75    = gg_t_samples[150];
        pred_q90    = gg_t_samples[180];
        pred_q95    = gg_t_samples[190];

      } else {
        vector[L] means;
        vector[L] medians;
        vector[L] q25s;
        vector[L] q75s;
        vector[L] q90s;
        vector[L] q95s;
        vector[L] sds;

        for (l in 1:L) {
          real loc_sample = normal_rng(mu0, tau);

          if (dist_type == 1) {  // lognormal
            means[l]   = exp(loc_sample + phi^2 / 2);
            medians[l] = exp(loc_sample);
            q25s[l]    = exp(loc_sample - 0.6745  * phi);
            q75s[l]    = exp(loc_sample + 0.6745  * phi);
            q90s[l]    = exp(loc_sample + 1.28155 * phi);
            q95s[l]    = exp(loc_sample + 1.64485 * phi);
            sds[l]     = sqrt((exp(phi^2) - 1) * exp(2 * loc_sample + phi^2));

          } else if (dist_type == 2) {  // gamma
            real mean_d      = exp(loc_sample);
            real scale_param = mean_d / phi;
            means[l]   = mean_d;
            sds[l]     = sqrt(mean_d * scale_param);
            medians[l] = gamma_quantile_approx(0.5,  phi, scale_param);
            q25s[l]    = gamma_quantile_approx(0.25, phi, scale_param);
            q75s[l]    = gamma_quantile_approx(0.75, phi, scale_param);
            q90s[l]    = gamma_quantile_approx(0.90, phi, scale_param);
            q95s[l]    = gamma_quantile_approx(0.95, phi, scale_param);

          } else if (dist_type == 3) {  // weibull
            real scale    = exp(loc_sample);
            means[l]      = scale * tgamma(1 + 1.0 / phi);
            medians[l]    = scale * pow(log(2),         1.0 / phi);
            q25s[l]       = scale * pow(log(4.0 / 3.0), 1.0 / phi);
            q75s[l]       = scale * pow(log(4.0),       1.0 / phi);
            q90s[l]       = scale * pow(log(10.0),      1.0 / phi);
            q95s[l]       = scale * pow(log(20.0),      1.0 / phi);
            real var_weib = scale^2 * (tgamma(1 + 2.0/phi) - pow(tgamma(1 + 1.0/phi), 2));
            sds[l]        = sqrt(var_weib);

          } else if (dist_type == 4) {  // burr XII
            real lam_l  = exp(loc_sample);
            medians[l]  = lam_l * pow(pow(0.5,  -1.0/kappa) - 1.0, 1.0/phi);
            q25s[l]     = lam_l * pow(pow(0.75, -1.0/kappa) - 1.0, 1.0/phi);
            q75s[l]     = lam_l * pow(pow(0.25, -1.0/kappa) - 1.0, 1.0/phi);
            q90s[l]     = lam_l * pow(pow(0.10, -1.0/kappa) - 1.0, 1.0/phi);
            q95s[l]     = lam_l * pow(pow(0.05, -1.0/kappa) - 1.0, 1.0/phi);
            if (kappa * phi > 1.0) {
              means[l] = lam_l * kappa * exp(lbeta(kappa - 1.0/phi, 1.0 + 1.0/phi));
            } else {
              means[l] = positive_infinity();
            }
            if (kappa * phi > 2.0) {
              real e2_l = lam_l^2 * kappa * exp(lbeta(kappa - 2.0/phi, 1.0 + 2.0/phi));
              sds[l] = (kappa * phi > 1.0) ? sqrt(abs(e2_l - means[l]^2)) : positive_infinity();
            } else {
              sds[l] = positive_infinity();
            }
          }
        }

        pred_mean   = mean(means);
        pred_median = mean(medians);
        pred_q25    = mean(q25s);
        pred_q75    = mean(q75s);
        pred_q90    = mean(q90s);
        pred_q95    = mean(q95s);
        pred_sd     = mean(sds);
      }
    }
  }

  // Log likelihood
  {
    int idx = 1;

    for (d in 1:n_datasets) {
      real loc = loc_d[d];
      real phi = phi_d[d];
      int n = n_obs[d];

      if (summary_type[d] == 1) {  // joint density of (min, median, max), rounded
        real k_median = (n + 1) / 2.0;
        log_lik[idx] = joint_3_order_stat_rounded_loglik(
            obs_stat2[d], obs_stat1[d], obs_stat3[d],
            1, k_median, n,
            n, dist_type, loc, phi, kappa, resolution[d],
          n_panels_joint2[d], n_panels_joint1[d], n_panels_joint3[d]);
        log_lik[idx + 1] = 0;
        log_lik[idx + 2] = 0;

      } else if (summary_type[d] == 2) {  // joint density of (q25, median, q75), rounded
        real k_median = (n + 1) / 2.0;
        real k_q25    = fmax((n + 1) / 4.0, 1);
        real k_q75    = fmin(3 * (n + 1) / 4.0, n);
        log_lik[idx] = joint_3_order_stat_rounded_loglik(
            obs_stat2[d], obs_stat1[d], obs_stat3[d],
            k_q25, k_median, k_q75,
            n, dist_type, loc, phi, kappa, resolution[d],
          n_panels_joint2[d], n_panels_joint1[d], n_panels_joint3[d]);
        log_lik[idx + 1] = 0;
        log_lik[idx + 2] = 0;

      } else if (summary_type[d] == 3) {  // mean + sd (see model block for derivation)
        real mean_d;
        real var_d;
        real mu3;
        real mu4;
        int  moments_ok = 1;

        if (dist_type == 1) {
          real w_ln = exp(phi^2);  // named w_ln, not omega; see model block
          mean_d = exp(loc + phi^2 / 2);
          var_d  = mean_d^2 * (w_ln - 1);
          mu3    = (w_ln + 2) * (w_ln - 1)^2 * mean_d^3;
          mu4    = (w_ln^4 + 2*w_ln^3 + 3*w_ln^2 - 3) * (w_ln - 1)^2 * mean_d^4;

        } else if (dist_type == 2) {
          real shape = phi;
          mean_d = exp(loc);
          var_d  = mean_d^2 / shape;
          mu3    = 2 * mean_d^3 / shape^2;
          mu4    = (3 + 6 / shape) * var_d^2;

        } else if (dist_type == 3) {
          real shape = phi;
          real scale = exp(loc);
          real g1 = tgamma(1 + 1.0/shape);
          real g2 = tgamma(1 + 2.0/shape);
          real g3 = tgamma(1 + 3.0/shape);
          real g4 = tgamma(1 + 4.0/shape);
          mean_d = scale * g1;
          var_d  = scale^2 * (g2 - g1^2);
          mu3    = scale^3 * (g3 - 3*g1*g2 + 2*g1^3);
          mu4    = scale^4 * (g4 - 4*g1*g3 + 6*g1^2*g2 - 3*g1^4);

        } else if (dist_type == 4) {
          if (kappa * phi <= 4.0) {
            moments_ok = 0;
          } else {
            real lam = exp(loc);
            real m1 = lam   * kappa * exp(lbeta(kappa - 1.0/phi, 1 + 1.0/phi));
            real m2 = lam^2 * kappa * exp(lbeta(kappa - 2.0/phi, 1 + 2.0/phi));
            real m3 = lam^3 * kappa * exp(lbeta(kappa - 3.0/phi, 1 + 3.0/phi));
            real m4 = lam^4 * kappa * exp(lbeta(kappa - 4.0/phi, 1 + 4.0/phi));
            mean_d = m1;
            var_d  = abs(m2 - m1^2);
            mu3    = m3 - 3*m1*m2 + 2*m1^3;
            mu4    = m4 - 4*m1*m3 + 6*m1^2*m2 - 3*m1^4;
          }

        } else if (dist_type == 5) {
          real gamma_shape = 1.0 / (kappa * kappa);
          real m1 = exp(loc     + 2.0*phi/kappa * log(kappa) + lgamma(gamma_shape + phi/kappa)   - lgamma(gamma_shape));
          real m2 = exp(2.0*loc + 4.0*phi/kappa * log(kappa) + lgamma(gamma_shape + 2.0*phi/kappa) - lgamma(gamma_shape));
          real m3 = exp(3.0*loc + 6.0*phi/kappa * log(kappa) + lgamma(gamma_shape + 3.0*phi/kappa) - lgamma(gamma_shape));
          real m4 = exp(4.0*loc + 8.0*phi/kappa * log(kappa) + lgamma(gamma_shape + 4.0*phi/kappa) - lgamma(gamma_shape));
          mean_d = m1;
          var_d  = abs(m2 - m1^2);
          mu3    = m3 - 3*m1*m2 + 2*m1^3;
          mu4    = m4 - 4*m1*m3 + 6*m1^2*m2 - 3*m1^4;
        }

        if (moments_ok == 1) {
          real var_mean = var_d / n;
          real var_var2 = (mu4 - ((n - 3.0) / (n - 1.0)) * var_d^2) / n;
          real cov_mv2  = mu3 / n;
          log_lik[idx]  = bvn_log_dens(obs_stat1[d], obs_stat2[d]^2, mean_d, var_d, var_mean, var_var2, cov_mv2);
        } else {
          log_lik[idx]  = negative_infinity();
        }
        log_lik[idx + 1] = 0;  // unused
        log_lik[idx + 2] = 0;  // unused

      } else if (summary_type[d] == 4) {  // raw frequency table
        real ll_type4 = 0;
        int s = freq_start[d];
        int len = freq_len[d];
        if (share_ep) {
          ll_type4 = shared_endpoint_loglik(ep_value[ep_start[d]:(ep_start[d] + ep_len[d] - 1)], ep_lo[s:(s + len - 1)],
                                            ep_hi[s:(s + len - 1)], freq_count[s:(s + len - 1)], dist_type, loc, phi, kappa);
        } else {
          for (i in s:(s + len - 1)) {
            ll_type4 += freq_count[i] * rounded_freq_loglik_fun(freq_value[i], dist_type, loc, phi, kappa, resolution[d]);
          }
        }
        log_lik[idx]     = ll_type4;
        log_lik[idx + 1] = 0;
        log_lik[idx + 2] = 0;

      } else if (summary_type[d] == 5) {  // interval-censored frequency table
        real ll_type5 = 0;
        int s = freq_start[d];
        int len = freq_len[d];
        if (share_ep) {
          ll_type5 = shared_endpoint_loglik(ep_value[ep_start[d]:(ep_start[d] + ep_len[d] - 1)], ep_lo[s:(s + len - 1)],
                                            ep_hi[s:(s + len - 1)], freq_count[s:(s + len - 1)], dist_type, loc, phi, kappa);
        } else {
          for (i in s:(s + len - 1)) {
            if (freq_lower[i] == freq_upper[i]) {
              ll_type5 += freq_count[i] * rounded_freq_loglik_fun(freq_lower[i], dist_type, loc, phi, kappa, resolution[d]);
            } else {
              ll_type5 += freq_count[i] * interval_log_prob_fun(
                freq_lower[i], freq_upper[i], dist_type, loc, phi, kappa);
            }
          }
        }
        log_lik[idx]     = ll_type5;
        log_lik[idx + 1] = 0;
        log_lik[idx + 2] = 0;

      } else if (summary_type[d] == 6) {  // double interval-censored frequency table
        real ll_type6 = 0;
        int s = freq_start[d];
        int len = freq_len[d];
        for (i in s:(s + len - 1)) {
          ll_type6 += freq_count[i] * dc_log_lik(
            freq_lower[i], freq_upper[i],
            event_lower[i], event_upper[i],
            dist_type, loc, phi, kappa, resolution[d]
          );
        }
        log_lik[idx]     = ll_type6;
        log_lik[idx + 1] = 0;
        log_lik[idx + 2] = 0;

      } else if (summary_type[d] == 7) {  // double interval-censored + right truncation/censoring
        real ll_type7 = 0;
        int s = freq_start[d];
        int len = freq_len[d];
        real T = truncation_time[d];
        for (i in s:(s + len - 1)) {
          if (event_observed[i] == 1) {
            ll_type7 += freq_count[i] * (
              dc_log_lik(freq_lower[i], freq_upper[i],
                         event_lower[i], event_upper[i],
                         dist_type, loc, phi, kappa, resolution[d])
              - trunc_denom_log(freq_lower[i], freq_upper[i], T,
                                dist_type, loc, phi, kappa)
            );
          } else {
            ll_type7 += freq_count[i] * right_censor_log_lik(
              freq_lower[i], freq_upper[i], T,
              dist_type, loc, phi, kappa
            );
          }
        }
        log_lik[idx]     = ll_type7;
        log_lik[idx + 1] = 0;  // unused
        log_lik[idx + 2] = 0;  // unused
      }

      idx += 3;
    }
  }
}
