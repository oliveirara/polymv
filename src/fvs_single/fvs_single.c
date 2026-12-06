#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <chealpix.h>
#include <nlopt.h>

#include "fvs_single.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define NSIDE_COARSE 64
#define NSIDE_FINE 1024
#define FINE_RADIUS_DEG 2.0

typedef struct _SingleData {
  int n;
  double *restrict x;
  double *restrict y;
  double *restrict z;
} SingleData;

/* Finite check on the bit pattern. isfinite() cannot be used: the extension is
 * built with -ffast-math, which lets the compiler assume it is always true. */
static int is_finite(double d) {
  uint64_t bits;
  memcpy(&bits, &d, sizeof bits);
  return ((bits >> 52) & 0x7ff) != 0x7ff;
}

/* Sum of squared geodesic distances between the unit vector v and the n input
 * vectors (x[i], y[i], z[i]). */
static double sum_sq_geodesic(const double v[3], int n, const double *x,
                              const double *y, const double *z) {
  double sum = 0.0;
  for (int i = 0; i < n; i++) {
    const double ab = v[0] * x[i] + v[1] * y[i] + v[2] * z[i];
    const double d = acos(fmax(-1.0, fmin(1.0, ab)));
    sum += d * d;
  }
  return sum;
}

/* Brings (theta, phi) back to theta in [0, pi] and phi in [0, 2pi) without
 * changing the point it describes. The optimizers run without bounds, so they
 * may cross the poles or the phi = 0 / 2pi seam. */
static void normalize_angles(double *theta, double *phi) {
  double t = fmod(*theta, 2.0 * M_PI);
  double p = *phi;
  if (t < 0.0) {
    t += 2.0 * M_PI;
  }
  if (t > M_PI) {
    t = 2.0 * M_PI - t;
    p += M_PI;
  }
  p = fmod(p, 2.0 * M_PI);
  if (p < 0.0) {
    p += 2.0 * M_PI;
  }
  if (p >= 2.0 * M_PI) {
    p = 0.0;
  }
  *theta = t;
  *phi = p;
}

/* Initial guess for the optimizer: the pixel centre with the lowest objective,
 * first over the full sky at NSIDE_COARSE, then within FINE_RADIUS_DEG of that
 * pixel at NSIDE_FINE. Returns 0 on success and -1 if no finite objective was
 * found. */
static int guess_single(int n, const double *x, const double *y,
                        const double *z, double *s) {
  if (x == NULL || y == NULL || z == NULL || s == NULL) {
    return -1;
  }

  /* Coarse pass over the full sky. */
  const long npix_coarse = 12L * NSIDE_COARSE * NSIDE_COARSE;
  double psi_min = 0.0;
  double center[3] = {0.0, 0.0, 1.0};
  int found = 0;

  for (long ipix = 0; ipix < npix_coarse; ipix++) {
    double vec[3];
    pix2vec_ring(NSIDE_COARSE, ipix, vec);
    const double psi = sum_sq_geodesic(vec, n, x, y, z);
    if (is_finite(psi) && (!found || psi < psi_min)) {
      psi_min = psi;
      center[0] = vec[0];
      center[1] = vec[1];
      center[2] = vec[2];
      found = 1;
    }
  }
  if (!found) {
    return -1;
  }

  /* Fine pass inside a fixed disc around the coarse pixel. The disc is tested
   * against `center`, which does not move; improvements go to `best`.
   * RING ordering stores rings north to south, so only the colatitude band
   * around `center` needs scanning. */
  const double cos_radius = cos(FINE_RADIUS_DEG * M_PI / 180.0);
  double best[3] = {center[0], center[1], center[2]};

  double theta_c, phi_c;
  vec2ang(center, &theta_c, &phi_c);
  const double band = (FINE_RADIUS_DEG + 0.5) * M_PI / 180.0;
  long ipix_lo, ipix_hi;
  ang2pix_ring(NSIDE_FINE, fmax(0.0, theta_c - band), 0.0, &ipix_lo);
  ang2pix_ring(NSIDE_FINE, fmin(M_PI, theta_c + band), 2.0 * M_PI - 1e-9,
               &ipix_hi);

  for (long ipix = ipix_lo; ipix <= ipix_hi; ipix++) {
    double vec[3];
    pix2vec_ring(NSIDE_FINE, ipix, vec);
    const double cos_dist =
        vec[0] * center[0] + vec[1] * center[1] + vec[2] * center[2];
    if (cos_dist <= cos_radius) {
      continue;
    }
    const double psi = sum_sq_geodesic(vec, n, x, y, z);
    if (is_finite(psi) && psi < psi_min) {
      psi_min = psi;
      best[0] = vec[0];
      best[1] = vec[1];
      best[2] = vec[2];
    }
  }

  vec2ang(best, &s[0], &s[1]);
  return 0;
}

/* NLopt objective: sum of squared geodesic distances from the point
 * (theta, phi) = (v[0], v[1]) to the input vectors, with its gradient. */
static double frechet_objective(unsigned dim, const double *v, double *grad,
                                void *data) {
  (void)dim;
  if (v == NULL || data == NULL) {
    return DBL_MAX;
  }

  const SingleData *sd = (const SingleData *)data;
  const double theta = v[0];
  const double phi = v[1];

  const double p[3] = {sin(theta) * cos(phi), sin(theta) * sin(phi),
                       cos(theta)};
  const double value = sum_sq_geodesic(p, sd->n, sd->x, sd->y, sd->z);

  if (grad != NULL) {
    const double dxdtheta = cos(theta) * cos(phi);
    const double dydtheta = cos(theta) * sin(phi);
    const double dzdtheta = -sin(theta);
    const double dxdphi = -sin(theta) * sin(phi);
    const double dydphi = sin(theta) * cos(phi);

    grad[0] = 0.0;
    grad[1] = 0.0;

    for (int i = 0; i < sd->n; i++) {
      const double ab = p[0] * sd->x[i] + p[1] * sd->y[i] + p[2] * sd->z[i];
      const double ab_clamped = fmax(-1.0, fmin(1.0, ab));
      if (fabs(ab_clamped) == 1.0) {
        /* d(acos^2)/d(ab) is singular here; skip this term. */
        continue;
      }
      const double acos_ab = acos(ab_clamped);
      const double sqrt_1mab = sqrt(1.0 - ab_clamped * ab_clamped);

      grad[0] -=
          2.0 * acos_ab *
          (dxdtheta * sd->x[i] + dydtheta * sd->y[i] + dzdtheta * sd->z[i]) /
          sqrt_1mab;
      grad[1] -=
          2.0 * acos_ab * (dxdphi * sd->x[i] + dydphi * sd->y[i]) / sqrt_1mab;
    }
  }

  return value;
}

/* Runs one local NLopt optimization starting from v, without bounds.
 * On success v holds the result, *f its objective, and 1 is returned.
 * On failure v is restored to the starting point and 0 is returned.
 * NLOPT_ROUNDOFF_LIMITED counts as success: NLopt documents that the point
 * is usually still useful. */
static int run_local(nlopt_algorithm algorithm, double xtol_rel,
                     double initial_step, SingleData *sd, double v[2],
                     double *f) {
  const double start[2] = {v[0], v[1]};
  nlopt_result result = NLOPT_FAILURE;

  nlopt_opt opt = nlopt_create(algorithm, 2);
  if (opt == NULL) {
    return 0;
  }
  if (nlopt_set_min_objective(opt, frechet_objective, sd) >= 0 &&
      nlopt_set_xtol_rel(opt, xtol_rel) >= 0 &&
      nlopt_set_xtol_abs1(opt, 1e-12) >= 0 &&
      nlopt_set_maxeval(opt, 100000) >= 0 &&
      (initial_step <= 0.0 ||
       nlopt_set_initial_step1(opt, initial_step) >= 0)) {
    result = nlopt_optimize(opt, v, f);
  }
  nlopt_destroy(opt);

  if ((result > 0 || result == NLOPT_ROUNDOFF_LIMITED) && is_finite(*f) &&
      is_finite(v[0]) && is_finite(v[1])) {
    return 1;
  }
  v[0] = start[0];
  v[1] = start[1];
  return 0;
}

void fvs_single(double *theta, double *phi, int n_vecs, double *out_theta,
                double *out_phi) {
  if (out_theta == NULL || out_phi == NULL) {
    return;
  }
  *out_theta = NAN;
  *out_phi = NAN;
  if (theta == NULL || phi == NULL) {
    return;
  }
  if (n_vecs <= 0) {
    fprintf(stderr, "fvs_single: n_vecs must be positive (got %d)\n", n_vecs);
    return;
  }
  for (int i = 0; i < n_vecs; i++) {
    if (!is_finite(theta[i]) || !is_finite(phi[i])) {
      fprintf(stderr, "fvs_single: input %d is not finite\n", i);
      return;
    }
  }

  double *x = malloc(sizeof(double) * n_vecs);
  double *y = malloc(sizeof(double) * n_vecs);
  double *z = malloc(sizeof(double) * n_vecs);
  if (x == NULL || y == NULL || z == NULL) {
    fprintf(stderr, "fvs_single: memory allocation failed\n");
    goto cleanup;
  }
  for (int i = 0; i < n_vecs; i++) {
    x[i] = sin(theta[i]) * cos(phi[i]);
    y[i] = sin(theta[i]) * sin(phi[i]);
    z[i] = cos(theta[i]);
  }

  SingleData sd = {n_vecs, x, y, z};

  /* Step 1: pixel-scan guess. Without it there is nothing to optimize. */
  double best[2];
  if (guess_single(n_vecs, x, y, z, best) != 0) {
    fprintf(stderr, "fvs_single: pixel scan found no initial guess\n");
    goto cleanup;
  }
  double f_best = frechet_objective(2, best, NULL, &sd);

  /* Step 2: coarse Nelder-Mead. If it fails, keep the pixel guess. */
  double v[2] = {best[0], best[1]};
  double f;
  if (run_local(NLOPT_LN_NELDERMEAD, 1e-4, 1e-2, &sd, v, &f) && f <= f_best) {
    best[0] = v[0];
    best[1] = v[1];
    f_best = f;
  }

  /* Step 3: L-BFGS from the current best point and from its antipode. A
   * failed run is ignored, so the result is never worse than step 2. */
  const double starts[2][2] = {{best[0], best[1]},
                               {M_PI - best[0], best[1] + M_PI}};
  for (int k = 0; k < 2; k++) {
    v[0] = starts[k][0];
    v[1] = starts[k][1];
    if (run_local(NLOPT_LD_LBFGS, 1e-7, 0.0, &sd, v, &f) && f < f_best) {
      best[0] = v[0];
      best[1] = v[1];
      f_best = f;
    }
  }

  normalize_angles(&best[0], &best[1]);
  *out_theta = best[0];
  *out_phi = best[1];

cleanup:
  free(x);
  free(y);
  free(z);
}
