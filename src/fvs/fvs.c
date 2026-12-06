#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <nlopt.h>
#include <chealpix.h>
#include <omp.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#define NSIDE 64

typedef struct _FrechetData {
  int l;
  double *restrict x;
  double *restrict y;
  double *restrict z;
} FrechetData;

/* Finite check on the bit pattern. isfinite() cannot be used: the extension is
 * built with -ffast-math, which lets the compiler assume it is always true. */
static int is_finite(double d) {
  uint64_t bits;
  memcpy(&bits, &d, sizeof bits);
  return ((bits >> 52) & 0x7ff) != 0x7ff;
}

/* Brings (theta, phi) back to theta in [0, pi] and phi in [0, 2pi) without
 * changing the point it describes. The optimizer runs without bounds, so it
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

/* This function calculates the psi function of MVs for each ipix and returns
 * the initial guess for minimize. When antipodal_pairs is non-zero, (x, y, z)
 * holds n_vecs = ell northern-hemisphere vectors and each term accounts for
 * both the vector and its antipode; otherwise (x, y, z) holds all 2*ell
 * vectors. */
static void guess(int n_vecs, int antipodal_pairs, const double *x,
                  const double *y, const double *z, double *s) {
  if (x == NULL || y == NULL || z == NULL || s == NULL) {
    return;
  }

  const int npix = (12 * NSIDE * NSIDE) / 2;

  double (*pixel_coords)[3] = malloc(sizeof(*pixel_coords) * npix);
  if (pixel_coords == NULL) {
    fprintf(stderr, "Memory allocation failed for pixel_coords\n");
    return;
  }

  double psi_min = 0.0;
  double best[3] = {0.0, 0.0, 1.0};
  int found = 0;

  for (int ipix = 0; ipix < npix; ipix++) {
    double vec[3];
    pix2vec_ring(NSIDE, ipix, vec);
    pixel_coords[ipix][0] = vec[0];
    pixel_coords[ipix][1] = vec[1];
    pixel_coords[ipix][2] = vec[2];
  }

  for (int ipix = 0; ipix < npix; ipix++) {
    double sum_arccos_squared = 0.0;

    for (int pos_mv = 0; pos_mv < n_vecs; pos_mv++) {
      double dot_product = (pixel_coords[ipix][0] * x[pos_mv]) +
                           (pixel_coords[ipix][1] * y[pos_mv]) +
                           (pixel_coords[ipix][2] * z[pos_mv]);

      double dp_clamped = fmax(-1.0, fmin(1.0, dot_product));
      double acos_val = acos(dp_clamped);

      if (antipodal_pairs) {
        sum_arccos_squared +=
            (acos_val * acos_val) + ((M_PI - acos_val) * (M_PI - acos_val));
      } else {
        sum_arccos_squared += acos_val * acos_val;
      }
    }

    if (is_finite(sum_arccos_squared) &&
        (!found || sum_arccos_squared < psi_min)) {
      psi_min = sum_arccos_squared;
      best[0] = pixel_coords[ipix][0];
      best[1] = pixel_coords[ipix][1];
      best[2] = pixel_coords[ipix][2];
      found = 1;
    }
  }

  double theta_frechet[1], phi_frechet[1];
  vec2ang(best, theta_frechet, phi_frechet);

  s[0] = theta_frechet[0];
  s[1] = phi_frechet[0];

  free(pixel_coords);
}

double frechet_pol_min(unsigned n, const double *x, double *grad,
                       void *my_func_data) {
  // Check for NULL pointers
  if (x == NULL || my_func_data == NULL) {
    return -1.0; // Return an error value
  }

  FrechetData *fd = (FrechetData *)my_func_data;
  const int twol = 2 * fd->l;
  double frechet_mean = 0.0;
  double x_v, y_v, z_v;

  // Extract theta and phi from input array
  const double theta = x[0];
  const double phi = x[1];

  // Calculate Cartesian coordinates
  x_v = sin(theta) * cos(phi);
  y_v = sin(theta) * sin(phi);
  z_v = cos(theta);

  // Calculate Frechet mean
  for (int i = 0; i < twol; i++) {
    const double ab = (x_v * fd->x[i]) + (y_v * fd->y[i]) + (z_v * fd->z[i]);
    const double ab_clamped = fmax(-1.0, fmin(1.0, ab));
    const double acos_ab = acos(ab_clamped);
    frechet_mean += acos_ab * acos_ab;
  }

  // Calculate gradient if required
  if (grad != NULL) {
    const double dxdtheta = cos(theta) * cos(phi);
    const double dydtheta = cos(theta) * sin(phi);
    const double dzdtheta = -sin(theta);

    const double dxdphi = -sin(theta) * sin(phi);
    const double dydphi = sin(theta) * cos(phi);

    grad[0] = 0.0;
    grad[1] = 0.0;

    for (int i = 0; i < twol; i++) {
      const double ab = (x_v * fd->x[i]) + (y_v * fd->y[i]) + (z_v * fd->z[i]);
      const double ab_clamped = fmax(-1.0, fmin(1.0, ab));
      const double acos_ab = acos(ab_clamped);
      const double sqrt_1mab = sqrt(1.0 - ab_clamped * ab_clamped);

      if (fabs(ab_clamped) == 1.0) {
      // Gradient is ill-defined here; handle carefully or skip
        continue;
      }

      grad[0] -=
          2.0 * acos_ab *
          (dxdtheta * fd->x[i] + dydtheta * fd->y[i] + dzdtheta * fd->z[i]) /
          sqrt_1mab;
      grad[1] -=
          2.0 * acos_ab * (dxdphi * fd->x[i] + dydphi * fd->y[i]) / sqrt_1mab;
    }
  }

  return frechet_mean;
}
void frechet_pol(int l, double *restrict theta, double *restrict phi,
                 double *frechet_vec_theta, double *frechet_vec_phi) {
  // Check for NULL pointers
  if (theta == NULL || phi == NULL || frechet_vec_theta == NULL ||
      frechet_vec_phi == NULL) {
    return;
  }

  const int twol = 2 * l;
  double x[twol], y[twol], z[twol];
  double x_ant[l], y_ant[l], z_ant[l];
  double f;
  int i;
  FrechetData fd = {l, x, y, z};

  *frechet_vec_theta = 0.0;
  *frechet_vec_phi = 0.0;

  double ant_theta[l], ant_phi[l];

  int muda = 0;
  int antipodes_ok = 1;
  for (i = 0; i < twol; i++) {
    if (theta[i] < M_PI / 2) {
      if (muda < l) {
        ant_theta[muda] = theta[i];
        ant_phi[muda] = phi[i];
        muda++;
      } else {
        antipodes_ok = 0;
        break;
      }
    }
  }
  if (muda != l) {
    antipodes_ok = 0;
  }

  if (antipodes_ok) {
    for (i = 0; i < l; i++) {
      x_ant[i] = sin(ant_theta[i]) * cos(ant_phi[i]);
      y_ant[i] = sin(ant_theta[i]) * sin(ant_phi[i]);
      z_ant[i] = cos(ant_theta[i]);
    }
  }

  for (i = 0; i < twol; i++) {
    x[i] = sin(theta[i]) * cos(phi[i]);
    y[i] = sin(theta[i]) * sin(phi[i]);
    z[i] = cos(theta[i]);
  }

  {
    double s[2] = {0.0, 0.0};
    if (antipodes_ok) {
      guess(l, 1, x_ant, y_ant, z_ant, s);
    } else {
      guess(twol, 0, x, y, z, s);
    }

    double best[2] = {s[0], s[1]};
    double min_f = frechet_pol_min(2, best, NULL, &fd);

    /* Optimize without angle bounds and normalize afterwards so the poles and
     * the phi = 0 / 2pi seam do not clamp the solution. */
    nlopt_opt opt = nlopt_create(NLOPT_LN_NELDERMEAD, 2);
    if (opt != NULL) {
      if (nlopt_set_min_objective(opt, &frechet_pol_min, &fd) >= 0 &&
          nlopt_set_xtol_rel(opt, 1.0e-7) >= 0 &&
          nlopt_set_xtol_abs1(opt, 1.0e-12) >= 0 &&
          nlopt_set_maxeval(opt, 100000) >= 0 &&
          nlopt_set_initial_step1(opt, 1.0e-2) >= 0) {
        nlopt_result res = nlopt_optimize(opt, s, &f);
        if ((res > 0 || res == NLOPT_ROUNDOFF_LIMITED) && is_finite(f) &&
            is_finite(s[0]) && is_finite(s[1]) && f <= min_f) {
          min_f = f;
          best[0] = s[0];
          best[1] = s[1];
        }
      }
      nlopt_destroy(opt);
    }

    normalize_angles(&best[0], &best[1]);

    if (best[0] > (M_PI / 2.0)) {
      best[0] = M_PI - best[0];
      best[1] += M_PI;
      if (best[1] >= 2.0 * M_PI) {
        best[1] -= 2.0 * M_PI;
      }
    }

    *frechet_vec_theta = best[0];
    *frechet_vec_phi = best[1];
  }
}

void frechet_vec(double *coef_theta, double *coef_phi, double *frechet_theta,
                 double *frechet_phi, int LMAX) {
// Parallel loop for calculations
#pragma omp parallel for ordered
  for (int l = 2; l <= LMAX; l++) {

    double frechet_vec_theta, frechet_vec_phi;

    int lim_min = ((pow((l - 1), 2)) + (l - 1) - 2);
    int lim_max = ((pow(l, 2)) + l - 2);

    double *theta_each_l = malloc(sizeof(double) * 2 * l);
    double *phi_each_l = malloc(sizeof(double) * 2 * l);
    if (theta_each_l == NULL || phi_each_l == NULL) {
      // Handle allocation failure
      free(theta_each_l);
      free(phi_each_l);
      continue;
    }

    int n = 0;

    for (int pos = lim_min; pos < lim_max; pos++) {
      theta_each_l[n] = coef_theta[pos];
      phi_each_l[n] = coef_phi[pos];

      n++;
    }

    // Calculate the Frechet mean
    frechet_pol(l, theta_each_l, phi_each_l, &frechet_vec_theta,
               &frechet_vec_phi);

    frechet_theta[l - 2] = frechet_vec_theta;
    frechet_phi[l - 2] = frechet_vec_phi;

    // Free allocated memory
    free(theta_each_l);
    free(phi_each_l);
  }
}
