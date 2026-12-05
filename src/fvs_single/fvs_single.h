#ifndef FVS_SINGLE_H
#define FVS_SINGLE_H

/*
 * fvs_single - Fréchet mean of an arbitrary set of unit vectors on S2.
 *
 * Minimises the sum of squared geodesic distances to the n_vecs input
 * vectors. No antipodal symmetry is assumed and, unlike frechet_vec() in
 * fvs.c, the result is not folded into the northern hemisphere.
 *
 * Parameters:
 *   theta     - polar angles of the input vectors, length n_vecs (radians)
 *   phi       - azimuthal angles of the input vectors, length n_vecs (radians)
 *   n_vecs    - number of input vectors (> 0)
 *   out_theta - polar angle of the Fréchet mean, in [0, pi]
 *   out_phi   - azimuthal angle of the Fréchet mean, in [0, 2pi)
 *
 * On failure (n_vecs <= 0, allocation failure, non-finite input) both outputs
 * are set to NaN.
 */
void fvs_single(double *theta, double *phi, int n_vecs, double *out_theta,
                double *out_phi);

#endif
