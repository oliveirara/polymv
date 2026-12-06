from libc.limits cimport INT_MAX
cimport numpy as np
import numpy as np


cdef extern from "mvs/mvs.h":
    void multipol_vec(double* input1, double* input2, double* output1, double* output2, int LMAX)


cdef extern from "fvs/fvs.h":
    void frechet_vec(double* input1, double* input2, double* output1, double* output2, int LMAX)

cdef extern from "fvs_single/fvs_single.h":
    void fvs_single(double* theta, double* phi, int n_vecs, double* out_theta, double* out_phi)


def mvs(np.ndarray[double, ndim=1] input1, np.ndarray[double, ndim=1] input2, int LMAX):
    """
    Get multipole vectors in spherical coordinates for a multipole given a map based on lmax.

    Parameters:
        input1 (float): Real part of multipole moments from a map (Healpy indexing).
        input2 (float): Imaginary part of multipole moments from a map (Healpy indexing).
        LMAX (int): Maximum l value to compute the multipole vectors.

    Returns:
        array: An array for all multipole vectors in spherical coordinates (theta, phi in radians) from l=2 to lmax.
    """
    # Contiguous arrays
    input1 = np.ascontiguousarray(input1, dtype=np.float64)
    input2 = np.ascontiguousarray(input2, dtype=np.float64)

    cdef int tamanho_output = ((LMAX * (LMAX + 1)) - 2)

    cdef np.ndarray[double, ndim=1] output1 = np.zeros(tamanho_output, dtype=np.float64)
    cdef np.ndarray[double, ndim=1] output2 = np.zeros(tamanho_output, dtype=np.float64)

    multipol_vec(&input1[0], &input2[0], &output1[0], &output2[0], LMAX)

    return output1, output2


def fvs(np.ndarray[double, ndim=1] input1, np.ndarray[double, ndim=1] input2, int LMAX):
    """
    Get Fréchet mean vectors in spherical coordinates for a multipole given a map based on lmax.

    Parameters:
        input1 (float): Multipole vector theta coordinate.
        input2 (float): Multipole vector phi coordinate.
        LMAX (int): Maximum l value to compute the Fréchet mean.

    Returns:
        array: An array for all Fréchet mean based on all multipole vectors in spherical coordinates (theta, phi) from l=2 to lmax.
    """
    # Contiguous arrays
    input1 = np.ascontiguousarray(input1, dtype=np.float64)
    input2 = np.ascontiguousarray(input2, dtype=np.float64)

    cdef int tamanho_output = LMAX - 1

    cdef np.ndarray[double, ndim=1] output1 = np.zeros(tamanho_output, dtype=np.float64)
    cdef np.ndarray[double, ndim=1] output2 = np.zeros(tamanho_output, dtype=np.float64)

    frechet_vec(&input1[0], &input2[0], &output1[0], &output2[0], LMAX)

    return output1, output2



def frechet_single(theta, phi):
    """
    Compute a single Fréchet vector for an arbitrary set of polar unit vectors.

    No antipodal symmetry is assumed. Unlike fvs(), the result is not folded
    into the northern hemisphere: for headless data, pass each vector together
    with its antipode (as mvs() already does, whereas fvs() does not) and treat
    the result as an axis.

    Parameters:
        theta: polar angles in radians
        phi:   azimuthal angles in radians
    Returns:
        (out_theta, out_phi): scalar floats, out_theta in [0, pi] and
        out_phi in [0, 2*pi)
    """
    t_arr = np.asarray(theta, dtype=np.float64)
    p_arr = np.asarray(phi, dtype=np.float64)
    if t_arr.ndim != 1 or p_arr.ndim != 1:
        raise ValueError("theta and phi must be 1D arrays")
    cdef np.ndarray[double, ndim=1, mode="c"] t = np.ascontiguousarray(t_arr, dtype=np.float64)
    cdef np.ndarray[double, ndim=1, mode="c"] p = np.ascontiguousarray(p_arr, dtype=np.float64)
    if t.shape[0] != p.shape[0]:
        raise ValueError("theta and phi must have the same length")
    if t.shape[0] == 0:
        raise ValueError("theta and phi must be non-empty")
    if t.shape[0] > INT_MAX:
        raise ValueError("theta and phi must have at most INT_MAX elements")
    if not (np.isfinite(t).all() and np.isfinite(p).all()):
        raise ValueError("theta and phi must be finite")
    cdef double out_theta = 0.0
    cdef double out_phi   = 0.0
    fvs_single(&t[0], &p[0], <int>t.shape[0], &out_theta, &out_phi)
    if not np.isfinite(out_theta) or not np.isfinite(out_phi):
        raise RuntimeError("frechet_single failed")
    return out_theta, out_phi
