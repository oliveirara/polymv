import healpy as hp
import numpy as np
import pytest
from scipy.optimize import minimize

from polymv import polymv

TWO_PI = 2.0 * np.pi


def to_cartesian(theta, phi):
    theta = np.asarray(theta, dtype=np.float64)
    phi = np.asarray(phi, dtype=np.float64)
    return np.stack(
        [np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)],
        axis=-1,
    )


def objective(v, vectors):
    """Sum of squared geodesic distances from unit vector v to the inputs."""
    return np.sum(np.arccos(np.clip(vectors @ v, -1.0, 1.0)) ** 2)


def reference_mean(vectors, rng, n_random_starts=200):
    """Independent Fréchet mean: multi-start Nelder-Mead in Cartesian space."""
    random_starts = to_cartesian(
        np.arccos(rng.uniform(-1, 1, n_random_starts)),
        rng.uniform(0, TWO_PI, n_random_starts),
    )
    starts = np.vstack([vectors, random_starts])
    values = np.array([objective(s, vectors) for s in starts])
    best = None
    for start in starts[np.argsort(values)[:10]]:
        result = minimize(
            lambda u: objective(u / np.linalg.norm(u), vectors),
            start,
            method="Nelder-Mead",
            options={"xatol": 1e-12, "fatol": 1e-15, "maxiter": 20000},
        )
        v = result.x / np.linalg.norm(result.x)
        if best is None or objective(v, vectors) < objective(best, vectors):
            best = v
    return best


def run(theta, phi):
    theta = np.ascontiguousarray(theta, dtype=np.float64)
    phi = np.ascontiguousarray(phi, dtype=np.float64)
    out_theta, out_phi = polymv.frechet_single(theta, phi)
    assert 0.0 <= out_theta <= np.pi
    assert 0.0 <= out_phi < TWO_PI
    return out_theta, out_phi


def make_cases():
    rng = np.random.default_rng(2024)
    cases = []
    for n in (3, 12, 25):
        cases.append((
            f"uniform-n{n}",
            np.arccos(rng.uniform(-1, 1, n)),
            rng.uniform(0, TWO_PI, n),
        ))
    for i in range(3):
        t0, p0 = rng.uniform(0.3, 2.8), rng.uniform(0, TWO_PI)
        cases.append((
            f"cluster-{i}",
            t0 + 0.2 * rng.standard_normal(8),
            p0 + 0.2 * rng.standard_normal(8),
        ))
    cases.append(("seam-equator", np.full(3, np.pi / 2), np.array([6.27, 0.01, 0.02])))
    cases.append(("seam-th1", np.full(4, 1.0), np.array([6.25, 6.28, 0.03, 0.05])))
    cases.append((
        "north-pole",
        np.abs(0.05 * rng.standard_normal(10)),
        rng.uniform(0, TWO_PI, 10),
    ))
    cases.append((
        "south-pole",
        np.pi - np.abs(0.05 * rng.standard_normal(10)),
        rng.uniform(0, TWO_PI, 10),
    ))
    cases.append(("negative-phi", np.array([1.0, 1.1, 0.9]), np.array([-0.2, -0.1, -0.3])))
    return cases


@pytest.mark.parametrize("theta,phi", [c[1:] for c in make_cases()], ids=[c[0] for c in make_cases()])
def test_matches_reference(theta, phi):
    vectors = to_cartesian(theta, phi)
    out = to_cartesian(*run(theta, phi))
    ref = reference_mean(vectors, np.random.default_rng(0))
    f, f_ref = objective(out, vectors), objective(ref, vectors)
    assert f <= f_ref + 1e-9 * max(1.0, f_ref)


@pytest.mark.parametrize("phi_center", [0.0, 1e-9, TWO_PI - 1e-9])
def test_tight_cluster_across_seam(phi_center):
    rng = np.random.default_rng(7)
    center = to_cartesian(1.2, phi_center)
    vectors = center + 1e-4 * rng.standard_normal((6, 3))
    vectors /= np.linalg.norm(vectors, axis=1)[:, None]
    theta = np.arccos(vectors[:, 2])
    phi = np.arctan2(vectors[:, 1], vectors[:, 0]) % TWO_PI
    out = to_cartesian(*run(theta, phi))
    ref = reference_mean(vectors, rng)
    assert np.degrees(np.arccos(np.clip(out @ ref, -1, 1))) < 1e-5


def test_single_and_identical_vectors():
    assert run([1.0], [2.0]) == pytest.approx((1.0, 2.0), abs=1e-9)
    assert run([1.0, 1.0], [2.0, 2.0]) == pytest.approx((1.0, 2.0), abs=1e-9)


def test_consistent_with_fvs_up_to_antipode():
    lmax = 8
    alm = hp.synalm(np.ones(lmax + 1), lmax=lmax)
    real = np.ascontiguousarray(alm.real)
    imag = np.ascontiguousarray(alm.imag)
    mvs_theta, mvs_phi = polymv.mvs(real, imag, lmax)
    fvs_theta, fvs_phi = polymv.fvs(mvs_theta, mvs_phi, lmax)

    def lim(ell):
        return ell * ell + ell - 2

    for i in range(len(fvs_theta)):
        ell = i + 2
        theta = mvs_theta[lim(ell - 1) : lim(ell)]
        phi = mvs_phi[lim(ell - 1) : lim(ell)]
        vectors = to_cartesian(theta, phi)
        out = to_cartesian(*run(theta, phi))
        expected = to_cartesian(fvs_theta[i], fvs_phi[i])
        assert objective(out, vectors) <= objective(expected, vectors) + 1e-7
        assert abs(out @ expected) == pytest.approx(1.0, abs=1e-6)


@pytest.mark.parametrize(
    "theta,phi",
    [
        ([np.nan, 0.5, 0.7], [0.1, 0.2, 0.3]),
        ([0.4, 0.5, 0.7], [0.1, np.inf, 0.3]),
    ],
    ids=["nan", "inf"],
)
def test_non_finite_input_raises(theta, phi):
    with pytest.raises((ValueError, RuntimeError)):
        polymv.frechet_single(np.array(theta), np.array(phi))


def test_length_validation():
    with pytest.raises(ValueError):
        polymv.frechet_single(np.array([0.4, 0.5]), np.array([0.1]))
    with pytest.raises(ValueError):
        polymv.frechet_single(np.array([]), np.array([]))


def test_ndim_validation():
    with pytest.raises(ValueError):
        polymv.frechet_single(np.array([[0.4, 0.5]]), np.array([[0.1, 0.2]]))
    with pytest.raises(ValueError):
        polymv.frechet_single(np.array(0.4), np.array(0.1))


@pytest.mark.parametrize(
    ("name", "north_theta", "north_phi"),
    [
        ("seam", np.array([1.2, 1.25]), np.array([TWO_PI - 0.01, 0.03])),
        ("north-pole", np.array([0.005, 0.004]), np.array([0.5, 1.2])),
        ("equatorial", np.array([np.pi / 2, 1.0]), np.array([0.4, 0.5])),
    ],
    ids=["seam", "north-pole", "equatorial"],
)
def test_fvs_no_boundary_clamping(name, north_theta, north_phi):
    del name
    theta = np.concatenate([north_theta, np.pi - north_theta])
    phi = np.concatenate([north_phi, (north_phi + np.pi) % TWO_PI])
    fvs_theta, fvs_phi = polymv.fvs(theta, phi, 2)
    assert fvs_theta.shape == (1,)
    assert fvs_phi.shape == (1,)
    assert 0.0 <= fvs_theta[0] <= np.pi / 2
    assert 0.0 <= fvs_phi[0] < TWO_PI

    vectors = to_cartesian(theta, phi)
    out = to_cartesian(fvs_theta[0], fvs_phi[0])
    ref = reference_mean(vectors, np.random.default_rng(1))
    f, f_ref = objective(out, vectors), objective(ref, vectors)
    assert f <= f_ref + 1e-7 * max(1.0, f_ref)
