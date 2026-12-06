# polymv Usage Guide

This guide demonstrates how to use the main features of the `polymv` package for working with multipole vectors.

---

## Setup

Import the necessary libraries:

```python
import numpy as np
import healpy as hp

from polymv import polymv
from polymv import utils
```

---

## Generating Test Data

Let's create a test set of $a_{\ell m}$s:

```python
lmax = 1500
np.random.seed(1)
alm = hp.synalm(np.ones(2000), lmax=lmax)
alm = np.column_stack([alm.real, alm.imag])
alm.shape
```

**Output:**
```
(1127251, 2)
```

---

## Multipole Vectors (`mvs`)

To obtain multipole vectors from $\ell=2$ to $\ell=1500$:

```python
mvs_1500 = polymv.mvs(alm[:, 0], alm[:, 1], lmax)
np.vstack(mvs_1500).shape
```

**Output:**
```
(2, 2251498)
```

You can view a sample of the multipole vectors:

```python
np.vstack(mvs_1500)[:, :5]
```

**Output:**
```
array([[ 1.83441666,  1.37302603,  1.30717599,  1.52087956,  1.62071309],
       [ 0.12767786,  1.33828394, -3.01391479,  0.19300013, -2.94859252]])
```

---

## Utility Functions

### Extracting Specific Multipole Vectors

Get multipole vectors for $\ell=3$:

```python
utils.get_mvs_from_many(np.vstack(mvs_1500).T, 2, lmax, 3)
```

**Output:**
```
array([[ 2.73836992,  2.08191869],
       [ 1.52087956,  0.19300013],
       [ 1.62071309, -2.94859252],
       [ 2.34022757,  0.13144151],
       [ 0.40322273, -1.05967396],
       [ 0.80136509, -3.01015115]])
```

---

### Convert to Cartesian Coordinates

Convert the multipole vectors to Cartesian coordinates:

```python
cart_coords = utils.to_cart(np.vstack(mvs_1500).T)
cart_coords[:3]
```

**Output:**
```
array([[ 0.95759438,  0.12293233, -0.26057752],
       [ 0.22593142,  0.95412221,  0.19648358],
       [-0.95759438, -0.12293233,  0.26057752]])
```

---

### Filter for North Hemisphere

Get only vectors in the north hemisphere:

```python
north_mvs = utils.mvs_north(np.vstack(mvs_1500).T)
north_mvs.shape
```

**Output:**
```
(1125749, 2)
```

---

## Fréchet Mean Vectors (`fvs`)

Compute Fréchet mean vectors for all multipoles:

```python
fvs = polymv.fvs(mvs_1500[0], mvs_1500[1], lmax)
np.vstack(fvs).shape
```

**Output:**
```
(2, 1499)
```

Show a sample:

```python
np.vstack(fvs)[:, :5]
```

**Output:**
```
array([[0.3937189 , 1.30677598, 1.41442987, 1.4358714 , 0.64439493],
       [5.54729025, 1.64988279, 0.53026618, 5.37247517, 5.57464314]])
```

---

## Single Fréchet Vector (`frechet_single`)

`frechet_single` computes the Fréchet mean of an arbitrary set of unit vectors, given their polar
(`theta`) and azimuthal (`phi`) angles in radians. It returns a single `(theta, phi)` pair, with
`theta` in $[0, \pi]$ and `phi` in $[0, 2\pi)$.

Unlike `fvs`, it assumes no antipodal symmetry and does not fold the result into the northern
hemisphere. Multipole vectors are headless, so pass each vector together with its antipode (as
`mvs` already does) and read the result as an axis.

Using the multipole vectors of $\ell=3$ from above:

```python
mvs_l3 = utils.get_mvs_from_many(np.vstack(mvs_1500).T, 2, lmax, 3)
polymv.frechet_single(mvs_l3[:, 0], mvs_l3[:, 1])
```

**Output:**
```text
(1.8348167168327982, 4.791475372335721)
```

This is the antipode of the $\ell=3$ entry of `fvs` above (`1.30677598, 1.64988279`):
folding $(\pi - \theta,\, \phi - \pi)$ gives `(1.30677594, 1.64988272)`, the same axis to within
0.02 arcseconds.
