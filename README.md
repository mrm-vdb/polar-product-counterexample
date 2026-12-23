# A counterexample for the product of two isotropic constants

Li, Wan and Zhang asked whether the cube and its polar maximise $L_K L_{K^\circ}$ among centrally symmetric convex bodies. [The note](counterexample.md) gives an eight-dimensional counterexample. Taking a Cartesian product with a cube gives one in every higher dimension.

The example is a polytope whose defining inequalities have rational coefficients. For the parameters in section 6, the product exceeds the proposed bound by a factor greater than $1+3\cdot10^{-23}$. This concerns the **second assertion of Conjecture 3** in [*Volume inequalities and matrix Mahler conjectures for inertia ellipsoids*, p. 37](https://arxiv.org/pdf/2612.28784#page=37). It does not settle the matrix conjecture or determine the maximum.

## Check the numbers

From this directory, run the following with Python 3.8 or later. No packages are needed.

```sh
python check-counterexample.py
```

The [script](check-counterexample.py) integrates the polynomial moments and checks both rational parameter choices, without rounding. It does not check the geometric inclusions: the volume estimates for the polytope and its polar are proved in sections 3 and 6.
