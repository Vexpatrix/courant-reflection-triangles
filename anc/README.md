# Courant-sharp eigenvalues on reflection triangles

Keep the files together and run the following command from this directory.

```
python -B verify.py
```

Tested with Python 3.14.2 and NumPy 2.5.5, SciPy 1.18.1 and python-flint 0.9.0. Keep assertions enabled. A failed comparison raises an exception and a successful run exits with status zero.

This CPU calculation starts with the twelve compatible boundary assignments. It enumerates levels up to the spectral cutoffs, checks the half-equilateral separating segment, builds the real Fourier polynomials and checks closed coefficient intervals on a mesh of order 48. No saved sign data are needed.

The files plane.py and roots.py supply the frequency calculations and orbit arithmetic. The driver checks the 172 levels, including 36 sharp cases, 136 exclusions and 202 coefficient boxes. Section 4 proves the sharp examples. Separate checks in Section 7 give the five maxima 4, 7, 10, 14, 19 and the two odd moment columns at energy 49.

The option `--list` prints the problem and energy, first index, upper bound and boxes. EQ and ED denote the full Neumann and Dirichlet equilateral triangles. Two letters denote the half-equilateral problem and three the right isosceles problem. Each box gives grid order, lower and upper coefficient vectors and an upper count.
