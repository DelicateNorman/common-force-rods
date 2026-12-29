# Checks and scope

## Force reduction

With the spatial cosine modes normalized to have squared integral one, each nonconstant mode has input $\sqrt2 F$ and frequency $2\pi k/P$. The constant mode has input $F$. These factors give the moment conditions in (1). The unscaled first moment of the difference of the two length-A indicators is $-AB$. Hence the factor $AB$ multiplies the force in (2), and the normalized energy at the earliest deadline equals $2A$.

## Slopes and jump signs

A direct comparison of the two minimizers gives (6). For increasing time, the newly admitted sites at the right end are coupled to sites just inside the left boundary. For a decrease of time those sites at the left are outside. The same pair of endpoint equations thus uses two different left conventions. The inverse series on bounded sequences converges from the polynomial row count and exponential norm bound. Only changes of finitely many boundary data are treated as square-summable lattice perturbations.

The sign in (7) can be checked by writing the reduced matrix's diagonal as a and the off-diagonal as b. The slope ratio is $(a+b)/(a-b)$, whereas the inverse entry ratio is $-b/a$. In particular a positive ratio of inverse entries means that the negative slope becomes less negative. The coloring of the tridiagonal chain counts positive links. For endpoints in the same double run the direct term has to be retained when evaluating the inverse. The strict bound on the one-sided returns in Section 6 excludes cancellation, even at $d=B$.

## Certificate format and negative tests

Each row of [strip.json](strip.json) gives integers $(a,b,c,q,m,n)$ specifying $A=(a+b\sqrt c)/q$, $B=1$ and $d=mA+nB$. Each triple $(i,j,k)$ in the values array specifies a coefficient $k/10^{40}$ at the lattice site $(i,j)$. Other coefficients are zero. The nearest field is the nearest integer to $10^{10} r_d$.

[verify.py](verify.py) reconstructs all neighbors from the nine-point stencil and includes the residual on every site that can receive a contribution. It computes the bound of Section 9 and requires a ratio interval of width below $10^{-12}$ inside the stated rounding cell. The tests inject an exterior site, repeat a site, change a coefficient by one unit of unscaled amplitude, and change the claimed rounded value. All four copies are rejected.

## Independent numerical comparisons

The direct control calculation uses coprime integer bin counts $(p,q)$ equal to $(55,89)$, $(28,99)$ and $(112,153)$ for the three period ratios. With $k=mp+nq$, use $p+q+k$ bins and impose two sets of residue-class sums and first moment $-pq$. The half-bin offset drops out by zero mean. One redundant sum is removed. Computing the three energies at $k-1,k,k+1$ then gives a discrete version of the slope ratio. This calculation bypasses the strip matrix.

The independent electrical calculation uses rows $-128$ through 128, grounds the sink and injects one unit at the source. Its voltage differences give the complementary projection. Both routes agree with the certificates to within $10^{-9}$ in the recorded runs. Finite networks and rational approximants alone do not give an infinite-strip error bound.

## Large-time checks

The sum rule uses the full diagonal including the upper site, and its left limit excluding that site. In the trial of Section 7 the row and column balances can be verified by summing the tensor factors individually. The adjustment sites all have times between zero and the permitted upper bound. The leading squared tail is exhausted by the two axis families in Section 10.

The profile in (14) was integrated to $4096\pi$ using 32 Gauss nodes per interval of length $\pi$. Independently, a grid of spacing $1/1024$ on a periodic box of length 128 solves the sampled triangular convolution equation with mean fixed by $\int W=2$. The two estimates of W agree within $10^{-4}$ at 12 positions. The latter calculation is least accurate near changes of slope. Finite graphs supply additional comparisons along sequences both inside and outside the central interval. These are numerical diagnostics.

The exact question remains open for arbitrary late combinations, especially positions near zeros of the scaled profile and those leaving every bounded range. No finite cutoff for the eventual signs is asserted.
