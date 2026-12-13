# Gaussian adjacent NK with K = 1

I obtain a rational enclosure of width $10^{-140}$ for the Gaussian main
target. The endpoints in claim.json start with 0.57075918847484298893.
This refines the interval in [#276](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/276).
A separate argument below gives simplicity and sign alternation for the
**entire** nonzero spectrum. In particular the odd size correction has a
strict sign for every odd ring of size at least three.

## Transfer operator

Let $\nu$ be standard Gaussian measure and $\Phi$ its CDF. By shifting and
scaling the site variables we can use standard normals. Conditional on the
original ring values, the two new values involved in each one-bit flip are
independent standard normals. The alternative entries at different flips
are distinct, so the conditional probabilities multiply. The probability
at a site bordered by values $x,y$ is $K(x,y)=\Phi((x+y)/\sqrt2)$.
Thus on $L^2(\nu)$ the compact symmetric integral operator $T$ with this
kernel has $\operatorname{tr}(T^n)$ equal to the probability that a fixed
configuration is a local maximum for $n\ge2$, by cyclic integration.
The expected count is $2^n$ times this probability. The largest eigenvalue
is the probability growth constant since it strictly dominates all other
eigenvalues in modulus, as proved below.

## Full spectrum and finite rings

For every $m$ and strictly increasing lists $x_i,y_j$, the determinant
of $K(x_i,y_j)$ has strict sign $(-1)^{m(m-1)/2}$. Indeed reverse the
columns and write $z_j=-y_{m+1-j}$. The reordered kernel is the composition
of the variance-two Gaussian density at $x-t$ and $1_{t\ge z}$, integrating
over Lebesgue measure in $t$. Expand the determinant and partition into
ordered simplices. On $t_1<\cdots<t_m$ the resulting integrand is the
product of the two determinants. The indicator determinant is zero or one,
and is one when $z_i<t_i<z_{i+1}$ for $i<m$ and $z_m<t_m$.
The Gaussian determinant is strictly positive. After removing positive row
and column factors it is $\det[\exp(x_i t_j/2)]$. Shifting both lists into
the positive half-line changes only positive factors. Expand the exponentials
by the power series and apply finite Cauchy-Binet before taking the limit.
Each increasing power list gives positive generalized Vandermonde determinants
(the ordinary Vandermonde times a Schur polynomial with nonnegative coefficients).
The term with powers zero through $m-1$ already gives strict positivity.

On the ordered chamber the exterior power of $T$ has this determinant as
kernel, by antisymmetric extension. Multiplying it by the stated sign gives
a compact self-adjoint operator with strictly positive kernel. Its spectral
radius is a simple positive eigenvalue and strictly dominates all others in
modulus. To see this, take a real extremal eigenfunction. Replacing it by its
absolute value would strictly improve the absolute Rayleigh quotient if both
signs occurred on sets of positive measure. A one-sign eigenfunction is strict
a.e. and has positive eigenvalue. Two such eigenfunctions cannot be orthogonal.
The wedge eigenvalues are the products of distinct eigenbasis entries.
Strict positivity for every order implies infinite rank. Ordering by decreasing
modulus, a tie at any adjacent positions would violate strict dominance at that
wedge order. The sign of the product of the first $m$ eigenvalues is therefore
$(-1)^{m(m-1)/2}$. Division by the preceding product gives alternating signs
starting positive. The trace series converges absolutely for $n\ge2$.
Its remainder after the first term is positive for even $n$ and strictly
negative for odd $n$ by pairing successive terms.

## Integer certificate

Use normalized probabilists' Hermite polynomials. For independent standard
normals $X,Y,Z,W$, put $U=(X+Y-Z-W)/2$. Then $K$ is the conditional mean
of $1_{U\ge0}$. Conditioning the Hermite generating functions on $U$ shows
that the coefficient at $(i,j)$ is
$2^{-s} E[1_{U\ge0}\mathrm{He}_s(U)]/\sqrt{i!j!}$ with $s=i+j$.
Indeed the conditional product generating function is
$\exp((u+v)U/2-(u+v)^2/8)$. Integration by parts gives constant coefficient
$1/2$, all other even degrees zero and odd $s=2k+1$ numerator
$(-1)^k(2k-1)!!/\sqrt{2\pi}$ before the factor $2^{-s}/\sqrt{i!j!}$.
Change basis signs by $(-1)^{\lfloor i/2\rfloor}$ to make all entries nonnegative.

The code bounds the leading $N$ by $N$ block using Machin's pi formula,
alternating series, integer floors and integer square roots. The entry errors
are at most $2/Q$, hence operator error at most $\epsilon=2N/Q$. At total
degree $s$ the squared coefficients sum to at most $2^{-s}$ by the binomial
theorem and Cauchy-Schwarz on the normalized Hermite coefficient of the
indicator. All entries outside the block thus have squared sum at most
$2^{1-N}$.

For the integer trial vector the program computes the exact Rayleigh quotient
$r$ and squared residual $v$ for the rounded block divided by $Q$. The true
quotient is within $\epsilon$. Project perpendicular to the trial vector.
Inside the block the resulting squared norm for a normalized input is at most
$2v+2\epsilon^2$. The orthogonal tail adds at most $2^{1-N}$.
Finally $K(X,Y)$ is uniform on $[0,1]$, so subtracting the constant kernel
$1/2$ leaves Hilbert-Schmidt norm $\sqrt{1/12}<0.3$. On the orthogonal
complement of constants this bounds the Rayleigh quotient, hence the second
largest eigenvalue is below 0.3. For true quotient $R>0.3$ and maximum $L$,
averaging $(L-t)(t-0.3)\le0$ over the trial vector's spectral measure gives
$(L-R)(R-0.3)\le\mathrm{variance}$. The program uses the lower bound for $R$
in the denominator and rounds both endpoints outwards. No accuracy of the
iteration, quadrature or tail truncation is assumed.
