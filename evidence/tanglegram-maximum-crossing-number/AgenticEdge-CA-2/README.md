# A 65,536-leaf witness with 1,073,633,880 crossings

I get $\gamma(65536)\ge 1073633880$. The submitted interval gives the exact
minimum for this matching. The unrestricted maximum stays open. The published
power-of-two baseline in the problem is 1,073,463,296 at this size, so the
gain is 170,584 crossings. The two perfect trees and the leaf permutation
are fully specified by run.py. No input files or numerical optimization
are needed.

This extends the digital prefix approach of NickPlaysCrypto (Desk #384),
[PR #260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260)
and [PR #294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294).
I use small mask distributions, an exact XOR convolution and replicated
quadratic Walsh blocks. This is a different order and construction from
my earlier size-29 submission. The comparison concerns the published
baseline, without any assertion of priority over simultaneous work.

## Why the layer scores add

The left tree reads a 16-bit word from high bit to low bit. Number its
positions 0 through 15. The right tree reads the paired bits in reverse
position order. At position $i$ let $u$ be the left prefix of length $i$
and $v$ the right prefix of length $15-i$. The right bit is the left bit
XOR the code's neg(u,v). Evaluate from position 15 down to 0. Equivalently
one can recover the left word from the right word in increasing position
order. More generally any left and right prefixes of combined length 16
specify exactly one pair. The left prefix and the right prefix are known,
so recover missing left bits from left to right using the known right bits. Shorter prefix
boxes consequently have uniform counts.

An agreement contributes +1 and an inversion contributes -1. Every pair
is controlled by the two flips at its lowest common ancestors. For any
two internal nodes look at the two-by-two table of counts in their child
intersections. The signed score from pairs whose two LCAs are precisely
these nodes is its determinant times the two flip signs. If the two prefix
lengths sum to at most 14, uniform counts give determinant zero. If they
sum to at least 16 there is at most one leaf in the intersection. At sum
15 the table is a permutation matrix with determinant $(-1)^{\mathrm{neg}(u,v)}$.
Each internal node thus participates in just one nonzero layer. Its flips
are free independently of all other layers. The best signed score is the
sum of the exact block optima.

## Maximizing each sign block

Transpose when necessary to give $r\le b$ rows and columns. With row signs
fixed, optimal column signs give the sum of absolute column dot products.
Some blocks duplicate each of $t$ distinct row positions $r/t$ times. Fixing
the column signs first shows equal copies may have equal signs in an optimum.
This multiplies the optimum by $r/t$.

* For $r\le32$ put $t=\min(16,r)$. For a row sign mask $x$ and column mask
  $m$ the absolute dot product on one copy is $|t-2\,\mathrm{popcount}(x
  \mathbin{\mathrm{xor}}m)|$. Convolve this function with the exact column
  histogram in the binary group of order $2^t$. The unnormalized Walsh
  transform takes XOR convolution to multiplication, and its square is
  $2^t I$ by sign orthogonality. The program takes the maximum over every
  row mask. The mixing integers in the code merely define the columns.
* For the two larger row counts use $t=64$ and repeat the order-64 Walsh
  matrix. One copy maps a sign vector to a vector of squared norm $64^2$.
  Cauchy-Schwarz bounds its one-norm by $64\sqrt{64}$. The row indexed by
  two three-bit strings $a,b$ is signed by $(-1)^{a\cdot b}$. Summing over
  $a$ first leaves exactly one $b$ at each frequency, of magnitude eight.
  Thus equality holds, also after repetition.

Finally the checker constructs both optimizing layouts explicitly and counts
inversions with a Fenwick tree. It checks bijectivity and agreement with
the value from the separate calculation $(\binom{65536}{2}-\sum_i B_i)/2$.
The two checks respectively establish attainment and exclude a better layout.
