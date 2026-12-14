# A finite prefix cutoff for all Pisot shifts of order two

Let $P$ be the monic minimal polynomial of a Pisot number, put $`P^*(z)=z^{\deg P}P(1/z)`$, and set $`f=\mathop{\mathrm{sgn}}(P(0))P/P^*`$. Write $k-1$ for the first degree where the Taylor series of $f$ differs from $(1-2z)^{-1}$. If the normalized shift $`T^2P+\mathop{\mathrm{sgn}}(P(0))P^*`$ has a positive exterior root, then

~~~math
                              k<60{,}000{,}000 .
~~~

The other sign has an exterior root at least as large as the Pisot number. Together with the effective gap for each fixed excluded dyadic prefix, this gives a **uniform, computable positive gap above one for all noncyclotomic factors of both shift-two hosts**. The cutoff counts Taylor coefficients. The sharp minimum for all shift-two hosts remains undetermined, and the seed degrees in this result are unbounded.

T. A. Salem's bounded-level theorem already gives the qualitative gap for shifts of order at least two. The argument here supplies an independent proof and a specific Taylor-prefix cutoff. A positive integral moment estimate in this repository also gives an explicit gap by a different argument. [T. A. Salem, bounded-level theorem](https://doi.org/10.5281/zenodo.24662700) · [Positive integral moment estimate](../../research/lehmer-mahler-measure/a-uniform-spectral-gap-for-positive-integral-moment-measures.md)

## The two Toeplitz arrays

Write $\tau>1$ for the exterior root of the normalized shift, $\eta=\tau+\tau^{-1}-2$ and $T_0=1/\sqrt\eta$. Define

~~~math
 (1+z^2 f)^{-1}=\sum_{j\ge0}m_jz^j,\qquad m_{-j}=m_j,\qquad
 b_j=2m_j-m_{j-1}-m_{j+1},\qquad v_j=b_j+\eta m_j.
~~~

All $m_j,b_j$ are integers. We have $m_0=1$, $m_1=0$, $b_0=2$, and $b_j=0$ for $0<|j|<k$. The last assertion follows by expanding $(1-2z)/(1-z)^2$ on the matching prefix. Every Toeplitz matrix of the $v_j$ is positive semidefinite. In particular $|v_j|\le v_0=2+\eta$. The same positivity tested on a vector of ones of length $k$ yields $\eta k^2\le8$ for $k\ge19$, so $T_0\ge k/\sqrt8$. [Proof of the finite matrix inequality and the prefix estimate](the-only-coefficient-prefix-that-can-close-the-shift-two-gap.md#a-positive-matrix-at-a-finite-exterior-root)

We use an entrywise stability property with a dimension-independent tolerance. Suppose $B$ is an integer symmetric matrix of diagonal two and its entries differ in absolute value by less than $1/21000$ from those of a positive semidefinite matrix. Then $B$ is positive semidefinite. Indeed, the forbidden principal submatrix theorem at threshold $-2$, applied to $B-2I$, puts any failure of positivity on a principal submatrix of order at most ten. Take a minimal such submatrix. By interlacing it has only one negative eigenvalue, say $-h$. If $0<h<1/10$, its positive eigenvalues have sum less than $20.1$ by the trace bound and there are at most nine of them. Their product is at most $2051$ by the arithmetic-geometric mean inequality, since the maximum of $(20.1/l)^l$ over integers $1\le l\le9$ is less than $2051$. The absolute product of *all nonzero* eigenvalues is a nonzero integer, as a coefficient of the characteristic polynomial. The empty positive product is one. Thus $h\ge1/2051$, also true when $h\ge1/10$. The perturbation of this submatrix has operator norm less than $10/21000=1/2100$, which cannot remove its negative eigenvalue. [Vijayakumar’s order-ten theorem and Jiang’s treatment of symmetric hollow integer matrices, pp. 1–4](https://arxiv.org/pdf/2408.16860#page=1)

## Extending positivity to four times the test length

Suppose $k\ge60{,}000{,}000$. Set $N=\lceil12T_0\rceil$, and put $t_0=0$, $t_j=1-m_j$ for $j\ge1$. For every $j\ge1$ one has the exact telescoping identity

~~~math
 \sum_{u,v=0}^{j-1} b_{u-v}
       =j b_0+2\sum_{i=1}^{j-1}(j-i)b_i=2t_j.
~~~

The second difference defining $b$ and the initial values $m_0=1,m_1=0$ give the last equality. It follows that if the $j$-site matrix of $b$ is positive semidefinite, $2t_j$ is the squared norm of the sum of its Gram vectors. Each block of at most $k$ consecutive Gram vectors consists of orthogonal vectors of squared norm two. Dividing into such blocks and applying the triangle inequality therefore gives

~~~math
                     0\le t_j\le k\lceil j/k\rceil^2 .
~~~

Starting with the one-site matrix $[2]$, induct to the matrix of size $4N$. In the step from $j$ to $j+1$, all old differences between entries of the two arrays already have absolute value below $1/21000$ (at lag zero the difference is $\eta\le8/k^2$). The new lag is $j$ and its difference is $\eta m_j$. We have $4N\le49T_0$, since $T_0\ge4$, and hence

~~~math
  \eta |m_j|\le \eta+\frac{(j+k)^2}{kT_0^2}
          \le \frac8{k^2}+\frac{(49+\sqrt8)^2}{k}
          <\frac{2700}{k}<\frac1{21000}.
~~~

The preceding bound used only the matrix at size $j$. The array $v$ supplies a positive semidefinite comparison at size $j+1$, so entrywise stability completes the induction.

## Incompatible bounds on the sums of squared norms

Fix a Gram realization of the resulting $4N$-site matrix. The squared norm of the sum on any interval of $j$ sites is $2t_j$, because the Gram matrix is Toeplitz. In particular $t_k=k$. For $a+b\le4N$, consecutive intervals give $\sqrt{t_{a+b}}\le\sqrt{t_a}+\sqrt{t_b}$. Put $U_m=\sum_{j=1}^m t_j$. For $2m\le4N$, the even lengths satisfy $t_{2i}\le4t_i$ and the odd lengths satisfy $t_{2i-1}\le2t_i+2t_{i-1}$. Summing over $1\le i\le m$ gives

~~~math
                       U_{2m}\le8U_m,\qquad U_{4N}\le64U_N .
~~~

We also need $U_N\ge9N$. The difference of the cumulative vector sums through sites $i+k$ and $i$ is a block of length $k$. The squared triangle inequality gives $t_{i+k}+t_i\ge k/2$. Pair the first $k$ indices of each full interval of $2k$ indices in $[1,N]$ with the last $k$. Each such interval contributes at least $k^2/2$. Since $N\ge12k/\sqrt8>4k$, there are at least $N/(4k)$ full intervals, and so $U_N\ge kN/8>9N$.

Finally test the positive semidefinite $j$-site matrix of $v$ on ones. Since $m_i=1-t_i$ also at $i=0$, its exact quadratic form gives

~~~math
 0\le \sum_{u,v=0}^{j-1}v_{u-v}
   = 2t_j+\eta j^2-2\eta\sum_{i=1}^{j-1}(j-i)t_i .
~~~

For $2N\le j\le3N$, terms with $1\le i\le N$ have $j-i\ge N$, and the remaining $t_i$ are nonnegative. Therefore

~~~math
 t_j\ge \eta N U_N-\tfrac92\eta N^2\ge\tfrac12\eta N U_N .
~~~

There are at least $N$ such $j$. They give $U_{4N}\ge(\eta N^2/2)U_N\ge72U_N$, contradicting $U_{4N}\le64U_N$ and $U_N>0$. This proves the prefix cutoff.

Every actual Pisot seed has a first departure because the normalized quotient has modulus one on the unit circle and cannot equal $(1-2z)^{-1}$ identically. The [effective localization theorem](the-only-coefficient-prefix-that-can-close-the-shift-two-gap.md#an-effective-cutoff-for-each-specified-prefix) gives a computable gap for all seeds outside any one prescribed prefix. Taking the first $60{,}000{,}000$ coefficients covers every normalized host with an exterior root by the cutoff just proved. Reciprocal Pisot seeds and the opposite sign have the existing Pisot lower bound. This establishes the gap for shift two. Unrestricted shift one and the general reciprocal-polynomial problem remain open.
