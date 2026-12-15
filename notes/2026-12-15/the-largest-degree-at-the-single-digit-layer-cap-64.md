# The largest degree at the single digit-layer cap 64

Let $D_{64}$ be the greatest degree $d$ of a monic irreducible nontorsion unit polynomial $P\in\mathbb Z[X]$ satisfying $M(P)^{64}<2^{64-d}$, where $M$ is the Mahler measure. This is the single-layer catalogue with parameters $R=64$ and $a=1$. Then

~~~math
                         D_{64}\in\{44,56,58\}.
~~~

In degrees 56 and 58, write $b$ for the number of reciprocal pairs of real roots, and $c$ for the number of complex places of the trace field $\mathbb Q(\alpha+\alpha^{-1})$. Each such place contributes four nonreal roots off the unit circle. Any surviving signature satisfies the following upper bounds. The existence of a polynomial passing the measure test in either degree remains undecided. [Single digit-layer catalogue, equation (2)](how-many-new-residues-one-digit-layer-can-add-at-a-sparse-cap.md) · [Certificate](verify_digit_layer_degree_64.py)

| Degree | $b=0$ | $b=1$ | $b=2$ | $b=3$ | $b\ge4$ |
| --- | --- | --- | --- | --- | --- |
| 56 | $c\le10$ | $c\le10$ | $c\le9$ | $c\le8$, both real signs occur | excluded |
| 58 | $c\le8$ | $c\le7$ | $c\le6$ | excluded | excluded |

## The degree trichotomy

The strict threshold forces $d<64$. For $d\ge45$ it forces $M<13/10$, so Smyth's theorem makes $P$ reciprocal, of even degree. For $d\le54$ write $P(X)=B(X^e)$ with $e$ the gcd of its positive exponents. Then $B$ is irreducible with exponent gcd one, its degree divides $d$, and $M(B)=M(P)$. The complete census below $1.3$ through degree 44 and the proved minima at degrees 46 through 54 apply to $B$. There are no primitive examples below $1.3$ in degrees below eight. For each even $46\le d\le54$, the minimum for every possible even divisor $\deg B\ge8$ exceeds $2^{1-d/64}$. At degree 44 the primitive minimum is attained below $2^{20/64}$ by

~~~math
             X^{44}+X^{37}-X^{29}-X^{22}-X^{15}+X^7+1.
~~~

The certificate uses the exact integer coefficients of the published minima. After $t$ Graeffe steps, the transformed polynomial has measure $M(B)^{2^t}$. Its coefficient one-norm bounds that measure above, and its $`j`$th coefficient divided in absolute value by $\binom{\deg B}{j}$ bounds it below. Raising these bounds to the 64th power gives strict integer comparisons. [Mossinghoff, Rhin and Wu, Theorem 1 and Table 1](https://doi.org/10.1080/10586458.2008.10128872) · [Pinned polynomial data](https://github.com/mossinghoff/Mahler-Measure-Database/tree/598fbc5ba96de6094a67e9a928a6f48f4055e02c) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

For $56\le d<64$, every passing unit $\alpha$ has all its powers of degree $d$. Indeed, choose $N$ minimizing $e=[\mathbb Q(\alpha^N):\mathbb Q]$, let $F=\mathbb Q(\alpha^N)$, and put $\gamma=N_{\mathbb Q(\alpha)/F}(\alpha)$. If $e<d$ then $e\mid d$ and $e\le31$. All the conjugates of $\alpha$ above any embedding of $F$ have the same absolute value, so $M(\gamma)=M(\alpha)$ once $\gamma$ is seen to generate $F$. In fact $\gamma^N=(\alpha^N)^{d/e}$, and every positive power of $\alpha^N$ generates $F$ by minimality of $e$. Thus every power of $\gamma$ generates $F$. Its minimal polynomial is primitive in the exponent-gcd sense. The census in these smaller degrees gives $M(\gamma)>2^{8/64}$ for any such reciprocal unit, and the nonreciprocal bound is larger still. This contradicts the cap. For power-stable reciprocal units in degrees 60 and 62 the proved mixed-signature estimate gives $M>21/20>2^{4/64}$. The same estimate leaves degrees 56 and 58 above. [Mixed-signature measure bound](../2026-12-14/the-exact-cubic-logarithmic-gram-margin-in-all-signatures.md)

## The signature restrictions

Put $h=(1-d/64)\log 2$. For integers $n\ge2$ and $k=1,2$ use the auxiliary polynomial

~~~math
               A(X)=\prod_{j=1}^{n-1}(1-X^{kj})^{n-j},
               \qquad L=\deg A=k n(n^2-1)/6 .
~~~

On the unit circle its absolute value is the absolute Vandermonde determinant of $1,X^k,\ldots,X^{k(n-1)}$, hence is at most $n^{n/2}$ by Hadamard. The maximum principle and reciprocity give $|A(z)|\le n^{n/2}\max(1,|z|)^L$ everywhere. For $k=2$, choose any $u$ real reciprocal pairs. Let $y_i$ be their positive logarithmic radii, so $\sum_i y_i\le h$. In each such pair, after removing the radial factor $\max(1,|z|)^L$, each root contributes exactly $\prod_{j<n}(1-e^{-kj y_i})^{n-j}$. The functions $\log(1-e^{-kj y})$ are increasing and concave. Therefore the nonzero integer $`|\mathop{\mathrm{Res}}(P,A)|`$ gives

~~~math
 0\le Lh+(d-2u)\frac n2\log n+
       2u\sum_{j=1}^{n-1}(n-j)\log(1-e^{-kjh/u}).
~~~

At $n=30,k=2$ the right side is below $-1371$ for $(d,u)=(56,4)$ and below $-212$ for $(58,3)$. For $k=1$ the same argument applies to $u$ pairs of the same sign, reflecting $P$ if needed. At $n=61$ the right side is below $-2900$ for $(56,3)$, proving the sign restriction.

For the remaining columns of the table use the mixed-signature determinant bound (3) in the linked proof. Its paired-column saving applies to all $s=2c+b$ inverse-radius pairs with equal argument. This includes pairs on the positive and negative real axes. At exponent $j$ their positive log radii sum to $j\log M(P)\le jh$. Convexity and monotonicity of the saving function $g_m$ in that proof give a total saving of at least $s g_m(jh/s)$ in the log squared determinant. Thus replace $c g_m(jh/(2c))$ in (3) by $(s/2)g_m(jh/s)$ whenever $s>0$. For the log root discriminant take the greater of $\log(14.39)$ for the full field and the trace-field lower bound (1). The certificate tests each excluded signature against the single-node profile of multiplicity one and two profiles on $j=(1,5,7,11,13,17,19)$ with multiplicities $(v,1,2,2,2,1,1)$ for $v=18,24$. At least one gives a strict lower bound above $h$ in each indicated exclusion. All logarithmic comparisons use enclosing Arb intervals. [Paired-column determinant bound](../2026-12-14/the-exact-cubic-logarithmic-gram-margin-in-all-signatures.md#pairing-columns-with-the-same-angle) · [Unconditional root-discriminant input](../2026-12-14/a-confluent-determinant-bound-for-the-logarithmic-degree-weight.md) · [Certificate](verify_digit_layer_degree_64.py)
