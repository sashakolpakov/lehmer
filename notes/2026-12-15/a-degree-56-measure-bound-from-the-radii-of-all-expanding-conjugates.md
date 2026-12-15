# A degree-56 measure bound from the radii of all expanding conjugates

Every nontorsion algebraic unit of degree at most 56 satisfies

~~~math
                           M(\alpha)>1.05721.
~~~

More generally the conclusion holds whenever some positive power has degree at most 56. Group the conjugates by root-of-unity quotients. Galois transitivity gives equal class sizes, and the class products are conjugates of a nontorsion unit of the same Mahler measure. Their degree equals the least degree of a positive power, and distinct class products have nontorsion quotients. Below degree 56, Smyth's nonreciprocal bound and the small-measure census give the stronger lower bound $7/6$. This leaves the reciprocal case of stable degree 56. [Class-product descent](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md) · [Lower-degree estimates and census](../2026-12-14/a-confluent-determinant-bound-for-the-logarithmic-degree-weight.md#the-exact-lower-degree-comparisons)

For reciprocal units the proof uses one profile of seven powers in every trace signature. The new estimate retains the radius of each conjugate outside the unit circle in the determinant comparison. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169) · [Reproducible Arb certificate](verify_degree_56_paired_discriminant.py)

## A bound at one pair of nodes

Put $d=56$, $H=\ln M(\alpha)$ and $h=\ln(105721/100000)$. Suppose $H\le h$. Use powers $j=(1,5,7,11,13,17,19)$ and multiplicities $m_j=(19,2,3,4,3,2,1)$. Write $T=\sum m_j$, $N=dT$, $U=\sum jm_j$ and $\ell_m=\ln G_m(N,1)$ for the log squared volume of the $m$ derivative columns at one. Let $B(\delta)$ denote the lower bound from the confluent determinant at field log root discriminant $\delta$. [Confluent determinant bound and derivative volumes](../2026-12-14/a-confluent-determinant-bound-for-the-logarithmic-degree-weight.md#the-determinant-with-multiplicities-on-prime-powers-of-the-slope)

Each expanding root $z$ pairs with $1/\bar z$, including when $z$ is real. Let $t=\ln|z|$ and write $v=jt$. At power $j$ the two nodes have the same angle and opposite log radii. After removing their common angle by isometries, let $D_m(v)$ be the squared volume of their combined $2m$ derivative columns. For $v>0$ put

~~~math
      L_m(v)=\ln D_m(v)-2m^2\ln(2\sinh v),\qquad
      g_m(v)=2mNv+2\ell_m-\ln D_m(v).
~~~

The coalescing alternant formula gives $L_m(0)=\ell_{2m}$. For every row minor, removing the cross difference to power $m^2$ leaves a Schur polynomial evaluated at $m$ copies of each of $e^v,e^{-v}$. Its coefficients are nonnegative. Every variable has exponent at most $N-2m$, by the tableau formula. Squaring, then summing over row sets, expresses $e^{L_m(v)}$ as a sum of positive multiples of $e^{av}$ with $|a|\le2m(N-2m)$. Thus $L_m$ is convex, its derivative is at most $2m(N-2m)$, and $2mNv-L_m(v)$ is increasing. In particular any chord of $L_m$ majorizes it on the interval between its endpoints. [Coalesced minors, grid volumes and angular pairing](../2026-12-14/the-exact-cubic-logarithmic-gram-margin-in-all-signatures.md#pairing-columns-with-the-same-angle)

There is also a radial lower bound

~~~math
 g_m(v)\ge2m^2v+2\max\bigl(0,\ell_m+m^2\ln(1-e^{-2v})\bigr).
 \tag{1}
~~~

Indeed the paired volume is at most the product of its two separate squared volumes. Reflection of row sets relates those volumes by $G_m(N,e^v)=e^{2m(N-m)v}G_m(N,e^{-v})$, and $G_m(N,e^{-v})\le\min(e^{\ell_m},(1-e^{-2v})^{-m^2})$. [Reflection and infinite Cauchy–Binet bound](../2026-12-14/a-confluent-determinant-bound-for-the-logarithmic-degree-weight.md#the-five-remaining-degrees-for-the-unlogged-ratio)

## A scalar inequality simultaneously covering all radii

Let $t_1,\ldots,t_k$ be the positive log radii, counted with multiplicity, so $\sum_i t_i=H$ and $1\le k\le28$. Write $c$ for the number of pairs of nonreal embeddings of $\mathbb Q(\alpha+\alpha^{-1})$. Each one contributes two expanding roots, hence $2c\le k$. Put $f(t)=\sum_j g_{m_j}(jt)$. In the upper bound for the squared determinant, the pair at power $j$ replaces $2m_jNjt_i+2\ell_{m_j}$ by $\ln D_{m_j}(jt_i)$. The other nodes have modulus one. Comparing with the arithmetic lower bound gives

~~~math
                    H\ge B(\delta)+\frac1{2NU}\sum_{i=1}^k f(t_i).
 \tag{2}
~~~

For the trace field take Poitou's unconditional Tartar kernel at $y=7/25$. With $q=28$ and $\rho=(28-2c)/28$, a valid $\delta$ is

~~~math
 \gamma+\ln(4\pi)+\rho-\frac{12\pi}{5q\sqrt y}
 -\sum_{a=1}^{13}\frac{(-1)^{a+1}9\cdot 2^{2a+4}y^a}
 {(2a+1)(2a+3)(2a+4)(2a+6)}
 \big[(1-2^{-2a-1})\zeta(2a+1)+\rho(1-2^{1-2a})\zeta(2a)\big].
~~~

The odd Taylor truncation majorizes the integral subtracted in the discriminant formula. The log root discriminant of the quadratic extension is at least that of the trace field. [Poitou, equations (18)–(20), (22) and (26)](https://www.numdam.org/article/SDPP_1976-1977__18_1_A6_0.pdf#page=14)

For $K=1024$ let $s_i$ be a lower bound for $f(t)$ throughout $ih/K\le t\le(i+1)h/K$. At power one the certificate evaluates $L_{19}$ at the fractions $0,1/32,1/16,1/8,1/4,1/2,1$ of $h$, using its exact value at zero and the positive Gram determinant elsewhere. For the other powers it uses $L_m(v)\le\ell_{2m}+2m(N-2m)v$. At cell endpoints $u=jih/K$, $w=j(i+1)h/K$, a lower bound for $g_m$ is $2mNu+2\ell_m-\overline L_m(u)-2m^2\ln(2\sinh w)$, using the chord or the indicated linear bound. This follows from the monotonicity of $2mNv-L_m(v)$. Taking the maximum with (1) at $u$ and summing over powers gives $s_i$.

The exact Gram calculation uses the $N$ rows with entries $\binom{l}{a}e^{\pm lv}$ for $0\le a<m$. Omitting the factors $e^{\mp av}$ has product one across the paired columns. The three moment matrices for the resulting Gram matrix therefore have weights $e^{-2lv},1,e^{2lv}$. Their entries are finite sums. The certificate computes them using the expansion of $\binom la\binom lb$ in the binomial basis by grouping two chosen subsets according to their union.

Choose $b_k=75/1000,30/1000,25/1000,18/1000$ for $k=1,2,3,4$, respectively, and $b_k=0$ otherwise. For every allowed $k,c$ and every cell the certificate checks

~~~math
          B(\delta)+b_kh+k\left(\frac{s_i}{2NU}
                          -b_k\frac{(i+1)h}{K}\right)>h.              \tag{3}
~~~

To apply (3), subtract $b_k t$ from $f(t)/(2NU)$ and take the least of its certified cell lower bounds. In (2) the terms $b_k t_i$ sum to $b_k H$. Since $b_k<1$, (3) implies $H>h$ in every signature. The smallest exponential of its right side exceeds $1.057217$, at two expanding roots and one nonreal trace pair. This gives a fixed-degree bound. Degrees tending to infinity remain outside this calculation.
