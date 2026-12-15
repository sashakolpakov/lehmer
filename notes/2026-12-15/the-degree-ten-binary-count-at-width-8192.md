# The degree-ten binary count at width 8192

Let $\tau>1$ be the root of Lehmer's degree-ten polynomial $L=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$. Write $K_n(\tau)$ for the number of distinct sums of subsets of $1,\tau,\ldots,\tau^{n-1}$. Then

~~~math
              K_{8192}(\tau)>6(59/50)^{8192}.
~~~

This settles one of the two finite comparisons left by the degree classification. At $\lambda=59/50$, the generating function counting degrees at their first dyadic width with $K_n<\lambda^n$, for substitution-primitive units of stable degree at most 55, is $20z^{4^{j_0}}$ with $`j_0\in\{14,15\}`$. The [width-16384 calculation](the-exact-first-width-series-through-stable-degree-55.md) settles the last comparison and gives $j_0=15$. The two contributions are the signed degree-ten polynomials of $\tau$ and $-\tau$. The earlier classification supplies the strict upper bound at width 32768. [Classification and first-width series](an-abel-degree-cutoff-from-the-first-small-binary-subset-count.md#a-computed-boundary-value-and-the-unrestricted-alternatives)

## The Gram determinant for one parity of the digits

Put $m=4096$, $k=m-10$ and $\beta=\tau^2$. Its minimal polynomial is

~~~math
 P=X^{10}-X^9-X^7+X^6-X^5+X^4-X^3-X+1 .
~~~

The identity $P(X^2)=L(X)L(-X)$ gives the polynomial. The squares of the ten conjugates are distinct. An opposite pair of conjugates would map under a Galois automorphism to a pair containing both $\tau$ and $-\tau$, whereas $L$ has only one exterior root.

Let $\Delta_j$ be the coefficient Gram determinant of $P,XP,\ldots,X^{j-1}P$, with $\Delta_0=1$. The ratios $\rho_j=\Delta_j/\Delta_{j-1}$ decrease weakly. Write $D_s=\sum_{a\in\mathbb Z}e^{-a^2/(2s^2)}$. The fair binary collision estimate on the two equal progressions of even and odd positions gives

~~~math
       K_{8192}(\tau)\ \ge
       \ \frac{D_1^{m}}{\prod_{j=1}^k D_{1/\sqrt{\rho_j}}}.
 \tag{1}
~~~

Indeed the inverse collision probability bounds the support from below. In the character integral for that probability, apply Cauchy–Schwarz to the even and odd factors. The two squared integrals agree, since multiplication by the unit $\tau$ preserves Haar measure on the character torus. In either integral the fourth power of each absolute cosine is bounded by the characteristic function of a centered discrete Gaussian with parameter one. The resulting integral counts Gaussian-weighted relations among the powers of $\beta$. The consecutive shifts of $P$ form an integral basis for those relations. Summing their cofactor coordinates by Gram–Schmidt bounds the numerator of that probability by $\prod_j D_{1/\sqrt{\rho_j}}$, using that each translated one-dimensional Gaussian sum is largest at zero. [Fourier and discrete Gaussian comparison](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md)

Poisson summation in (1) and $m-k=10$ now give

~~~math
 \log K_{8192}\ge\tfrac12\log\Delta_k+5\log(2\pi)
   -\sum_{j=1}^k\log\left(1+2\sum_{h\ge1}e^{-2\pi^2h^2/\rho_j}\right).
~~~

The following rational bounds on $\rho_j$ at five indices control the entire sum. In each row $U$ applies up to the next starting index, and $e^{18/U}>B$.

| Starting index | Number of indices | $U$ | $B$ |
| ---: | ---: | ---: | ---: |
| 1 | 1 | 9 | 7 |
| 2 | 6 | 5 | 36 |
| 8 | 24 | $25/8$ | 300 |
| 32 | 96 | $7/3$ | 2100 |
| 128 | 3959 | $41/20$ | 6000 |

Since $\pi>3$ and $h^2\ge h$, each individual log is bounded by $2/(B-1)$. The sum of these bounds is $126959836417/56474675985<3$. Using $e<3$, it therefore suffices to check the integer inequality

~~~math
          6^{10}\Delta_{4086}\,50^{16384}>36\cdot3^6\,59^{16384}.
~~~

The verifier checks this and all five starting ratios using ten-dimensional integer matrices. If $v_i$ is the coordinate vector of $X^i$ modulo $P$ in the power basis, then $\Delta_j=\det(\sum_{i<j+10}v_i v_i^{\mathsf T})$. The complementary maximal minors of the power map and its shift-kernel basis agree up to sign, since their respective identity and monic triangular minors have determinant one. Apply Cauchy–Binet. The exponential comparisons use the first 36 Taylor terms, all rational and positive. [Exact Python verifier](verify_degree_ten_binary_width_8192.py)
