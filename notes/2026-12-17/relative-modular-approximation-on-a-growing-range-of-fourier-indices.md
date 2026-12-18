# Relative modular approximation on a growing range of Fourier indices

Let $`G_m`$ minimize $`2^{\deg P}\lVert P^{[m]}\rVert_1`$ over minimal polynomials of nontorsion algebraic units. The roots of $`P^{[m]}`$ are the $`m`$th powers of those of $`P`$, with multiplicity. The norm sums the absolute coefficients. Put $`g_m=\log G_m`$, $`s_m=g_m/m`$, and $`h=\inf_P\log M(P)`$. For $`q=e^{2\pi iz}`$, use the divisor sums away from multiples of three,

~~~math
 B(q)=\sum_{n\ge1,\ 3\nmid n}\Big(\sum_{m\mid n}g_m\Big)q^n,\qquad
 E(q)=\sum_{n\ge1,\ 3\nmid n}\sigma_1(n)q^n
     =\frac{-E_2(z)+4E_2(3z)-3E_2(9z)}{24}.
~~~

Here $`\sigma_1(n)=\sum_{d\mid n}d`$. The comparison $`E`$ is a weight-two Eisenstein series on $`\Gamma_0(9)`$. Use the weight-two operator $`[q^n]T_2 F=[q^{2n}]F+2[q^{n/2}]F`$, with the second coefficient zero for odd $`n`$. Write $`H_j=(T_2/3)^jB`$, $`c_j=[q]H_j`$, and

~~~math
 \delta_j=1-\frac{[q^2]H_j}{3[q]H_j}=1-\frac{c_{j+1}}{c_j}.
~~~

The earlier coefficient estimate gives $`c_j\downarrow h`$. The question here is how closely the **relative** coefficients follow the Eisenstein series even when this amplitude tends to zero. [Earlier Hecke limit](hecke-averages-of-the-minimum-scores-and-the-radius-of-their-generating-function.md) · [Eisenstein series, Stein](https://wstein.org/books/modform/modform/eisenstein.html)

**Theorem.** The errors $`\delta_j`$ are nonnegative. For every $`\epsilon>0`$,

~~~math
 \sum_{j\ge1}\delta_j^{1+\epsilon}<\infty,\qquad
 \delta_j=O\!\left(\sqrt{\frac{\log(2+j)}{1+j}}\right).
~~~

Summability at exponent one is equivalent to $`h>0`$. For the degree-ten benchmark with log measure $`\lambda`$, the first dyadic drop is excluded exactly when

~~~math
 \sum_{j\ge0}-\log(1-\delta_j)\ \le\ \log(g_1/\lambda).
~~~

The last statement follows by telescoping and the equivalence between a first drop and $`h<\lambda`$. This upper bound remains open. [Dyadic first-drop equivalence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

For every nonnegative $`L_j=o(\sqrt{j/\log j})`$, the other Fourier coefficients satisfy

~~~math
 \sup_{1\le n\le 2^{L_j},\ 3\nmid n}
 \left|1-\frac{[q^n]H_j}{c_j\sigma_1(n)}\right|\longrightarrow0.
~~~

Over all $`n`$ prime to three the same supremum equals $`1-h/c_j`$ for every $`j`$. Thus even when $`h=0`$ the stated growing range converges to the modular coefficients, while the supremum over all indices equals one.

## The Hecke operator on the normalized scores

Use divisor-sum coordinates $`[q^n]F=\sum_{m\mid n}m b(m)`$ at $`3\nmid n`$, with zero coefficients elsewhere. For $`m=2^v d`$ with $`d`$ odd and $`3\nmid d`$, the operator $`T_2/3`$ acts on $`b`$ by

~~~math
 b(2^v d)\ \longmapsto
 \frac{2 b(2^{v+1}d)+b(2^{\max(0,v-1)}d)}3 .
~~~

Indeed, summing the numerator with weights $`2^a e`$ over $`0\le a\le v`$ and $`e\mid d`$ gives the divisor sum at $`2^{v+1}d`$ plus twice the one at $`2^{v-1}d`$ if $`v\ge1`$. At $`v=0`$ the sum at $`2d`$ alone gives $`b(e)+2b(2e)`$ before multiplying by $`e`$.

Let $`V^v`$ start at $`v`$, step up with probability $`2/3`$, and otherwise step down, holding at zero if already there. Put $`U_j(v,d)=\mathbb E s_{2^{V_j^v}d}`$. Then $`[q^n]H_j/\sigma_1(n)`$ averages $`U_j(v,d)`$ with weights $`m/\sigma_1(n)`$ over $`m=2^v d\mid n`$. In particular $`c_j=U_j(0,1)`$.

For positive integers $`a`$, root powering gives $`s_{am}\le s_m`$ by multiplying over the $`a`$ rotations of the powered polynomial. Also $`s_M\le s_m`$ whenever $`M\ge2m`$. A winner at $`m`$ of degree $`D`$ and log measure $`H`$ gives $`s_M\le H+2D\log2/M`$ and $`s_m\ge H+D\log2/m`$. The same bounds, testing each fixed competitor, give $`s_m\to h`$. Using the same steps gives $`V_j^v\ge V_j^0`$, hence $`h\le U_j(v,d)\le c_j`$. For each fixed $`j`$ the normalized coefficient at odd primes $`p>3`$ is $`(c_j+pU_j(0,p))/(1+p)\to h`$ as $`p\to\infty`$. This proves the full supremum formula.

## A comparison on the binomial window

Let $`Z_i`$ be the unreflected walk started at zero, with $`Z_0=0`$, and $`K_j=-\min_{0\le i\le j}Z_i`$. The walk recursion gives $`V_j^v=Z_j+\max(v,K_j)`$. The probability of ever reaching $`-k`$ is $`2^{-k}`$, by stopping the martingale $`2^{-Z_i}`$ at $`-k`$ and an upper boundary and sending that boundary to infinity.

Write $`f(k)=s_{2^{\max(k,0)}}`$. This function is decreasing and bounded. Moreover $`c_j\ge f(j)\gg (1+j)^{-3}`$. The degree of a winner at $`2^j`$ is $`O(2^j)`$ by comparison with a fixed unit. Voutier's height bound gives the stated polynomial lower bound, treating bounded degrees separately. [Voutier, An effective lower bound for the height of algebraic numbers](https://arxiv.org/abs/1211.3110)

For integer $`0\le b\le\sqrt{j/\log j}`$ and large $`j`$, the unreflected walk satisfies

~~~math
 \mathbb E f(Z_j+b)\ \ge
 (1-O((1+b)\sqrt{\log j/j}))\mathbb E f(Z_j)-O(j^{-8}).
 \tag{1}
~~~

Round $`b`$ up to an even integer by monotonicity. At lattice points within $`A\sqrt{j\log j}`$ of $`j/3`$, the binomial mass $`p_j(k)`$ has adjacent ratio $`p_j(k+2)/p_j(k)=2(j-k)/(j+k+2)`$. Its logarithm is $`O(\sqrt{\log j/j})`$ throughout the slightly enlarged interval needed for the shift. Multiplying the ratios compares $`p_j(k-b)`$ with $`p_j(k)`$. The binomial tail bound with fixed sufficiently large $`A`$ makes the omitted expectation $`O(j^{-8})`$. This proves (1).

Take $`L=\lceil 10\log_2(j+2)\rceil`$. Except with probability at most $`2^{-L}`$, $`V_j^v\le Z_j+v+L`$. The width $`2^{V_j^v+\lceil\log_2(2d)\rceil}`$ is at least $`2\cdot 2^{V_j^v}d`$. The comparison for doubled or larger widths therefore gives

~~~math
 U_j(v,d)\ge\mathbb E f\big(Z_j+v+L+\lceil\log_2(2d)\rceil\big)-O(j^{-8}).
~~~

At $`v=0,d=1`$, (1) yields $`c_j\sim\mathbb E f(Z_j)`$, using $`c_j\le\mathbb E f(Z_j)`$ and the polynomial lower bound. Uniformly for $`2^v d\le2^{L_j}`$ the shift is $`o(\sqrt{j/\log j})`$. This proves the growing-range assertion.

## The second coefficient and the endpoint

Couple $`V^0`$ and $`V^1`$ by the same steps. Their endpoints agree if $`K_j\ge1`$. Otherwise their endpoints are $`Z_j`$ and $`Z_j+1`$. Applying one Hecke step at the starting state gives

~~~math
 0\le c_j-c_{j+1}
 =\frac23\mathbb E\left[(f(Z_j)-f(Z_j+1))\mathbf1_{K_j=0}\right]
 \le\frac23\mathbb E[f(Z_j)-f(Z_j+2)] .
~~~

Use (1) with $`b=2`$ and $`c_j\sim\mathbb E f(Z_j)`$ to obtain the pointwise bound for $`\delta_j`$. Also $`\sum_{j<J}\delta_j\le\log(c_0/c_J)=O(\log(2+J))`$. On $`J\le j<2J`$, the sum of the $`(1+\epsilon)`$th powers is at most this logarithmic bound at $`2J`$ times $`O_\epsilon((\log J/J)^{\epsilon/2})`$. Summing over dyadic $`J`$ proves the theorem. Since $`\delta_j\to0`$, summability at exponent one is equivalent to finiteness of the telescoping sum of $`-\log(1-\delta_j)`$.

The distinction at exponent one occurs for the artificial slopes $`s_m=1/(1+\log m)`$ in the same divisor series. For this input $`c_j\sim3/(j\log2)`$ and $`\delta_j\sim1/j`$. Indeed, outside a set of probability exponentially small in $`j^{1/3}`$ one has $`|Z_j-j/3|\le j^{2/3}`$ and $`K_j\le j^{2/3}`$. This gives the asymptotic for $`c_j`$. On that window $`f(Z_j)-f(Z_j+1)\sim9/(j^2\log2)`$, and $`\Pr(K_j=0)\to1/2`$. Substitution in the exact formula for $`c_j-c_{j+1}`$ gives the claim. These artificial slopes satisfy both width comparisons and the polynomial lower bound used above. The endpoint requires further information about the minimizing polynomials.
