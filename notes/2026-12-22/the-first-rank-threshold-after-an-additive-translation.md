# The first rank threshold after an additive translation

## One prime and one multiplier

Let $p$ be an $n$-bit prime, $`x\in\mathbb F_p^\times`$ and

~~~math
 y(b)=\sum_{i=0}^{m-1} b_i x^i,\qquad
 Y_m=\{y(b):b\in\{0,1\}^m\},\qquad S_m=\ln |Y_m|.
~~~

Define $\iota(u)=1/u$ on $`\mathbb F_p^\times`$ and $\iota(0)=0$. Put $J=\lfloor n/20\rfloor$. For each $1\le j\le J$ partition the residue cycle into $\lceil e^j\rceil$ consecutive intervals with sizes differing by at most one. All the partitions may be chosen separately. For a translation $`z\in\mathbb F_p`$, label a word by the interval containing $\iota(z+y(b))$.

At width $m=n$ take the rational rank of the rows

~~~math
             b-c,\qquad y(b)\ne y(c),\qquad
                     b,c\text{ have the same label}.                 \tag{1}
~~~

The inequality between the original readings is important. In particular no row is counted just because two words already gave the same sum. Let $`P_j`$ be the fraction of translations giving rank $n$. Use the finite Abel average

~~~math
                A=(1-r)\sum_{j=1}^{J}r^{j-1}P_j,\qquad r=e^{-1/n}.
~~~

**Theorem.** At every sufficiently large prime and every multiplier, with an absolute error,

~~~math
           \boxed{\displaystyle
      -\ln(1-A)=\min\{2S_n/n,J/n\}+O((\ln n)/n).}                     \tag{2}
~~~

The same holds using the mean rank divided by $n$ in place of $`P_j`$. Both estimates even hold with the **same single translation at all scales** outside an $O(n^{-10})$ fraction of translations for the given input. In that version replace $`P_j`$ by the full-rank indicator or the normalized rank at that translation. Thus one may use the median of the individual averages.

Consequently uniform exponential growth is equivalent to a fixed positive lower bound on this average for all inputs of order at least $n$ at all sufficiently large bit lengths. A lower bound at arbitrarily large bit lengths would already suffice, as explained below. This does not prove the required lower bound.

We prove a rank transition that also works for higher Boolean degrees, unbalanced partitions, a single interval of differences and actual multiplicative cosets. Compared with the [untranslated coset estimate](the-boolean-degree-of-a-label-at-the-first-coset-collisions.md#a-quantitative-bound-for-a-family-of-lifts), the translation removes all prime deletions, the multiplicative energy cost and the need for a lift. At short widths there is a second Abel limit in which the width varies and the partition stays fixed.

## The transition for a single list

In this section the readings can use **any** list of $m$ residues, $1\le m\le n$. Set $`N=|Y_m|`$ and $S=\ln N$. Take one of the following tests on distinct residues $a,b$ with $z$ uniform in $`\mathbb F_p`$. Denote its indicator by $`I_{ab}`$.

1. Partition the cycle into $K\le e^{n/20}+1$ arbitrary intervals of relative sizes $`t_i`$. Require $\iota(z+a)$ and $\iota(z+b)$ to lie in the same interval. Put $`\theta=\sum_i t_i^2`$.
2. Take any one cyclic interval of relative size $\theta\ge e^{-n/20}$. Require $\iota(z+a)-\iota(z+b)$ to lie in the interval.
3. For any integer $2\le q\le e^{n/20}+1$ dividing $p-1$, require $z+a,z+b$ to be nonzero and in the same multiplicative coset of $`(\mathbb F_p^\times)^q`$. Put $\theta=1/q$.

The estimates are uniform in each test chosen before sampling $z$. Use ordered pairs. Write $`h_k(b)`$ for the vector of all nonempty squarefree monomials through degree $k$ on the bits, where $1\le k\le m$. Replace the rows in (1) by

~~~math
 h_k(b)-h_k(c),\qquad y(b)\ne y(c),\qquad I_{y(b),y(c)}=1 .
~~~

Write $`R_k`$ for the resulting rational rank. Put

~~~math
       D=2S+\ln\theta,\qquad T=k\ln(10m/k),\qquad
                    M_k=\sum_{i=0}^k\binom mi .
~~~

There are absolute $c,C>0$ with

~~~math
 \boxed{\begin{aligned}
       \Pr(R_k>0)&\le C e^D,
       \\ D\ge C T\quad&\Longrightarrow\quad
          \Pr(R_k\lt M_k-1)\le C e^{-cD}.
 \end{aligned}}                                                       \tag{3}
~~~

For instance if $D\ge\delta m$ with fixed $\delta>0$, then outside a fraction exponentially small in $m$, every polynomial of degree at most $`c_\delta m`$ on the bits agreeing on the tested pairs is constant. This can happen even with far fewer different readings than available labels.

## Correlations of two tests

Set $`U_{ab}=I_{ab}/\theta-1`$. For distinct entries within each pair we have

~~~math
 \mathbb E I_{ab}\le 2\theta,\qquad
 |\mathbb E U_{ab}U_{cd}|\ll
 \begin{cases}
   e^{-n/12},&|\{a,b,c,d\}|=4,
   \\ \theta^{-1/2},&|\{a,b,c,d\}|=3,
   \\ \theta^{-1},&|\{a,b,c,d\}|=2.
 \end{cases}                                                         \tag{4}
~~~

For the first two tests use normalized Fourier coefficients on $`\mathbb F_p`$. An interval indicator has Fourier $\ell^1$ norm $O(\ln p)$ by summing the geometric-series bound $1/(2\min(h,p-h))$ at $`0<h<p`$. On two variables the equality-of-intervals test has norm $O(K\ln^2 p)$ by adding the products of indicators. The difference test has norm $O(\ln p)$ since its modes occur at $(h,-h)$.

In a single test or a product of two, use one variable per **distinct** residue involved. Identification of variables cannot increase the Fourier $\ell^1$ bound, by grouping coefficients. For any nonzero frequency vector on these variables, the average of its character on the translated inverses is $O(p^{-1/2})$. Indeed the additive argument is

~~~math
                       \sum_i\frac{h_i}{Z+a_i}
~~~

with distinct $`a_i`$ and at least one simple pole. It cannot be a scalar multiple of $g^p-g$, since a pole of that function has order divisible by $p$. Apply the [Weil bound of Mérai, Shparlinski and Winterhof, Lemma 3.1](https://www.ricam.oeaw.ac.at/files/reports/22/rep22-33.pdf#page=9) with trivial multiplicative factor. At most four exceptional arguments at poles change the normalized average by $O(1/p)$.

Thus the averages differ from those of independent uniform residues, one per distinct input, by at most $O(p^{-1/2}(e^{n/20}+1)^2\ln^4 p)$. Even after division by $\theta^2$ this is $O(e^{-n/12})$, since $p\ge 2^{n-1}$ and $\theta\ge1/(e^{n/20}+1)$. In the independent model the single probability is $\theta$ and disjoint pairs are independent. With one shared entry the joint probability for the partition is $`\sum_i t_i^3\le\theta^{3/2}`$, and for differences it is $\theta^2$ by conditioning on that entry. With both entries shared the probability is at most $\theta$. This proves (4) in the first two cases.

For cosets expand each indicator off the exceptional zeros using the $q$ powers of a multiplicative character of order $q$ on $(Z+a)/(Z+b)$, with coefficients $1/q$. For one or two factors the total absolute coefficient sum is one. In a product on three or four distinct inputs, any nonzero pair of character indices gives an argument with a zero or pole of order not divisible by $q$, by looking at a private entry of a pair with nonzero index. The same holds for a single factor. The multiplicative case of the same Weil bound gives normalized error $O(q/\sqrt p)$ since the rational function has degree at most $2q$. Omitting the zeros costs $O(1/p)$. After division by $\theta^2$ this still gives $O(e^{-n/12})$. For two shared entries use the single probability bound. This proves (4), and a union bound over distinct readings proves the first line of (3).

## A measure that tests every polynomial

We need a measure on words that spreads its mass over the readings and allows evaluation of every polynomial through degree $k$. Choose one representative word per reading, uniformly among the $N$ representatives. Then toggle a uniformly random subset of at most $k$ bits, independently of that word. Write $\nu$ for the resulting measure and $`\pi_a`$ for the probability of reading $a$ under $\nu$. We have

~~~math
        \max_a\pi_a\le 2^k/N,\qquad
        \|f\|_\infty\le e^{2T}\|f\|_{L^2(\nu)}
               \quad(\deg f\le k).                                   \tag{5}
~~~

Here $f$ need not factor through the readings.

For a fixed toggle set $J'$ the change in reading is one of at most $`2^{|J'|}`$ signed sums. This proves the mass bound. For point evaluation, start at any representative $b$ and expand the multilinear polynomial of $f$ at $b$ to evaluate at a fixed word $c$. For each subset $I$ of size at most $k$ the mixed partial at $b$ is an alternating sum of values of $f$ on the face where bits in $I$ vary, up to an overall sign. The remaining factors $`c_i-b_i`$ have absolute value at most one. Therefore

~~~math
    |f(c)|\le 2^k M_k\max_{|J'|\le k}|f(b^{J'})|,
~~~

where $b^{J'}$ toggles the indicated subset. Square and bound the squared maximum by the sum over those $`M_k`$ subsets. Average over $b$ to get $`\|f\|_\infty\le 2^k M_k^{3/2}\|f\|_{L^2(\nu)}`$. Since $`M_k\le(em/k)^k`$ by the binomial theorem with weight $k/m$, this proves (5). In particular this is a genuine norm on all such polynomial functions, even if $\nu$ has smaller support than the cube.

## A matrix estimate on pairs of distinct readings

Use an orthonormal basis of the mean-zero real polynomial functions through degree $k$ for the inner product from $\nu$. Write $`v_b`$ for the vector of basis values at $b$, so $`\|v_b\|\le e^{2T}`$ by (5). For readings $a,c$ define the positive semidefinite matrix

~~~math
 B_{ac}=\frac12\sum_{\substack{y(b)=a\\y(b')=c}}
             \nu(b)\nu(b')(v_b-v_{b'})(v_b-v_{b'})^{\mathsf T}.
~~~

Then $`\sum_{a,c}B_{ac}`$ is the identity and

~~~math
 \|B_{ac}\|_{\rm F}\le 2e^{4T}\pi_a\pi_c,\qquad
 \left\|\sum_a B_{aa}\right\|_{\rm F}\le 2 e^{4T}\max_a\pi_a ,
~~~

using the Frobenius norm. For $`Z=\sum_{a\ne c}U_{ac} B_{ac}`$, expand its squared Frobenius norm and apply (4). With $`\pi_*=\max_a\pi_a`$ this gives

~~~math
 \begin{aligned}
     \mathbb E\|Z\|_{\rm F}^2
       &\ll e^{8T}\left(e^{-n/12}+\theta^{-1/2}\pi_*+
                                      \theta^{-1}\pi_*^2\right)
       \\ &\ll e^{8T}\left(e^{-n/12}+e^{T-D/2}+e^{2T-D}\right).
 \end{aligned}                                                       \tag{6}
~~~

In fact for four independent draws from $\pi$ the chance of one specified coincidence is at most $`\pi_*`$, and the chance of two specified disjoint coincidences is at most $`\pi_*^2`$. These bound the weights of the three-entry and two-entry terms.

Since $D\le 2n\ln2$, taking $D\ge1000T$ makes (6) exponentially small in $D$ and $`2e^{4T}\pi_*\le 1/4`$. Except with probability $O(e^{-cD})$, the operator norm of $Z$ is below $1/4$. Thus

~~~math
       \frac1\theta\sum_{a\ne c}I_{ac}B_{ac}
         ={\rm Id}-\sum_a B_{aa}+Z\ \succeq\ \tfrac12{\rm Id}.
~~~

Any polynomial agreeing on all the tested pairs must therefore have zero variance under $\nu$, hence be constant everywhere by (5). Duality gives full rank over the reals and over the rationals because the rows have integer entries. This proves (3).

## Inverting the average at the full width

For the balanced partitions at scale $j$,

~~~math
                   -\ln\theta=j+O(1)
~~~

uniformly, by $`1/K\le\sum_i t_i^2\le 1/K+1/p`$ for $K=\lceil e^j\rceil$. Thus (3) at $k=1$ gives the following for a single $z$ with probability at least $1-O(n^{-10})$, by summing over the scales. For a sufficiently large absolute $`C_1`$,

~~~math
 \begin{aligned}
   j\le 2S_n-C_1\ln n &\quad\Longrightarrow\quad R_1=n,
   \\ j\ge 2S_n+C_1\ln n &\quad\Longrightarrow\quad R_1=0 .
 \end{aligned}                                                       \tag{7}
~~~

Nested partitions are unnecessary. The same holds, for example, with **one** interval of differences of length $\lceil p e^{-j}\rceil$ at each scale, placed anywhere in advance.

Set $`J_*=\min(J,\lfloor2S_n\rfloor)`$. Replacing each rank statistic by $`\mathbf1_{j\le J_*}`$ changes its individual Abel average by $O((\ln n)/n)$ on (7), since every weight is at most $1/n$. The replacement gives $`1-e^{-J_*/n}`$. The averages lie in $[0,1-e^{-J/n}]$, so passing to $-\ln(1-A)$ costs only a bounded factor. Averaging over $z$ or taking a median gives the same accuracy. This proves (2). Even at a single scale $j$ with $j/n$ bounded away from zero, a positive proportion of translations giving full rank forces $`S_n\ge j/2-O(1)`$ by (3).

## Varying the width at a fixed partition

There is also an exact limit using the order of first appearance of the rank. Put $\lambda=\sqrt n$ and use a **single** balanced partition into $\lceil e^\lambda\rceil$ intervals. For a given $p,x$ as above with order at least $n$, and a translation $z$, let $`t_z`$ be the first $2\le m\le n$ for which the differences (1), now at width $m$, span $`e_0-e_1`$ over the rationals. Put $`t_z=n+1`$ if there is no such width. The event persists at all larger widths by zero padding. Define

~~~math
    B(p,x)=\frac1p\sum_z e^{-2t_z/\lambda},\qquad
    s_*=\inf_{\alpha}\lim_{m\to\infty}\frac1m
              \ln\left|\sum_{i\lt m}\{0,\alpha^i\}\right|,
~~~

where $\alpha$ ranges over all nontorsion algebraic units. Equivalently $B$ is the Abel average with ratio $e^{-2/\lambda}$ of the fractions of translations passing by width $m$, setting them equal to one from $n+1$ on. Then

~~~math
               \boxed{\displaystyle
       \lim_{n\to\infty}\min_{p,x}B(p,x)=\exp(-1/s_*),}               \tag{8}
~~~

where the right side is zero when $`s_*=0`$. This also holds if the rows with **equal** original readings are included at every width.

We give the details of the short-width transfer. For $m\le n/(4\ln n)$ we have $`S_m\ge m s_*`$. If there is no binary collision this follows from $`s_*\le\ln2`$. Otherwise trim a nonzero signed difference and choose its monic irreducible factor $P$ vanishing at $x$ modulo $p$, changing signs as needed. The constant term is a unit and the log Mahler measure is at most $\tfrac12\ln m$ by Jensen. Every signed difference vanishing at $x$ is divisible by $P$ over the integers. Indeed if the resultant is nonzero, its log absolute value is at most

~~~math
              (\deg P)\ln m + m(\ln m)/2 <\ln p
~~~

by multiplying over the roots, contradicting divisibility by $p$. For a nontorsion root the same binary partition therefore occurs over the number field. Subadditivity by concatenation makes its limiting rate an infimum over widths.

The root must be nontorsion. Otherwise $P$ is cyclotomic of order $l\ge n$ by reduction. If $l$ has $v$ distinct prime divisors, ordering these increasingly gives $`l/\varphi(l)\le\prod_{i=1}^v(i+1)/i=v+1\le1+\log_2 l`$. Thus $`\deg P\ge n/(1+\log_2 n)>m`$ for large $n$, a contradiction.

At these same widths the rows for equal readings alone cannot span $`e_0-e_1`$. In fact the ranks of their matrix and its augmentation by this vector are preserved modulo $p$, since every minor has absolute value at most $`m^{m/2}<p`$ by Hadamard. Over $`\mathbb F_p`$ the power vector annihilates the rows but has nonzero pairing $1-x$ with $`e_0-e_1`$. Thus in the version allowing equal readings, passing the test still requires at least one pair of distinct readings with the same label.

Suppose $`s_*>0`$. For fixed $`0<\epsilon<1`$ take

~~~math
                   m=\left\lceil\frac{(1+\epsilon)\lambda}{2s_*}
                       \right\rceil .
~~~

This is in the short range for sufficiently large $n$. Here $`2S_m-\lambda\ge\epsilon\lambda`$, so (3) gives full rank for all but $o(1)$ of the translations uniformly in $p,x$. It follows that the lower limit in (8) is at least $`\exp(-(1+\epsilon)/s_*)`$. When $`s_*=0`$ the lower bound is automatic.

For the reverse direction fix a nontorsion unit of limiting rate $s$, and choose a positive $s'>s$. For every sufficiently large $n$ take a reduction $x$ at an $n$-bit prime splitting completely in its fixed splitting field, of order at least $n$. Such primes exist by the [prime ideal count](../2026-12-20/prime-ideal-counts-at-exponential-degrees.md) in that field, since the divisors of the nonzero norms of the first $n$ powers minus one exclude only polynomially many primes. At

~~~math
                   m=\left\lfloor\frac{(1-\epsilon)\lambda}{2s'}
                       \right\rfloor
~~~

we have $`S_m\le m s'`$ by reduction and the native limit for all sufficiently large $n$. Now $`2S_m-\lambda\le-\epsilon\lambda`$. By (3) and the preceding separation of $`e_0-e_1`$, only $o(1)$ of the translations have $`t_z\le m`$, in either version. Hence the upper limit in (8) is at most $\exp(-(1-\epsilon)/s')$. Letting $\epsilon$ decrease to zero and $s'$ approach $`s_*`$ proves (8).

Finally $`s_*>0`$ is equivalent to uniform exponential growth by the [ordinary minimum theorem](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) and the [comparison with log measure (4)](an-abel-average-predicts-the-last-power-coset.md#which-units-can-occur). This also explains the subsequence assertion for (2). If growth fails, fix a unit with arbitrarily small limiting rate. The same reductions at every large bit length give $`S_n/n`$ at most that rate plus $o(1)$ by subadditivity. Thus the minimum of (2) must tend to zero. The argument locates the rank transition for each input but leaves the uniform positive lower bound open.
