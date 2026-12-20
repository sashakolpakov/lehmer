# One binary sum tested in all small characteristics

Use the [two subset counts at a prime stride](two-subset-counts-after-arbitrary-deletions-and-a-tauberian-bound.md#finite-tests). There is a test for a uniform gain in those counts using only the primes $\ell\le 8\ln D$ for the auxiliary reductions. It allows two arbitrary local targets at each coordinate and requires only half the total weight of matches. The targets can disagree at different powers of the same irreducible polynomial.

A second test allows linear dependencies with **different coefficients at different primes**. In particular, if the gain tends to zero, every independent set of $D^{o(1)}$ monomials in a word of length $O(d\ln D)$ retains almost all its rank at almost all these primes. Here $d$ is the degree recovered from the early collision.

## The test with eight sums

For clarity fix the case of no deletions. At each sufficiently large $D$ put

~~~math
 L=\lceil\log_2(2D)\rceil,\qquad w=8DL,\qquad
 q=\min\{v>D^2:v\text{ prime}\},\qquad N=32qDL .
~~~

Take an $N$-bit prime $p$ and $x$ of order at least $N$ in $\mathbb F_p^\times$. Require a collision between two different binary words on $1,x,\ldots,x^{w-1}$. Remove initial powers of $T$ from a signed difference of these words, and take a monic irreducible factor $P$ over $\mathbb Q$ vanishing at $x$ modulo $p$. Put $d=\deg P$.

Let $S_j$ count distinct subset sums in the prime cycle of

~~~math
         (2^u x^{qi})_{0\le i<2D,\ 0\le u\lt jq},\qquad j=1,2.
~~~

Put $F_j=2D jq\ln2-\ln S_j$ and $G=F_2-F_1$. Require $G\ge(D-1/2)q\ln2$, and set

~~~math
             U=(\ln2)(1-F_1/G).
~~~

These are the eligible inputs. For a constant $B>0$ let $t=\lceil Bd\ln D\rceil$. A word is now a polynomial $A$ of degree less than $t$ with coefficients zero or one. Its sum is $A(x)$ in the prime cycle.

At each prime $\ell\le8\ln D$ factor $P$ over $\mathbb F_\ell$. For **each** monic irreducible factor $Q$ of multiplicity $a$ take the following coordinates, including all intermediate powers.

~~~math
 \begin{array}{c|c|c}
   \text{coordinate} & \text{label of }A & \text{weight}\\ \hline
   (\ell,Q,j),\ 1\le j\le a & A\bmod Q^j\text{ over }\mathbb F_\ell
                                  & (\deg Q)\ln\ell
 \end{array}
~~~

The weight at $\ell$ is $d\ln\ell$. At each coordinate select a list of at most two labels, with no compatibility required between lists.

**Theorem.** A uniform lower bound $U\ge c>0$ for all eligible inputs at all sufficiently large $D$ is equivalent to the following assertion.

> There exists a constant $B>0$ such that for every sufficiently large $D$ and every eligible input one can choose lists and eight words with pairwise distinct sums. Each of the eight words has its label in the chosen list on at least half the total weight of coordinates.

The lists are shared by all eight words. The sets of matching coordinates may differ. At any input witnessing the eight sums,

~~~math
             U\ge \min\left\{\frac{1}{14B},\ln(4/3)\right\}-o(1).
                                                                         \tag{1}
~~~

By the [two-count comparison (3)](two-subset-counts-after-arbitrary-deletions-and-a-tauberian-bound.md#finite-tests) the uniform lower bound is equivalent to uniform exponential growth. The theorem does not prove existence of the eight sums.

## Transfer and simultaneous agreements

Write $\beta$ for a root of $P$ and $H=\ln M(P)$. The [degree cutoff and lower estimate](two-subset-counts-after-arbitrary-deletions-and-a-tauberian-bound.md#the-lower-estimate-and-the-degree-cutoff) give

~~~math
 \beta\text{ a nontorsion unit},\quad d\le D,\quad H\le\tfrac12\ln w,
 \qquad U\ge\min\{H,\ln(4/3)\}-O(\ln D/q).                            \tag{2}
~~~

For the last estimate use $`\min\{H,\ln(4/3)\}`$ in place of the degree minimum in that proof. The minimum length of a nonzero relation vector is still at least the exponential of $q$ times this quantity divided by $\sqrt{2D}$, since the relation polynomial is divisible by the minimal polynomial of $\beta^q$, of log measure $qH$.

Every signed polynomial $V$ of width at most $t+w$ satisfies $V(x)=0$ if and only if $V(\beta)=0$. Indeed a nonzero value at $\beta$ has log absolute norm at most

~~~math
            d\ln(t+w)+(t+w)H=O_B(D\ln^2 D)<\ln p .
~~~

Vanishing only at $x$ would force divisibility by $p$. The reverse implication is reduction. The choice of $P$ is also unique. If another possible factor $P'$ differed from $P$, then $P'(\beta)$ would have nonzero norm divisible by $p$. Its log absolute norm is bounded by $`d\ln\|P'\|_1+wH=O(w^2)`$ since $`\|P'\|_1\le 2^w\sqrt w`$ by the root expansion and the early collision. This is again less than $\ln p$.

Consequently equal sums give identical labels everywhere. For different sums take the signed difference $V$. Its agreement weight at $\ell$ is

~~~math
       b_\ell\ln\ell,\qquad
       b_\ell=\deg\gcd(\overline P,\overline V)\quad\text{over }\mathbb F_\ell .
~~~

Indeed every factor $Q$ contributes once for each common power. The integer matrix of multiplication by $V(\beta)$ in the power basis has determinant equal to its norm and nullity $b_\ell$ modulo $\ell$. The latter follows by dividing $\overline P$ by the gcd to describe the kernel. Smith normal form gives divisibility by $\ell^{b_\ell}$ simultaneously at all primes.

For the rest of the proof of the agreement bound suppose $H\le1$. The [Poisson norm estimate (4)](the-first-extra-binary-collision-after-reducing-the-powered-relation-modulo-its-stride.md#a-norm-bound-for-signed-words), with $s$ the number of nonzero coefficients of $V$, gives

~~~math
 \begin{aligned}
   \sum_\ell b_\ell\ln\ell
        &\le\ln|\mathrm{Norm}\,V(\beta)|
        \\ &\le(t-1)H+\frac d2\ln\left(C_0s(1+t\ln(2t)/d)\right)
        \\ &\le d\ln D\left(BH+\frac12+
                    O_B\left(\frac{\ln\ln D}{\ln D}\right)\right).
 \end{aligned}                                                         \tag{3}
~~~

Here $t\ge d$ eventually, $s\le t$, and $C_0$ is absolute. For any fixed $C>0$ the total weight through $C\ln D$ is $d(C+o(1))\ln D$ by the prime number theorem. Thus the fraction of agreement between any two distinct sums is at most

~~~math
                  \delta=\frac{BH+1/2}{C}+o_{B,C}(1).                \tag{4}
~~~

This also proves recovery after arbitrary erasures leaving weight greater than the right side of (3).

## Arbitrary lists and the converse

Normalize the weights to sum to one, and sample a coordinate accordingly. Suppose $M\ge2$ words with distinct sums match lists of size at most $J$ on mean weight at least $\lambda$ across the words. At the sampled coordinate let $k_i$ be the number matching the $i$-th entry, padding with zeros, and $k=\sum_i k_i$. Use distinct entries in each list. The number of ordered pairs of different words agreeing at this coordinate is at least

~~~math
                \sum_i k_i(k_i-1)\ge k^2/J-k .
~~~

Taking expectations and using convexity, if $M\lambda\ge J$ then

~~~math
   M(M-1)\delta\ge (M\lambda)^2/J-M\lambda,
         \qquad M(\lambda^2/J-\delta)\le\lambda-\delta .              \tag{5}
~~~

Indeed the quadratic is increasing from $J$ onwards. For $M=8$, $J=2$, $\lambda=1/2$, the required agreement fraction is at least $4/56=1/14$. With $C=8$, (4) forces $BH\ge8/14-1/2-o(1)=1/14-o(1)$. This proves (1) by (2), including the case $H>1$ directly from (2). The same proof works with only the **mean** match requirement.

Integrality also gives $k_i(k_i-1)\ge 2(k_i-1)$, so that $M(M-1)\delta\ge 2(M\lambda-J)$. Keeping $J=2$ and $\lambda=1/2$, **seven sums** give the same $1/14$ agreement bound, and **six sums** give $1/15$, still sufficient at $C=8$. With $C=12$ even **five sums** suffice, giving agreement at least $1/20$ and hence $BH\ge1/10-o(1)$ when $H\le1$. Five is the fewest possible for a nontrivial test with the mean match requirement. For four sums one can always list the first two labels at every coordinate and thereby meet the mean.

Conversely a positive uniform bound on $U$ implies a positive infimum $h$ of the log measures of nontorsion units by the upper estimate of the two-count comparison. The [ordinary binary lower bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) and transfer give at least $\exp(at)$ distinct sums, where $a=\min(h,(\ln2)/68)>0$. The number of possible simultaneous labels is at most

~~~math
               \prod_{\ell\le 8\ln D}\ell^d
                        =\exp((8+o(1))d\ln D).
~~~

For this upper bound a single remainder modulo $\overline P$ at each prime determines all the local labels. Choose $aB>8$. A common fiber then has at least eight distinct sums for large $D$, and even singleton lists give full agreement. The same argument works for every fixed $C$ with $aB>C$ and any fixed number of sums.

## Arbitrary moduli, including powers of two

Instead of the product of small primes, take any integer $m$ with $\ln m=(C+o(1))\ln D$. In particular one can use $m=2^{\lceil C\log_2 D\rceil}$. For every $\ell^e$ exactly dividing $m$, repeat the coordinates at $\ell$ in layers $h=1,\ldots,e$ with the original weights. In layer $h$, label a word by its image in

~~~math
           \mathbb Z[T]/(P,\ell^h,\ell^{h-1}\widetilde Q^{\,j}),
~~~

where $\widetilde Q$ is any integral lift of $Q$. At $h=1$ this gives the original label. The total weight is $d\ln m$, and a single remainder in $(\mathbb Z/m\mathbb Z)[T]/(P)$ determines all the labels.

To bound agreement, let $v$ be the largest integer such that $V(\beta)\in\ell^v\mathbb Z[\beta]$ for a difference of distinct sums. All coordinates through layer $\min(v,e)$ agree. Layers above $v+1$ have no agreement since agreement at layer $h$ requires divisibility by $\ell^{h-1}$ in the order. If $v<e$, write $V(\beta)=\ell^v W(\beta)$ with $W$ integral. At layer $v+1$ one may cancel $\ell^v$ in the order. Agreement then means divisibility of $\overline W$ by $Q^j$ modulo $\overline P$, since $Q^j$ divides $\overline P$. The total weight at this prime is thus at most

~~~math
         (dv+\deg\gcd(\overline P,\overline W))\ln\ell
                   \le v_\ell(\mathrm{Norm}\,V(\beta))\ln\ell ,
~~~

when $v<e$, using Smith normal form for multiplication by $W(\beta)$. If $v\ge e$ the total is $de\ln\ell$, again at most the log contribution of this prime to the norm. Summing gives the same estimate (3) for the agreement weight. Thus the list tests, including the converse by counting at most $m^d$ joint labels, work at these moduli as well.

## Arbitrary dependencies at each prime

For the same $t$ let $V_1,\ldots,V_r$ be signed words independent modulo $P$ over $\mathbb Q$, so $1\le r\le d$. Write $`s_j=\|V_j\|_2^2`$ for the number of nonzero coefficients. Put

~~~math
     c_\ell=r-\dim_{\mathbb F_\ell}
               \langle \overline V_1,\ldots,\overline V_r\rangle
                 \quad\text{in }\mathbb F_\ell[T]/(\overline P).
~~~

The kernel may be a different subspace at every prime. We have

~~~math
 \boxed{\displaystyle
     \frac1r\sum_\ell c_\ell\ln\ell
          \le \frac{(t-1)H}{d}+\frac12\ln r+
                        \frac1r\sum_{j=1}^r\ln s_j .}                 \tag{6}
~~~

If $H\le1$, the final term can also be replaced by

~~~math
           \frac1{2r}\sum_{j=1}^r\ln s_j+
                       \frac12\ln(C_0(1+t\ln(2t)/d)).                 \tag{7}
~~~

In particular, along any sequence with $U\to0$, for every family with $r=D^{o(1)}$ and $\max_j s_j=D^{o(1)}$, one has

~~~math
             \sum_{\ell\le C\ln D}c_\ell\ln\ell=o(r\ln D)
~~~

for every fixed $C>0$. For each family, only a vanishing fraction of these primes can lose a fixed fraction of rank, by the prime number theorem. The estimate is uniform in the family. The exceptional primes may depend on the family.

To prove (6), form the integral $d$ by $r$ matrix $A$ of the remainders of the $V_j$ modulo $P$. Let $g$ be the positive gcd of the maximal minors. If $u_1,\ldots,u_r$ are the Smith invariant factors, then

~~~math
   g=\prod_j u_j,\qquad
   \prod_\ell\ell^{c_\ell}\mid g,\qquad
   |\ker(A\bmod m)|=\prod_j\gcd(m,u_j)\mid g
~~~

for any positive integer $m$, taking the kernel on $(\mathbb Z/m\mathbb Z)^r$. We prove (6) and (7) even with $\ln g$ replacing $\sum_\ell c_\ell\ln\ell$. Thus the same upper bound controls the log number of dependencies at any composite modulus.

Let $\alpha_i$ be the conjugates of $\beta$. Multiplication on the left by their Vandermonde matrix gives $(V_j(\alpha_i))$. Choose any $r$ rows $I$ with nonzero determinant $Z$. By Cauchy–Binet, $Z/g$ is an algebraic integer in the splitting field. Hence the mean of $\ln|\sigma Z|$ over its Galois group is at least $\ln g$.

Divide column $j$ by $s_j$ for the archimedean estimate. Row $i$ has length at most $`\sqrt r\, b_i^{t-1}`$, where $b_i=\max(1,|\alpha_i|)$. Apply Hadamard at every embedding. By transitivity the mean contribution of $\ln b_i$ from each chosen row is $H/d$. Restoring the column factors gives (6).

For (7) divide instead by $\sqrt{s_j}$ and use the vector of polynomials $`W=(V_j/\sqrt{s_j})_j`$. Here are the details of the vector version of the same Poisson estimate. Set $z_i=\alpha_i/b_i^2$, $R=e^{1/t}$ and $`W^*(T)=T^{t-1}W(1/T)`$. The mean $v$ of the Poisson kernels at $z_i/R$ is a probability density for normalized angular measure $\mu$ and satisfies $`\int v^2\,d\mu\ll1+t\ln(2t)/d`$ by the discriminant estimate in the linked proof. Put

~~~math
        \psi(u)=\|W(Re^{iu})\|_2^2+\|W^*(Re^{iu})\|_2^2 .
~~~

By Parseval $`\int\psi\,d\mu\le2e^2r`$. The logarithm of a sum of squared moduli of holomorphic polynomials is subharmonic. Apply the Poisson inequality to the combined vector $`(W,W^*)`$ at $z_i$. The $W$ terms suffice in the disk, and the $`W^*`$ terms handle exterior conjugates after dividing by $b_i^{t-1}$ since the coefficients are real. Thus

~~~math
 \begin{aligned}
  \frac1d\sum_i\ln\frac{\|W(\alpha_i)\|_2^2}{b_i^{2(t-1)}}
    &\le\int v\ln\psi\,d\mu
    \\ &\le\ln\int\psi\,d\mu+\ln\int v^2\,d\mu .
 \end{aligned}
~~~

The last inequality is Jensen applied to $\psi/v$ and $v$ under $`v\,d\mu`$. This bounds the mean log row length in Hadamard's inequality and proves (7), enlarging $C_0$ if necessary.

For example, another equivalent test is that for some fixed $B>0$, at every sufficiently large eligible input there exist **$`d`$** independent signed words of width $t$ with

~~~math
             \sum_{\ell\le8\ln D} c_\ell\ln\ell\ge 2d\ln D .           \tag{8}
~~~

Indeed (6) with (7) bounds the left side by $(BH+1+o(1))d\ln D$ for $H\le1$, so (8) gives a positive bound in (2). Conversely under a positive gap use the common fiber argument at width $\lceil B_0d\ln D\rceil$ with $aB_0>8$. A difference $V$ between two distinct sums in that fiber vanishes modulo $\overline P$ at every tested prime. The words $T^i V$ for $0\le i<d$ are independent modulo $P$ since $V(\beta)\ne0$ and $\mathbb Q[T]/(P)$ is a field. They fit for $B=B_0+1$ and give full deficiency at all these primes. For sufficiency (8) requires no common factor in the words and no common choice of a dependency.
