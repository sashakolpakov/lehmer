# A single alphabet for every disjoint placement up to the field size

How many letters can we keep from an ordinary block of subset sums if we require **exact decoding** after adding many shifted copies? The same letters have to work at every position, for every allowed placement. Even the labels used to separate the letters can be chosen once, with increasing precision as the spacing decreases.

## A finite quantity

Use an $n$-bit prime $p$ and a multiplier $y$ of order at least $n$. Write

~~~math
 \begin{gathered}
 B_m=\left\{\sum_{i=0}^{m-1}b_i y^i:b_i\in\{0,1\}\right\},
 \quad B=B_n,\quad S=\ln|B|,\quad Q=2S-\ln|B_{2n}|,\quad
 \rho=S/n,
 \\ R=\lfloor\ln(p)/\rho\rfloor.
 \end{gathered}
~~~

Thus $R$ is the largest integer with $|B|^R\le p^n$. For a positive integer $g$ allow every list of integer starts

~~~math
      0=t_1<\cdots\lt t_k,\qquad t_{i+1}-t_i\ge g,\qquad t_k+g\le R.       \tag{1}
~~~

The final condition applies even to a single letter. For each list the observation in the field is

~~~math
                         \sum_{i=1}^k y^{t_i}x_i,\qquad x_i\in B .
~~~

The receiver knows the list. Define $D(g)$ as the largest size of a subset $D\subseteq B$ on which every such observation is injective on $D^k$. Define $L(g)$ as the fewest colors of $B$ that make every observation injective on **every** product of color classes. The colors in a product may be different. Equivalently, the observation together with the ordered colors must determine all the letters. Both definitions use one choice for all lists. In particular,

~~~math
                     0\le S-\ln D(g)\le\ln L(g).                       \tag{2}
~~~

## The transition in the spacing

Suppose uniform exponential growth fails. Work along the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) with $n=2^j$ and $\rho\to0$. Let $H$ be the log measure of the unit lifting $y$ and put $T=\ln(1/\rho)$ and $\Delta=Q\rho^{1/15}$.

**Theorem.** Uniformly for all integers $n-Q/\rho\le g\le 2n$,

~~~math
 \boxed{\displaystyle
    (S-gH)_+-O(Q\rho)
       \le S-\ln D(g)\le\ln L(g)\le (S-gH)_++O(\Delta).}              \tag{3}
~~~

One map $B\to[0,1)$ gives all the upper bounds by keeping an initial string of binary digits, of length depending only on $g$. In particular the partitions can be nested. For disjoint blocks at spacing $n$,

~~~math
       \ln D(n)=nH+O(\Delta)=S-Q+O(Q/T),\qquad
       \ln L(n)=Q+O(Q/T).                                             \tag{4}
~~~

For $k=\lfloor\ln p/S\rfloor$ one can therefore use one alphabet giving exactly $D(n)^k=p^{1-o(1)}$ different outputs on consecutive blocks. The alphabet works also for every shorter list with arbitrary additional spaces as in (1). The exponent statement allows the ratio $D(n)^k/p$ to be small.

The proof counts the rational rank of a **difference tuple**. Estimating the largest multiplicity for each individual list would by itself leave open the existence of such a common alphabet.

## Bounds for a word before reduction

Use the [lifting unit](all-short-strides-at-one-near-minimum-in-the-original-prime.md#removing-the-collisions) $\beta$, with minimal polynomial $P$, field $K$, degree $d$, order $O=\mathbb Z[\beta]$ and ideal $\mathfrak p$ of index $p$ given by $\beta\mapsto y$. Write $E(b)$ for the log covolume of $b$ fitting shifts of $P$ minus $bH$. We need the [near-minimum estimates and embedding bound](a-fixed-ratio-of-six-fifths-at-two-subset-sum-crossings.md#locating-the-scale-before-counting) and the [ordinary case of (6)–(7)](each-additional-derivative-costs-more-than-the-previous-one.md#extracting-the-curvature),

~~~math
 \begin{gathered}
 H\sim\rho,\quad S-nH=Q+O(Q/T),\quad E(n)\ll Q,\qquad
 \rho\gg(\ln j/j)^3,
 \\ S/(j(\ln j)^2)\ll Q\ll S/j,\qquad
 Q\ll d\ln n,\qquad d\ll Q\rho^{1/3}/T .
 \end{gathered}                                                       \tag{5}
~~~

In particular $n/d$ and $R/n$ are bounded by fixed powers of $j$, and $d$ exceeds every fixed power of $j$. We have $R H\le\ln p$ eventually since $H<\rho$. The [norm test](each-additional-derivative-costs-more-than-the-previous-one.md#identifying-all-the-collisions) identifies the individual letters with their values in $O$, including all signed differences. We impose the actual congruence modulo $\mathfrak p$ on the longer sum.

Use the [Lewis metrics](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) at widths $n$ and $n+d$ for $M,N$. In $M$, every signed difference of letters has norm at most $\sqrt d$. Multiplication by $\beta^i$ is a contraction from $M$ to $N$ for $0\le i<d$. Moreover

~~~math
                          a=-\ln\det_N O\le S+O(\Delta).               \tag{6}
~~~

Indeed the same metric calculation bounds $a$ by the log volume of the cube image at width $n+d$ in the power basis. Use the [volume estimate (4)](each-additional-derivative-costs-more-than-the-previous-one.md#an-error-smaller-than-one-second-difference) and the fact that $d$ more bits add at most $d\ln2$ to the log count.

## Counting rational patterns

We give the argument also for any alphabet of signed words of width at most $n$ with coefficients bounded by an absolute constant, using metrics satisfying the same contraction and norm hypotheses up to a fixed constant in the radius. In this paragraph and the next, $k$ can be as large as any fixed power of $j$ and the exponents may range up to $R$ or up to $\ln p/H$.

For a nonzero tuple $z=(z_i)$ of differences in $O^k$, let $r$ be the dimension over $\mathbb Q$ of the span of its entries in $K$. Choose $r$ independent entries as pivots. The pivot indices and all the rational coefficients expressing the remaining entries in them determine an $r$-dimensional rational subspace of $\mathbb Q^k$. Its extension to $K$ contains $z$. We claim there are at most $\exp(j^{O(1)})$ such patterns, even counting all possible exponent lists.

In the matrix of the $d$ embeddings applied to the pivot entries, choose $r$ independent rows. These exist because the embeddings give an isomorphism after extension of scalars to $\mathbb C$. By Cramer's rule every rational coefficient $u/v$ in lowest terms, $v>0$, is a ratio $A/B'$ of minors of size $r$ using these rows. Both minors are algebraic integers in the normal closure. By Bézout, $B'/v$ is a nonzero algebraic integer and $A=u(B'/v)$. Thus

~~~math
 \ln\max(|u|,v)\le
 \mathop{\mathrm{avg}}_{\gamma}\ln\max(|\gamma A|,|\gamma B'|)
 \le r\left(\ln(C n\sqrt r)+\frac{nH}{d}\right).                     \tag{7}
~~~

The average is over the Galois group. For the second inequality each row at embedding $\sigma$ has length at most $Cn\sqrt r\max(1,|\sigma\beta|^n)$, and each row visits all embeddings equally often. This proves the claim by (5), since the number of coefficients is at most $k^2$ and the lists contribute at most $(1+\ln p/H)^k$. The bound includes tuples at every possible rank.

## A count per independent entry

Fix a list and a pattern of rank $r$. Restrict the congruence lattice

~~~math
             \Gamma=\{z\in O^k:\sum_i\beta^{t_i}z_i\in\mathfrak p\}
~~~

to the extension of the pattern. Suppose all consecutive gaps times $H$ and the last quantity $\ln p-t_kH$ are at least $q$. Apply the [exterior power estimate (7)](an-exterior-power-bound-at-independent-cuts-of-a-subset-sum.md#passing-to-every-sublattice-in-just-one-degree) to the restriction. The invariant span used in that proof has dimension at most $r$ over $K$. Thus for $s=\frac12\ln(k/r)$ the largest value of $s$ times integer rank minus log covolume over sublattices in $M$ is at most

~~~math
 \max_{0\le m\le r}
       \left(m(a+ds-q)+\frac{dm}2\ln(k/m)\right)
           \le r(a-q)_++O(rd\ln(ek/r)).
~~~

Take the term for zero to be zero and use monotonicity of $m\ln(ek/m)$ through $k$. Scale lengths by $e^{-s}$, turning the ball of radius $C\sqrt{kd}$ into one of radius $C\sqrt{rd}$ in dimension $rd$. The [ball bound (2)](linear-equations-on-several-binary-words.md#counting-in-balls) in this metric gives the following log upper bound for the number of difference tuples,

~~~math
                 r(a-q)_++O(rd\ln(ek/r))+j^{O(1)}.                    \tag{8}
~~~

The last term pays for **all** patterns and lists when the same bounds apply. No assumption of independence between positions was made.

## One random character

For (1) we may take $q=gH$, since $RH\le\ln p$. Also $k\le 2R/n\ll 1/\rho$, so $d\ln(ek)=O(dT)=o(\Delta)$. By (6) and (8) the total number of rank $r$ nonzero difference tuples giving collisions, over all lists for this $g$, is at most

~~~math
                     \exp\{r((S-gH)_++C_0\Delta)\}.                  \tag{9}
~~~

Choose an additive character $\chi:O\to\mathbb R/\mathbb Z$ by assigning independent uniform circle values to an integral basis of $O$. On any $r$ rationally independent elements its values are jointly uniform. Indeed the corresponding integer matrix has full row rank, so its real map is onto, and the induced torus map sends Haar measure to Haar measure.

Let $L_g$ be the least power of two at least $`\exp((S-gH)_++(C_0+2)\Delta)`$. Color a letter by the interval of length $1/L_g$ containing its character value, using half-open intervals starting at zero. A missed collision requires all differences to have circle distance at most $1/L_g$ from zero. Its probability is at most $(2/L_g)^r$ by using the pivots. The union bound over $g$ and $r$ costs at most

~~~math
                       2n\sum_{r\ge1}(2e^{-2\Delta})^r=o(1).
~~~

Thus a single character works with all these nested partitions. This proves the upper bound of (3).

## The converse from a single placement

Take $k=\lfloor R/g\rfloor\asymp1/\rho$ and starts $0,g,\ldots,(k-1)g$. Every output is the reduction of a native word of width $m=(k-1)g+n$ with coefficients at most two since $g\ge n/2$. The log number of these words evaluated at $\beta$ is at most

~~~math
                              mH+O(Q).                                \tag{10}
~~~

To verify this, add unit cells in the power basis. The first $d$ columns give the identity, so the cells fit in a translate of three times the cube image at width $m$, at cost $O(d)$ in log volume. The log volume before dilation is $(m-d)H+E(m-d)$ plus the log volume of the orthogonal projection of the cube. The [angular width estimate (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E(m-d)\ll Q$ by (5), since $\ln(m/n)=O(T)$ and $\ln(n/d)\gg T$. By the [projection bound (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width), the projection term is at most

~~~math
              U_n+(d/2)\ln(m/n)+O(d(1+H+\ln(1+Q/d)))\ll Q,
~~~

where $U_n$ is the radial term bounded in the [calculation of (7)](each-additional-derivative-costs-more-than-the-previous-one.md#extracting-the-curvature). This proves (10).

In the stated range $`(n-g)_+ H\le Q`$. Hence $k\ln D(g)\le kgH+O(Q)$ by injectivity for just this list. Divide by $k$ and also use $\ln D(g)\le S$ to finish (3). The same proof for $n/2\le g<n-Q/\rho$ gives the upper bound on $\ln L(g)$ unchanged and the lower bound with error $O(\rho(Q+(n-g)H))$.

## Abel and Tauberian forms using only finite data

Put $h=\rho/Q$ and take either $f(t)=\ln L(n+t)/Q$ or $f(t)=(S-\ln D(n+t))/Q$ for integer $t\ge0$. Both are nonnegative and nonincreasing because increasing the spacing removes constraints. Both vanish for $n+t>R/2$, when at most one letter is allowed. Uniformly for **all** $t\ge0$,

~~~math
            f(t)=(1-ht)_++O(1/T).                                    \tag{11}
~~~

Indeed $S-nH=Q+O(Q/T)$ and $H/\rho=1+O(1/j)$. Use (3) up to $t=\lceil 2/h\rceil=o(n)$, then monotonicity. In particular, for fixed $s>0$ we get the Abel limit

~~~math
 \boxed{\displaystyle
  (1-e^{-sh})\sum_{t\ge0} e^{-sht}f(t)
          \ \longrightarrow\ 1-\frac{1-e^{-s}}s .}                    \tag{12}
~~~

The left side is a finite sum. It integrates the step function $f(\lfloor x/h\rfloor)$ exactly against $s e^{-sx}$ on the positive half-line. The right side integrates $`(1-x)_+`$ against that same density. At $s=1$ the required number is $1/e$.

There is a converse that needs no algebraic lift. Suppose $h\to0$, $f$ is nonnegative and nonincreasing, and (12) holds for all positive **integer** $s$. Put a measure on $[0,1]$ with density $f(\lfloor-\ln u/h\rfloor)$ against $du$. At $s=m+1$ the Abel average divided by $s$ gives its $m$-th moment. Thus the masses stay bounded and polynomial approximation gives weak convergence to the measure with density $`(1+\ln u)_+`$. Since the densities are nondecreasing in $u$, averages on two adjacent short intervals bound their values at the common endpoint. Taking limits and shrinking the intervals gives convergence at every $0<u<1$. Monotonicity and continuity of the limit give uniform convergence of $f(\lfloor x/h\rfloor)$ to $`(1-x)_+`$ for $x$ on compact subintervals of $(0,\infty)$. The tail follows by monotonicity past $x=2$. Convergence at zero needs an endpoint bound such as $f(0)\le1+o(1)$, which (3) supplies here. One Abel value alone does not imply this converse.

## A sufficient collision statement

All quantities in this test are defined in the field. For $n=2^j$ let $`S_*`$ be the minimum of $S$ over the eligible pairs. Use pairs with

~~~math
     0\le S-S_*\le Q/10,\qquad
        \frac{S}{j(\ln j)^3}\le Q\le\frac{S\ln j}{j},\qquad
                         S\le\eta n .
~~~

It would suffice to find $\eta,\epsilon>0$ such that for every sufficiently large $j$ and every such pair, **every** $D\subseteq B$ with

~~~math
                          \ln|D|\ge S-(1+\epsilon)Q
~~~

admits two distinct tuples in $D^k$ with equal observations for some one list (1) at $g=n$. Indeed the [selection](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) would meet the hypotheses under failure, whereas (4) supplies an alphabet avoiding all these collisions. The quantifier over $D$ matters. A single collision on the full block is already forced by $Q>0$.

Alternatively a fixed separation from $1/e$ in just one of the two finite averages (12) at $s=1$ on the same pairs would suffice. Neither exclusion has been proved.
