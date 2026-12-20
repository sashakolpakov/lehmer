# The first covering integer at a prescribed root

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ of order $r\ge n$. Write

~~~math
 \begin{aligned}
     S&=\left\{\sum_{i=0}^{n-1}b_i x^i:b_i\in\{0,1\}\right\},
      &s&=|S|, &T&=\frac{\ln p}{\ln s},
     \\ N_t(y,z)&=\#\left\{a\in S^t:\sum_{j=0}^{t-1}y^j a_j=z\right\}.
 \end{aligned}
~~~

Each distinct element of $S$ is counted once. Fix an integer $q\ge2$. When $\gcd(q,r)=1$, prescribe the scalar

~~~math
                    y=x^{q^{-1}\bmod r}.
~~~

This is the unique $`q`$th root of $x$ in $\langle x\rangle$. With this choice, $q$ slots give precisely the binary sums of the first $qn$ powers of $y$, by interlacing the slots.

The [coverage theorem for almost every scalar](exact-coverage-just-above-the-counting-limit-for-geometric-dilates.md#the-transition) does not decide the behavior at this particular power of $x$. Here we give a case where the two sides of the transition are **consecutive integers**, and the first covering integer is $q=\lceil T\rceil$. In particular a positive gap would follow from excluding this configuration at just one fixed $q\ge209$.

## A test at one prescribed scalar

Let $h$ be the infimum of positive log Mahler measures of algebraic units. For every fixed $q\ge209$, suppose

~~~math
                        h<\frac{\ln2}{q^2(q-1)}.                      \tag{1}
~~~

Then there are constants $c,C,\theta>0$ such that at every sufficiently large bit length, a proportion at least $\theta$ of its primes admit an $x$ of order $r>p^{1/3}$ coprime to $q$ with $q-1<T<q$ and

~~~math
    \boxed{\begin{aligned}
          N_{q-1}(y,z)&\le 1 &&\text{for every }z,
          \\ c\,\frac{s^t}{p}\le N_t(y,z)&\le C\,\frac{s^t}{p}
                            &&\text{for every }z\text{ and every }t\ge q .
    \end{aligned}}                                                     \tag{2}
~~~

There is no choice of $y$ left after specifying $p,x,q$. Condition (2) gives the maximum possible number $q-1$ of [independent geometric slots](a-bounded-ratio-of-three-counts-of-ordered-dilates.md#three-integer-counts) and covers the whole field on adding the very next slot. At $q-1$ slots even the total number of tuples is smaller than $p$.

For example, take just the requirements on $r,T$, injectivity at $q-1$ and coverage at $q$, dropping the bounds on multiplicities. If for one $q\ge209$ the proportion of primes admitting such an input has lower limit zero over bit lengths, then $h\ge (\ln2)/(q^2(q-1))$. Conversely if $h>0$, the [all-prime lower bound (1)](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md) bounds $T$ absolutely at every eligible input. This rules out the configuration at all sufficiently large fixed $q$. Whether it can be ruled out at any one such $q$ is open.

## A fixed unit and all its reductions

The argument for coverage is pointwise. Fix a nontorsion algebraic unit $\beta$, let $E=\mathbb Q(\beta)$, and suppose

~~~math
 \begin{gathered}
      H=\ln M(\beta)\le 1/300,\qquad
      (q-1)H<\ln2\lt qH,
      \\ \mathbb Q(\beta^3)=E,\qquad
                 X^q-\beta\text{ is irreducible over }E .
 \end{gathered}                                                        \tag{3}
~~~

Choose $\gamma^q=\beta$. For all sufficiently large $n$, every reduction $\beta\mapsto x\in\mathbb F_p$ at an $n$-bit prime, and **every** root $y^q=x$ in the prime field, we prove $q-1<T<q$ and the second line of (2). The first line holds for all these choices outside $O_{\beta,q}(2^{(1-\epsilon)n})$ rational primes at that bit length for some $\epsilon>0$. The constants and starting widths in this argument can depend on the fixed unit and $q$.

By a reduction we mean a ring map $\mathbb Z[\beta]\to\mathbb F_p$ preserving one. By (3) it extends to $\mathbb Z[\gamma]$ by sending $\gamma$ to any such $y$. Indeed monic division by $X^q-\beta$ gives a unique expression on the basis $1,\gamma,\ldots,\gamma^{q-1}$ over $\mathbb Z[\beta]$. If a nonzero algebraic integer of this order maps to zero, its absolute norm in $\mathbb Q(\gamma)$ is divisible by $p$. Apply the map to the characteristic polynomial identity for multiplication by the element. The same fact applies in $E$ for elements of $\mathbb Z[\beta]$.

### Counting in the embedding boxes

For a fixed nontorsion unit $\alpha$, let $H_\alpha=\ln M(\alpha)$, let $b_\alpha$ count the conjugates on the unit circle with both members of each complex pair, and write $B_L(\alpha)$ for the set of distinct algebraic binary sums of length $L$. For $0<H_\alpha\le1/100$,

~~~math
                |B_L(\alpha)|\asymp_\alpha
                         L^{b_\alpha} e^{LH_\alpha}.                  \tag{4}
~~~

Indeed at each embedding $\sigma$ these sums, and their differences, have absolute value at most a fixed multiple of

~~~math
      R_\sigma(L)=
       \begin{cases}
            |\sigma\alpha|^L & |\sigma\alpha|>1,
            \\ L & |\sigma\alpha|=1,
            \\ 1 & |\sigma\alpha|<1 .
       \end{cases}
~~~

The product of these radii is the expression in (4). Work in real coordinates, one real coordinate at a real place and two at each complex pair. Subdivide into cubes of side $1/3$. Two distinct algebraic integers cannot lie in one such cube, since the absolute norm of the difference would be below one. This gives the upper bound also for the difference set.

If $b_\alpha=0$ the [binary expansion bound (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) gives the lower bound, since $1/100<\frac12\ln(49/48)$. If $b_\alpha>0$, use the [one-sided bounded approximation at (2)](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md#a-bounded-approximation-at-all-embeddings) with last exponent $L-1$, ignoring the count coordinate. That approximation holds for $H_\alpha\le1/100$ before the further steps for exact representation. In the expanding and unit-circle coordinates the sums come within bounded distance of every point of a translated box with radii at least $c_\alpha R_\sigma(L)$. The volume of this box is $\gg_\alpha L^{b_\alpha}e^{LH_\alpha}$, and the bounded neighborhood of each reading has bounded volume. This proves (4).

For $\alpha=\beta$ put $b=b_\beta$. The difference of two distinct elements of $B_n(\beta)$ has nonzero absolute norm at most $C_\beta n^b e^{nH}<p$ for large $n$. Thus reduction is injective on this set. Also $x$ has order at least $n$ because $1,\beta,\ldots,\beta^{n-1}$ are distinct members. We have

~~~math
                  s\asymp_\beta n^b e^{nH},\qquad
                T\longrightarrow\frac{\ln2}H\in(q-1,q).               \tag{5}
~~~

### How many values one residue can contain

For $\alpha=\beta$ or $\beta^3$ let

~~~math
   \mathcal B_L(\alpha)=
        \left\{\sum_{j=0}^{q-1}\gamma^j a_j:a_j\in B_L(\alpha)\right\},
                 \qquad V_L(\alpha)=L^{qb}e^{qLH_\alpha}.
~~~

We have $H_{\beta^3}=3H$ and $b_{\beta^3}=b$ by (3). Both units satisfy (4). By the basis property every tuple gives a distinct value, so $|\mathcal B_L(\alpha)|\asymp V_L(\alpha)$. At each embedding of $\mathbb Q(\gamma)$ extending $\sigma$ of $E$ the absolute values are at most $C_{\beta,q} R_\sigma(L)$ using the radii for $\alpha$. The product of these bounds over all embeddings is $O_{\beta,q}(V_L(\alpha))$ since each $\sigma$ has $q$ extensions.

At any of our reductions every residue therefore occurs at most

~~~math
                         C_{\beta,q}\max\{1,V_L(\alpha)/p\}           \tag{6}
~~~

times among these values. To see this let $d'=q[E:\mathbb Q]$ and $M=\lceil C\max(1,V_L(\alpha)/p)^{1/d'}\rceil$. In the real embedding coordinates divide each side of the bounding box into $M$ equal parts. Two distinct integers in the same cell have absolute norm of their difference at most $C' V_L(\alpha)/M^{d'}<p$ for sufficiently large fixed $C$, including the factor $\sqrt2$ at complex places. They cannot have the same reduction. The number of cells gives (6).

In particular $N_q(y,z)\ll s^q/p$ by (5) and (6) with $\alpha=\beta,L=n$, since $qH>\ln2$. For the lower bound we will use (6) on three disjoint sets of powers.

### Three independent shifts inside the slots

Choose an integer $h_0\ge1$, fixed independently of $n$ and to be specified. Set $L=\lfloor n/3\rfloor-h_0$. For each $c=0,1,2$ use the sites

~~~math
           c+3(l+i),\qquad 0\le i\lt L,\qquad 0\le l\lt h_0 ,
~~~

with one shift $l$ per color, common to its $q$ slots. These sites fit in the word and different colors are disjoint. Let $\rho$ be the probability on the field obtained by reducing a uniform member of $\mathcal B_L(\beta^3)$. For every fixed $h_0$,

~~~math
         \ln V_L(\beta^3)=qnH+O_{\beta,q,h_0}(\ln n)>\ln p
~~~

eventually. Thus (4) and (6) give $p\max_z\rho(z)\le C_1$ with $C_1$ depending only on $\beta,q$. In particular $C_1$ is independent of $h_0$ once $n$ is large enough.

Use $\widehat\rho(\xi)=\sum_z \rho(z)e^{2\pi\mathrm i\xi z/p}$. Let $\rho_c$ be the law of $x^{c+3l} Z$ for $Z$ of law $\rho$ and $l$ independent uniform in $[0,h_0)\cap\mathbb Z$. By Parseval,

~~~math
   \sum_{\xi}|\widehat\rho(\xi)|^2=p\sum_z\rho(z)^2\le C_1,\qquad
   \sum_{\xi}|\widehat\rho_c(\xi)|^2\le C_1 .
~~~

The second assertion also uses convexity. At any $\xi\ne0$ the $h_0$ points $x^{c+3l}\xi$ are distinct since $r\ge n>3h_0$. Hence Cauchy–Schwarz on this orbit gives $|\widehat\rho_c(\xi)|\le\sqrt{C_1/h_0}$. Take $h_0$ large enough that

~~~math
     \sum_{\xi\ne0}|\widehat\rho_0(\xi)\widehat\rho_1(\xi)
                                     \widehat\rho_2(\xi)|
                      \le C_1\sqrt{C_1/h_0}\le1/2 .                   \tag{7}
~~~

Here two factors use their squared sums, and the third the orbit bound. Fourier inversion gives $`(\rho_0*\rho_1*\rho_2)(z)\ge1/(2p)`$ at every $z$.

To count distinct input tuples, realize this convolution by sampling the shifts independently and, for each color, sampling a uniform tuple in $B_L(\beta^3)^q$. After reduction and multiplication by $x^{c+3l}$ add the three contributions separately in each slot to obtain a tuple $U\in S^q$. Indeed each algebraic reading has a binary representative, and the three shifted representatives fit on disjoint sites. Its total $\sum_j y^j U_j$ has the convolution law. Given all shifts and the samples for the last two colors, distinct samples of the first color give distinct tuples by the injectivity of reduction on $B_n(\beta)$, applied in each slot. Therefore

~~~math
       \max_u\Pr(U=u)\le |B_L(\beta^3)|^{-q}\ll_{\beta,q,h_0}s^{-q}.
~~~

For the comparison use (4) and (5) with $3L=n-O_{h_0}(1)$. The lower bound from (7) now gives $N_q(y,z)\gg s^q/p$ everywhere. Each further slot averages the normalized counts $N_t(y,z)/s^t$ over translations. Both bounds persist for all $t\ge q$.

### Injectivity one slot earlier

Use the [count of distinct values before excluding primes](../2026-12-19/the-longest-run-of-failed-zero-sums-on-a-power-orbit.md#counting-distinct-values-before-excluding-primes). At length $n$ consider all nonzero tuples

~~~math
        (a_0,\ldots,a_{q-2})\in
                          (B_n(\beta)-B_n(\beta))^{q-1}.
~~~

Each gives a nonzero algebraic integer $\sum_{j=0}^{q-2}\gamma^j a_j$ by (3). Its absolute norm is at most $C_{\beta,q}n^{qb}e^{qnH}$ by the same box bound as in (6), so only $O_{\beta,q}(1)$ different $n$-bit primes can divide the norm. Every failure of injectivity for any reduction and any $y^q=x$ gives such a divisor. By the difference bound in (4) the number of excluded primes is

~~~math
          O_{\beta,q}\left(n^{(q-1)b}e^{(q-1)nH}\right)
                         =O_{\beta,q}(2^{(1-\epsilon)n})
~~~

for some $\epsilon>0$ by the strict left inequality in (3). This finishes the fixed-unit assertion. In particular whenever $H\le1/300$, $\mathbb Q(\beta^3)=E$ and the radical polynomial is irreducible at $q=\lceil(\ln2)/H\rceil$, there is no ambiguity from an integral threshold. Indeed $M(\beta)$ is an algebraic unit, since it is a product of expanding conjugates up to sign. No positive integral power of it equals two.

## Forcing the desired integer

Fix $q\ge209$ satisfying (1). Take a degree bound for which the least positive log measure $H_0$ of a unit within the bound satisfies $H_0<(\ln2)/(q^2(q-1))$. The minimum is attained by finiteness at bounded degree and measure, from the coefficient bounds by elementary symmetric functions. Choose a minimizing unit $\beta_0$ of least degree at ties and put $E=\mathbb Q(\beta_0)$.

We recall the [two minimality arguments](../2026-12-19/one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#choosing-a-degree-below-the-bit-length). Every positive power $\beta_0^j$ generates $E$. Otherwise the relative norm of $\beta_0$ down to its power field is a unit of lower degree, nontorsion because the $`j`$th power of the norm is $\beta_0^{j[E:\mathbb Q(\beta_0^j)]}$. Its log measure is at most $H_0$ by grouping the embeddings, a contradiction. Also every $X^q-\beta_0$ is irreducible over $E$. A proper monic factor of positive degree $i<q$ would have root product $v\in E$ with $v^q=\beta_0^i$. This gives a nontorsion unit of degree at most $[E:\mathbb Q]$ and log measure at most $iH_0/q$, again impossible.

The open interval

~~~math
            \left(\frac{\ln2}{qH_0},\frac{\ln2}{(q-1)H_0}\right)
~~~

has length greater than $q$, so choose a positive integer $m$ in it congruent to one modulo $q$. Set $\beta=\beta_0^m$. Its log measure is $H=mH_0$ by equality of the power fields. Thus $(q-1)H<\ln2<qH$ and $H<(\ln2)/208<1/300$. Also $\mathbb Q(\beta^3)=E$. For $\gamma_0^q=\beta_0$, the element $\gamma=\gamma_0^m$ generates $E(\gamma_0)$ over $E$ since $\gamma=\gamma_0\beta_0^{(m-1)/q}$. This gives the last condition of (3).

Finally use the [fixed-unit reduction order argument](../2026-12-19/the-longest-run-of-failed-zero-sums-on-a-power-orbit.md#the-order-of-the-reduction-and-the-number-of-usable-indices) for $\beta$ and the primes through $q$. It gives a positive proportion of primes in every sufficiently large bit length with a degree-one reduction $x$ whose order is coprime to $q$. In detail the order theorem used there gives positive natural density among prime ideals of $E$, applied to the torsion-free subgroup generated by $\beta$. Subtracting prime-ideal counts at $2^n$ and $2^{n-1}$ gives $\gg_{\beta,q}2^n/n$ such ideals. The $O_\beta(2^{n/2})$ of higher residue degree can be dropped and at most $[E:\mathbb Q]$ ideals lie above any one rational prime. We may also drop primes with any reduction of order at most $2^{n/3}$, since they divide

~~~math
                 \prod_{1\le j\le 2^{n/3}}
                   |N_{E/\mathbb Q}(\beta^j-1)| ,
~~~

whose logarithm is $O_\beta(2^{2n/3})$ by the bound $[E:\mathbb Q]\ln2+jH$ for each log norm. The exceptional primes for injectivity are also negligible. At all the remaining primes use the prescribed $y=x^{q^{-1}\bmod r}$. This proves (2). The argument does not give (1) for an unbounded sequence of $q$ without assuming $h=0$, nor does it prove a positive lower bound for $h$.
