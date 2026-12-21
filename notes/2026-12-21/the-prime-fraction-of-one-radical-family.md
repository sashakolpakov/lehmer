# The prime fraction of one radical family

Use the [binary rank and count test (1)](abel-and-tauberian-limits-for-the-degrees-of-small-binary-partitions.md). Its length parameters are

~~~math
 D=dn,\qquad v=D^{A\lceil\sqrt D\rceil},\qquad m=v^2,\qquad
                         \rho=(\ln 2)/b .
~~~

Here $A,b$ are sufficiently large fixed integers. The prime is uniform among $m$-bit primes. Write $`q_D`$ for the fraction having a multiplier of order at least $m$ whose length-$`v`$ binary sums have cardinality at most $e^{\rho v}$ and whose binary relations span a rational space of codimension $D$.

Let $\lambda$ be any nontorsion algebraic unit of degree $d$ with minimal polynomial $P$ and log Mahler measure $`H<\rho`$. Set $K=\mathbb Q(\lambda)$ and put

~~~math
 w=|\mu(K)|,\qquad
 h_K=\min\{\ln M(\eta)>0:\eta\text{ a unit of }K\},\qquad
 B=wH/h_K,\qquad J=dB .
~~~

The minimum exists by finiteness in bounded degree and bounded measure. In particular, when $\lambda$ is a minimizer, $B=w$.

For a prime $p$ count the **distinct** values

~~~math
 R_p=\#\{y\in\mathbb F_p:P(y)=0,\quad
          y=x^n\text{ for some }x\in\mathbb F_p^\times
                    \text{ of order at least }m\}.
~~~

Let $`Q_\lambda(n)=\Pr(R_p>0)`$. The difference between this fraction and the mean of $`R_p`$ involves at most a factor $d$.

## Pointwise bounds

For each prime power $\ell^k$ with $k\ge1$ define

~~~math
 \psi(\ell^k)=\frac{\ell-2}{\ell-1}
             +\sum_{j=1}^{k-1}\ell^{-2j}
             +\frac{\ell^{1-2k}}{\ell-1},
 \qquad \Psi(n)=\prod_{\ell^k\parallel n}\psi(\ell^k).
~~~

Then $\Psi(n)\asymp\varphi(n)/n$ with absolute constants. For $D\to\infty$ and $d\le D^{1/5}$, uniformly in the unit and without any irreducibility assumption on $P(X^n)$, there is a number $`\Pi_\lambda(n)`$ satisfying

~~~math
 \boxed{\displaystyle
 \begin{gathered}
   \mathbb E_p R_p=\Pi_\lambda(n)+O(D^{-100}),\qquad
   \frac{\Psi(n)}{J^2}\le\Pi_\lambda(n)\le J\Psi(n),
   \\ \frac{\mathbb E_pR_p}{d}\le Q_\lambda(n)\le\mathbb E_pR_p .
 \end{gathered}}                                                       \tag{1}
~~~

The exponent $100$ can be replaced by any fixed constant. For fixed $\lambda$ we give an exact Euler product for $`\Pi_\lambda(n)`$ with a correction at finitely many primes. In particular

~~~math
                   Q_\lambda(n)\asymp_\lambda\frac{\varphi(n)}n
~~~

at **every** sufficiently large $n$.

If $P(X^n)$ is irreducible and $`d\le\frac12\log_2 D`$, every root counted in $`R_p`$ has a preimage passing the binary test for all sufficiently large $D$. Consequently

~~~math
                 q_D\ge Q_\lambda(n)
                    \ge \frac{\Psi(n)}{dJ^2}-O(D^{-100}).              \tag{2}
~~~

The degree restriction can be replaced by $d\le D^{1/5}$ and the explicit slack $H+D\ln(8v)/v\le\rho$. For $\lambda$ minimizing in $K$, irreducibility holds at every $n$ by the [relative norm argument (5)](abel-and-tauberian-limits-for-the-degrees-of-small-binary-partitions.md#propagation-with-the-same-threshold). In this case $w\le 2d^2$ since $\varphi(w)\le d$ and $\varphi(w)^2\ge w/2$, the latter by multiplication of prime-power factors. Thus even for moving minimizers in the range of (2) the lower bound is $\gg d^{-7}\varphi(n)/n$.

In particular, one fixed witness to a positive limit in the [degree test (2)](abel-and-tauberian-limits-for-the-degrees-of-small-binary-partitions.md#the-three-limits) gives a fixed $d$ with $`q_{dn}\gg_\lambda\varphi(n)/n`$ at all sufficiently large $n$, by taking a minimizing unit in the witness field. This includes $n$ divisible by every prime up to a growing bound.

## Affine action and a bounded index

Choose a root $\theta$ of $X^n-\lambda$ and a primitive $`n`$th root of unity $`\zeta_n`$. Over $K$, the Galois group of $`K(\zeta_n,\theta)`$ acts faithfully on the labels of $`\theta\zeta_n^j`$ by

~~~math
                         j\longmapsto a j+c
                  \quad(j\in\mathbb Z/n\mathbb Z).
~~~

Write $`G_n`$ for this image in the full affine group $`\mathcal G_n`$, whose multipliers form $`U_n=(\mathbb Z/n\mathbb Z)^\times`$. Its multiplier projection has index at most $d$ in $`U_n`$ by restriction to $`\mathbb Q(\zeta_n)`$.

Suppose the translations in $`G_n`$ have order $r$ as a subgroup. Then $r\mid n$ and $z=\theta^r$ lies in $`K(\zeta_n)`$, since the translations are precisely the kernel over that field. Write $s=n/r$, so $z^s=\lambda$. We claim

~~~math
                   s\le B,\qquad [\mathcal G_n:G_n]\le J .             \tag{3}
~~~

Indeed $`\mathop{\mathrm{Gal}}(K(\zeta_n)/K)`$ is abelian. Put $`\zeta_s=\zeta_n^r`$, and write $`\sigma z=\zeta_s^{t_\sigma}z`$ and $`\sigma\zeta_s=\zeta_s^{a_\sigma}`$. Commutativity gives

~~~math
           (a_\tau-1)t_\sigma=(a_\sigma-1)t_\tau\pmod s .
~~~

Let $`u=\gcd(s,\{a_\tau-1\}_\tau)`$. Thus $`\zeta_s^{s/u}`$ is fixed by the group, so $u\mid w$. A Bézout combination of the congruences gives $`u t_\sigma=(a_\sigma-1)C\bmod s`$ for a common integer $C$. Hence $`\eta=z^u\zeta_s^{-C}`$ is a nontorsion unit of $K$. Since $\eta^s=\lambda^u$, summing the positive log moduli over embeddings of $K$ gives

~~~math
       h_K\le\ln M(\eta)\le [K:\mathbb Q(\eta)]\ln M(\eta)
                              =uH/s .
~~~

This proves (3) by multiplying the two indices. The argument also works at $s=1$.

## Counting fixed points

Define $`\Pi_\lambda(n)`$ to be the probability that a uniform element of $`G_n`$ fixes at least one label. A full affine map of multiplier $a$ has either zero fixed points or $g(a)=\gcd(a-1,n)$ of them, according as $g(a)$ fails to divide $c$ or divides it. Thus in the full group this probability is

~~~math
              \mathbb E_{a\in U_n}\frac1{g(a)}=\Psi(n).               \tag{4}
~~~

In fact, for $\ell^k\parallel n$, the probability that $\gcd(a-1,\ell^k)\ge\ell^j$ is $1/\varphi(\ell^j)$ for $1\le j\le k$. Taking differences gives $\psi(\ell^k)$ as written above. These factors decrease from $1-1/\ell$ at $k=1$ to $1-\ell/(\ell^2-1)>0$. The ratios to $1-1/\ell$ therefore lie between $1-1/((\ell-1)(\ell^2-1))$ and one. Their product is bounded below by an absolute positive constant. The upper bound in (1) now follows from (3).

For the lower bound choose one representative $j$ of each $`G_n`$-orbit, and let $U(j)$ be the multiplier image of its stabilizer. A map fixing $j$ has $c=(1-a)j$, so the stabilizer maps bijectively to $U(j)$. Its index inside the full stabilizer is at most $`[\mathcal G_n:G_n]`$. Counting fixed labels with weight $1/g(a)$ gives exactly

~~~math
          \Pi_\lambda(n)=\sum_{j\ \mathrm{representative}}
                        \mathbb E_{a\in U(j)}\frac1{g(a)} .            \tag{5}
~~~

Indeed all stabilizers in an orbit have the same multiplier image, and the orbit length cancels the probability of fixing its representative. This argument allows any number of orbits.

For every subgroup $`U\le U_n`$ of index $I$ we have

~~~math
                     \mathbb E_{a\in U}\frac1{g(a)}
                              \ge I^{-2}\Psi(n).                      \tag{6}
~~~

Reveal its prime-power components in any order. At each step the conditional law is uniform on a coset of the image of the kernel of the preceding projection. The index $i$ of that local subgroup does not depend on the observed values, and the product of all such indices is $I$ by the order formula for successive kernels.

For a coset in $`U_{\ell^k}`$ of index $i=1$ the local mean is exactly $\psi(\ell^k)$. For $i\ge2$, if the coset has an element different from $1$ modulo $\ell$, at least half its elements have this property by uniformity on the image. Their local weight is one. Otherwise let $j\ge1$ be maximal up to $k$ with the whole coset equal to one modulo $\ell^j$. Then $i\ge\varphi(\ell^j)$. If $`j<k`$, the image modulo $\ell^{j+1}$ is either a singleton different from one or the whole order-$`\ell`$ kernel over one. Thus at least $1-1/\ell$ of the elements have local weight $\ell^{-j}$. The same lower bound holds when $j=k$. It follows that the mean is at least

~~~math
              (1-1/\ell)\ell^{-j}
             \ge\frac{(1-1/\ell)^2}{i}
             \ge\frac{\psi(\ell^k)}{i^2}.
~~~

The last step uses $i\ge2$ and $\psi(\ell^k)\le1-1/\ell$. Iterated conditional expectation proves (6). Keeping just one summand in (5) proves the lower bound in (1).

## Exact factors outside a fixed level

For fixed $\lambda$, choose compatible $`\zeta_n`$ and $`\theta_n`$ at every $n$, by fixing a complex logarithm of $\lambda$ and taking the corresponding roots. Then $`G_n`$ projects onto $`G_e`$ by reduction for $e\mid n$, by Galois restriction. The full affine groups also project onto one another. Hence the indices in (3) are nondecreasing under divisibility. Choose $M$ at which this bounded sequence of integers attains its maximum. Then $`G_{nM}`$ is the full preimage of $`G_M`$ for every $n$, by equality of indices. With $g=\gcd(n,M)$ this gives

~~~math
                   G_n=\{f\in\mathcal G_n:f\bmod g\in G_g\}.           \tag{7}
~~~

To see the reverse inclusion, choose a lift in $`G_M`$ of the specified element of $`G_g`$ and combine its coordinates with those of $f$ by the Chinese remainder theorem. The combined multiplier is a unit, and the resulting map modulo $`\mathop{\mathrm{lcm}}(M,n)`$ lifts to $`\mathcal G_{nM}`$.

For $1\le e\le k$ and a pair $(a,c)$ modulo $\ell^e$ with invertible $a$, put $`j=\max\{i\le e:a\equiv1\bmod\ell^i\}`$. Define

~~~math
 L_{\ell,k,e}(a,c)=
 \begin{cases}
  \mathbf 1_{\ell^j\mid c},& j\lt e,
  \\ 0,& j=e,\ \ell^e\nmid c,
  \\ (1-1/\ell)\displaystyle\sum_{i=0}^{k-e-1}\ell^{-2i}
                         +\ell^{-2(k-e)},& j=e,\ \ell^e\mid c .
 \end{cases}
~~~

The empty sum is zero. These are the probabilities of having a fixed point for a uniform affine lift modulo $\ell^k$. Only the last case needs calculation. Divide the fixed point equation by $\ell^e$. The new coefficient $(a'-1)/\ell^e$ and right side $-c'/\ell^e$ of a random lift are independent uniform residues modulo $\ell^{k-e}$. The valuation of the coefficient truncated at $k-e$ is $`i<k-e`$ with probability $(1-1/\ell)\ell^{-i}$, and $k-e$ with probability $\ell^{-(k-e)}$. The right side is then compatible with probability $\ell^{-i}$ for valuation $i$, including the final case.

Using (7) and independent lifts at all primes yields

~~~math
 \boxed{\displaystyle
     \Pi_\lambda(n)=
       \prod_{\substack{\ell^k\parallel n\\\ell\nmid M}}\psi(\ell^k)
        \ \frac1{|G_g|}\sum_{(a,c)\in G_g}
          \prod_{\substack{\ell^k\parallel n\\\ell^e\parallel g,\ e>0}}
                          L_{\ell,k,e}(a,c) .}                        \tag{8}
~~~

In the inner product the indices range over primes dividing $g$, with $k$ and $e$ their respective valuations in $n$ and $g$. For $g=1$ the correction is one. The level is fixed for a fixed unit. No bound on that level is used in (1).

## Passing to primes with a growing degree

Let $\mathcal L$ be the splitting field of $P(X^n)$ over $\mathbb Q$. Put $N=[\mathcal L:\mathbb Q]$, $`\Delta=|\mathop{\mathrm{disc}}\mathcal L|`$, $Y=2^{m-1}$. We claim

~~~math
        N\le d!\,n^{d+1},\qquad
                \ln(\Delta^{1/N})\ll d^2+(d+1)\ln(2n).                \tag{9}
~~~

First adjoin all conjugates of $\lambda$ successively. At each step of degree $a\le d$ the power-basis discriminant has modulus at most $4^{a(a-1)}$ under each embedding of the preceding field since the conjugates have modulus at most $`e^H<2`$. The relative discriminant divides it, so the logarithm of the root discriminant increases by at most $(a-1)\ln4$. Next adjoin $`\zeta_n`$ and one $`n`$th root of each conjugate. At each such step the derivative of the relative minimal polynomial at the new element divides $n$ times a unit, by factoring $X^n-\gamma$ over the preceding field with $\gamma$ a unit. The factors are monic and integral. The norm of the derivative gives the power-basis discriminant up to sign, so this step adds at most $\ln n$ to the log root discriminant. Multiplication of the degree bounds gives (9).

In particular for $d\le D^{1/5}$ we have

~~~math
        N,\quad \ln(2\Delta),\quad \Delta^{1/N}
                   \le \exp\!\big(O(D^{2/5}+D^{1/5}\ln(2D))\big)
                   = m^{o(1)} .
~~~

Apply [Kurlberg, Luca and Shparlinski, Lemma 2](https://kurlberg.github.io/eprints/FixPoint_x%5Ex.pdf#page=6) to a union of conjugacy classes in $`\mathop{\mathrm{Gal}}(\mathcal L/\mathbb Q)`$ at $Y$ and $2Y$. Its range $\ln Y\ge10N(\ln\Delta)^2$ holds. The error apart from a possible real zero is $O(NY\exp(-c\sqrt{\ln Y/N}))$. Any exceptional term uses an exponent at most $1-c'/\max(\Delta^{1/N},\ln\Delta)$, so contributes at most $O(Y\exp(-m^{1-o(1)}))$. Both errors divided by $Y/\ln Y$ are $O(D^{-110})$. This holds also for the full group, allowing normalization by the prime count on this dyad. Indeed no prime of the dyad divides the discriminant of $P(X^n)$, by the Vandermonde bound

~~~math
             \ln|\mathop{\mathrm{disc}}(P(X^n))|
                             \le D\ln D+2(D-1)H <\ln Y .
~~~

The polynomial is separable and its log measure is $H$ even when reducible. Thus its distinct roots reduce distinctly, the primes are unramified, and the roots over $`\mathbb F_p`$ correspond to fixed points of Frobenius.

For an element of the full splitting group count how many conjugates of $\lambda$ have at least one fixed $`n`$th root above them. This is a class function between zero and $d$, so summing the estimates for its upper level sets costs a factor of at most $d$. Its group mean is exactly $`\Pi_\lambda(n)`$. In fact for each of the $d$ conjugates the probability of fixing the conjugate is $1/d$, and conditional on that event the action on its $`n`$th roots is uniform in a copy of $`G_n`$ by Galois restriction. This proves the required prime mean before the order restriction.

If a reducing $x$ has order less than $m$, then $x^n$ also has order less than $m$. Such a prime divides

~~~math
               \prod_{j=1}^{m-1}|N_{K/\mathbb Q}(\lambda^j-1)| .
~~~

This nonzero integer has log at most $`\sum_{j<m}(d\ln2+jH)=O(dm+m^2)`$. The proportion discarded, even weighted by $d$, is $O(D^{-110})$. This completes (1).

## When the preimages pass the binary test

Suppose $P(X^n)$ is irreducible and let $\theta$ be any root. Its degree is $D$ and its log measure is $H$. At a reduction to $x$ the binary partition at width $v$ agrees with that at $\theta$, since a nonzero difference has log absolute norm at most $`D\ln v+vH<\ln p`$. The [rational rank bound (6)](a-uniform-width-for-the-rank-of-the-binary-relations.md#a-smaller-width-for-rank) gives codimension $D$ at width $v$, and the [norm packing bound (8)](the-degree-at-the-salem-cutoff-of-one-binary-partition.md#a-shorter-test-using-counts-and-ranks) gives log count at most $vH+D\ln(8v)$. These estimates give (2) under the explicit slack condition.

For the smaller range of $d$ we verify that slack uniformly. The number $M(\lambda)$ is the signed product of the expanding conjugates, an algebraic unit of degree at most $2^d$, and every conjugate has modulus at most $M(\lambda)$. The nonzero algebraic integer $2-M(\lambda)^b$ therefore has all conjugates bounded in modulus by four. Its norm gives

~~~math
          4^{-2^d}\le 2-e^{bH}\le 2b(\rho-H).
~~~

If $`d\le\frac12\log_2D`$ then $2^d\le\sqrt D$ and $D\ln(8v)/v=o(4^{-\sqrt D})$, proving the assertion. This argument covers in particular $d\le(\ln\ln D)^{1/10}$.

The formula (8) concerns the mean of the distinct seed values. Different conjugates can contribute at the same prime, so the formula need not equal the proportion of primes. The inequalities (1) apply to that proportion, and only under the degree and count conditions does (2) transfer the estimate to $`q_D`$.
