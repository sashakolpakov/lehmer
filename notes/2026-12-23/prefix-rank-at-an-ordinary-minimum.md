# Prefix rank at an ordinary minimum

## One bound for every longer prefix of the same word

Take a nontorsion algebraic unit minimizing the number of different binary readings at length $n$. Let $P$ be its minimal polynomial, $S(v)$ the log number of binary remainders modulo $P$ in $v$ positions starting at zero, and

~~~math
                 S=S(n),\qquad s=S/n,\qquad \ell=\ln(1/s).
~~~

Assume $n$ large and $s$ sufficiently small. By the [transfer of the minimum](the-relative-drops-carried-by-two-ordinary-readings.md#finding-a-short-interval-with-little-decrease), one can start with **any** winning partition on binary words at an $n^3$-bit prime, with multiplier of order at least $n^3$. For shorter prefixes use the same input. Padding by zeros preserves each partition under the lift.

Write $`\Lambda_v`$ for the integer lattice of fitting multiples of $P$ in width $v$. Take the greatest-rank minimizer $`M_v`$ in

~~~math
          B(v)=\min_{M\subseteq\Lambda_v}
           \{\ln\det M+u(v-\mathrm{rank}\,M)\},\qquad u=\ln\sqrt2,
          \qquad k(v)=v-\mathrm{rank}\,M_v .
~~~

Here determinants are Euclidean covolumes in the spans. Write $`G_v`$ for the primitive gcd of the rows of $`M_v`$, with positive leading coefficient, whenever the optimizer is nonzero. For unit polynomials $F$ put $`d_F=\deg F`$, $`H_F=\ln M(F)`$ for log Mahler measure, and $`E_F(a)`$ for the log volume of the first $a$ coefficient shifts of $F$ minus $`aH_F`$. Define

~~~math
         G=G_n,\qquad h=H_G,\qquad X=S-nh .
~~~

The [ordinary minimum estimates](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) give $`0<X<S`$ and $X\ll n(s-r(2n))$, with $r(2n)$ the analogous minimum rate at twice the length.

**Theorem.** For $X/s\le w\le n$ integral put

~~~math
                  L=\min\{1/s,ws/X\}\ge1 .
~~~

There is an absolute $\gamma>0$ such that, simultaneously for every $w\le v\le n$,

~~~math
               \boxed{\displaystyle
                  k(v)\ln(2L)\ll L^{-\gamma}X.}                      \tag{1}
~~~

The same bound holds for the dimension of all rational linear forms of the bits determined by the binary reading. In fact, for all these lengths the coefficient lists of the forms satisfy **one common recurrence** of order $O(L^{-\gamma}X/\ln(2L))$, with unit endpoints. The recurrence comes from collisions within the first $w$ sites. Also, for $`A_v`$ the binary support in any additive image of the algebraic reading, and $b>a\ge1$ integers,

~~~math
       \ln(|bA_v|/|aA_v|)
          \ll L^{-\gamma}X\left(s^{1/96}
                              +\frac{\ln(b/a)}{\ln(2L)}\right).       \tag{2}
~~~

Here $`jA_v`$ denotes a sum of $j$ copies. The additive images include reduction to the original prime.

For instance, if $X\le s^c S$ for a fixed $`0<c\le1`$, then all prefixes of length at least $s^{c/2}n$ have $`k(v)\ell\ll_c s^{c\gamma/2}X`$, with the same bound for the recurrence order times $\ell$. The [earlier prefix estimate (3)](the-rank-of-all-linear-readings-of-the-binary-partition.md#shorter-prefixes-of-the-same-winner) has a term proportional to $(1-v/n)X$ even for $v=n/2$. No minimizing property is assumed at a shorter length.

## The cost of roots added at a shorter width

We first record estimates for $w/4\le v\le n$. The [native comparison (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives $`d_G\ell\ll X`$ and $`E_G(n)\ll X`$. Use the [recurrence volume bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) at $G$, with monotonicity of the excess. Since $P\mid G$,

~~~math
                  S(v)\le vh+O(X),\qquad S(v)/v\asymp s.              \tag{3}
~~~

Use the trivial $v\ln2$ bound for $`v<d_G`$. For the rate comparison, $X/v\le4s$ and $S\le\lceil n/v\rceil S(v)$.

The native comparison at $v$ now applies uniformly. By [nesting under shifts](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), $`G\mid G_v`$. In particular,

~~~math
 \begin{aligned}
       0\le H_{G_v}-h&\ll X/v,\qquad
         0\lt X_v=S(v)-vH_{G_v}\ll X,
        \\ k(v)\ell+E_{G_v}(v)&\ll X_v .
 \end{aligned}                                                         \tag{4}
~~~

The first two bounds follow from (3) and nonnegativity of the native excess. They only use the height difference for the *additional* factors, counted with multiplicity.

Choose a regular width $a$ between $\lceil w/4\rceil$ and $\lfloor w/2\rfloor$, so that $k(a)=k(a+1)$. Indeed the codimensions decrease weakly there by the two shift inclusions and (4) bounds them by $O(ws/\ell)=o(w)$. Also $w\to\infty$ since $X\gg\ell$. By the [consecutive-width argument](a-growing-lattice-penalty-paid-by-every-ordinary-binary-count.md#a-polynomial-multiple-at-the-full-width), $`M_a`$ consists of all fitting multiples of $`R=G_a`$ and $`D=d_R=k(a)`$. In particular $R$ is monic integral with unit constant term. The estimates give

~~~math
       H_R\ll s,\qquad H_{R/G}\ll s/L,\qquad
                      D\ell+E_R(a)\ll X.                              \tag{5}
~~~

For each monic $P\mid F\mid R$, testing its shifts in the minimization at $a$ gives

~~~math
                        E_F(a)\ge E_R(a)-O(sD).                      \tag{6}
~~~

Indeed the linear part of the trial cost is $`aH_F+d_F(u-H_F)\le aH_R+uD`$. Passing from $a-D$ shifts of $R$ to $a$ costs $O(sD)$ by concavity of log volume, (3)–(5) and $D=o(a)$. For $F$ use monotonicity of the excess.

We shall show $D\ln(2L)\ll L^{-\gamma}X$. For bounded $L$ this follows from (5), so work as $L\to\infty$. Put

~~~math
       t=L^{-1/2},\qquad Q=t^{-1/4}=L^{1/8},\qquad
          \mathcal Q=\{q\text{ prime}:Q\le q<4Q\},\qquad
                       m=|\mathcal Q|\asymp Q/\ln Q .
~~~

In particular $s\le t^2$, $X/S\le1/L$, $X\le at$ for large $L$, and $Q^2/L\to0$.

## First separate the powered roots at full width

We claim that each nonzero nontorsion value $y$ has at most one incoming pair $(q,z)$ with $q\in\mathcal Q$, $G(z)=0$ and $z^q=y$. Each root here is counted once, regardless of multiplicity. This is the [small excess argument for an ordinary minimum](a-summable-doubling-bound-at-every-ordinary-minimum.md#when-the-excess-is-smaller). We detail the parameter check since the powers are chosen from $L$.

For every monic integral unit polynomial $F$ with a nontorsion root and $`d_F\le n`$, minimality at $n$ and the recurrence volume bound give

~~~math
                         S\le n H_F+O(E_F(n)+d_F).                    \tag{7}
~~~

Fix $q\in\mathcal Q$ and sort the multiplicities over each fiber of $z\mapsto z^q$ for $G$. The $q$ layers $`G_i'`$ put the $`i`$th largest multiplicity at every image, padding with zeros. They are monic integral by Galois invariance. We have

~~~math
       \sum_i d_{G_i'}=d_G,\qquad
       \sum_i H_{G_i'}=qh,\qquad
                        \sum_i E_{G_i'}(2qn)\ll X .                  \tag{8}
~~~

For the last estimate use the [powered layer estimates (2)–(3)](../2026-12-22/injectivity-at-power-sized-primes-for-global-minima.md#the-powered-layers). Their proof uses $h\le t$, $`d_G\ln(1/t)\ll X\le nt`$ and $`E_G(n)\ll X`$. At the shorter width $\lfloor n/q^3\rfloor$ the disjoint block bound absorbs each degree times $\ln(1/t)$ into its excess. The comparison of widths followed by interleaving costs $`O(E_G(n)+d_G+d_G qh)=O(X)`$.

If the largest number $l$ of distinct nontorsion roots in a fiber equals $q$, all layers are eligible for (7), giving $q(S-nh)\ll X$ by (8), contrary to $q\to\infty$. For $`2\le l<q`$ the [center argument (5)–(10)](../2026-12-22/injectivity-at-power-sized-primes-for-global-minima.md#a-center-in-each-fiber-with-a-strict-gap) gives a monic unit polynomial $F$ with a nontorsion root and

~~~math
                 d_F\le d_G/l,\qquad H_F\le h/l,\qquad E_F(n)\ll X .
~~~

For clarity, the bound on the excess uses only the estimates before the final comparison with the minimum in that argument. With scale $t$ and cost bound $X$, (8) gives $n\bar h\ll q X/\ln(1/t)$ for the mean error there and $`\|\omega_i\|_V^2\ll qX`$ for every layer. The errors in the comparison of quadratic terms are $`O(d_G+X/\ln(1/t))`$ since $q^2t=O(1)$ and $X\le nt$. The negative square divided by $2q$ costs $O(X)$ by the same layer bound. Now (7) gives $S\le nh/2+O(X)$, impossible since $X=o(S)$.

Finally if $z^q=y^r$ for distinct primes in the list and nontorsion roots of $G$, write $z=\xi^r$, $y=\xi^q$ by Bézout. The polynomial $B=\gcd(G(T^q),G(T^r))$ has a nontorsion root. On its nontorsion roots raising to $r$ is injective by the single-prime result at $G$, and multiplicities cannot increase over the corresponding roots of $G$. Hence $`rH_B\le h`$. At ambient width $2n$ the [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) gives $`E_B(n)\ll Q X`$. Indeed the lcm has degree at most $`(q+r)d_G=o(n)`$, the linear terms cancel up to $`O(Qd_G h)`$, and each input excess is at most $`(q+r)E_G(n)`$ by splitting shifts into residue classes and using $q,r\ge2$. Thus (7) yields $S\le nh/r+O(QX)=o(S)$, proving the claim.

## The second layer at the prefix

Now sort the powered roots of $R$ **jointly** over $\mathcal Q$. At every image order all the incoming multiplicities, with one entry per pair $(q,z)$. Let $`V_i`$ be the polynomial putting the $`i`$th entry at every image, with zeros for missing entries. Then

~~~math
 \boxed{\displaystyle
        H_{V_2}\ll s Q^2/L,\qquad d_{V_2}\le mD,\qquad
           E_{V_2}(n)\ll m X\left(1+\frac{\ln(n/a)}{\ell}\right).}    \tag{9}
~~~

For the first assertion, at a nontorsion image at most one incoming pair has positive multiplicity in $G$, by the preceding claim. All other multiplicities come entirely from $R/G$. Thus the second entry is at most the sum of incoming multiplicities from $R/G$. This works even when the one old entry itself has large multiplicity. Sum with weight $`\ln^+|y|`$ at each image $y$ and use

~~~math
                   H_{V_2}\le\sum_{q\in\mathcal Q}q H_{R/G}.
~~~

The degree bound is immediate. For the excess, [sorting and interleaving (6)](../2026-12-22/forward-decay-with-unequal-widths.md#widths-and-sorting) at width $a$ with $m$ copies of $R$ gives $`\sum_i(E_{V_i}(2ma)+d_{V_i})\ll mX`$. The hypotheses follow from (5) and $X\le at$. For $n>2ma$ use the [angular comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) from $2ma$ to $n$, using $`\ln(2ma/d_{V_2})\gg\ell`$ when $`d_{V_2}>0`$. This gives (9).

Write $z=X/S\le1/L$. We have $n/a\le4n/w\le4/z$. Consequently

~~~math
    \frac{d_{V_2}+E_{V_2}(n)}S\ll Qz(1+\ln(4/z))\ll Q\frac{\ln(4L)}L=o(1).
~~~

Also $`nH_{V_2}=o(S)`$. By (7) **the entire second layer has only cyclotomic roots**. Thus even at the shorter width $a$ the powered lists are jointly injective on the distinct nontorsion roots. This includes the case of complete substitution fibers, which could not be excluded just by applying the full-width test to $R$ in place of $G$, since $`H_R`$ can exceed $s$.

## Bounding the order of the recurrence

Choose a root $\alpha$ of $P$. Apply [forward decay (1)–(5)](../2026-12-22/forward-decay-with-unequal-widths.md#a-cut-retaining-the-marked-root) at width $a$, with size $X$, parameter $t$, and all inputs equal to $R$. The version for $X\le at$ is justified in the [size check preceding (3)](../2026-12-22/a-summable-degree-cost-at-the-minimum-shift-determinant.md#a-comparison-allowing-errors). In fact $`H_R\ll t`$, $D\ln(1/t)\ll X$ and $`E_R(a)\ll X`$. Equation (6) and the error at most $D/2$ between the capped maximum and the excess give tolerance $O(D/X)$. At every cut rank $j\ge2$, $`V_j`$ misses every $\alpha^q$, by (9) and its consequence.

Hence for some integer $t^{-0.04}\le j\le t^{-0.08}$ and $`R_q=\gcd(R,V_j(T^q))`$, some absolute $\kappa>0$ satisfies

~~~math
        \ln(1/t)\sum_q d_{R_q}
                    \ll\sum_q E_{R_q}(a)
                    \ll m(D+t^\kappa X).
~~~

The degree bound on the left is the disjoint block estimate for divisors. After removing $`R_q`$ at each input, the remaining sorted list has fewer than $j$ nonconstant layers, since one subtracts the $`j`$th entry at each image from each multiplicity with a floor at zero. Each remaining layer divides $`V_1`$. Use the [successive resultant estimate (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) at $b=\lceil X/t\rceil\le a$. As $`b H_R+E_R(b)\ll X`$ and $b/Q\ge Xt^{-3/4}$, it gives $`d_{V_1}\ll\sqrt m\, X/\ln(1/t)`$. Therefore

~~~math
   \ln(1/t)\sum_q (D-d_{R_q})
            \le j\ln(1/t)\,d_{V_1}
            \ll t^{0.03}m X
~~~

since $j/\sqrt m\ll t^{0.03}$. Add, divide by $m$ and absorb $O(D)$ into $D\ln(1/t)$. As $t=L^{-1/2}$, this proves $D\ln(2L)\ll L^{-\gamma}X$ for some absolute $`0<\gamma\le1/96`$. Now $k(v)\le k(a)=D$ for $v\ge a$ through $n$, proving (1). The [single projected cube estimate (2)](one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#a-single-projected-cube) applied at $v$ gives

~~~math
          \ln(|bA_v|/|a'A_v|)\le k(v)\ln(b/a')+O(s^{1/48}X)
                     \qquad (b>a'\ge1).
~~~

Here (3)–(4) control the local parameters. As $L\le1/s$, this proves (2).

Let $F$ be the primitive gcd of all nonzero signed differences vanishing at $P$ in the first $a$ positions. These exist by (3). It is monic with unit constant term, contains $P$ and gives exactly the same binary partition at $a$. The [relative determinant comparison (4)](the-rank-of-all-linear-readings-of-the-binary-partition.md#shorter-prefixes-of-the-same-winner), applied directly at $a$ with (3)–(4), gives for $\lambda=\ell/5$

~~~math
 B_\lambda(\Lambda_F(a))\le B_\lambda(\Lambda_P(a))+O(s^{1/48}X).
~~~

Here $`B_\lambda`$ is the same minimum with price $\lambda$ in the indicated lattice. Indeed the native excess at $F$ is at most that at $P$ by equality of the partitions and nesting, and $\lambda\le\ln(a/S(a))/4$ eventually. The left side is at least $`B(a)+(\lambda-u)d_F`$, whereas the right side without its error is at most $B(a)+(\lambda-u)D$ by testing $`M_a`$. Hence $`d_F\ln(2L)\ll L^{-\gamma}X`$.

For any $v\ge w$, take the span of the signed differences through width $a$ and all their fitting translates. By the [shift span argument](the-rank-of-all-linear-readings-of-the-binary-partition.md#reaching-the-full-span-inside-the-original-positions), this contains every fitting multiple of $F$ over the rationals. Indeed after dividing by $F$ the starting space has gcd one and codimension at most $a$ in the space through degree $`a-1-d_F`$. The top degree is active by translation. Each additional shift reduces that codimension by at least one until it reaches zero, and $v-a\ge a$. Thus any recoverable linear form annihilates all fitting shifts of $F$. Its coefficients satisfy that recurrence, as claimed.

## Consequence at dyadic lengths

Set $`n_i=2^i`$, $`s_i=r(n_i)`$, $`\ell_i=\ln(1/s_i)`$ and choose any winner at each length. Fix $`0<c\le1`$. For each sufficiently large $i$ at sufficiently small rate let $`K_i`$ be the largest rank of recoverable linear forms at a prefix length between $`n_i s_i^{c/2}`$ and $`n_i`$. On the indices with $`s_i-s_{i+1}\le s_i^{1+c}`$ we have $`X\ll n_i s_i^{1+c}`$, so $`L\gg s_i^{-c/2}`$ there for the shortest such prefix. Therefore for $`0\le\eta<c\gamma/2`$,

~~~math
    \sum_{\substack{i\ge J,\ s_i\le s_0\\ s_i-s_{i+1}\le s_i^{1+c}}}
                 \frac{\ell_i K_i}{n_i s_i^{1+\eta}}
              \ll_{c,\eta} s_J^{c\gamma/2-\eta}.
~~~

This follows by integrating $v^{c\gamma/2-\eta-1}$ from $`s_{i+1}`$ to $`s_i`$ and using the disjoint intervals of decrease. The same bound holds for the maximal log doubling of these prefixes, decreasing $\gamma$ if necessary to absorb the error in (2). These rank bounds control a longer range of prefixes in the small-loss regime. They still leave open [summability of the normalized Abel means themselves](an-abel-mean-that-detects-the-number-of-neutral-roots.md#the-series-of-averages-at-consecutive-minima).
