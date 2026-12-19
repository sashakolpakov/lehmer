# Many readings on the same mask at a near-minimum

Take the sequence from [all short strides](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform exponential growth. At width $n=2^j$ let $p,x$ be **any** minimizing pair, $S$ the natural log count of ordinary binary sums, $\rho=S/n$ and $Q$ twice $S$ less the log count at the doubled width. Use the same near-minimizer $y$ in the original prime field as there. We have $\rho\to0$,

~~~math
    \rho\gg(\ln j/j)^3,\qquad
    S/(j(\ln j)^2)\ll Q\ll S/j .
~~~

Take a prime $n/4\le q\le n$. For a mask $J\subseteq\mathbb Z/q$ and distinct nonzero slopes $v\in I\subseteq\mathbb Z/q$, use independent fair bits $X_i$ on $J$. Read them in several orders, with **one common set of bits**,

~~~math
       Y=\left(\sum_{i\in J}X_i y^{[vi+a_v]_q}\right)_{v\in I}
                    \in\mathbb F_p^I ,
~~~

where brackets denote least nonnegative residues. The offsets $a_v$ are arbitrary. The modulus $q$ governs only the permutation of the positions. Even very large slopes use just the first $q$ powers of $y$.

## Uniform bounds on all masks

**Theorem.** For all but a proportion $o(1)$ of these primes $q$ there is a set of slopes $\mathcal V$ containing $1$ with

~~~math
                        |\mathcal V|\gg \sqrt n / j^{13}.
~~~

For every nonempty $I\subseteq\mathcal V$, with $t=|I|$, simultaneously for every mask and every choice of offsets, we have

~~~math
        -\ln\max_z\Pr(Y=z)\gg |J|\min(1,t\rho).                         \tag{1}
~~~

If $t\rho=o(1)$ the Shannon entropy satisfies

~~~math
                     \mathcal H(Y)\ge (1-o(1))|J|t\rho .                \tag{2}
~~~

On the full mask in this range, the negative log peak, Shannon entropy and log support are all $(1+o(1))qt\rho$. If

~~~math
                 t\ge\left\lceil\frac{\ln n}{\rho}\right\rceil ,
~~~

the reading is injective on **all** binary words. All statements hold also with $\mathcal V$ replaced by the prescribed interval $1,\ldots,\lfloor n^{1/3}/j\rfloor$, or with all slopes of either family multiplied by an arbitrary common nonzero scalar modulo $q$.

Thus a failure of growth would require a prescribed collection of permutations in which *any* $\lceil1/\rho\rceil$ readings have entropy linear in the number of retained sites. The total number of slopes available in the interval alone is exponentially large in $j$.

## A cyclic quotient with a controlled size

Use [the unit and the prime reduction](all-short-strides-at-one-near-minimum-in-the-original-prime.md#preserving-the-excess-and-the-prime) $\beta\mapsto y$ of degree $f$, log measure $H$ and $T=\ln(1/\rho)$. We have

~~~math
      nH=S-Q+o(Q),\qquad f\ll Q\rho^{1/3}/T,\qquad f\ln n=o(S).
~~~

Every equality of readings in the original prime lifts at $\beta$, since the norm of a nonzero signed difference has log size at most $f\ln n+nH\lt \ln p$. We may therefore bound entropy from below by passing to any further quotient of $\mathbb Z[\beta]$ after lifting.

Write $\Phi_q$ for the prime cyclotomic polynomial and let

~~~math
     R_q=\mathbb Z[\beta]/(\Phi_q(\beta)),\qquad
                 z=\beta\bmod\Phi_q(\beta),\qquad L_q=\ln|R_q|.
~~~

For a relative proportion $1-o(1)$ of the indicated primes,

~~~math
          L_q=qH+o(Q),\qquad q\text{ is a unit in }R_q.                 \tag{3}
~~~

For (1), (2) and injectivity the weaker $o(S)$ error suffices. Here is a direct proof of that version. The [elementary prime counts](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides) give $\gg n/\ln n$ primes in the range. Discard primes dividing the absolute norm of $\beta-1$, whose log is at most $f\ln 2+H$. Reduction of $\Phi_q$ modulo $q$ gives $(X-1)^{q-1}$, so $q$ is a unit in every remaining quotient. Also $z-1$ is a unit since $\Phi_q(1)=q$.

For each conjugate take $w$ equal to that conjugate or its inverse so $|w|\le1$. Then

~~~math
 L_q=(q-1)H+\sum_w\left(\ln|1-w^q|-\ln|1-w|\right),\qquad
              \sum_w\ln^-|1-w|\le f\ln2+H .
~~~

The last bound follows from the nonzero integral norm. Write $\theta=\arg(w)/(2\pi)$ with $|\theta|\le1/2$. If $|\theta|\lt 1/(4n)$, then $|1-w^q|\gg|1-w|$ by comparing radial and angular distances. Indeed when $|w|^q\lt 1/2$ the left side is bounded below and otherwise both radii are bounded below and the argument increases in absolute value by $q$ within a quarter turn. For every remaining $w$ discard primes with $`\|q\theta\|\lt n^{-3}`$, where the norm denotes distance to an integer. There is at most one such prime per conjugate by separation of distinct fractions with denominators at most $n$ by $n^{-2}$, since the nearest numerator is nonzero and prime to $q$. Thus we discard at most $f=o(n/\ln n)$ primes. Now each such $w$ has $\ln^-|1-w^q|=O(\ln n)$. This proves the weaker error. The [sharper estimate](#the-error-on-the-scale-of-the-drop) is proved below.

## Separating the slots

For each nonzero signed integer $a$ write $P_a$ for the monic minimal polynomial of $\beta^a$. It has degree at most $f$ and log measure divided by degree equal to $|a|H/f$ by counting conjugates with multiplicities. For $|a|\ne|b|$, both nonzero and prime to $q$, define

~~~math
       c_q(a,b)=\ln|R_q/(P_a(z^b))|.
~~~

For fixed $a,b$ we have, summing over the retained primes prime to both,

~~~math
      \sum_q c_q(a,b)\le
         \ln|\mathop{\mathrm{Res}}(P_a,P_b)|
             \ll f\left(\ln(2f)+(|a|+|b|)H\right).                     \tag{4}
~~~

Indeed $\mathbb Z[\beta^b]\to R_q$ is onto since $z^b$ generates $R_q$ and $z^q=1$. The kernel contains $\Phi_q(\beta^b)$, as $z^b-1$ is a unit by $z-1$ being a unit. For two distinct primes the two cyclotomic polynomials are comaximal in $\mathbb Z[X]$. They have no common root modulo any prime, so their resultant is a unit. Thus the map onto the product is surjective. Reduce by $P_a(\beta^b)$ and take cardinalities for the first bound. The resultant is nonzero by the different normalized log measures. For the second bound apply Hadamard to the Vandermonde matrix of all roots of $P_aP_b$, scaling each row by the maximum of one and the root modulus raised to the degree of the product less one. Both individual absolute discriminants are at least one.

For an ordered pair of distinct slopes $v,w$ with $v/w\ne -1$, choose $a,b$ as above such that $v/w=a/b$ modulo $q$. There exists an integer $l>0$ with $lv=a$ and $lw=b$ modulo $q$. The polynomial $P_a(X^l)$ vanishes at $z^v$ and takes value $P_a(z^b)$ at $z^w$.

Put

~~~math
 D_I=\{(F(z^v))_{v\in I}: F\in\mathbb Z[X]\},\qquad B_I=\ln|D_I|.
~~~

Provided no two slopes are opposite, choose one pair $a,b$ for each ordered pair $v,w$ as above, writing $c(v,w)$ for its cost. Then

~~~math
       tL_q-\sum_{v\ne w}c(v,w)\le B_I\le tL_q.                        \tag{5}
~~~

In fact, multiply the indicated polynomials over $v\ne w$ at a fixed $w$. Since $z^w$ generates the ring, the whole ideal generated by this product in slot $w$, with zero elsewhere, belongs to $D_I$. For principal ideals in a finite ring one has $`|R/(AB)|\le |R/(A)|\,|R/(B)|`$ by multiplication by $A$ onto $(A)/(AB)$. Adding the independent ideals proves (5).

## A large family and a prescribed interval

Every ratio $d\ne\pm1$ of nonzero slopes has a representative $a/b$ with $1\le|a|,|b|\le 2\sqrt n$ and $|a|\ne |b|$. Indeed among the multiples $0,d,\ldots,\lfloor\sqrt q\rfloor d$ two are close on the circle by pigeonholing. Sum (4) over all such integer pairs and divide by the number of primes. The mean total cost per prime is

~~~math
                 \ll jf(\ln n+\sqrt n H)\ll Q\sqrt n\,j^2 .
~~~

Allowing an extra factor of $j$ excludes only a proportion $o(1)$. At each remaining prime forbid ratios $\pm1$, every other ratio for which the least cost exceeds $Q/j^{10}$, and all their inverses. This forbids $`O(\sqrt n\,j^{13})`$ ratios. Greedily select slopes starting with $1$, each time removing the selected slope times every forbidden ratio. This gives the desired $\mathcal V$. For $t\le \lceil(\ln n)/\rho\rceil=O(j^4)$ the total cost in (5) is $o(Q)$.

For the prescribed interval of length $K=\lfloor n^{1/3}/j\rfloor$, use $a=v,b=w$ at all ordered pairs. The mean total cost is now

~~~math
       \ll (j/n)K^2 f(\ln n+KH)=o(Q).
~~~

Discarding a further proportion $o(1)$ leaves total cost $o(Q)$ on the whole interval. All choices use only ratios, so the estimates persist under common dilations. In particular, in both families up to the indicated cutoff on $t$,

~~~math
                 B_I=tL_q-o(Q)=(1+o(1))tq\rho.                        \tag{6}
~~~

## From the ring to the bits

In $R_q^I$ remove the offsets by multiplying each slot by $z^{-a_v}$. The full list of $q$ steps is the orbit of $(1,\ldots,1)$ under diagonal multiplication by $(z^v)_{v\in I}$ and spans $D_I$ additively. Its integer relation lattice $\Lambda\subseteq\mathbb Z^q$ has determinant $e^{B_I}$.

Let $u=\ln\sqrt2$. For every nonzero rank-$`r`$ sublattice $M$ of $\Lambda$,

~~~math
                    \ln\det M\ge r\min(u,B_I/q).                      \tag{7}
~~~

Indeed minimize $\ln\det M/r$ and choose a minimizer of largest rank, possible by discreteness in each rank. As in [the full cycle](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle), the minimizing lattice must be invariant under shift. Equivalently at threshold equal to this minimum it is the unique largest-rank minimizer of the lattice cost by the [variational comparison](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Its rational span is an ideal in $\mathbb Q[X]/(X^q-1)$, so is the constants, the augmentation space of coefficient sum zero, or the full space. In the constants every nonzero vector has length at least $\sqrt q$. The augmentation lattice maps onto $D_I$ because multiplication by $X-1$ is injective on this finite image, hence surjective. Its kernel therefore has determinant $`\sqrt q\,e^{B_I}`$. The full space gives determinant at least $e^{B_I}$. This proves (7).

Pad any relation on a mask by zeros. By (7) the minimum of $(|J|-r)u+\ln\det M$ over its rank-$`r`$ relation sublattices and all $r$ is at least $|J|\min(u,B_I/q)$. The [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) and (6) give (1). For more slots than the cutoff it suffices to keep a subset.

If $t\rho=o(1)$ the minimum on the full word is exactly $B_I$ by taking all of $\Lambda$. Thus the [entropy estimate (2) for automorphism orbits](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md) gives negative log peak at least $(1-o(1))B_I$ on the full word. In the original prime each individual support has log size at most $qH+f\ln(2n)$ by the [embedding estimate](a-binary-count-at-the-first-doubling-of-the-relation-length.md#why-the-length-in-the-test-is-exact) at $\beta$. This proves the asserted full-mask asymptotics. For (2), the Shannon entropy of a sum of independent terms is submodular on the set of summands. Indeed the increment of adding a summand equals its mutual information with the new sum and decreases under further independent noise. Apply the fractional covering bound to all $q$ translates of $J$ in the quotient. Each site is covered $|J|$ times, and every translate has the same entropy by the orbit property. Thus the entropy on $J$ is at least $|J|/q$ times the full entropy, as also follows by adding sites in a fixed order and comparing each increment with that in the full word. Transfer by lifting.

## Injectivity

Keep exactly $t=\lceil(\ln n)/\rho\rceil$ slots. A signed difference polynomial $F$ of degree below $q$ which vanishes in every slot in the quotient must be a multiple of $\Phi_q$. Indeed otherwise $\mathbb Z[X]/(\Phi_q,F)$ maps onto $D_I$, whereas

~~~math
        \ln|\mathop{\mathrm{Res}}(\Phi_q,F)|
              \le \frac{q-1}{2}\ln\left(\frac{q^2}{q-1}\right)\lt B_I .
~~~

Here Parseval on all $q$ roots of unity gives sum of squared moduli at most $q^2$, and we used the arithmetic-geometric mean inequality on the nontrivial roots, then (6). A nonzero multiple of $\Phi_q$ of this form has every coefficient $1$ or every coefficient $-1$. In the original prime these two differences are impossible because the order of $y$ is at least $n>q$ and each slot uses every exponent once. This proves injectivity even on the full mask.

## The error on the scale of the drop

We prove (3) for use in a sharper support estimate. We need the uniform count, for $1/(4n)\le|\theta|\le1/2$ and $0\lt h\le1/8$,

~~~math
    \#\{q\text{ prime in }[n/4,n]:\|q\theta\|\le h\}
          \ll \frac n{\ln n}(h^{1/4}+n^{-1/25}).                      \tag{8}
~~~

Here is an elementary proof. For an integer set in $[n/4,n]$ with counts of multiples of $k$ equal to $A/k+O(E)$ for all $k\le u^2$ coprime to $b$, with $u=\lfloor n^{1/400}\rfloor$, the [square weights](the-size-of-a-power-fiber-at-arbitrary-exponents.md#an-elementary-sieve-estimate-for-5) on squarefree divisors at most $u$ coprime to $b$ give a prime count

~~~math
                   \ll \frac{Ab}{\varphi(b)\ln n}+u^4 E .
~~~

Indeed the quadratic form there is $1/G$ with $G$ at least the sum of $1/m$ for $m\le u$ coprime to $b$. This sum is at least $(\varphi(b)/b)\ln u$ by splitting off all prime factors dividing $b$ in the ordinary harmonic sum. The weights have modulus at most their index, giving the stated error.

Choose $\theta=a/b+\delta$ in lowest terms for the rational part with $1\le b\le\sqrt n$ and $|\delta|\le 2/(b\sqrt n)$ by pigeonholing. First let $b\ge n^{3/20}$. Among the multiples $km\in[n/4,n]$, for $k\le u^2$, take blocks of $b/\gcd(b,k)$ consecutive $m$. On each full block $kma/b$ runs through the equally spaced grid, and $km\delta$ varies by at most $2k/\sqrt n$. Thus the number with $`\|km\theta\|\le h`$ is

~~~math
       \frac{2h(3n/4)}k+O(\sqrt n+n/b+b),
~~~

including the final incomplete block and the bounded grid-count error on each full block. The weights with coprimality parameter one give (8).

If $b\lt n^{3/20}$, partition $[n/4,n]$ into intervals of lengths comparable to $n^{3/10}$. In each such interval of length $X$, each reduced residue class modulo $b$ contains $O(X/(\varphi(b)\ln n))$ primes by the weights with $A=X/b$, $E=1$. All primes in the range are coprime to $b$. On one interval the offset $q\delta$ varies by $O(n^{-1/5})$. Thus at most

~~~math
             O\big((h+n^{-1/5})\varphi(b)+\tau(b)\big)
~~~

classes can contribute, by counting reduced residues in an arc by inclusion-exclusion, where $\tau$ counts positive divisors. If $b\ge h^{-1/2}$ this gives (8) by $\tau(b)/\varphi(b)\ll b^{-1/2}$. The latter follows by multiplying the prime-power bounds, absorbing the finitely many small primes in the constant.

If $b\lt h^{-1/2}$ and there is a contribution, $n|\delta|\ge1/(4b)$. For $b=1$ this follows from the assumption on $\theta$ and for $b>1$ from $`\|qa/b\|\ge1/b`$ and $bh\lt \sqrt h$. For one residue class, with fixed rational phase $c$ modulo one, the entire intervals where it contributes are contained in $`\|c+x\delta\|\le h+O(n^{-1/5})`$. Their total length is

~~~math
        \ll (n+1/|\delta|)(h+n^{-1/5})
                 \ll n(\sqrt h+n^{-1/20}).
~~~

Apply the interval prime bound per class and sum to prove (8).

For each $w$ outside the small angular range, $`|1-w^q|\gg\|q\theta\|`$. After the exceptional primes have been discarded as above, integrate (8) at $h=e^{-s}$ for $\ln8\le s\le3\ln n$. The mean contribution to $\ln^-|1-w^q|$ is $O(1)$. Including the small angles by the norm bound, the mean absolute error in (3) is $O(f+H)=o(Q)$. Markov's inequality proves (3) after discarding a proportion $o(1)$.


## Disjoint masks retaining the leading term to within the drop

Fix a list $I$ of distinct positive slopes, possibly varying with the minimizing pair but chosen before $q$. Put $W=\sum_{v\in I}v$, $t=|I|$, and now suppose $\rho W\to0$. Fix any power of two $r\ge2$ with $\ln r=o(\ln(1/(\rho W)))$.

For a relative proportion $1-o(1)$ of primes $q$ as above, group the $q$ sites arbitrarily into groups of $r$ with a last shorter group allowed. They can be colored so each full group has all colors, no group repeats a color, and on **every** color $J$ and for **all** offsets the log support satisfies

~~~math
             \ln|\mathop{\mathrm{supp}}Y|\ge tqH-o(tQ).                  \tag{9}
~~~

In the cyclic quotient $R_q^I$ the matching upper bound is $tqH+o(tQ)$. In the original prime the upper bound is $t(qH+Q+o(Q))$. In fact for the full ordinary length-$`q`$ alphabet of signed differences the log count is at most $qH+Q+o(Q)$ too. To check this, use [the projected cube and radial estimates (5) and (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) at $\beta$ as in [the proof of (6)](all-short-strides-at-one-near-minimum-in-the-original-prime.md#preserving-the-excess-and-the-prime). The shift excess and radial sum at $q$ are at most those at $n$. Replacing digits $0,1$ by $-1,0,1$ uses the containing cube of side three instead of two in the unit-cell estimate, costing $O(f)=o(Q)$.

Here is a proof of (9). Start with the **unpermuted** simultaneous polynomial reading in

~~~math
        O=\mathbb Z[X]/(A),\qquad A=\prod_{v\in I}P_v .
~~~

For every $n/4\le m\le n$ let $S_m'$ be the log number of binary remainders at width $m$. We have

~~~math
               mHW\le S_m'\le mHW+O(tQ).                             \tag{10}
~~~

In fact $v\le W=o(1/\rho)$, so [degree preservation and the same-bits proof](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-same-bits-at-every-stride) apply. Each degree is $f$, the log measure is $vH$, and the upper bound there uses the shift excess at $n$ which bounds that at $m$. The joint projection lower bound applies at $m$ with the small threshold enlarged by a constant factor since $n/m\le4$. All these estimates also hold on any nonempty sublist.

Write $F_m$ for the full gcd for this remainder reading at width $m$ and threshold $\ln\sqrt2$, and $F_{\circ}=F_{n/4}$. The [full gcd estimates for a product](the-size-of-a-power-fiber-at-arbitrary-exponents.md#computing-the-projected-volume-and-the-joint-excess) give

~~~math
    A\mid F_m\mid F_{\circ},\qquad
    0\le X_m=S_m'-m\ln M(F_m)\ll tQ,\qquad
      \deg F_{\circ}\ll tQ,\qquad \ln M(F_{\circ})=o(1).
~~~

Here $A$ divides every relation, and padding the earlier minimizing lattice into the later one gives the second divisibility. The estimates use the actual log rate $S_m'/m\sim\rho W$ by (10). These full gcd, coloring and ideal arguments work in $O$ for the same reason as in the cited product proof. The integer relation lattice is saturated, the additive group is free of finite rank, Fourier inversion is on its character torus, multiplication by two is injective and shifting is invertible. Remainder maps have kernel the ideal of the defining monic polynomial. In particular the proofs of the two estimates below, through the displayed bounds cited there, use no irreducibility or field division.

Map $O$ onto $D_I$ by $X\mapsto (z^v)_{v\in I}$, denoting this quotient map by $\pi$. This is well defined because $P_v(z^v)=0$. For monic $G\mid F_q$ let $S_G$ count width-$`q`$ binary remainders modulo $G$ logarithmically. Set

~~~math
           U=\min_{G\mid F_q}\{S_G+\ln|\pi(G)D_I|\}.
~~~

By the [ideal fiber bound](all-ideals-at-a-single-slow-binary-word.md#passing-from-remainders-to-distinct-readings), at most $\exp(S_q'-U+o(tQ))$ distinct native readings have one fixed image. By the [one-per-group coloring (12)](common-signed-returns-after-splitting-every-group-of-sites.md#from-volume-to-ordinary-words-in-a-color) each color can retain at least $\exp(S_q'-o(tQ))$ native readings. Both error estimates here use the versions with $X_q$ in the proofs, since the logarithm of the inverse rate tends to infinity and dominates $\ln r$. Thus each color gives log support at least $U-o(tQ)$ after reduction. Offsets preserve this count by scaling the slots by units.

It remains to prove $U\ge tqH-o(tQ)$ uniformly in the divisors. For each $v$ divide $F_{\circ}$ by the full power of $P_v$ in it, obtaining $C_v$, and set

~~~math
           d_{v,q}=\ln|R_q/(C_v(z^v))|.
~~~

The same simultaneous surjection as in (4), now from $\mathbb Z[\beta^v]$, gives

~~~math
    \sum_q d_{v,q}\le\ln|\mathop{\mathrm{Res}}(P_v,C_v)|
             \le f\deg C_v\ln2+f\ln M(C_v)+(\deg C_v)vH
             \ll ftQ .
~~~

The middle inequality multiplies pairwise root distances using $|a-b|\le 2\max(1,|a|)\max(1,|b|)$. The mean over primes of $\sum_v d_{v,q}$ is therefore

~~~math
           \ll ft^2Qj/n\ll Q t^2\rho^{4/3}/T=o(Q),
~~~

since $t^2\le2W$. Discard another proportion $o(1)$ so the sum is $o(Q)$.

For any divisor $G$ in the minimum, let $I_0$ be the slots where $P_v\mid G$. Then $S_G\ge qH|I_0|$ by (10) on that sublist, with zero understood for an empty list. For each $v$ outside $I_0$, the polynomial $C_v$ is divisible by $G$ and vanishes in every other slot. Thus $\pi(G)D_I$ contains the direct sum of the corresponding single-slot ideals, with log size at least $(t-|I_0|)L_q-\sum_v d_{v,q}$. Now (3) proves the claimed bound on $U$ and hence (9).

## A consequence in the original prime alone

After choosing the coloring in (9), assign offsets separately in every color and mark any one slot separately in every color. There is a set $B\subseteq\mathbb F_p$ with

~~~math
                  \ln|B|\ge qH-(rt-1)Q-o(rtQ)                         \tag{11}
~~~

such that **every** $b\in B-B$ can be read in **each** color by a signed word supported on that color giving $b$ in the marked slot and zero simultaneously in all its other slots. In particular $rt=o(j)$ suffices to keep $(1-o(1))qH$ in the log count.

Indeed choose one binary reading vector on each color independently from its support. Record every unmarked entry, and record the differences of the marked entries from the first marked entry. There are $rt-1$ records, each taking at most $\exp(qH+Q+o(Q))$ values by the signed upper bound. The original tuple has at least $\exp(rtqH-o(rtQ))$ possibilities by (9). In a largest fiber let $B$ consist of the possible first marked entries. Each determines the tuple uniquely within that fiber. Subtracting two tuples using the corresponding binary words proves the assertion.

This leaves a finite obstruction to exclude. For example, take $I=1,\ldots,\lfloor\min(\rho^{-1/3},\sqrt j)\rfloor$ and a fixed number of colors. For a positive proportion of the auxiliary primes, it would suffice to find a grouping such that every coloring admits offsets and marks for which the logarithm of the number of common signed values is at most $(1-\epsilon)qH$ for some absolute $\epsilon>0$. The estimates above force the large common set and do not exclude its existence.
