# Recovering an integer from splitting primes of binary sources

Let $`r\to\infty`$ and $`X\to\infty`$ with $`r\log r\le a\log\log X`$ for a fixed $`0<a<1`$. Choose a list of nontorsion, power-stable reciprocal units of degree $`2r`$ and Mahler measure at most a fixed $`B`$. Power-stability means that every positive power generates the same number field. The list may depend on the dyad $`X<p\le2X`$ and is fixed before testing its primes. Identify two entries when some conjugates have equal nonzero integral powers. Write $`\mathcal P`$ for the minimal polynomials of one representative per resulting Galois orbit of multiplicative lines. Write $`F_P`$ for the splitting field of $`P`$, $`N_P=[F_P:\mathbb Q]`$ and $`W=2^r r!`$.

Let $`\delta_X`$ be the fraction of primes in this dyad splitting completely in at least one $`F_P`$. Uniformly in the choice of list,

```math
                  W\delta_X=\sum_{P\in\mathcal P}\frac W{N_P}+o(1).
                                                                         \tag{1}
```

Every summand is a positive integer. Thus, for all sufficiently large $`r`$ in this range, the nearest integer to $`W\delta_X`$ recovers the sum exactly, including zero for the empty list. The signed Galois action on the $`r`$ inverse pairs embeds in the group of order $`W`$, so $`N_P\mid W`$. Also, if $`u^i=v^j`$ for nonzero integers $`i,j`$ and both units are power-stable, then $`\mathbb Q(u)=\mathbb Q(v)`$. Hence representatives of a single orbit give the same normal closure. [Primitive sources and their stable fields](counting-multiplicatively-unrelated-exceptions-in-a-prime-cycle.md#the-smallest-measure-and-degree-on-one-line)

## Complete splitting for one source

Put $`Y=\log X`$. Stirling's formula gives $`N_P\le W\le Y^{a+o(1)}`$. Adjoining each conjugate costs at most $`\log|\mathrm{disc}(P)|/(2r)`$ in the logarithm of the root discriminant, by the different bound at that root. Mahler's bound gives $`\log|\mathrm{disc}(P)|\le 2r\log(2r)+O_B(r)`$. Thus $`\log(|\Delta_{F_P}|N_P^{N_P})\le Y^{a+o(1)}`$, uniformly over the list. [The discriminant calculation for a tuple of roots](the-prime-tail-for-many-visible-lines-from-one-binary-source.md#counting-ordered-tuples-using-prime-ideals)

Reciprocity also bounds the conductor of a possible exceptional quadratic character. Write $`P(Z)=Z^r f(Z+Z^{-1})`$. Factoring into quadratics $`Z^2-tZ+1`$ over the trace roots gives

```math
 |\mathrm{disc}(P)|=|P(1)P(-1)|\,|\mathrm{disc}(f)|^2,\qquad
 \mathrm{rad}(|\mathrm{disc}(P)|)
       \le\sqrt{|\mathrm{disc}(P)P(1)P(-1)|}
       \le \exp(r\log r+O_B(r)).
```

Indeed the resultant of two of those quadratics is the square of the trace difference, and $`|P(\pm1)|\le 2^{2r}B`$. Every ramified prime of $`F_P`$ divides $`\mathrm{disc}(P)`$. If its zeta function has an exceptional zero $`\beta>1-1/(16\log|\Delta_{F_P}|)`$, Stark's quadratic descent for normal fields places it in a quadratic field of conductor $`q\le8\,\mathrm{rad}(|\mathrm{disc}(P)|)`$. In this field $`1-\beta\gg(\sqrt q+\log(2q))^{-1}`$. In either range for a possible zero, $`(1-\beta)Y\ge Y^{1-a-o(1)}`$. [Stark, Lemma 10](https://doi.org/10.1007/BF01405166) · [Thorner and Zaman, (1.4) and Theorem 1.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=4)

Apply the latter theorem to the identity class at $`X`$ and $`2X`$ and subtract. Its two relative error terms and the exceptional logarithmic integral each cost $`O(\exp(-Y^{c_a}))`$ for some $`c_a>0`$. The ordinary prime number theorem with its classical error gives the same precision for the dyadic denominator after decreasing $`c_a`$. Hence the single-field proportion is $`N_P^{-1}(1+O(\exp(-Y^{c_a})))`$. Dubickas and Konyagin's inequality (5) bounds the number of candidate polynomials by $`\exp(O_B(r))`$. Even after summing over the list and multiplying by $`W`$, these errors tend to zero. [Dubickas and Konyagin, inequality (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

## Controlling simultaneous splitting at the integer scale

Let $`K_Q`$ be the normal closure of the trace field of $`Q`$. Its group on the $`r`$ inverse pairs has unique minimal nontrivial normal subgroup $`D_Q=A_s^t`$, with $`s=r/t`$ and $`t\ll_B(\log(3r))^{212}`$. In particular this group has no nontrivial normal 2-subgroup. Distinct line orbits of the same sufficiently large degree have incomparable trace splitting fields. The latter fact uses recovery of the trace action from the group and the two-variable height bound for roots on distinct lines. If $`K_Q\subset F_P`$, the elementary abelian kernel of the action of $`\mathrm{Gal}(F_P/\mathbb Q)`$ on its trace roots would map to a normal 2-subgroup of $`\mathrm{Gal}(K_Q/\mathbb Q)`$. The map would therefore factor through $`\mathrm{Gal}(K_P/\mathbb Q)`$, giving $`K_Q\subseteq K_P`$, a contradiction for distinct representatives. Thus the action over $`F_P`$ on the trace roots of $`Q`$ contains $`D_Q`$. [Incomparability and the unique minimal normal subgroup](prime-density-separating-bounded-reciprocal-measures.md#alternating-groups-in-the-two-galois-fields) · [Independent block actions](independent-alternating-actions-on-all-blocks.md)

The same alternating subgroup for $`P`$ gives $`\log N_P\ge r\log r-O_B(r\log\log r)`$. In particular $`\log(W/N_P)\le C_B r\log\log r`$ for large $`r`$. Choose $`K>C_B+3`$ and set $`h=\lceil K r\log\log r/\log r\rceil`$. In the blocks of $`Q`$ choose an ordered tuple of $`h`$ distinct trace roots, using at most $`\lfloor s/2\rfloor`$ positions from each block. This is possible as $`h=o(r)`$ and $`s\to\infty`$. Let $`E`$ be $`F_P`$ with these $`h`$ trace roots adjoined. Since each alternating factor is transitive on ordered tuples of up to $`s-2`$ distinct entries, this gives

```math
  [E:F_P]\ge (s/2)^h\ge\exp\big((K-o(1))r\log\log r\big),\qquad
  [E:\mathbb Q]\le N_P r^h\le Y^{a+o(1)}.
```

For the upper bound use $`h\log r=O_B(r\log\log r)=o(r\log r)`$. To bound the discriminant, adjoin one oriented root of $`Q`$ above each chosen trace root. The root discriminant of $`E`$ is at most that of this larger compositum, so its logarithm exceeds that of $`F_P`$ by at most $`h\log|\mathrm{disc}(Q)|/(2r)`$. Hence the trivial extension $`E/E`$ is in the range of Thorner and Zaman's upper bound, which counts $`O(X/\log X)`$ prime ideals of norm at most $`2X`$, uniformly. A prime splitting completely in both source fields supplies $`[E:\mathbb Q]`$ degree-one prime ideals to this count. Thus the proportion splitting in both, multiplied by $`W`$, is at most

```math
             O\!\left(\frac{W}{N_P}\exp(-(K-o(1))r\log\log r)\right).
```

Summing over at most $`\exp(O_B(r))`$ ordered pairs gives $`o(1)`$. The first two inclusion-exclusion bounds now prove (1). The condition $`r\to\infty`$ matters here because splitting in two fields of fixed degree can contribute a positive proportion.

## A binary test at a prescribed degree and width

Fix an integer $`b\ge16`$, let $`\gamma=(\log 2)/b`$, and fix $`0<\kappa<\gamma`$. For each positive integer $`r`$, put

```math
        m=\left\lceil\frac{r\log(2r)}{\kappa}\right\rceil,\qquad
        X=2^{(5/4)2^m}.
```

Every prime of this dyad has $`m=\lfloor\log_2 L\rfloor`$ for its bit length $`L`$, and $`r\log r/\log\log X\to\kappa/\log2<1`$. Use all power-stable reciprocal nontorsion units $`u`$ of degree exactly $`2r`$ for which the ordinary binary support satisfies $`|S_m(u)|^b\le2^m`$. This test always implies $`\log M(u)\le4\log(4)/b`$ by the finite dissociation bound, so the preceding uniform measure cap applies. Keep one qualifying polynomial per Galois orbit of lines. [Finite support and measure bound](a-polynomial-time-count-of-slow-subset-sum-families-in-a-prime-cycle.md#why-the-shorter-test-suffices-at-every-prime)

Let $`\delta_{b,\kappa}(r)`$ be the proportion of primes in this dyad at which one qualifying polynomial splits into $`2r`$ distinct linear factors and every root of that polynomial has multiplicative order at least $`L^2`$. One may use all qualifying polynomials or a single qualifying representative per orbit. Both proportions satisfy (1) with the same integer on the right. Indeed every possible representative is included in the $`\exp(O_b(r))`$ count. For a root $`u`$ of any one such polynomial, the nonzero integer $`N_{\mathbb Q(u)/\mathbb Q}(u^j-1)`$ has log absolute value at most $`2r\log 2+j\log M(u)`$. Sum through $`j\le(\log_2(2X)+1)^2`$. The number of primes lost to low orders over all representatives is at most $`\exp(O_b(r))(\log X)^{O(1)}`$. Even multiplied by $`W`$ and divided by the number of primes in the dyad this tends to zero. Discriminant primes lie below $`X`$ for all large $`r`$. Every linear root has the same width-$`m`$ binary partition as its native conjugate, by the signed-word norm bound $`m^{2r}M(u)^{m-1}<X`$.

It follows that **Lehmer's conjecture is equivalent to the existence of** $`b\ge16`$ **and** $`0<\kappa<(\log 2)/b`$ **for which**

```math
               \limsup_{r\to\infty}2^r r!\,\delta_{b,\kappa}(r)<1 .
                                                                         \tag{2}
```

If there is a positive Mahler gap, choose $`b`$ so that $`4\log(4)/b`$ is below it. The qualifying list is empty at every degree. If the gap fails, take a sequence of power-stable reciprocal primitive units with degree $`2r\to\infty`$ and $`\log M(u)\to0`$. The binary zonotope bound gives

```math
 \frac{\log|S_m(u)|}{m}
 \le \log M(u)+\frac{2r}{m}\log\!\left(e\!\left(1+\frac{m}{2r}\right)\right)
                   +\frac{r\log(2r)}m
 \le \kappa+o(1)<\gamma.
```

Thus the list is nonempty along this sequence for every permitted $`b,\kappa`$, and the integer in (1) is at least one. This proves the failure of (2) on that sequence. The integer weights individual splitting-field indices, so it can exceed the number of represented source orbits. [Power-stable reciprocal sources and the zonotope estimate at this width](a-polynomial-time-count-of-slow-subset-sum-families-in-a-prime-cycle.md#realizing-the-near-linear-count-at-the-primes-own-width)
