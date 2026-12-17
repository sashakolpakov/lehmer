# How a small fair-bit entropy increment persists at other primes

For independent fair bits $`B_i`$, let $`F_j(z)`$ be the Shannon entropy in nats of $`\sum_{i=0}^{j-1}B_i z^i`$, let $`F_0(z)=0`$, and put $`b_j(z)=F_j(z)-F_{j-1}(z)`$. These quantities are determined by the cardinalities of the labeled binary fibers. Let $`Y_j(z)`$ be the number of distinct subset sums.

Fix $`0<\delta<1`$. At a sufficiently large odd prime $`p`$, put $`Q=\ln p`$, $`n=\lceil\log_2 p\rceil`$, and assume $`x\in\mathbb F_p^\times`$ satisfies $`\varphi(\mathop{\mathrm{ord}}_p x)>n/2`$. Suppose $`F_{n-1}(x)\le(1-\delta)Q`$, and put $`b=b_n(x)`$. There are positive constants $`b_0,c,C`$ depending only on $`\delta`$ such that, if $`b\le b_0`$, a monic irreducible nontorsion unit polynomial $`P`$ satisfies $`P(x)=0\bmod p`$. Each complex root $`\alpha`$ of this polynomial satisfies

~~~math
 \deg P\le Cnb,\qquad
 b_{2n}(\alpha)\le b+C b\exp[-\exp(c/b)],\qquad
 H:=\ln M(P)\le b+C b\exp[-\pi^2/(2e b)].                          \tag{1}
~~~

At **every** prime $`\ell`$ with a root $`y`$ of $`P`$ modulo $`\ell`$, and for **every** $`j\ge2n`$, one has $`b_j(y)\le b_{2n}(\alpha)`$. At that root the ordinary cardinalities satisfy, for $`j\ge2n`$,

~~~math
 \frac{\ln Y_j(y)}j
 \le b+C b\exp[-\pi^2/(2e b)]+\frac{\deg P}{j}\ln(2+4j).            \tag{2}
~~~

In particular an observed $`g=n^{-1}\ln Y_n(x)`$ small enough implies the entropy deficit and gives $`b\le g`$. Thus (2) propagates a possibly smaller rate measured from the same labeled words. A uniform positive lower bound for $`b`$ throughout the indicated entropy deficit remains open. [Earlier one-bit inverse and its asymptotic degree bound](../2026-12-12/when-one-extra-bit-determines-the-later-prime-cycle-growth.md#recovering-a-factor-from-one-bit)

## The native entropy comparison on a finite block

The increment $`b_j`$ is the mutual information of the fresh bit and the endpoint. Multiplying a block by $`z`$ and then prepending an independent bit shows $`b_{j+1}\le b_j`$ by data processing. Reduction from $`\mathbb Z[\alpha]`$ to a prime field is another data processing operation, so $`b_j(y)\le b_j(\alpha)`$. At the original odd prime $`b>0`$, since equality would force a probability distribution with dyadic masses to be invariant under a nonzero translation and thus uniform.

Use the stable filtration of the index-$`p`$ evaluation lattice in each width, with log-slope cutoff $`w=\gamma_\delta/b`$ for a sufficiently small constant $`\gamma_\delta>0`$. The high quotient ranks are at most $`L=\lfloor Q/w\rfloor`$. We recall why all ranks on $`2n\le m\le 2n+L+1`$ are positive under these finite hypotheses. Reduce $`b_0`$ to ensure $`L<n/2`$ and $`m\le3n`$ there. Write $`D=Q-F_{n-1}(x)\ge\delta Q`$. At a rank-zero width the digit-cube covering estimate gives entropy at least $`Q-D/4`$ with uniform digits of side $`2^s`$, where $`s\le C_\delta+C_1w`$. At the same width its entropy is bounded above by $`F_m(x)+3(s-1)\Delta_m`$ with $`\Delta_m\le2(F_{2m}(x)-F_m(x))\le2mb`$. Also $`F_m(x)\le F_{n-1}(x)+(m-n+1)b`$. The upper bound is therefore at most $`Q-D+C_2nb(C_\delta+1+C_1w)`$. Choose $`\gamma_\delta`$ small, then $`b_0`$ small, to put this below $`Q-D/4`$. [Digit-cube and covering estimates](../../research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md#from-an-unusually-small-increment-to-a-native-word)

The high ranks are nonincreasing on this interval. Some pair $`m,m+1`$ has common positive high rank $`k\le L`$. The low space at $`m`$ is spanned by consecutive shifts of a primitive polynomial of degree at most $`k`$ vanishing at $`x`$. Choose an irreducible factor $`P`$ that vanishes at $`x`$. For a complex root $`\alpha`$, each padded fair word of width $`r\le m`$ satisfies

~~~math
 0\le F_r(\alpha)-F_r(x)
   \le -k\ln\left(1-\exp[-e^{2w}/(4\pi e)]\right).                   \tag{3}
~~~

Indeed the projected word off the low space determines its native endpoint, and all projected points of a modular fiber differ by vectors of the high quotient lattice. The conditional entropy bound sums the Hellinger overlaps of the projected word with these translates. The rank-$`k`$ Gaussian estimate on the quotient then gives (3). This holds before deciding whether $`P`$ is monic or a unit, by divisibility over the rationals and Gauss's lemma. [Consecutive ranks and conditional entropy bound (4)](../../research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md#from-an-unusually-small-increment-to-a-native-word) · [Projected entropy proof](../../research/lehmer-mahler-measure/when-a-modular-binary-collision-is-already-an-algebraic-collision.md#decoding-the-native-value-of-an-ordinary-word)

Apply the upper comparison at $`r=2n`$ and the lower comparison at $`r=n-1`$. The $`n+1`$ successive native increments average at least $`b_{2n}(\alpha)`$, while all the modular increments on that interval are at most $`b`$. Hence

~~~math
 b_{2n}(\alpha)\le b+
   \frac{k}{n+1}\left[-\ln\left(1-\exp[-e^{2w}/(4\pi e)]\right)\right].
~~~

Here $`k\le Qb/\gamma_\delta`$, proving the first two bounds of (1). If $`P`$ were not a unit polynomial, all native binary words would be distinct: any nonzero difference, trimmed at its ends, is monic up to sign and has unit constant term, forcing the same properties for a primitive irreducible factor with nonzero constant term. Thus $`b_{2n}(\alpha)`$ would equal $`\ln2`$. For small $`b_0`$ this is impossible. A cyclotomic $`P`$ marking $`x`$ would have degree at least $`\varphi(\mathop{\mathrm{ord}}_p x)>n/2`$. This proves that $`P`$ can be chosen monic and nontorsion.

## The height and ordinary support of the same source

The decreasing native increments tend to $`s=\lim_j F_j(\alpha)/j`$. The native largest-atom bound gives $`s\ge(1-e^{-2H})/2`$. Together with the second estimate of (1) this first yields $`H=O_\delta(b)`$. The sharper native fair collision bound gives, for small $`H>0`$,

~~~math
 s\ge H-C_3 H\exp[-\pi^2/(2eH)].
~~~

Indeed Shannon entropy is at least the negative log collision probability. Apply the native full-word estimate for two fair words with stride parameter nearest to $`1/(2H)`$, discarding its nonnegative rank term. [Finite largest-atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Native collision estimate (3) and the optimized exponent](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

Since $`s\le b_{2n}(\alpha)`$, substitution first gives $`H\le b+O_\delta(e^{-c'/b})`$ for some $`c'>0`$. Where $`H>b`$ it follows that $`1/H=1/b+o_\delta(1)`$. Substituting again yields the last bound of (1), since the double exponential is smaller than $`\exp[-\pi^2/(2e b)]`$ for small $`b`$. Width monotonicity and reduction now give the stated increment at every later root. Finally, every native equality reduces, and counting the native endpoints in the archimedean box gives $`\ln Y_j(y)\le jH+(\deg P)\ln(2+4j)`$. This proves (2). [Uniform embedding count (8)](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md)
