# One binary word at every reciprocal rate stride

## Deleting positions in the original prime cycle

At $n=2^j$ take any minimizing prime and multiplier $p,x$ in the [single prime experiment](a-summable-comparison-on-a-single-prime-cycle.md#two-integer-minima-and-a-doubled-word). Thus $p$ has bit length $10n^2$, the order of $x$ is at least $10n^2$, and we minimize

~~~math
      t_j=\frac{\ln\det M+(n-\mathop{\mathrm{rank}}M)\ln\sqrt2}{n}
~~~

over these choices and sublattices $M$ of integer relations on $1,x,\ldots,x^{n-1}$ modulo $p$. The determinant is covolume in the span. The same $p,x$ are used for every stride at this index.

In the additive prime cycle put

~~~math
  A_j(q)=\sum_{0\le i<\lfloor n/q\rfloor}\{0,x^{qi}\},
   \qquad R_j(q)=1-\frac{\ln|A_j(q)|}{\ln|A_j(1)|}.
~~~

In particular $`0\le R_j(q)\le1`$. This is the fraction of log support lost on retaining only every $`q`$th position, even discarding the last incomplete block.

**Theorem.** The uniform positive exponential bound for ordinary subset sums at every sufficiently large prime and every multiplier of order at least its bit length is equivalent to

~~~math
  \boxed{\displaystyle
    \text{For some fixed prime }q,\qquad
          \sum_{j\ge1}\frac{R_j(q)}{j}=\infty .}                       \tag{1}
~~~

It is also equivalent to the same series with weights $j^{-\sigma}$ for any prescribed $`0<\sigma\le1`$. A single prime with partial sums of $`R_j(q)`$ growing faster than $O(\ln J)$ through index $J$ suffices. So does

~~~math
    \limsup_{z\uparrow1}
      \frac{\sum_{j\ge1}R_j(q)z^j}{\ln(1/(1-z))}=\infty
~~~

for one fixed prime. Omit any undefined initial indices.

More precisely, let $a=\tfrac12\ln(49/48)$. If the uniform bound fails, $`t_j\to0`$, and with a fixed absolute integer $K$,

~~~math
  \boxed{\displaystyle
  \max_{\substack{q\ {\rm prime}\\q\le a/t_j}} R_j(q)
                \ll 1-\frac{t_{j+K}}{t_j}.}                          \tag{2}
~~~

Thus even the sum of the simultaneous maxima through $J$ is $O(\ln J)$. In the other direction, if the uniform bound holds then for every sufficiently large fixed prime $q$ we have $`R_j(q)\ge1/2`$ eventually. All claims are uniform in the choices of ties. We have yet to prove divergence in (1).

## A high penalty on the same orbit

Assume $`t=t_j\to0`$. Write $`G=G_j`$ for the [polynomial of the last equal codimensions](no-prime-collisions-up-to-and-beyond-the-reciprocal-rate.md#a-uniform-statement-about-the-minimizing-polynomials) in $[n/2,n]$. Use the notation there, so $D=\deg G$, $h=\ln M(G)$, $Y=n(t-h)$ and $\ell=\ln(1/t)$. We have

~~~math
 D\ell\ll t^\delta Y,\qquad E_G(n)=Y+O(D),\qquad
            Y/(nt)\ll 1-t_{j+1}/t_j                                  \tag{3}
~~~

for an absolute $\delta>0$ by [the comparison at three widths (6)–(7)](a-summable-comparison-on-a-single-prime-cycle.md#the-same-polynomial-at-three-widths). Here $`E_F(v)`$ denotes the log volume of the first $v$ coefficient shifts of $F$ minus $`vH_F`$ with $`H_F=\ln M(F)`$.

Use the new codimension penalty

~~~math
                          s=nt/D\gg \ell t^{-\delta}.
~~~

For every width from $n$ through $2n$, the fitting shifts of $G$ give cost at most $4nt$, by (3) and concavity. Take greatest-rank minimizing lattices at penalty $s$. Their codimensions are at most $4D=o(n)$ and nonincreasing by [nesting under both paddings](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). They are saturated since the saturation index divides $p$ and is below $p$. Take the last $w\in[n,2n)$ with equal codimensions at $w,w+1$. As in [the two nested polynomials](which-factors-can-change-the-doubling-loss.md#the-two-nested-polynomials), the lattice $M'$ at $w$ consists of all fitting multiples of a primitive polynomial $F$. Nesting from the lower penalty at the original equal pair gives $F\mid G$. Normalize to monic. It vanishes at $x$ and has a nontorsion root since cyclotomic factors of degree at most $D$ cannot vanish at $x$ by the order bound. We have $`E_F(n)\ll nt`$ since $w-\deg F\ge n-D$ shifts have log volume at most $4nt$.

There exists an absolute $K$ such that

~~~math
      t_{j+K}>3t/4\quad\Longrightarrow\quad H_F=h .                   \tag{4}
~~~

In fact, if $B=G/F$ has a nontorsion root, [the quotient inequality (6)](which-factors-can-change-the-doubling-loss.md#a-fixed-future-drop) gives $`E_B(n)\ll nt`$. For either $P=B,F$ we then have $`E_P(2^K n)\ll nt`$ with a constant independent of fixed $K$ for sufficiently small $t$ depending on $K$. This is the logarithmic width comparison in the same proof. Trial at a nontorsion root of each gives

~~~math
      t_{j+K}\le\min(H_B,H_F)+O(2^{-K}t)\le t/2+O(2^{-K}t).
~~~

Here we used [the equality of the prime and native minima](a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima). Fix $K$ sufficiently large. We may increase it to ensure $h\ge t/2$ whenever the premise of (4) holds, by the same trial at $G$.

## The cost of projecting a binary fiber

Let $\Lambda$ be the kernel at $w$ and $Q$ its orthogonal projection off the span of $M'$. Every rank $r$ sublattice of $Q$ has determinant at least $e^{sr}$ by lifting and adjoining $M'$. Thus $e^{-s}Q$ is weakly stable, of rank at most $4D$. By the [Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice),

~~~math
 \begin{aligned}
 \ln\#\{y\in Q:\|y\|\le\sqrt n\}
 &\le ne^{-s}+\ln\sum_{y\in Q}\exp(-e^{-s}\|y\|^2)
 \\ &\le ne^{-s}-4D\ln(1-\exp(-c e^s))\ll D
 \end{aligned}                                                       \tag{5}
~~~

for an absolute $c>0$. For the last inequality $ne^{-s}/D=s e^{-s}/t=o(1)$ by (3).

For any binary mask in the first $n$ positions, subtract a fixed word from all the words giving a particular residue in the prime cycle. The differences project into the ball in (5). Two differences with equal projection differ by an element of $M'$ by primitivity in $\Lambda$. Thus the number of distinct remainders modulo $F$ over any one residue is at most $e^{O(D)}$.

## The count at every short stride

Suppose (4) applies. For a prime $q\le a/t$ let $P$ be the monic polynomial of least degree with $F\mid P(T^q)$. By [injectivity on all nontorsion roots](no-prime-collisions-up-to-and-beyond-the-reciprocal-rate.md#a-uniform-statement-about-the-minimizing-polynomials) of $G$, the same holds for its divisor $F$, and

~~~math
                             H_P=qh\le a.
~~~

The remainder of $U(T^q)$ modulo $F$ carries exactly the remainder information of $U(T)$ modulo $P$, by the maximum multiplicity rule at each image. By [binary support (2)](one-alphabet-for-all-finite-lists-of-simultaneous-readings.md#the-cost-of-the-union-of-the-roots) at length $m=\lfloor n/q\rfloor$, there are at least $e^{mqh}$ such remainders. To recall the volume argument, multiplication by $T$ in the real quotient on the contracting roots of $P$ has determinant of modulus $e^{-qh}$. The infinite binary expansion set there has positive volume by the binary rounding theorem. Its $m$-prefixes cover it by translates of its contracted copy of relative volume $e^{-mqh}$. Applying (5) gives

~~~math
    \ln|A_j(q)|\ge mqh-O(D)\ge nh-O(D).                               \tag{6}
~~~

The last incomplete block costs at most $qh\le a$. The same bound holds at stride one. Conversely $G(x)=0$ in the prime cycle, so the [recurrence volume estimate (1)](the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) gives

~~~math
                       \ln|A_j(1)|\le nh+O(Y).
~~~

Since $h\ge t/2$ and $D=o(nt)$, these estimates give (2) by (3). If the premise of (4) fails, the trivial bound $`R_j(q)\le1`$ suffices.

## Partial sums and Abel means

By the [degree bound at the minima](which-factors-can-change-the-doubling-loss.md#omitting-the-exceptional-indices), $`t_j\gg(\ln j/j)^3`$ at small rates. Thus (2) gives, starting sufficiently late,

~~~math
  \sum_{j\le J}\max_{q\le a/t_j,\ q\ {\rm prime}}R_j(q)
    \ll\sum_{j\le J}\ln(t_j/t_{j+K})=O(\ln J)
~~~

by telescoping. Every fixed prime eventually occurs. Summation by parts gives convergence with each weight $j^{-\sigma}$ for $\sigma>0$. More generally (1) works with any decreasing positive weights $`w_j`$ such that $`\sum w_j=\infty`$ and $`\sum w_j/j<\infty`$. Indeed the partial sums of the losses are bounded by a constant times the partial sums of $1/j$, so the same comparison holds after weighting by summation by parts. For example one may use $`1/(\ln j\,(\ln\ln j)^{1+\epsilon})`$ starting at $j\ge3$, for every $\epsilon>0$.

The Abel series at $z$ is $(1-z)$ times the generating function of the partial sums, hence $`O_q(1+\ln(1/(1-z)))`$ by concavity of the logarithm.

If the uniform bound holds, $`t_j`$ decreases to a positive limit $\tau$ by the identification of the minima. The [binary comparison (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives $`\ln|A_j(1)|\ge nt_j/48`$. But $`\ln|A_j(q)|\le n(\ln2)/q`$. Thus $q\ge96(\ln2)/\tau$ gives $`R_j(q)\ge1/2`$. This proves all the tests.

## Beyond the reciprocal rate

On indices satisfying (4), there is a second conclusion for every prime $q\le cn/D$, decreasing the constant $c$ of the injectivity theorem to at most one. On any nonempty $I\subseteq[0,\lfloor n/q\rfloor)$ let $`B_I`$ be the number of subsets giving a most frequent value of $`\sum_{i\in I}u_i x^{qi}`$. Uniformly,

~~~math
        \frac{\ln B_I}{|I|}
             \ll (1+b)e^{-2b},\qquad b=qh.                  \tag{7}
~~~

In particular the largest multiplicity is subexponential in $`|I|`$ when $qt\to\infty$. The range contains $q$ of order $t^{-1-\delta/2}$ by (3).

Indeed every rank $r$ sublattice of the kernel on $I$ has determinant at least $e^{br}$. Here $qh\le q t\le s$. Embed the mask by zero padding and project off $M'$. The image has determinant at least $e^s$ to the power of its rank. The kernel of this projection consists of words $U(T^q)$ divisible by $F$, so in the compressed coordinates they are multiples of $P$. Here again $`H_P=qh`$. In a basis echeloned by increasing degree each orthogonal residual is a real multiple of $P$ with nonzero integral leading coefficient. Jensen and Parseval give norm at least $e^{qh}$. Multiplication of the two determinant bounds proves the assertion. Differences from one word in a largest class have norm at most $`\sqrt{|I|}`$. Repeat (5) on this mask lattice with exponent $C(1+b)e^{-2b}$ in place of $e^{-s}$. The Gaussian term divided by $`|I|`$ is bounded by $-\ln(1-e^{-cC(1+b)})$, proving (7) for sufficiently large absolute $C$.

The exceptional indices excluded by the premise of (4) number $O(\ln J)$ through $J$ by the same telescoping estimate. Thus the two parts describe retention of almost the entire logarithmic support at small strides and near maximal entropy per retained bit at larger strides, in the very same prime cycles.

## Several prime factors in the stride

There is a useful extension for (2) and (7). In the maxima and the ranges for these two bounds one may also take **all odd integers** $q>1$ such that

~~~math
                 \gcd\left(q,\prod_{p\mid q,\ p\ {\rm prime}}(p-1)\right)=1.
                                                                        \tag{8}
~~~

This includes odd prime powers and products of any powers of odd primes from one interval $[Q,2Q)$. In (7) one may need to decrease $c$ and increase $K$ by absolute amounts. In particular only one prime cycle is needed for all these strides simultaneously.

Here is the additional injectivity argument. It suffices to rule out collisions along a sequence with $t\to0$, $h\ge t/2$ and $qD=o(n)$. This gives some absolute $c>0$ under the premise of (4), as the trial at $G$ gives $h\ge t/2$ there. The full range of (2) satisfies $qD=o(n)$ by (3).

Use the notation of the [prime proof](no-prime-collisions-up-to-and-beyond-the-reciprocal-rate.md#all-the-layers-at-one-width), replacing $q$ by a least colliding divisor. The prime theorem allows us to suppose $q$ composite. Two distinct nontorsion points in one fiber differ in position by a unit modulo $q$, since otherwise a proper divisor gives a collision. Hence the maximal nontorsion occupancy $r$ satisfies $`2\le r\le p_0`$, the least prime divisor of $q$.

We need a choice of center for every possible top $r$ set $S$ of such positions, equivariant under all invertible affine maps of $\mathbb Z/q$. Its stabilizer $H$ acts faithfully on $S$ since two positions at unit distance determine an affine map. No nonidentity translation stabilizes $S$, since its translation parameter would be a unit and then $S$ would be the whole space.

In fact $`|H|`$ is coprime to $q$. Otherwise for a common prime $p$, faithful action gives $`p\le r\le p_0\le p`$. Take an element $g(x)=a x+b$ of order $p$ by Cauchy's theorem. Its multiplier has order $p$ by exclusion of translations. The order of the unit group and (8) thus imply $p^2\mid q$. Also $a\equiv1\bmod p$. At a moved point $x\in S$, $u=g(x)-x$ is a unit. Since $p$ is odd,

~~~math
             0=g^p(x)-x=u(1+a+\cdots+a^{p-1})\equiv up\bmod p^2 ,
~~~

a contradiction. For one representative of each affine orbit of sets, average $g(0)$ over $g\in H$ modulo $q$. This is a fixed point for $H$, so it extends to an equivariant center on the whole orbit.

In [the quadratic comparison (7)–(10)](no-prime-collisions-up-to-and-beyond-the-reciprocal-rate.md#comparing-with-a-centered-polynomial) use this center and set both the gap and the centered weight to zero on torsion labels. The dot product bound is unchanged because different centers imply different top sets, and all formulas through (9) work for arbitrary integer strides. In (10) the subtracted square is now

~~~math
                           \|\nu_{N_r(T^q)}\|^2 .
~~~

Write $`V=\nu_{C_r(T^q)}`$. By (9) of the prime proof, $`\|V\|^2=o(qX)`$ and $`\|\omega_r\|^2=O(qX)`$ with $X=Y+Dqh=O(nt)$. Keep the positive $`r`$th square to obtain

~~~math
        \|\omega_r\|^2-\|\omega_r-V\|^2\ge-o(qX).
~~~

The centered polynomial still has log measure at most $h/r$ and a nontorsion root. Thus (10) gives $nh\le o(X)+O(D(1+qh)+Z/L)=o(nt)$, contradicting $h\ge t/2$. This proves the extension.
