# A linear count at the minimum rate of a larger prime cycle

## A finite comparison of ordinary subset sums

For a bit length $m$ let $s(m)$ be the minimum, over $m$-bit primes and multipliers of order at least $m$, of the log number of ordinary subset sums of the first $m$ powers divided by $m$.

Take a prime $p$ of bit length $n$ and any $x$ of order at least $n$ modulo $p$. Write $S(I)$ for the log number of ordinary binary sums on positions $I\subseteq[0,n)$. Select $q$ by [the two one-row counts](an-abel-bound-for-the-first-slow-progression-of-rows.md#two-counting-polynomials-in-the-prime-cycle). Thus among the first primes above $\sqrt n$ and $2\sqrt n$ choose the one maximizing $S(q[0,L))/L$ with $L=\lfloor n/q\rfloor$, breaking ties toward the smaller one.

**Theorem.** Put $`m_n=\lceil n(\ln n)^{10}\rceil`$ and $`\sigma=s(m_n)`$. For any $A>0$, let $`N_A(t)`$ count the nonzero steps $a\bmod q$ for which **some** nonempty $I\subseteq[0,n)$ supported in a translate of $a[0,t)\bmod q$ satisfies

~~~math
                           S(I)\le A\sigma |I| .
~~~

For all large $n$, integers $1\le t\le q$ and $A\sigma\le c$ with a sufficiently small absolute $c$,

~~~math
      \boxed{\displaystyle
                     N_A(t)\ll A\ln(2+A)\,t .}                       \tag{1}
~~~

One may choose the translate and all deletions separately for each step. In particular the estimate holds for the first slow prefix in the ordered-row experiment. At each fixed $A$ there is no growing logarithmic factor in $t$.

To compare with the [Abel criterion (1)](an-abel-bound-for-the-first-slow-progression-of-rows.md#the-two-directions-of-the-test), this theorem gives a linear bound when the threshold tracks $\sigma$. That criterion requires a fixed positive threshold. If $\sigma$ tends to zero then keeping $A\sigma$ fixed costs the growing factor $A\ln(2+A)$ here. The final section gives the threshold for the leading constant at any fixed $A>1$.

## Small specializations with controlled measure

Write $h$ for the minimum positive log Mahler measure of an algebraic unit of degree at most $`D_n=\lfloor n(\ln n)^6\rfloor`$. By the [degree bound (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime),

~~~math
                         h\gg(\ln\ln n/\ln n)^3 .
~~~

Also $\sigma\le 2h$ for sufficiently large $n$. For $h\ge\ln\sqrt2$ this is trivial. Otherwise take a unit attaining $h$, of degree $`d\le D_n`$. At $`m=m_n`$ the [uniform prime comparison](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#exact-comparison-and-the-exceptional-set) applies since $d\ln(2d)=o(m)$ and $h$ is bounded. The norm of any of its first $m-1$ positive powers minus one has log absolute value at most $`d\ln 2+mh<(m-1)\ln2`$, so a reduction at such an $m$-bit prime has order at least $m$. The log count at the unit is at most $mh+O(d\ln(2m))$ by [the embedding box argument for (7)](../2026-12-21/a-totient-obstruction-at-minimizing-multipliers.md#charging-the-exceptional-bands), and reduction can only lower it.

Use $m(F)$ for log Mahler measure in all variables. We claim that for every primitive irreducible integral Laurent polynomial $F(T,Z)$ of exponent spans at most $100\sqrt n$ with $m(F)>0$,

~~~math
                              m(F)\ge h/2 .                           \tag{2}
~~~

Set both lowest exponents to zero by a Laurent monomial shift and write $`F=F_0(T^{2^l},Z^{2^l})`$ with $l$ maximal. This preserves log measure. For just one active variable, a nontorsion root gives the claim if the endpoints have modulus one, and otherwise Jensen or reversal gives $m(F)\ge\ln2$. Here $`h<\ln 2`$ by the unit polynomial $X^2-X-1$. For two active variables we find coprime positive integers $r,s$ with $r\le2$ and $\sqrt n(\ln n)^4\le s\le\sqrt n(\ln n)^4+2$ such that $`F_0(X^r,X^s)`$ has a nonzero nontorsion root.

Here are details of the [torsion avoidance argument](../2026-12-18/compressing-the-parameters-of-a-system-of-sparse-relations.md#a-small-specialization-with-a-nontorsion-root). Choose signs $`\tau=(\tau_1,\tau_2)`$ for which $`F_0(\tau_1 T,\tau_2 Z)`$ is nonassociate to $`F_0`$, possible by maximality of $l$. With $X=(T,Z)$ use the three polynomials

~~~math
           F_0(\tau X),\qquad F_0(X^2),\qquad F_0(\tau X^2).
~~~

Each is coprime to $`F_0`$. As in the cited argument, divisibility for a signed squaring would make the zero set invariant in the forward direction. Iteration forces two leading monomial moduli to agree at every point, and then a quotient of two monomials is constant on a component by the open mapping theorem. Such a component must be a monomial level set with torsion value by finiteness of the component orbit. Rational irreducibility would force measure zero.

Take $`r\in\{1,2\}`$ and $s$ in the stated interval with parities giving the signs. They are coprime since the signs are not both positive. Put $`D_T=\deg_T F_0`$ and $`D_Z=\deg_Z F_0`$. Each nonzero resultant in $Z$ of $`F_0`$ with one of the three auxiliary polynomials has degree at most $`4D_TD_Z`$ in $T$ by homogeneity.

If a torsion root $\zeta$ of $`F_0(X^r,X^s)`$ has multiplicity $`l_0`$, at least one of the three auxiliary specializations vanishes there with multiplicity at least $`l_0`$. Indeed according as the order is odd, divisible by four or twice odd, the conjugate $\zeta^2$, $-\zeta$ or $-\zeta^2$ has the same multiplicity in the original specialization. The corresponding power map is unramified at $\zeta$. The resultant evaluated at $T=X^r$ is a polynomial combination of the two specializations by the resultant identity. Hence its order at $\zeta$ is at least $`l_0`$ too. Summing over the three resultants bounds the **total multiplicity** of torsion roots by $`12rD_TD_Z`$. The specialization has exponent span at least $`sD_Z-rD_T`$, strictly larger for large $n$. Consequently it has a nonzero nontorsion root.

The specialized polynomial has degree at most $`sD_Z+rD_T\le D_n`$, so its log measure is at least $h$ by factoring and applying the endpoint argument. On the other hand,

~~~math
        m(F_0(X^r,X^s))\le m(F_0)+\frac{\deg_T F_0}{s}\ln 2 .        \tag{3}
~~~

Indeed on the unit circle first fix $Z=X^s$. The $s$ values of $X^r$ are the full set of roots of $T^s=Z^r$. Averaging $`\ln|T-w|`$ over them gives $`s^{-1}\ln|Z^r-w^s|\le\ln^+|w|+(\ln2)/s`$. Factor $`F_0(T,Z)`$ in $T$ and integrate this bound in $Z$. The exceptional base points where the degree drops are null. Since $`D_T/s\ll(\ln n)^{-4}=o(h)`$, this proves (2).

## A variable slope on bounded positions

Let $\alpha$ be a nontorsion unit reducing to $x$, of degree at most $n$, and suppose

~~~math
         0\lt H=\ln M(\alpha)\le1,\qquad b=\ln M(\alpha^q)\ge qh .
~~~

For $`0<v\le\ln\sqrt2`$ let $`B_t(v)`$ count the nonzero steps for which some nonempty mask in $[0,n)$ on a translate of the first $t$ rows has a positive-rank lattice of relations at $\alpha$ of slope at most $v$. Here slope is the log covolume divided by the rank. We prove

~~~math
         B_t(v)\ll \frac{qvt}{b}\ln(2+v/h).                         \tag{4}
~~~

We give the modifications to the [nested-factor proof of (2)](nested-factors-and-shorter-progressions-of-rows.md). If $`v<H`$ there is no such lattice, by echelon reduction in the original positions and Jensen with the minimal polynomial of $\alpha$. Otherwise $b\le qH\le qv$. Thus for $R=\lfloor b/(4vt)\rfloor$ we have $Rt\le q/4$. The single-row lower bound $b$ excludes $t=1$ when $b>v$. The case $b\le v$ is trivial in (4).

Take $R\ge2$, the other cases being immediate. Write the positions as $i=u+ea+qj$ with the translate $u$ and step $a$ represented in $[0,q)$, $`0\le e<t`$. Now $`|j|\le n/q+q+1\le 6\sqrt n`$. Dividing out the common initial power of $\alpha$ leaves exactly the polynomial encoding used in [the nesting argument](nested-factors-and-shorter-progressions-of-rows.md#comparing-the-lists-at-a-common-center). Use the minimum slope on the chosen mask, at most $v$. The shifted determinant upper bound is $2vRt(J+O(1))$ as required. The conclusion about nested lists holds without change. In each descent retain the actual subset of positions in $[0,n)$, absorbing the initial row of a subsequence into its translate. Thus all masks stay within the original word throughout the induction.

The essential change concerns the two uses of a Mahler lower bound. We check the degrees in both variables.

* For a step $a$, the fixed vanishing factor $`F_a`$ has $`m(F_a)\le v`$ and $T$-span at most $12\sqrt n$ by divisibility of the encoded lattice vectors. The [prime label argument](nested-factors-and-shorter-progressions-of-rows.md#prime-labels-and-the-cost-at-a-step) gives $B^M=T^e V$ for a root $V$ of $`F_a`$, with $M$ the product of all the primes charged to that step. It gives $`m_B=m(F_a)/M>0`$. Replace $B$ by an integral monomial twist so $`0\le e<M`$. Its primitive minimal polynomial has root degree $`\deg_Z F_a\le q`$ since $K(B)=K(V)$. Its polynomial after powering all roots by $M$ equals $`F_a(T,T^{-e}Y)`$ up to a Laurent unit. By [the power formula](a-mahler-bound-in-one-variable-with-unrestricted-coefficients.md#powers-and-products), powering multiplies the $T$-span exactly by $M$ (the two extreme coefficient polynomials stay nonzero). Thus the $T$-span before powering is at most $(12\sqrt n+e q)/M\le16\sqrt n$. Equation (2) now gives $M\le2v/h$. In particular the log weight charged to the step is $O(\ln(2+v/h))$.
* In the [integer-label argument](nested-factors-and-shorter-progressions-of-rows.md#integer-labels-with-large-prime-factors), $U$ is a root of a common factor $G$ of polynomials obtained by substituting $T^{-l}Y^r$ for $Z$, with $`|l|\le r\le R`$. Hence $`\deg_Y G\le Rt`$ and the $T$-span is at most $12\sqrt n+Rt\le 16\sqrt n$. If a prime $`p_0\le R`$ has a partial degree drop or no drop at $U$, norm descent gives $`W^{p_0}=U^{p_0}`$ and $`m_{U^{p_0}}=p_0 m_W`$ as there. The polynomial of $W$ after powering by $`p_0`$ divides $`G^{[p_0]}(T,Y)`$, since $`K(W)=K(U^{p_0})`$. As the powering operation multiplies both $T$-spans by $`p_0`$ and preserves both root degrees, the original spans for $W$ are bounded by those for $G$. We have $`0<m_{U^{p_0}}\le v`$ whenever this prime divides the reduced label in that argument. Thus (2) gives $`p_0\le 2v/h`$.

For clarity put $D=\ln(2+v/h)$ and choose $`z_0=C(2+v/h)^2`$ with an absolute constant $C$ sufficiently large. Then $`\ln z_0\asymp D`$ and $`D/z_0`$ is uniformly small. With $`\mu_t=B_t(v)/q`$, the same [prime recurrence (5)](nested-factors-and-shorter-progressions-of-rows.md#the-recurrence) applies for $R\ge C' D$. That recurrence is

~~~math
       \mu_t\ll \frac{\ln R}{R}+\sqrt{\mu_{\lceil t/(\delta R)\rceil}}
~~~

for fixed $\delta>0$. For $`R<z_0^{C_0}`$ the first term is $O(D/R)$. For $`R\ge z_0^{C_0}`$, all prime factors of the sieved labels exceed $2v/h$, so the [integer-label bound (6)](nested-factors-and-shorter-progressions-of-rows.md#integer-labels-with-large-prime-factors) gives

~~~math
       \mu_t\ll D/R+
            D\sum_{z_0\lt p_0\le R,\ p_0\ {\rm prime}}
                      \mu_{\lceil t/p_0\rceil}/p_0 .
~~~

Inducting with $`\mu_t\le C_1 Dvt/b`$, the shorter lengths in the first bound contribute $`O(\sqrt{C_1D}/R)`$, and in the second contribute $`O(C_1D^2/(Rz_0))`$. Choose $C$ first to absorb the second contribution, then $`C_1`$ large enough for the first and for $`R<C'D`$. This proves (4).

## The comparison and a retention estimate

If any mask in the theorem exists, the [covering bound (2)](an-abel-bound-for-the-first-slow-progression-of-rows.md#the-two-directions-of-the-test) gives $S([0,n))/n\le192 A\sigma$. The choice of $q$ and the [common lift](arithmetic-progressions-of-residue-classes-at-every-slow-multiplier.md#one-lift-and-the-two-cases) give the unit used in (4), with $b\ge qh$ by the norm argument. At penalty $u=\ln\sqrt2$, [the lattice comparison (1)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives a cost at most $`48A\sigma |I|`$ at the lift. Taking $c$ small, the minimizing lattice has positive rank and slope at most $`v=48A\sigma<u`$. Since $\sigma\le 2h$, equation (4) proves (1).

In particular let $\theta=t/q$. For any fixed $`0<\epsilon<1`$, outside a fraction $\epsilon$ of the nonzero steps,

~~~math
   \frac{S(I)}{|I|}\gg_\epsilon
                   \min\left\{1,\frac{\sigma}{\theta\ln(2/\theta)}\right\}
~~~

simultaneously on every permitted nonempty mask. To see this take a threshold $`w=c_\epsilon\min\{1,\sigma/(\theta\ln(2/\theta))\}`$. Use (1) with $A=w/\sigma$. Then $`\theta A\ln(2+A)\ll c_\epsilon`$, as required. On the full set of the first $t$ rows this yields a log count

~~~math
           \gg_\epsilon n\min\{\theta,\sigma/\ln(2/\theta)\}.
~~~

Only the step is random. All positions within each of these rows are used.

## The critical constant for a single fixed multiplier of the rate

Fix $`0<\lambda\le c`$ once and for all. For $A>1$ use the same counts but cap the allowed rate at $\lambda$, so the threshold on each mask is $`\min\{\lambda,A\sigma\}`$. Denote this count by $`\widehat N_A(t)`$. The following quantity uses only finite cyclic groups.

~~~math
       K_\lambda(A)=\limsup_{n\to\infty}
             \max_{p,x,\ 1\le t\le q}\frac{\widehat N_A(t)}{t},
~~~

where $p,x$ and the choice of $q$ are as in the theorem. Then

~~~math
 \begin{aligned}
       K_\lambda(A)&\ll A\ln(2+A),
       \\ \text{uniform positive exponential growth}
          &\ \Longleftrightarrow
          \ \text{there exists a fixed }A>1\text{ with }K_\lambda(A)\lt A .
 \end{aligned}                                                       \tag{5}
~~~

The strict inequality concerns the limsup, so it requires a margin independent of the bit length. The first line follows from (1) with $A$ replaced by $`\min\{A,\lambda/\sigma\}`$. If uniform growth holds, $\sigma$ is bounded below and this replacement is bounded independently of $A$. Thus $`K_\lambda(A)`$ is bounded independently of $A$ and the strict inequality holds for all large $A$.

Conversely, under failure of uniform growth, $s(n)\to0$ at all large bit lengths by [the fixed-unit argument](an-abel-bound-for-the-first-slow-progression-of-rows.md#the-two-directions-of-the-test). We claim

~~~math
                     \limsup_{n\to\infty}\frac{s(m_n)}{s(n)}\ge1 .
~~~

If the ratio were eventually at most $1-\epsilon$, iterate $`n_{i+1}=m_{n_i}`$ from any sufficiently large starting length. Then $`s(n_i)`$ decays exponentially in $i$. But $`\ln n_{i+1}\le\ln n_i+11\ln\ln n_i`$, so $`\ln n_i=O((i+1)^2)`$ by induction. The [all-prime bound (1)](the-next-term-in-the-prime-cycle-growth-bound.md#the-bound-at-every-prime) gives $`s(n_i)\gg(i+1)^{-6}`$, a contradiction.

Fix $A>1$ and choose $`0<\epsilon<1-1/A`$. At arbitrarily large $n$ we therefore have $\sigma\ge(1-\epsilon)s(n)$ and $`A\sigma<\lambda`$. Take any minimizing pair at that bit length and put

~~~math
               t=\left\lceil\frac{n}{A(1-\epsilon)L}\right\rceil .
~~~

Since $q\asymp\sqrt n$ we have $t\le q$ eventually. At **every** nonzero step the full set $I$ of the first $t$ rows, each of length $L$, satisfies

~~~math
                   S(I)\le n s(n)\le A\sigma\, tL .
~~~

The first inequality simply pads missing positions by zeros. Thus $`\widehat N_A(t)=q-1`$, and $(q-1)/t\to A(1-\epsilon)$ along these lengths. Sending $\epsilon$ to zero gives $`K_\lambda(A)\ge A`$ for every $A>1$ under failure. This proves (5). Establishing a strict margin for even one value of $A$ remains open.
