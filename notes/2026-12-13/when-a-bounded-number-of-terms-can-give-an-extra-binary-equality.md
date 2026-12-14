# When a bounded number of terms can give an extra binary equality

Let $\alpha$ be a fixed nontorsion algebraic unit of degree $d$, and put $R=\mathbb Z[\alpha]$. A binary collision modulo $q$ is extra if its signed difference $G$ has $0\ne G(\alpha)\in qR$. At every $q$ there is such a difference within $O_\alpha(\ln(2q))$ positions. Can it have only a bounded number of nonzero terms? The answer depends on the conjugates and on which moduli are allowed. [General bound for the first extra equality](the-first-extra-binary-equality-modulo-an-integer.md#bounds-at-every-modulus)

* For moduli supported on any fixed finite set of primes, the number of terms must tend to infinity as $q\to\infty$ if the width is $O_\alpha(\ln q)$. This holds for every nontorsion $\alpha$, in particular at the dyadic moduli.
* Allow arbitrary integer moduli. There exist logarithmic-width witnesses on a bounded number of sites along an unbounded sequence of moduli **if and only if some positive power of $\alpha$ has degree two**. In that case two sites suffice. In all other cases the number of sites must tend to infinity even if the modulus is chosen after seeing the word.
* Both impossibility statements still hold if the word is a sum of a bounded number of signed indicators of finite arithmetic progressions. Their lengths, gaps and starting positions may all vary. Thus long runs of identical digits or a fixed number of regularly spaced blocks do not circumvent the restriction.

These are statements for a fixed source and width at most $C\ln q$ for any fixed $C$. They place no uniform upper bound on the degree needed for the original exponential growth question. The arithmetic input is the gcd theorem for values of polynomials at units, together with a local inequality for sums of units. [Levin–Wang, Theorem 1.13(a)](https://www.degruyterbrill.com/document/doi/10.1515/crelle-2019-0033/pdf#page=6) · [Evertse, Theorem 2](https://www.numdam.org/item/CM_1984__53_2_225_0/)

## The divisibility bound for sparse words

For $0\ne z\in R$, let $c(z)$ be the gcd of its integer coordinates in the power basis, taken positive. Fix the number of terms $t$ and an upper bound $B$ on their absolute coefficients. For words of width $m$ in this class with $G(\alpha)\ne0$, the following bounds hold uniformly as $m\to\infty$.

1. For each fixed finite set $P$ of rational primes, $\sum_{p\in P}v_p(c(G(\alpha)))\ln p=o(m)$.
2. If two conjugates $u,v$ of $\alpha$ are multiplicatively independent, $\ln c(G(\alpha))=o(m)$.

For the first assertion, write the value as a sum of nonzero terms $c_i\alpha^{n_i}$. Repeatedly remove a nonempty vanishing subsum. The remaining sum is nonzero and every nonempty subsum of its terms is nonzero. The terms are algebraic $S$-units for a fixed set of places containing the infinite places, the places above $P$, and those dividing any allowed coefficient. Their projective logarithmic height is $O_{\alpha,B,t}(m)$. At a fixed place $w$ above $p\in P$ their maximum absolute value is bounded below by a positive constant because $\alpha$ is a unit. Evertse's local inequality (Theorem 2, with $`T=\{w\}`$) bounds the absolute value of their sum from below by this maximum times the multiplicative projective height to the power $-\epsilon$, up to a positive constant. The product of the $S$-absolute values of the individual terms is one. There are only finitely many possible numbers of remaining terms; the one-term case is immediate. Since $p^{v_p(c)}$ divides the sum as an algebraic integer, this proves $v_p(c)\ln p=o(m)$. Sum over the fixed primes. [Local inequality for nondegenerate sums of units](https://www.numdam.org/item/CM_1984__53_2_225_0/)

For the second assertion, work in a normal closure $L$ of the field of $\alpha$ and let $S$ consist of the infinite places. If $q=c(G(\alpha))$, both $G(u)$ and $G(v)$ are nonzero elements of $q\mathcal O_L$. With absolute values normalized for the product formula, their logarithmic gcd outside $S$ is therefore at least $\ln q$. We prove that this gcd is $o(m)$.

Fix the coefficient list $c_i$. Suppose to the contrary that along a sequence of exponent tuples $n=(n_1,\ldots,n_t)$ of growing width the gcd is at least $\epsilon m$. More generally consider such tuples on an affine integer lattice $n=n_0+A z$, with $A$ an integer matrix of column rank $b$ and $z\in\mathbb Z^b$. Start with $A$ the identity. Because $A$ has a fixed left inverse over the rationals, $`\|z\|_\infty=O_A(m+\|n_0\|_\infty)`$. If $b=0$ the tuples are fixed and the claimed linear growth is impossible.

In dimension $b>0$ write the two sums as the values of the Laurent polynomials
```math
    F(X)=\sum_i c_i u^{n_{0,i}} X^{A_i},\qquad
    J(Y)=\sum_i c_i v^{n_{0,i}} Y^{A_i}
```
at $X=(u^{z_1},\ldots,u^{z_b})$ and $Y=(v^{z_1},\ldots,v^{z_b})$, where $A_i$ is row $i$. If either polynomial vanishes identically, its conjugate does too and there are no tuples of nonzero value on this lattice. Otherwise use the disjoint variable sets to see that the two Laurent polynomials are coprime. Clear negative exponents in each using only its own variables. This preserves coprimality and multiplies the values by global units, leaving the gcd outside $S$ unchanged. If one polynomial is constant up to a monomial its finite prime divisors already bound that gcd.

Apply the gcd theorem to the resulting polynomials in $2b$ variables. The largest logarithmic height of an input coordinate is $O(m)$ on this lattice. Choosing the theorem's parameter small enough, all sufficiently late tuples of the putative sequence lie in a finite union of translates of proper algebraic subgroups. Pass to one translate containing infinitely many tuples. Some nontrivial character is constant on it, so for two tuples $z,z_0$ from it we have
```math
                      u^{a\cdot(z-z_0)} v^{b'\cdot(z-z_0)}=1
```
for fixed integer vectors $a,b'$ that are not both zero. Multiplicative independence makes both scalar products zero. Consequently these $z$ lie on a translate of an integer lattice of strictly smaller rank. Parametrize this lattice by an integer basis and repeat. Rank decreases at each exceptional translate, and rank zero gives the contradiction. Taking the finite union over allowed coefficient lists and support sizes proves the uniform bound. [Gcd estimate with its exceptional translates, Theorem 1.13(a)](https://www.degruyterbrill.com/document/doi/10.1515/crelle-2019-0033/pdf#page=6)

## The exception and its exact exponent

If no two conjugates are multiplicatively independent, their classes generate a rank-one group modulo roots of unity. The Galois group acts on that infinite cyclic group by signs. Taking a common even power $s$ killing the torsion, the conjugates of $\eta=\alpha^s$ are exactly $\eta$ and $\eta^{-1}$. There must be two because a rational unit is $\pm1$. They are real after an even power: nonreal conjugate inverses would both have modulus one, contrary to the infinite order of an algebraic integer with all conjugates of modulus one. Conversely a quadratic power of a unit has conjugate equal to itself or, up to sign, its inverse, so all conjugate classes have rank one.

Use the embedding at which $\eta>1$. At every $n\ge1$ the trace $q_n=\eta^n+\eta^{-n}$ is a positive integer and
```math
            \alpha^{2sn}+1=q_n\alpha^{sn},\qquad
            c(\alpha^{2sn}+1)=q_n.
```
The equality of contents follows because $\alpha^{sn}$ is a unit of $R$. Each of the two conjugates of $\eta$ occurs $d/2$ times when counted from $\alpha$. Thus if $H=\ln M(\alpha)$ then $H=d\ln\eta/(2s)$, and the two-term witnesses satisfy $d\ln q_n/(2sn)\to H$. No bounded-term word can exceed this exponent asymptotically: the absolute norm gives $d\ln c(G(\alpha))\le(m-1)H+d\ln(tB)$. By taking $n=\lfloor(m-1)/(2s)\rfloor$, the maximum log content at every large width $m$, for any fixed caps $t\ge2$ and $B\ge1$, is $mH/d+O_{\alpha,t,B}(1)$ in the quadratic-power case. In the other case that maximum is $o(m)$.

The rank-one case itself has $M(\alpha)\ge(1+\sqrt5)/2$. The product of the expanding conjugates is real, with absolute value $M(\alpha)$, and the Galois group either preserves that set or exchanges it with the contracting conjugates. Consequently the real number $M(\alpha)>1$ is a quadratic algebraic unit with other conjugate $\pm1/M(\alpha)$. Its integral trace gives the bound. Equality is attained at the golden ratio.

Finally, suppose $G$ is a signed sum of at most $t$ finite arithmetic progressions within the first $m$ sites. Singletons may be given step one. Multiply by $\prod_i(1-T^{s_i})$, where $s_i\le m$ is the step of progression $i$. In each summand its own factor replaces the progression by its two endpoints. The product word now has width at most $(t+1)m$, at most $t2^t$ terms before collection, and coefficients of magnitude at most $t2^t$. Its value remains nonzero and divisible by $q$ because every factor at $\alpha$ is nonzero. The two divisibility bounds apply to this word as well.

For example, at the degree-ten Salem unit no positive power is quadratic, since its conjugates include both a number of modulus one and an expanding number. Therefore for **every** growing sequence of moduli, every logarithmic-width witness has both an unbounded number of terms and an unbounded minimum number of signed arithmetic progressions. The unrestricted first width for this same source is known to leading and second order. [Width asymptotic for small Salem units](the-first-extra-binary-equality-modulo-an-integer.md#neutral-conjugates-determine-the-second-term)

## Counting subsets of a fixed size at logarithmic widths

Fix $t\ge1$ and let $m\to\infty$ with $m\le C\ln q$. Either take moduli supported on a fixed finite set of primes, or fix a unit with two multiplicatively independent conjugates and take arbitrary moduli. The number of distinct sums of **exactly $t$** of the first $m$ powers, modulo $qR$, is
```math
                         \binom mt-O_{\alpha,t}(m^{t-1}).               \tag{1}
```
In fact, once $q$ is sufficiently large, the entire partition of these subsets by equal sum agrees with their partition over $R$. A new equality would give a nonzero multiple of $q$ represented on at most $2t$ sites, contradicting the divisibility estimates.

For a fixed nontorsion source, a minimal native signed zero sum of at most $2t$ terms has only finitely many possible patterns up to translation. To see this, choose an expanding conjugate. An unbounded sequence of normalized patterns, after passage to a subsequence, has a fixed sign list and each successive gap either is fixed or tends to infinity. At least one tends to infinity. Divide the relation by the power at the first site of the final group with fixed gaps. Every term in the preceding groups tends to zero. The final group then sums to zero itself, contradicting minimality. For two distinct equal $t$-subsets, cancel their $c$ common sites and partition the remaining $2(t-c)$ signed terms into minimal zero sums. Every block has at least three distinct sites, since a nonzero power of the unit cannot equal $\pm1$. The common sites and one translation per block determine the pair up to boundedly many choices. The number of free positions is at most $c+\lfloor 2(t-c)/3\rfloor\le t-1$. This bounds by $O_{\alpha,t}(m^{t-1})$ the number of ordered pairs responsible for the loss in (1).

There is also a version in prime cyclic groups. Fix independent conjugates $u,v$ in a normal closure $L$. At a completely split prime $p$ reduce them at the **same** place to $x,y\in\mathbb F_p$. Record the pair of sums, one in each copy of the prime cyclic group. At every sufficiently large such prime the same counting statement and equality partition hold for $m\le C\ln p$ with $C$ arbitrarily prescribed. If a nonnative sparse difference vanished at both marks, that one place would contribute at least $(\ln p)/[L:\mathbb Q]$ to the finite-place gcd. The proof above bounds the whole gcd by $o(m)$. This proves the claim at simultaneous reductions without requiring all power-basis coordinates to vanish modulo $p$.

For example take $u,v$ to be an expanding and a unit-circle conjugate of a Salem number. The two are multiplicatively independent by their absolute values and infinite order. Formula (1) controls any prescribed fixed cardinality on the paired geometric lists. To get the requested uniform exponential growth on a **single** original list one needs control with cardinality growing on the scale of the width.

## The spectral moments seen by a fixed number of steps

Under either modulus hypothesis of (1), join each $z\in R/qR$ to $z\pm\alpha^i$ for $0\le i<m$, counting steps with multiplicity. The eigenvalue at a character $\chi$ of the additive group, divided by $\sqrt{2m}$, is
```math
      L(\chi)=\frac1{\sqrt{2m}}\sum_{i=0}^{m-1}
                      (\chi(\alpha^i)+\overline{\chi(\alpha^i)}).
```
For $m\to\infty$ with $m\le C\ln q$, the empirical distribution of these eigenvalues tends to the standard real Gaussian. The same conclusion holds on the paired prime group just described with generators $(x^i,y^i)$ and $m\le C\ln p$.

Indeed the moment of fixed order $r$ over uniform characters counts ordered signed $r$-tuples summing to zero, divided by $(2m)^{r/2}$. Collect repeated positions; their coefficients now have absolute value at most $r$. The sparse divisibility bound makes this count exactly the native count at all sufficiently large moduli. A minimal block of size two consists of opposite signs at the same position. For even $r=2l$, pairings on $l$ distinct sites contribute $`(2l-1)!!\,2^l m(m-1)\cdots(m-l+1)`$. Tuples admitting a decomposition with a larger block have at most $\lfloor(r-1)/2\rfloor$ independently translated blocks, by the same finite-pattern argument, allowing repeated sites. Pairings with coincident pair sites also have lower order. The normalized even moments tend to $(2l-1)!!$; the odd ones tend to zero. The Gaussian is determined by these moments. [Related prime-field moment count](../../research/lehmer-mahler-measure/the-typical-fourier-product-at-the-original-binary-width.md#the-logarithmic-singularity-and-gaussian-moments)

Rank one explains the need for a modulus hypothesis even for this bulk statement. At the trace moduli $q_n$ above, multiplication by $\alpha^{2sn}$ equals minus one on $R/q_nR$. The symmetric steps therefore repeat exactly after $l_n=2sn$ sites. The normalized eigenvalue list at width $2l_n$ is exactly $\sqrt2$ times the list at $l_n$. Both widths are comparable to $\ln q_n$. Their empirical laws cannot both tend to the standard Gaussian. The bulk moment result gives no exponential estimate for the exceptional characters near the largest eigenvalue.
