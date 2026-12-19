# Primitive representations through a prescribed site

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and let $x$ have order at least $n$ modulo $p$. Put

~~~math
   F=[0,n)\cap\mathbb Z,\qquad
   a=\frac1n\ln\#\left\{\sum_{i\in B}x^i:B\subseteq F\right\},\qquad
   L=\ln(1/a).
~~~

A signed site consists of an index and a sign. A signed word uses at most one sign per index. A primitive return sums to zero and has no nonempty proper vanishing subsum with the specified signs. For a mask $A$ let $Z_A(z)$ sum $z^{|v|}$ over all signed returns on $A$, including zero, where $|v|$ is the number of occupied sites.

A count of many returns at one weight does not control how often they share a particular set of signed sites. We obtain simultaneous bounds on **every** such probability, including when the number of prescribed sites grows. The root is a specified term of the return and need not be its first term.

## Statement

Suppose $a\to0$ and $a\le5H_n/4$, where $H_n$ is the least positive log Mahler measure of a nontorsion unit of degree at most $n$. We also allow the [exact reductions without this degree comparison](a-single-weight-at-the-critical-value-or-more-primitive-returns.md#how-this-applies-without-a-degree-comparison). Set

~~~math
                         T=\exp((aL)^{-1/4}),\qquad M=an.
~~~

**Small critical value.** If $\ln Z_F(a/2)=o(M)$, then for all but $o(n)$ choices of $i\in F$ there is a probability law on primitive returns $P$ containing $(i,+)$, of weight between $T$ and $(1+o(1))M$ and with a gap of at least $1/a$ between consecutive sites. For every prescribed nonempty signed set $B$ avoiding the root, simultaneously,

~~~math
                \boxed{\displaystyle
            \Pr(B\subset P)\le \left((1+o(1))a/2\right)^{|B|}.}        \tag{1}
~~~

The error inside the base is uniform in $i,B$. Forgetting signs costs a factor two in the base. Removing the root and multiplying by $x^{-i}$ gives nondegenerate representations of $-1$ with signed powers in $[-i,n-1-i]$ avoiding exponent zero. Nondegenerate means that no nonempty subset of the remaining terms sums to zero.

**Large critical value.** If $\ln Z_F(a/2)\ge bM$ for some fixed $b>0$, there are constants $c,\eta>0$ and $C<\infty$ depending only on $b$ such that at least $cn$ choices of $i$ have such a law with $|P|\le 2M$ and

~~~math
            \Pr(B\subset P)\le C\left((1-\eta)a/2\right)^{|B|}.       \tag{2}
~~~

One can fix at most $O_b(1)$ further signed terms common to a conditioned family. After removing them and the root, the remaining nondegenerate representations of a single nonzero target satisfy (1) with the strictly smaller base $(1-\eta/2)a/2$. The target is the negative of a sum of a bounded number of signed powers.

**Without a critical value test**, for every fixed $0<\epsilon<1/10$ there are $c_\epsilon n$ good roots or more with the same conclusions on weight up to $2M$ and gap, and the upper bound

~~~math
           \Pr(B\subset P)\le C_\epsilon
                         \left((1+\epsilon)a/2\right)^{|B|}.           \tag{3}
~~~

Here too one can condition on $O_\epsilon(1)$ more terms and remove them to get the pure power bound with base $(1+2\epsilon)a/2$ at a nonzero target. All of these assertions concern actual primitive returns before any conditioning on extra terms.

## Producing gaps and removing local returns

For each sufficiently small **fixed** $\rho>0$, one can choose a union $I$ of blocks of consecutive sites $J$ with

~~~math
     |F\setminus I|\le\rho n,\qquad
     \sum_J\ln Z_J(2a)\le\rho M,
~~~

with gaps at least $1/a$ and such that every primitive return on $I$ meeting two or more blocks has weight $>T$.

Here are the details of the choice. The [short-interval estimate](primitive-returns-beyond-an-exponential-weight-cutoff.md#locating-the-first-crossing) supplies a unit of degree $d$ with $4a/5\le H=\ln M(\alpha)\le(1+o(1))a$. For
$`w=\lfloor c_\rho d\,a^{-4/3}L^{-1/3}\rfloor=o(n)`$, that estimate with dissociated size parameter $32/\rho$ supplies a dissociated set of size at least $32aj/\rho$ in every interval of length $j\le w$. The translated dissociated set estimate there gives $\ln Z_J(2a)\le 4j^2(2a)^2/(32aj/\rho)\le\rho aj$. Divide $F$ into $\lceil n/w\rceil$ intervals as equal as possible and remove their last $g=\lfloor\rho w/4\rfloor$ sites to leave the blocks. Then $ga/d\gg_\rho(aL)^{-1/3}$, so $g\ge1/a$ and $d\ln T<gH$. The [gap norm argument](primitive-returns-beyond-an-exponential-weight-cutoff.md#keeping-almost-all-sites-and-requiring-a-large-gap) lifts a return of weight at most $T$ because $d\ln T+nH=o(n)$, then excludes any such primitive return crossing the gap by the bound $T^d e^{-gH}<1$ for a nonzero integer norm.

Use the probability on returns $V$ on $I$ with weights $z^{|V|}/Z_I(z)$, for $0<z\le a$. The partition at any prescribed sum is at most the partition at zero since the factors $1+2z\cos\theta$ are nonnegative. Consequently

~~~math
   \Pr(B\subset V)\le z^{|B|},\qquad
   \ln Z_I(z)\ge\ln Z_F(z)-2z\rho n .                                \tag{4}
~~~

For the first assertion fix the signed terms of $B$ and use the target bound on the remaining sites. For the second, adding a site increases the partition by a factor at most $1+2z$.

Decompose $V$ into primitive parts by any deterministic rule invariant under simultaneous reversal of all signs. For instance repeatedly remove the lexicographically first inclusion-minimal nonempty vanishing set of sites. The parts within individual blocks together form a word $D$ that returns separately on every block. For any fixed such $D$, (4) bounds the chance that it occurs by $z^{|D|}$. Therefore

~~~math
               \mathbb E 2^{|D|}
                    \le \prod_J Z_J(2z)\le e^{\rho M},
              \qquad \mathbb E|D|\le \rho M/\ln2 .                    \tag{5}
~~~

In particular all but at most this expected number of occupied sites belong to primitive parts of weight greater than $T$. This estimate is why the block calculation was made at twice the sampling parameter.

## A law for each root

Write $K=|V|$. By expanding the product over occupied positions and using (4) for every choice of signs,

~~~math
       \mathbb E e^{sK}\le\exp(2zn(e^s-1)),\qquad s\ge0.
~~~

In particular $\mathbb E K\le2zn$, $\mathbb E K^2\le 2zn+(2zn)^2$. If $2zn\le cM$ for fixed $c>0$ and $U=(c+\tau)M$ with fixed $\tau>0$, the exponential Markov bound gives $\Pr(K>U)\le e^{-c' M}$ for some $c'>0$, and Cauchy–Schwarz gives $\mathbb E[K\mathbf1_{K>U}]=o(M)$.

For $i\in F$ let $p_i$ be the probability that $(i,+)$ belongs to a part crossing blocks and $K\le U$. Set $p_i=0$ off $I$. By (4), (5) and reversal symmetry,

~~~math
  p_i\le z,\qquad
  2\sum_i p_i\ge \mathbb E K-\rho M/\ln2-o(M).                        \tag{6}
~~~

For $p_i>0$ condition on this event and take its unique part through $i$ as $P$. Keeping also the prescribed signed terms $B$ requires all of them together with the root in $V$. Thus one and the same law satisfies

~~~math
                \Pr(B\subset P)\le z^{|B|+1}/p_i.                    \tag{7}
~~~

We estimate $p_i$ by choosing the activity before conditioning.

## The three choices of activity

For any $0<z'<z$, convexity of the log partition in the log parameter gives

~~~math
             \mathbb E K\ge
              \frac{\ln Z_I(z)-\ln Z_I(z')}{\ln(z/z')}.
                                                                         \tag{8}
~~~

At all the parameters used below, the biased binary collision bound gives
$\ln Z_F(z)\ge n\ln(1+2z)-M$. We also have $\ln Z_F(z)\le 2zn$ and $\partial_z\ln Z_F(z)\le 2n$, by deleting the differentiated site and applying the target bound.

For (1) take a small fixed $\tau>0$, $z=(1+\tau)a/2$, $z'=a/2$, $\rho=\tau^2$ and $U=(1+2\tau)M$. Equations (4) and (8) and the small critical value assumption give

~~~math
          \mathbb E K\ge
          \frac{\tau-(1+\tau)\tau^2-o(1)}{\ln(1+\tau)}M
                            \ge(1-O(\tau)-o(1))M.
~~~

Thus the average of $p_i/z$ is at least $1-O(\tau)-o(1)$. Since every ratio is at most one, all but $O(\sqrt\tau)n+o(n)$ of them are at least $1-\sqrt\tau$ (enlarging the exceptional constant if necessary). Take $\tau\downarrow0$ sufficiently slowly and use (7), absorbing the factor $(1-\sqrt\tau)^{-1}$ in the base for nonempty $B$. This proves (1).

For (2) we may assume $0<b\le1$. Take $\eta=b/4$, $z=(1-\eta)a/2$, $\rho=b/100$ and $U=2M$. By the derivative bound and (4),
$\ln Z_I(z)\ge(b-\eta-\rho)M$. Use $z'=ba/16$, so $\ln Z_I(z')\le bM/8$. Thus (8) gives

~~~math
                      \mathbb E K\ge\frac{bM}{2\ln(8/b)} .
~~~

To keep the removed mass negligible even for small fixed $b$, decrease $\rho$ further to $b/(100\ln(8/b))$. By (6) a positive fraction of the $p_i$ are bounded below by a positive multiple of $a$, with both constants depending only on $b$. This proves (2) by (7).

For (3) take $z=(1+\epsilon)a/2$, $z'=\epsilon a/16$, $\rho=\epsilon/(100\ln(16/\epsilon))$ and $U=2M$. Now $\ln Z_I(z)\ge(\epsilon-(1+\epsilon)\rho-o(1))M$ and $\ln Z_I(z')\le\epsilon M/8$. The same estimates give $\mathbb E K\ge\epsilon M/(2\ln(16/\epsilon))$ and then (3).

## Fixing a bounded number of signed sites

Suppose after deleting the root we have $\Pr(B\subset P)\le C z^{|B|}$ for all signed prescriptions on the remaining sites, with $C\ge1$. For $`z_*>z`$, maximize

~~~math
                        z_*^{-|A|}\Pr(A\subset P)
~~~

over all prescriptions off the root. The empty prescription has score one, hence any maximizer satisfies

~~~math
                |A|\le \frac{\ln C}{\ln(z_*/z)} .
~~~

After conditioning on $A$ and deleting it, maximality gives the bound $`z_*^{|B|}`$ for every further prescription $B$. In (2) choose $`z_*=(1-\eta/2)a/2`$ and in (3) choose $`z_*=(1+2\epsilon)a/2`$. The root and $A$ together are a nonempty proper subset since $T\to\infty$. Their sum is nonzero by primitivity and every remaining word represents its negative with no nonempty zero subsum. This [maximization argument](../2026-12-13/how-positive-binary-growth-limits-primitive-representations-of-every-target.md#from-many-representations-to-one-common-target-on-a-random-mask) costs only boundedly many sites here because (7) already controls all orders of inclusion.

## A finite covering problem

Here is one use of the entire collection of bounds (1). Fix a root and consider all possible primitive patterns satisfying the weight and gap restrictions through that root with sign plus. Give nonnegative weights $w_B$ to nonempty signed prescriptions off the root. If

~~~math
                     \sum_{B\subset P} w_B\ge1
~~~

for every candidate $P$, then (7) forces

~~~math
                 \sum_B w_B z^{|B|}\ge p_i/z.                         \tag{9}
~~~

In the small critical value case the lower bound tends to one at almost all roots. Conversely a probability law on the candidates with inclusion probabilities bounded by $C z^{|B|}$ exists whenever every such cover has cost at least $1/C$. To see this, maximize the total nonnegative mass on candidates subject to the constraints that the mass containing each $B$ is at most $z^{|B|}$. Its finite linear programming dual minimizes the cost on the left of (9) over covers. Each candidate contains a nonempty prescription off the root. Thus the maximum is finite and a maximizing mass of size at least $1/C$ can be normalized to give the claimed law.

In particular (3) gives a sufficient criterion independent of the critical value. Fix $\epsilon$ there. If one can cover the candidate families of weight in $(T,2M]$ and gap at least $1/a$ at all but $o(n)$ roots with costs $o(1)$ at $z=(1+\epsilon)a/2$ on all sufficiently slow examples, uniform exponential growth follows. The examples can be restricted to the exact reductions above. The cover may charge a short shared part of many different primitive patterns just once. Finding covers of this cost remains open.
