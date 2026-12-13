# A triangular product of ordinary subset counts at the same prime

For an odd prime $p$, put $n=\lceil\log_2p\rceil$, and let $S_m(x)$ be the set of sums of subsets of $1,x,\ldots,x^{m-1}$ in $C_p$. Put $F(n)=(\ln n/\ln\ln n)^3$ for large $n$. Fix any $A>\sqrt{8\ln2/9}$. At **every sufficiently large prime**, for **every** $x$ of order at least $n$, put $r=\lceil A\sqrt{F(n)}\rceil$. Then

```math
                 \prod_{j=1}^r |S_{jn}(x)|\ge p .                       \tag{1}
```

In fact the product of the largest point probabilities of the fair binary sums at these widths is at most $1/p$. The product of cardinalities counts tuples of endpoints, choosing a separate ordinary word at each width and using the same multiplier throughout.

A fixed $r$ satisfying (1) on a density-one set of primes for every $x$ of order greater than $2n^2$ would prove Lehmer. Indeed $|S_{jn}(x)|\le |S_n(x)|^j$ by splitting into consecutive blocks. Thus (1) implies $|S_n(x)|\ge p^{2/(r(r+1))}$. Conversely a uniform positive Mahler gap gives exponential ordinary support at natural width at every sufficiently large eligible prime, so a sufficiently large fixed $r$ works. [Finite-field criterion and its all-prime implication](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap)

## A short signed relation at any violating multiplier

Write $Q=\ln p$, $a_m=\max_z\Pr[\sum_{i<m}B_i x^i=z]$ for independent fair bits, and $E_m=-\ln a_m$. Convolution makes $E_m$ nondecreasing. Suppose $\sum_{j=1}^r E_{jn}<Q$. Then $E_n<Q/r$. A prefix of $k=\lfloor E_n/\ln2\rfloor+1$ positions contains a nonzero signed relation: injectivity there would give $E_n\ge k\ln2$ by conditioning on all later bits. For large $n$ we have $k\le n$. Remove the initial monomial of the relation, normalize its leading sign and take a monic irreducible factor $P$ which vanishes at $x$ modulo $p$. A root $\alpha$ is a unit, has degree $d\le E_n/\ln2$, and has log Mahler measure $H\le(\ln n)/2$ by Jensen's inequality and Parseval.

The root cannot be torsion. A cyclotomic factor of conductor $u$ would imply $u\ge\mathop{\rm ord}_p x\ge n$. If $u$ has $b$ distinct prime factors, their increasing list has $`i`$th member at least $i+1$. Thus $u/\varphi(u)\le b+1\le1+\log_2u$, and $d=\varphi(u)\gg n/\ln n$. In contrast $d=O(n/r)=o(n/\ln n)$ because $r/\ln n\to\infty$.

For each nonzero native difference $W(\alpha)$ between binary words of width $m$, its absolute norm is at most $m^d e^{(m-1)H}$. Whenever this is below $p$, the modular and native partitions agree exactly, including every fiber size. Indeed a modular zero would force divisibility of the nonzero norm by $p$, and native equalities always reduce. Apply this through width $m=\lfloor\min(n,Q/(2H))\rfloor$: the degree contribution $d\ln n=o(Q)$ and the other term is at most $Q/2$.

At any native width $t$, the largest atom is at most $e^{-t I(H)}$, with $I$ increasing and $I(H)/H\to1$ as $H\downarrow0$. It follows that $H=o(1)$ along any sequence of violations. Indeed if $H$ stays bounded away from zero on a subsequence, then $I(H)$ does too. Since $H\le(\ln n)/2$, the width $m$ above is at least a constant times $n/\ln n$. Exact lifting gives $E_n\ge E_m\ge m I(H)\gg n/\ln n$, contradicting $E_n<Q/r$. [Finite native atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Earlier short-relation lifting argument](../../solved-conjectures/research/lehmer-mahler-measure/from-one-heavy-binary-fiber-to-the-entire-prime-cycle-entropy-profile.md#finding-the-factor-from-the-observed-atom)

## Why the exponents add with weights one through r

Let $J$ be the smaller of $r$ and $\lceil\sqrt{(2\ln2+1)/I(H)}\rceil$. Since $H\to0$, we have $JH=O(\sqrt H)=o(1)$. Also $d\ln(Jn)=o(n)$ since $J\le r$ and $r/\ln n\to\infty$. The same norm bound is now strictly less than $p$ through **every** width $jn$ for $1\le j\le J$. Consequently the very same polynomial supplies all the terms
```math
          E_{jn}\ge jn I(H),\qquad
          \sum_{j=1}^r E_{jn}\ge n I(H)\frac{J(J+1)}2 .                 \tag{2}
```
If $J<r$, the latter exceeds $n\ln2$ by the definition of $J$. If $J=r$, Louboutin's refinement of Dobrowolski gives $I(H)\ge(9/4-o(1))/F(n)$ uniformly: the degree is at most $n$, and the small-measure sequence has unbounded degrees. For $A>\sqrt{8\ln2/9}$ the lower bound in (2) again exceeds $n\ln2\ge Q$. Both possibilities contradict the assumed violation. This proves the largest-atom assertion and hence (1), with no exceptional primes. [Louboutin's constant as stated in Smyth's survey](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

## What a fixed number of factors would establish

Let $`s_*`$ denote the infimum over nontorsion algebraic units of their limiting log binary support per bit. For each fixed integer $r\ge2$, the essential lower limit over primes of the smallest clipped log product, over multipliers of order greater than $2n^2$, is
```math
 \min\left(1,\frac{r(r+1)s_*}{2\ln2}\right).
```
Here the log product is divided by $\ln p$ and clipped at one. To see this, apply the [two-width argument](when-one-prime-residue-still-identifies-an-ordinary-subset-sum.md#the-exact-threshold-for-a-fixed-multiple-of-the-original-width) with uniform native representatives at all $r$ observed widths. A product below $p^{1-\epsilon}$ forces the first support below $p^{(1-\epsilon)/r}$, within the square-root range that supplies a marked factor of bounded measure. All $r$ support comparisons hold simultaneously. Summing the lower bounds gives the stated clipped result, and split reductions of a fixed near-minimizer give the reverse bound. There is also an exact conclusion at the borderline. For fixed $r\ge3$ put $T_r=r(r+1)/2$. If $`T_r s_*\ge\ln2`$, then on a density-one set of primes the product in (1) is **at least $p$**, including at equality. Indeed at any violation the first support is $<p^{1/r}$. Use the same marked factor and the two-width proof's uniform representative bounds, with excess collision at most $\delta=p^{-1+o(1)}$ at each of the $r$ widths. These bounds already give $`|S_n(x)|\ge\exp(ns_*-o(n))`$. Since $`s_*>0`$, a violation implies $\delta |S_{jn}(x)|\le \delta p/|S_n(x)|^{r-1}=o(1)$ for every $j$. The representative bound $Y\ge V/(1+\delta V)$ for native size $V$ and modular size $Y$ now gives $Y\ge(1-o(1))V$. The shared-digit inequality gives $|S_m(\alpha)|\ge2\exp((m-1)s(\alpha))$ at every width. Their product is therefore at least $`\exp(n T_r s_*+r(\ln2-s_*))`$. This exceeds $p$ by a fixed factor even when $`T_rs_*=\ln2`$, a contradiction. If $`T_r s_*<\ln2`$, a fixed source with $T_r s(\alpha)<\ln2$ yields strict violations on a positive proportion of primes in each large dyad. [Shared-digit inequality for binary supports](../../solved-conjectures/research/lehmer-mahler-measure/one-shared-digit-in-binary-subset-sums.md)

Two factors cannot suffice even for the clipped exponent one. Split high-order reductions of Lehmer's degree-ten Salem number $\tau$ give $`|S_n(x)|\,|S_{2n}(x)|\le p^{3\log_2\tau+o(1)}`$, with $3\log_2\tau<0.703$, on a positive proportion of primes. This uses the native lattice upper bound at that fixed source. Three is the first number of factors left open by this example. [Salem number and native count](how-many-prime-strides-can-hide-the-directions-of-sparse-collisions.md#the-behavior-of-one-fixed-signed-word-at-large-rank)

## How low the order can be for the cardinality bound

The cardinality statement (1) in fact holds, at the same $A$, under the weaker order condition
```math
         \varphi(q)\ge (\tfrac12\ln2+\eta)\frac{n}{r\ln r},
            \qquad q=\mathop{\rm ord}_p x,\quad \eta>0\ \text{fixed}.   \tag{3}
```
The leading constant is sharp for this extension to small orders. Fix any $0<c<(\ln2)/2$. There are arbitrarily large $p$ and prime orders $q\sim c n/(r\ln r)$ with $\prod_{j=1}^r |S_{jn}(x)|<p$ for every $x$ of that order.

To prove sufficiency, a violating product again gives $E_n<Q/r$ and a marked factor of degree $d\le n/r$. The preceding proof applies if it is nontorsion. Otherwise it is cyclotomic of conductor exactly $q$: its conductor is prime to $p$ since the degree is below $p-1$, and the corresponding roots retain their order on reduction. Thus $d=\varphi(q)$. The full partition now lifts through width $rn$ since the log Mahler measure is zero and $d\ln(rn)=o(n)$. In characteristic zero group positions by their residues modulo $q$ and use only the $d$ consecutive basis positions. This gives
```math
               |S_{jn}(x)|\ge (1+\lfloor jn/q\rfloor)^d .
```
The sum of the logarithms is at least $rd(\ln(nr/d)-\ln(q/d)-1)$ by $\ln(r!)\ge r\ln r-r$. The standard totient bound $q/\varphi(q)\ll\ln\ln(3q)$ gives $\ln(q/d)=o(\ln r)$ here, since $q\le2d^2$. The function $d(\ln(nr/d)-1-o(\ln r))$ is increasing for $d\le n/r$ using a uniform upper bound for the error. At the threshold in (3) it gives a total at least $(\ln2+2\eta-o(1))n$, contradicting a violation. [Totient estimates](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=9)

For sharpness choose, by the prime number theorem, a prime $q\sim c n/(r\ln r)$ as $n\to\infty$. The Siegel–Walfisz theorem supplies primes $p\equiv1\pmod q$ on $2^{n-1}<p<2^n$ since $q\le n$. For any element of this prime order, grouping all $q$ position classes gives $|S_{jn}(x)|\le (1+\lceil jn/q\rceil)^q$ directly over the prime field. Hence the log product is at most $rq\ln(2+rn/q)=(2c+o(1))n<\ln p$. [Siegel–Walfisz theorem](https://warwick.ac.uk/fac/sci/maths/people/staff/harper/elementarymethodsnotes2.pdf#page=11)
