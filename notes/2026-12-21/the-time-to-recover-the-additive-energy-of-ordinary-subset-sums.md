# The time to recover the additive energy of ordinary subset sums

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$ and $x\in\mathbb F_p^\times$ of order at least $n$. Put

~~~math
        A_j=\sum_{i=0}^{j-1}\{0,x^i\},\qquad S=A_n,\qquad s=|S|,
        \qquad u=\frac{\ln2}{68}.
~~~

We focus on $s\le e^{un}$, since larger sets already have an absolute exponential rate. Define

~~~math
 \begin{aligned}
       J&=\frac{s^3}{\#\{(a,b,c,d)\in S^4:a+b=c+d\}},\qquad g=\ln J,
       \\ q(t)&=\ln\frac{|A_{n+t}|}{s},\qquad
       \tau=\min\{t\ge1:q(t)\ge g\}.
 \end{aligned}
~~~

Each element of $S$ counts once. We have $1<J\le |S+S|/s$. Indeed equality of the energy with $s^3$ would make $S$ closed under $a+b-c$ and hence a subgroup since $0\in S$. The other bound follows from Cauchy–Schwarz. Also $\tau\le n$. The energy of pairs from $S$ and $x^n S$ is at most that of $S$ by Cauchy–Schwarz on the two difference counts. Applying Cauchy–Schwarz to their sum gives $|A_{2n}|\ge Js$.

## One local comparison and one Abel average

Write $h$ for the infimum of positive log Mahler measures of algebraic units. At every sufficiently large input with $s\le e^{un}$ there is a nontorsion algebraic unit $\beta$ reducing to $x$, of degree $d\le16g$ and log measure $H\lt u$, such that

~~~math
 \boxed{\displaystyle
     \ln\frac{|A_{i+t}|}{|A_i|}\ge tH-34g
                         \qquad(0\le i\le i+t\le 2n).}               \tag{1}
~~~

The same $\beta$ works at all these widths. In particular

~~~math
                   \tau\le\min(n,\lceil 35g/H\rceil).               \tag{2}
~~~

Thus the number of positions needed to recover the factor $J$ is bounded in terms of the energy alone. For example it is

~~~math
              O\left(g\left(\frac{\ln(3+g)}
                                  {\ln\ln(10+g)}\right)^3\right)
~~~

by [Dobrowolski's degree bound](https://arxiv.org/pdf/1211.3110#page=2) and positivity in bounded degree. There is no upper restriction on $g$ beyond the binary count assumption.

Consider the Abel average of the individual log gains, at the radius determined by the energy of the original set,

~~~math
       r=e^{-1/g},\qquad
       B=(1-r)\sum_{t\ge0}r^t
                         \ln\frac{|A_{n+t+1}|}{|A_{n+t}|}.
~~~

The sum has only finitely many nonzero terms, since sufficiently many copies of $1$ fill the group.

**Theorem.** The following are equivalent.

1. There is an absolute $c>0$ with $s\ge e^{cn}$ at all sufficiently large eligible inputs.
2. There is a constant $C>0$ such that $\tau\le Cg$ for all sufficiently large inputs with $s\le e^{un}$.
3. There is a constant $\eta>0$ such that $B\ge\eta$ for all sufficiently large inputs with $s\le e^{un}$.

In either test it suffices to use **any unbounded sequence of bit lengths** and a proportion tending to one of the primes at those lengths. Even on those primes one may discard $o(n)$ multipliers per prime and require order greater than $p^{1/3}$. The assertions in 2 and 3 are uniform bounds to be proved. The unconditional estimate (2) still loses a factor depending on the degree.

Here is the converse in a form that controls all future lengths at once. For every $h<b<u$, at every large bit length a positive proportion of primes have $\gg n$ distinct multipliers of order greater than $p^{1/3}$ with

~~~math
 \boxed{\displaystyle
       s\le e^{bn},\qquad g\asymp n,\qquad
       q(t)\le bt\qquad\text{for every integer }t\ge1.}              \tag{3}
~~~

The constants in (3) may depend on $b$ and the fixed algebraic witness. In particular, if $h=0$, every fixed multiple of $g$ can give an arbitrarily small fraction of the required log gain, even when $g$ is linear in $n$.

## Gaining positions in a polynomial quotient

Let $F$ be monic integral with constant term $\pm1$, and use the ring $R=\mathbb Z[X]/(F)$. Write $U_j$ for the binary readings on the first $j$ powers of $X$ in $R$. Suppose a factor of $F$ is the minimal polynomial of a nontorsion unit $\beta$ of log measure $H\le u$. For each conjugate $\gamma$ write $h_\gamma=|\ln|\gamma||$. Put $v_+=\max(v,0)$. Then for **every** $i,t\ge0$,

~~~math
 \boxed{\displaystyle
     \ln\frac{|U_{i+t}|}{|U_i|}
        \ge\max\left\{\sum_{|\gamma|<1}(t h_\gamma-\ln64)_+,
                       \sum_{|\gamma|>1}(t h_\gamma-\ln64)_+\right\}.} \tag{4}
~~~

In particular, if $k$ is the smaller of the two numbers of roots off the unit circle on the respective sides, the gain is at least $tH-k\ln64$. Roots on the circle cost nothing.

To prove the first bound take any nonempty set of contracting conjugates closed under conjugation. In real coordinates for these embeddings use the diagonal action $D$ of multiplication by $\beta$, with complex conjugate pairs written as planes. Write $a$ for the image of $1$. The dimension $b$ is the number of selected roots, $a$ is cyclic by Vandermonde, and $|\det D|=e^{-v}$ where $v$ sums their $h_\gamma$. Define

~~~math
       Z=\sum_{j\ge0}[-1,1]D^ja,\qquad
       E_j=\sum_{0\le l\lt j}\{-1,1\}X^l\subset R .
~~~

Use $\pi$ for evaluation into the chosen coordinates. Since $v\le u<\tfrac12\ln(49/48)$, the [binary self-affine inclusion](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md) gives

~~~math
                      Z/32\subseteq\pi(E_t)+D^t Z .
~~~

For each $y\in Z/32$ take a prefix $w\in E_t$ witnessing this inclusion. For **every** $z\in E_i$ the point $w+X^t z\in E_{i+t}$ satisfies

~~~math
                  y\in\pi(w+X^t z)+D^t(2Z).
~~~

These $|E_i|$ points are distinct in $R$ since $X$ is a unit. Count them there, even if several projections coincide. Integrating the covering multiplicity yields

~~~math
         |E_i|\,32^{-b}\mathop{\mathrm{vol}}Z
                  \le |E_{i+t}| e^{-tv} 2^b\mathop{\mathrm{vol}}Z.
~~~

The volume is finite and positive. Signed and binary counts agree because $R$ is additively free and the signed set is a translate of twice the binary set. Keep just the roots with positive summands, using monotonicity for the empty set. Applying the argument to $X^{-1}$ and $\beta^{-1}$ proves the other bound since reversing each length preserves the count.

## One projection for twice the original length

We give details because starting the inverse argument at twice the bit length would change its hypothesis. For $w$ positions let $\Lambda_w$ be the integer kernel of evaluation at $x$ modulo $p$. For $a>0$ use

~~~math
       C_a(w)=\min_{M\subseteq\Lambda_w}
           \big(\ln\det M+a(w-\mathop{\mathrm{rank}}M)\big),
~~~

where determinants are covolumes in the span. Let $D_a(w)$ be the codimension of the greatest-rank minimizer. At fixed $a$ the sequence of costs is concave. Indeed take the minimizing lattices on $[0,w)$ and $[1,w+1)$, which are isometric by the shift. Their sum and intersection are admissible on the union and intersection of the windows. The ranks add and the product of the two new covolumes is at most the original product, by projecting off the common span and then using the volume inequality for the combined bases. Here the spans are rational, so the lattice intersection spans the intersection of the spans. This proves

~~~math
        C_a(w+1)+C_a(w-1)\le2C_a(w),\qquad
        C_a(l)\le(l/w)C_a(w)\quad(l\ge w>0)
~~~

since $C_a(0)=0$.

We use the [minimizing span properties](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Increasing either parameter preserves the old minimizing lattice inside the new one, padding by zeros for the width. Once the minimizer is nonzero, the codimension is nonincreasing with width since the next span contains both the old span and its shift. At $D_a(w)=D_a(w+1)=f$ with $C_a(w)<\ln p$, the minimizing lattice consists of the fitting multiples of a primitive integer polynomial of degree $f$ with nonzero constant term vanishing at $x$ modulo $p$.

The [binary estimate (3)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#twenty-two-binary-layers) at the **original** width gives $C_9(n)<0.225n$ and $D_9(n)\le n/40$. Start at width $2n$ with threshold nine. The first equality of consecutive codimensions occurs by width $2n+n/40$, at cost below $0.456n$ by concavity.

At an equality of codimensions $f$ and threshold $a$ double the threshold and advance to the next equality as long as $200na e^{-2a}> f/100$. Each round costs at most $3af$ and adds at most $f$ positions. Thus the [same dyadic sum](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#adjusting-the-projection) adds less than $0.075n$ to the cost. In particular the cost remains below $\ln p$, the codimension stays positive and we terminate at

~~~math
      w\ge2n,\qquad 1\le f\le n/40,\qquad C_a(w)<0.531n,\qquad
      \delta=na e^{-2a}\le f/20000 .
~~~

Denote the polynomial there by $F_0$. The shift determinant gives $(w-f)\ln M(F_0)\le C_a(w)$ by Jensen. Thus $M(F_0)<2$ and it can be taken monic with unit constant term. The [energy calculation for the resulting ring](../2026-12-20/additive-energy-decays-in-the-degree-of-the-binary-remainder.md#reduction-of-pairs-of-sums) applies unchanged. The original $n$ positions are padded to $w$, with at most $e^{9\delta}$ readings per residue for binary digits and $e^{35\delta}$ for digits $0,1,2$. Thus

~~~math
             J^{-1}\le e^{62\delta}(7/8)^{f/2}\le e^{-f/16},
                      \qquad f\le16g.                               \tag{5}
~~~

For a smaller error at the longer lengths raise the threshold once more, to $\lambda=a+0.07n/f$. The cost at $w$ is at most $0.601n$ by testing the old minimizer. Advance at most $f$ positions to the next equality. By concavity at this new threshold the cost is at most $0.601n(1+1/80)<0.609n$. We obtain a polynomial $F$ of degree $f'\le f$, again monic with unit ends by the same determinant bound.

Use $U_j$ in the ring of $F$. For every $j\le2n$ the centered binary projection bound just used gives

~~~math
 \begin{aligned}
         0\le\ln |U_j|-\ln |A_j|
           &\le 18 n\lambda e^{-2\lambda}
              \le 0.0009 f e^{-0.07 n/f}=:\xi .
 \end{aligned} \tag{6}
~~~

Indeed the projected centered radius before scaling is at most $\sqrt{2n}/2$, and the Gaussian bound gives $\pi\mathrm e (2n)\lambda e^{-2\lambda}-f'\ln(1-e^{-2\lambda})$. For the second inequality use $\lambda/a\le e^{\lambda-a}$ and (5)'s bound on $\delta$.

Choose any irreducible factor of $F$ vanishing at $x$ modulo $p$, and a root $\beta$. It is nontorsion. Otherwise its order is at least $n$, and the original threshold-nine minimizer at width $n$ annihilates it by nesting. The [cycle determinant bound](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) then forces log determinant at least $0.975n(\ln2)/3>0.225n$.

Now $F$ divides $F_0$ by nesting, since $F_0$ itself belongs to the later lattice after padding. Thus we may use the [Gaussian comparison and overlap argument](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#keeping-the-gain-from-overlapping-windows) at the preceding equality with the very same $\beta$. The log fiber error on $n$ binary positions there is at most $9\delta\le 0.000028n$, so the comparison gives $H<\tfrac12\ln(49/48)$. Overlap on $f$ positions in the ring of $F_0$ gives

~~~math
             \ln s\ge (n-f)H+ f\ln(3/2)-9\delta
                            \ge nH+0.38 f,
~~~

hence $H<u$.

Combining (4) and (6) subtracts only the error $\xi$ at the upper endpoint. Since $k\le d/2\le f/2$, the total loss is at most

~~~math
                 k\ln64+\xi\le (\tfrac12\ln64+0.0009)f<34g .
~~~

This proves (1), and (2) follows using $\tau\le n$ when the proposed length exceeds $n$.
## A starting length controlling every future length

We prove (3). Fix $h<b<u$. Choose a nontorsion unit $\alpha$ with $H_\alpha<b$, minimizing positive log measure up to its degree. Write $P$ for its minimal polynomial and $d_0$ for its degree. Then $P(X^l)$ is irreducible for every $l\ge1$ by [radical descent](../2026-12-20/a-harmonic-sum-over-multipliers-in-one-rate-interval.md#radical-degrees). Indeed a proper factor of $X^l-\alpha$ over $\mathbb Q(\alpha)$ of degree $0<j<l$ would give by the product of its roots a unit of degree at most $d_0$ and positive log measure at most $jH_\alpha/l$.

Write $a(m)$ for the log count of ordinary binary sums of length $m$ at $\alpha$, with linear interpolation between integers. Fix $H_\alpha<b_0<b$. The upper bound $a(m)\le m H_\alpha+O_\alpha(\ln(2m))$ follows by packing in the embeddings. The radii are at most $m\max(1,|\gamma|^m)$ at each conjugate $\gamma$, and two distinct algebraic integers differ by at least one in some embedding by the integral norm. Thus $a(m)-b_0m$ tends to minus infinity. On the integers at or beyond any prescribed index it has a maximum. Choose such a maximizing index $M$ far enough out that $a(M)<b_0 M$. Then

~~~math
                   a(M+z)-a(M)\le b_0 z\qquad(z\ge0).               \tag{7}
~~~

The interpolation preserves the inequality. More is true. Choose $0<\eta<1$ with $b_0/(1-\eta)<b$. For $0\le v\le\eta$ and $z>0$,

~~~math
            a(M+v+z)-a(M+v)\le bz .                                 \tag{8}
~~~

If $v+z\le1$, the slope is at most $b_0$ by (7). Otherwise use monotonicity and (7) to bound the difference by $b_0(v+z)\le b_0z/(1-\eta)$. The interval of possible starting points in (8) lets us produce linearly many multipliers.

## Reduction preserving the entire pair sumset

Use all integers $l$ in the interval

~~~math
                       n/(M+\eta)\le l\le n/M.
~~~

For $\gamma^l=\alpha$ let $V_j$ be the binary sums of length $j$ at $\gamma$. The first $l$ powers are linearly independent over $\mathbb Q(\alpha)$. Splitting positions by their residues modulo $l$ gives a direct product of binary sets at $\alpha$, with factor lengths $\lfloor j/l\rfloor$ and $\lceil j/l\rceil$. Hence

~~~math
                        \ln |V_j|=l\,a(j/l).
~~~

In particular $|V_n|\le e^{b_0 n}$ by (7), and $\ln(|V_{n+t}|/|V_n|)\le bt$ for every $t\ge1$ by (8). The normalized additive energy is multiplicative on direct products. The two factor sets for $j=n$ are fixed nontrivial finite subsets of a torsion-free group, so each normalized energy is strictly between zero and one. Consequently the log reciprocal energy of $V_n$ is comparable with $l$, and hence with $n$.

For all but a vanishing proportion of primes these claims transfer simultaneously to all the indicated $l$ and every root $x$ of $P(X^l)$ modulo $p$. Indeed it suffices to preserve all equalities and inequalities between elements of $V_n+V_n$. Choose one ternary representative for each sum. Each pair of distinct sums gives a nonzero integer norm of their difference with log absolute value at most

~~~math
                          d_0 l\ln(2n)+n H_\alpha.
~~~

This uses $M(P(X^l))=M(P)$, with $M(\cdot)$ here denoting Mahler measure. Any collision at any such root forces divisibility by $p$ by taking the determinant of multiplication on the power order. There are at most $|V_n|^4\le e^{4b_0 n}$ pairs and only $O(n)$ choices of $l$. Thus the number of excluded primes is $e^{4b_0n+o(n)}$ or smaller, negligible since $4b_0<\ln2$. Injectivity on the pair sumset preserves the original count and its additive energy. At every later length the modular count is at most the native count by reduction alone. This direction of comparison lets us keep **all** the inequalities in (8) without any further exclusions.

For completeness, a positive proportion of the primes supply a reduction $y$ of $\alpha$ of order greater than $p^{1/3}$, by the [prime ideal theorem in this fixed field and the small-order norm exclusion](../2026-12-20/a-harmonic-sum-over-multipliers-in-one-rate-interval.md#transferring-the-interval-to-a-prime). Indeed the mean number of roots tends to one and their count is at most $d_0$. The nonzero norms of $\alpha^i-1$ through $2^{n/3}$ have total log absolute value $O_\alpha(2^{2n/3})$.

On a positive proportion of these primes, $\gg n$ of the chosen $l$ are coprime to $p-1$. Here are the details. Write $[c_-n,c_+n]$ for the interval. By [Brun–Titchmarsh, Lemma 11.1](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36) and the prime number theorem the mean over all primes of this bit length of

~~~math
           \sum_{\substack{Z\lt q\le n,\ q\ {\rm prime}\\ q\mid p-1}}
                                    \frac1q
~~~

is $O(1/Z)$. Thus on a positive proportion still having the required reduction, the sum is at most $C_\alpha/Z$ for a fixed sufficiently large constant. Excluding prime factors through $Z$ leaves $(c_+-c_-)n\prod_{q\le Z}(1-1/q)+O_Z(1)$ integers, with the product over primes. Its value is $\gg Z^{-1/2}$ by including all odd integers from three through $Z$ in place of the odd primes and summing logarithms. Larger prime divisors of $p-1$ remove at most $c_+ n C_\alpha/Z$ integers. Take $Z$ sufficiently large and fixed.

For each remaining $l$ there is a unique $x$ with $x^l=y$. Its order is that of $y$. Two different choices cannot give the same $x$, since the order exceeds $n$. This proves (3).

## The two directions of the Abel test

If $h>0$, the bound $\ln s\ge nH+0.38 f$ gives the first assertion of the theorem and (2) gives the second since $g\ge1/16$. In the other direction (3) with $h=0$ contradicts either assertion by choosing $b$ sufficiently small. The same argument works with the allowed exclusions.

If $\tau\le Cg$, positivity of the individual log gains gives

~~~math
                B\ge(1-r)r^{\tau-1}g
                    \ge \frac{1-e^{-16}}{16}\,e^{-C}.
~~~

Here $g(1-e^{-1/g})$ is increasing in $g>0$. Conversely the identity

~~~math
                 B=(1-r)^2\sum_{t\ge1} r^{t-1} q(t)
~~~

shows that (3) implies $B\le b$. When $h=0$ one may take $b$ arbitrarily small. This proves the third equivalence. The converse uses the simultaneous estimates on all later widths, so it needs no monotonicity assumption on the individual increments.

## What remains

It would suffice to prove **either** $\tau=O(g)$ **or** an absolute positive lower bound on $B$. The estimate (1) supplies a linear slope after an error proportional to $g$. Its slope can still shrink with $g$. The proof gives no absolute lower bound on that slope.
