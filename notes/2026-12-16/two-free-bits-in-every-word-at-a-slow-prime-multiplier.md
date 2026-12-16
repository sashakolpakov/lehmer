# Two free bits in every word at a slow prime multiplier

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and let $Y(x)$ count the sums of subsets of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. Write $K(y)$ for the reciprocal probability that two independent fair binary words of length $n$ agree at $y$. Always $K(y)\le Y(y)$. Assume $\operatorname{ord}_p(x)\ge n$ and set $g=(\ln Y(x))/n$.

There is one set of primes of relative natural density one with the following property. Leave the bit at $1$ and the bit at **any** $x^j$, $1\le j<n$, free. Fix all the other bits arbitrarily, with sum $z$. Define
~~~math
 K_* = \max\{K(z),K(z+1),K(z+x^j),K(z+1+x^j)\}.
~~~
Along every sequence of retained primes tending to infinity with $g\to0$, simultaneously for all these choices,
~~~math
 \ln\frac{p}{K_*}\le
   \ln Y(x)+\left(\frac18+o(1)\right)\frac{ng^2}{\ln(1/g)} .          \tag{1}
~~~
In particular every such four-point set contains a multiplier with $p^{1-o(1)}$ ordinary subset sums. The two sites can be arbitrarily far apart. The assertion concerns every choice of the fixed bits, including choices that depend on $p$ and $x$. Earlier results produce a large count at some sum among the first six positions or after randomly choosing a complete word. [Six-position result](../2026-12-11/four-of-six-consecutive-powers-give-a-multiplier-with-many-binary-sums.md) · [Random endpoint result](../2026-12-15/ordinary-subset-sums-after-one-random-change-of-multiplier.md)

For any two distinct free sites, even when neither is the constant site, the same statement $K_*\ge p^{1-o(1)}$ holds. For all sufficiently late sites a **single** free bit gives the quantitative bound (1) for the better of its two endpoints. More precisely the inverse supplies an integer $d\le(1+o(1))ng/\ln(1/g)$, and every site $j\ge8d$ works. In particular the final site always works at sufficiently small $g$. The bounds below also quantify what happens when several late sites are free at the same time. Freeing site $1$ alone with every other bit zero gives just the two multipliers $0,x$. A near-full conclusion for that edge would already rule out the original slow sequence.

There is a sufficient test **at the original multiplier**. Fix $\epsilon>0$ sufficiently small. If just one of the four-point sets above has $Y(y)\le p^{1-\epsilon}$ at all four corners, or if both endpoints of an edge obtained by freeing the final bit satisfy that bound, then on the same set of primes
~~~math
 \log_pY(x)\ge \epsilon-
       \left(\frac{\ln2}{8}+o(1)\right)
            \frac{\epsilon^2}{\ln(1/\epsilon)} .                       \tag{2}
~~~
Here $p$ is sufficiently large depending on $\epsilon$, and the error in the coefficient tends to zero as $\epsilon\downarrow0$. In particular the hypothesis only requires each secondary support to miss a fixed power of the field. A uniform lower bound without such a hypothesis remains open.

There is a stronger test using just the last original power. If $Y(x^{n-1})\le p^{1-\epsilon}$, then
~~~math
 \log_pY(x)\ \ge       \left(\frac2{\sqrt{\ln2}}-o(1)\right)
             \sqrt{\epsilon\ln(1/\epsilon)} .                         \tag{3}
~~~
The limiting convention is as in (2). This follows from the estimate on the individual powers below. If $v=\log_pY(x)$ tends to zero, that estimate forces $\epsilon\le((\ln2)/8+o(1))v^2/\ln(1/v)$. Inverting this increasing function at zero gives (3).

## Four algebraic endpoints

The all-prime inverse at small $g$ supplies a nontorsion algebraic unit $\alpha$ whose minimal polynomial $P$ vanishes at $x$ modulo $p$. It satisfies
~~~math
 d=\deg P\le n,\qquad H=\ln M(P)\le g+O(e^{-c/g}),\qquad
 \ln Y_n(\alpha)\le ng+O(ne^{-c/g}),
~~~
where $Y_n(\alpha)$ is the number of distinct native binary values. At a fixed width and rate bound $s$, possible labels can be chosen in a single list of size at most $\exp[(1/8+o(1))ns^2/\ln(1/s)]$, uniformly as $s\to0$. One can use the list defined by the degree and measure constraints in the counting proof. It contains the label satisfying the individual bounds at the measured rate. [All-prime inverse, native support and label count](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

Write $h$ for absolute logarithmic height. Put $E=\mathbb Q(\alpha^j)$, $e=[\mathbb Q(\alpha):E]$ and $u=N_{\mathbb Q(\alpha)/E}(\alpha)$. Then $u^j=\alpha^{je}$, so $u$ is a nontorsion algebraic unit and $h(u)=e h(\alpha)$. In particular
~~~math
 \ln M(u)=[\mathbb Q(u):\mathbb Q]h(u)\le [E:\mathbb Q]e h(\alpha)=H .
~~~
The degree-height inequality for nontorsion units gives $\ln M(u)\gg1/\ln^3(2\deg u)$. It follows that $[E:\mathbb Q]\ge\exp(c_1 g^{-1/3})$ at small $g$, independently of $j$. It also follows from $d\le n$ that $g\gg1/\ln^3(2n)$. [Degree-height inequality](https://arxiv.org/pdf/1211.3110#page=2)

Let $b$ be the native sum of the fixed bits. The compositum of $\mathbb Q(b)$ and $\mathbb Q(b+\alpha^j)$ contains $\alpha^j$. Thus one of $b,b+\alpha^j$, say $v$, has degree $m\ge [E:\mathbb Q]^{1/2}$. The other endpoint $v+1$ on that edge has the same degree. Both are nonzero for sufficiently small $g$. If either is a nonunit, no nonzero difference of binary words can vanish there. Indeed after removing its initial monomial a binary difference has both extreme coefficients equal to $\pm1$. Otherwise both are units. The Zhang–Zagier inequality applied to $-v$ yields $M(v)M(v+1)\ge\varphi^{m/2}$, where $\varphi=(1+\sqrt5)/2$. Its exceptional numbers have degree at most two. Hence one corner $w$ is a nonunit or satisfies $M(w)\ge\varphi^{m/4}$. [Zagier, *Algebraic Numbers Close to Both 0 and 1*](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.2307/2152970/fulltext.pdf)

For a unit the native collision probability at width $n$ is at most $2^{-n}\Theta((\ln2)M(w)^2)^n$, where $\Theta(t)=\sum_{a\in\mathbb Z}e^{-t a^2}$. This follows by summing a Gaussian over the lattice of multiples of the minimal polynomial. For a nonunit the probability is exactly $2^{-n}$. Since $m\ge\exp(c_2g^{-1/3})$, the theta correction in the log probability per site is $o(g^A)$ for every fixed $A$. In particular the native collision probability of this corner is at most $p^{-1}e^{ng/2}$ at sufficiently small $g$. [Native collision bound](../2026-12-15/the-product-of-two-full-width-binary-counts-at-a-rational-difference.md#a-native-collision-estimate-in-both-inputs)

## One free late site and two arbitrary sites

Dimitrov's house bound applied to the reverse polynomial of $P$ gives an embedding with $R=|\sigma\alpha|\ge2^{1/(4d)}$. Fix that embedding throughout. At a free site $j\ge8d$, the two possible sums differ by $\alpha^j$, whose modulus there is at least four. At least one endpoint therefore has modulus at least two. Every binary word at that endpoint is distinct over the number field, by geometric summation from the leading differing digit. The degree estimate in the introduction follows from the second inequality in the all-prime inverse. [Dimitrov, *The Schinzel–Zassenhaus conjecture*](https://annals.math.princeton.edu/articles/22975) · [Degree estimate (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)

More generally, free any $l$ sites starting at exponent at least $8d$ and spaced at least $4d$ apart. All other sites can be assigned arbitrarily. At most one of the $2^l$ native endpoints has modulus strictly below two in this embedding. In fact the terms have initial modulus at least four and successive modulus ratios at least two. In a difference of two words the largest differing term exceeds the sum of all smaller differing moduli by at least the initial modulus, using the geometric series also at ratio two. Thus distinct endpoints are separated by at least four. The uniform prime estimate below gives the right side of (1) as an upper bound on $\ln(p/K(y))$ at every corner except possibly one.

For two arbitrary free sites $0\le i<j<n$, the native four-corner theorem shows that some corner has Mahler measure tending to infinity, uniformly in the positions and in the fixed bits as $g\to0$. Its native collision probability is at most $2^{-n}\exp(o(n))$. The argument uses equidistribution of small algebraic points and the constraint that the two sides are powers of one unit. This yields the qualitative $p^{1-o(1)}$ conclusion after the same uniform sieve. The sharper error in (1) uses the constant site or a late site. [Four-corner theorem](four-algebraic-corners-at-any-two-powers-of-a-small-measure-unit.md)

## Paying for all faces simultaneously

Take a dyad $X<p<2X$ with $X=2^{n-1}$. Fix a rate bound $s$ and write $L$ for the number of polynomials in its list. For each $P$ take one representative polynomial $W$ for every distinct value $w=W(\alpha)$ of a width-$n$ binary word. Give each such value weight $1/Y_n(\alpha)$. For a difference $D$ of two independent fresh fair words with $D(w)\ne0$, every prime at which a scalar reduction kills $D(w)$ divides its nonzero integer norm. Uniformly in these words and labels,
~~~math
 \ln|N_{\mathbb Q(\alpha)/\mathbb Q}D(w)|
     \le O(n^2\ln(2n)).
~~~
Indeed $\ln^+|W(\sigma\alpha)|\le\ln n+(n-1)\ln^+|\sigma\alpha|$, and the same polynomial bound applies to $D$ evaluated at $W(\sigma\alpha)$. The label has degree at most $n$ and bounded log measure. Thus each sample charges at most $O(n^2\ln(2n))$ primes, counting each prime just once even if there are many scalar reductions.

For a given $P,w,p$, let $e_p(P,w)$ be the probability that $D(w)\ne0$ but at least one scalar reduction at $p$ kills $D(w)$. The weighted sum of these probabilities over all the primes, labels and their values is $O(L n^2\ln(2n))$. Therefore, outside $O(X/n^7)$ primes, simultaneously for every $P,w$,
~~~math
              e_p(P,w)\le Y_n(\alpha)L n^{11}/X .
~~~
Indeed the weighted sum at a prime exceeding $Ln^{11}/X$ suffices to discard it. Native equalities survive at every scalar reduction. Two choices of a representative for $w$ agree at all these reductions as well.

Use rate bounds on the geometric grid $s=(1+1/n)^i/n$ for $i\ge0$, stopping just above a sufficiently small fixed constant. There are $O(n\ln n)$ lists. Removing the union of the exceptional sets costs $o(X/\ln X)$ primes per dyad, giving a single relative-density-one set. Choose the first grid point at least $g$, using $g\gg1/\ln^3(2n)$. The possible labels satisfy the bounds at $s=(1+O(1/n))g$. Enlarging the absolute constants in the inverse estimates accommodates this rounding. For the distinguished corner the modular collision probability is bounded by its native probability plus $e_p(P,w)$. Taking logs of this upper bound gives (1), since
~~~math
 \ln Y_n(\alpha)\le ng+O(ne^{-c/g}),\qquad
 \ln L\le(1/8+o(1))ng^2/\ln(1/g),\qquad
 \ln n=o(ng^2/\ln(1/g)).
~~~
The same sieve applies to all the native-injective corners in the spaced late positions and to the qualitative native bound for two arbitrary positions. A sharper estimate applies to **individual original powers**. For $4d\le j<n$, every binary word at $\alpha^j$ is native-injective since $R^j\ge2$. In the sieve give weight $1/n$ to each of the $n$ powers, in place of the uniform weight on all native endpoints. Removing the additional exceptional primes by the same estimate gives simultaneously
~~~math
      \ln\frac{p}{K(x^j)}\le
        \left(\frac18+o(1)\right)\frac{ng^2}{\ln(1/g)}
        \qquad(4d\le j<n).
~~~
Here the factor $n$ costs only $O(\ln n)$ and the $2^{-n}$ native term is at most $1/p$.

In particular the cost of taking every center and every second free site is already included in the count of distinct primary endpoints. For (2), write $v=\log_pY(x)$. If $v<\epsilon$ along a sequence with $\epsilon\downarrow0$, (1) implies $\epsilon\le v+((\ln2)/8+o(1))v^2/\ln(1/v)$, since $n/\ln p\to1/\ln2$. Monotonicity of the correction near zero gives the stated bound.

## A sparse perturbation at every prime

Here no primes are removed. Along any eligible sequence with $g\to0$ set $V=\ln(1/g)$ and fix $A>1$, $\delta>0$. There is a set of original positions $J$ such that, from **any** binary word, flipping exactly
~~~math
        h=\left\lceil(A^2/8+\delta)\,ng^2/V^2\right\rceil
~~~
positions of $J$ gives distinct endpoints. The fraction having order below $n$, equal to zero, or having log support per site at most $Ag$, is at most $\exp[-(\delta-o(1))ng^2/V]$.

Take $J$ dissociated, of maximum size $b$. The shattering bound $Y(x)\le\sum_{i=0}^b\binom ni$ gives $b\ge(1-o(1))ng/V$ by the binomial entropy estimate. Flipping any of its bits changes its power by a prescribed sign. Changing signs preserves dissociation, as complementing the negatively signed bits translates the whole sumset. Thus the $\binom bh$ choices give distinct endpoints even with all other bits frozen. Their log count is at least $h\ln(b/h)\ge(A^2/8+\delta-o(1))ng^2/V$. The count of all slow marks anywhere in the field is at most $\exp[(A^2/8+o(1))ng^2/V]$ by the same census at $s=Ag$, including at most $n^2+1$ low-order or zero marks. Dividing proves the claim. [Shattering bound](../../research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)

There is also a single ordinary sum $t$ of at most $\lceil(A^2/4+\delta)ng^2/V^2\rceil$ original powers such that no two members of this entire exceptional set differ by $t$. Apply the preceding count from the zero word at this new radius. The difference set has size at most the square of the exceptional count. This supplies a separating translation at the original prime even when the density-one two-bit theorem does not apply.


## The remaining finite-field problem

Fix, for example, the exponent $99/100$. On the density-one set of primes above it suffices to prove the existence of a constant $c>0$ such that $Y(x)\ge p^c$ for eligible $x$ having **all three** of the following properties.

1. Every $x^j$ with $\lceil n/2\rceil\le j<n$ has $K(x^j)>p^{99/100}$.
2. For any assignment of all digits except a single site in that same upper half, one of the two endpoint multipliers has $K>p^{99/100}$.
3. For any assignment of all digits except any two distinct sites in the entire word, at least one of the four endpoint multipliers has $K>p^{99/100}$.

The exceptional cases outside this class already have a uniform positive exponent on these primes. Otherwise one could take $g\to0$ outside the class and contradict the three bounds above. To check sufficiency for the original conjecture, if the gap failed, for every fixed small $\delta>0$ one could choose a fixed nontorsion algebraic unit with $\log M<\delta$. At primes splitting completely in its splitting field, its binary support is at most $C_\alpha n^{C_\alpha}M^n$ by reduction of native equalities. These primes have positive relative density. Outside a density-zero set their scalar order exceeds $\sqrt{p/\ln p}$, hence exceeds the published bad-prime order cutoff as well as $n$. Intersect with our retained primes and take a diagonal sequence $\delta\downarrow0$. It gives $g\to0$ inside the stated class, contradicting the proposed $c$. Conversely a positive measure gap rules out $g\to0$ at every eligible mark by the all-prime inverse. The published equivalence itself quantifies the number of $\delta$-bad primes by $O_\varepsilon(X^\varepsilon)$ for every $\varepsilon>0$ and a corresponding $\delta>0$. The positive-density specialization explains why one retained density-one set suffices for this restricted test. [Published finite-field formulation, Theorem 4 and Lemmas 5–6](https://arxiv.org/pdf/1810.13363#page=3)

The conditions say how rapidly the neighboring multipliers grow. The missing bound is on $Y(x)$ itself when all three conditions hold.
