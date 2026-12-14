# The frequency of exceptional lists of increasing integers

Let $B=\lfloor 2^{m/2}\rfloor$. Choose an $m$-element subset of $[1,B]$ uniformly and write its elements in increasing order as $v_0,\ldots,v_{m-1}$. Group the binary words $I$ by their integer sums $\sum_{i\in I}v_i$. Write $W_I(T)=\sum_{i\in I}T^i$. Three distinct words in one group pass if $W_I-W_J$ and $W_I-W_K$ have only monomial and cyclotomic common factors.

Let $P_m$ be the probability that **some largest group contains no passing triple**. At this one fixed exponential size, uniform exponential growth of the binary power sums is equivalent to
```math
                        P_m\le \exp(-\delta m^2)
                  \quad\text{for some fixed }\delta>0
                  \text{ and all sufficiently large }m.                 \tag{1}
```
Let $`H_*`$ denote the infimum of the positive logarithmic Mahler measures of algebraic units. With $F_m=(\ln\ln m/\ln m)^3$, the unconditional bounds are
```math
       (9/8-o(1))F_m\ \le\ \frac{-\ln P_m}{m^2},\qquad
       \limsup_{m\to\infty}\frac{-\ln P_m}{m^2}\ \le\ H_* .            \tag{2}
```
In particular if the uniform growth statement fails, the normalized log probability tends to zero along **all** widths. The polynomial gcd and all probabilities in (1) use only the finite lists above. [Deterministic three-subset problem and binary growth equivalence](common-roots-of-equal-subset-sums-of-increasing-integers.md)

There is a stronger conclusion for typical lists. For each fixed $0<\gamma<9/4$, with probability at least
```math
       1-\exp\!\left[-\big((9/4-\gamma)/2-o(1)\big)m^2F_m\right] ,
```
in **every** largest group, **every** pair of distinct members can be completed to a passing triple by all but an $\exp(-\gamma mF_m)$ fraction of the group's members. The estimate already uses the given increasing order. A perturbation bound below applies around every prescribed increasing list.

## Counting independent equalities in a largest group

Write $U_m$ for a uniform lower bound on minus the logarithm of the largest fair binary atom at any nonzero noncyclotomic root of a nonzero ternary polynomial of degree below $m$. Removing initial zeros from the polynomial makes that root an algebraic unit. We can take $U_m=(9/4-o(1))mF_m$. If $`H_*>0`$ we can also take $`U_m=m I(H_*)`$, where $`I(h)=u\,\mathrm{arctanh}(u)-h`$ and $u=\sqrt{1-e^{-2h}}$. These bounds apply to every prescribed value of a power sum. [Binary atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Asymptotic degree bound and its use at a ternary root](common-roots-of-equal-subset-sums-of-increasing-integers.md#three-subsets-in-a-single-sum-fiber-suffice)

Here is the finite estimate with an arbitrary integer $B\ge m$. Let $S=2^m/(1+mB)$, a lower bound on the size of every largest group. Fix $0<\eta\le1$ and an integer $k\ge1$ such that $k+1\le m$ and $2^{k+1}\le\eta S/2$. Let the exceptional event be that in some largest group some distinct $I,J$ have at least a fraction $\eta$ of members failing to complete a passing triple, counting repeated words as failures. Then its probability is at most
```math
    4^m \left(\frac{2(2+m\,2^m e^{-U_m})}{\eta S}\right)^k
                 \frac{\binom{B}{m-k-1}}{\binom{B}{m}} .                 \tag{3}
```

For a fixed pair $I,J$ there are at most $m-1$ candidate nonzero noncyclotomic roots. At each such root, at most $2^m e^{-U_m}$ words have the value of $W_I$. Thus there are at most $`2+m\,2^m e^{-U_m}`$ choices for any single failing third word before looking at the integer labels. Use the two repeats in this count even if the root set is empty.

For an exceptional list fix a witnessing group and pair. Choose $k$ ordered failing words from this group, retaining linear independence over the rationals of their difference vectors from $I$ together with $J-I$. At a stage of rank $r$ at most $2^r$ binary words are in the current affine span. Indeed projection onto $r$ suitably chosen coordinates is injective there. At every choice at least $\eta S/2$ possibilities survive. Each resulting tuple imposes $k+1$ linearly independent equal-sum equations on the labels.

For any fixed system of $r$ independent equations on a sorted list, choose $r$ pivot columns. There are at most $\binom{B}{m-r}$ ways to fill the other columns in increasing order, and the equations determine the pivot entries uniquely. Thus the probability of all equations is at most $\binom{B}{m-r}/\binom{B}{m}$. This argument also works with an arbitrary prescribed right-hand side. Count the ordered tuples by first choosing a pair in at most $4^m$ ways and then choosing the failing words as above. Divide the expected count by the minimum count on an exceptional list. This proves (3).

For $B=\lfloor 2^{m/2}\rfloor$ and $\eta=\exp(-\gamma mF_m)$ take $k=\lfloor\log_2(\eta S)\rfloor-2=(1/2-o(1))m$. Bound the binomial ratio by $(m/(B-m+1))^{k+1}$. With the stated unconditional choice of $U_m$, the logarithm of (3) is at most
```math
                 O(m\ln m)-k\big(U_m+\ln\eta\big).
```
This proves the typical-list assertion. Taking $\eta=1$ gives the first inequality in (2), since a largest group with no passing triple has no completion for any pair. If $`H_*>0`$, the same choice with $\eta=1$ gives
```math
                    \liminf_{m\to\infty}-m^{-2}\ln P_m
                              \ge \tfrac12 I(H_*)>0 .                  \tag{4}
```
The choice $B=\lfloor e^{cm}\rfloor$ at any fixed $0<c<\ln2$ replaces the factor $1/2$ in this calculation by $1-c/\ln2$.

## Many exceptional sorted lists from one slow source

Fix a nontorsion unit $\alpha$ with $H=\ln M(\alpha)<(\ln2)/2$. The integral-basis encoding of its first $m$ powers gives signed integers $b_i$ with $\max_i|b_i|\le\exp((H+o_\alpha(1))m)$ for which $\sum e_i b_i=0$ for signed digits $e_i$ implies $\sum e_i\alpha^i=0$. Take $Q=1+2m\max_i|b_i|$. Whenever the labels satisfy $v_i\equiv b_i\bmod Q$, all equal-sum differences vanish at $\alpha$ because the absolute value of the signed sum of the $b_i$ is below $Q$. In fact no triple in any group passes. [Integral encoding and size bound](common-roots-of-equal-subset-sums-of-increasing-integers.md#how-small-integer-labels-can-encode-a-power-list)

Partition the first $m\lfloor B/m\rfloor$ integers into $m$ disjoint consecutive intervals of length $\lfloor B/m\rfloor$. Choose $v_i$ in interval $i$ in its prescribed residue class. Each interval has at least $\lfloor\lfloor B/m\rfloor/Q\rfloor$ choices. This number is at least $B/(3mQ)$ for all sufficiently large $m$ at the fixed source. Dividing the product by $\binom Bm\le(\mathrm eB/m)^m$ gives
```math
                P_m\ge(3\mathrm e Q)^{-m}
                     \ge\exp\big(-(H+o_\alpha(1))m^2\big).
```
The degree-ten unit has $H<(\ln 2)/2$, so we may take sources approaching $`H_*`$ within this range. This gives the second inequality of (2). Along with (4) it proves (1) in both directions. Requiring the absence of a passing triple in *every* group in the definition of $P_m$ gives the same equivalence and both bounds, since the lower construction already has that stronger property.

## An experiment using only one prime cyclic group

For a prime $p$ let $m=\lceil2\log_2p\rceil$ and draw $v_0,\ldots,v_{m-1}$ independently and uniformly in the additive group $\mathbb F_p$. Partition the binary words by $\sum_{i\in I}v_i\bmod p$. Say that three distinct members of one group pass if, for **each** $x$ for which $1,x,\ldots,x^{m-1}$ are distinct nonzero residues, their three sums on these powers do not all agree. Let $P(p)$ be the probability that some largest group has no passing triple. There are no polynomial gcds in this experiment.

For $m_X=2\log_2 X$ let $\overline P(X)$ be the average of $P(p)$ over the primes in $(X,2X]$. Then
```math
         (9/8-o(1))F_{m_X}\le \frac{-\ln\overline P(X)}{m_X^2},
         \qquad
         \limsup_{X\to\infty}\frac{-\ln\overline P(X)}{m_X^2}\le H_* .    \tag{5}
```
A positive constant lower bound for the middle expression at all sufficiently large $X$ is equivalent to uniform exponential growth of the original power sums. The same equivalence holds if the lower bound is required at every sufficiently large prime individually. For fixed $0<\gamma<9/4$ the stronger estimate concerning every pair and an $\exp(-\gamma mF_m)$ fraction of third choices holds separately at every sufficiently large prime with the same exceptional exponent as for the sorted integers.

For a fixed pair of words its nonzero difference polynomial has at most $m-1$ scalar roots in this prime field. At each qualifying $x$, the largest fair binary atom is at most $\exp[-(9/4-o(1))mF_m]$. To see the constant at this width, the all-prime observed-atom estimate for order at least $m$ either gives $E\gg m\ln\ln m/\ln m$ for the negative log peak, or a nontorsion lift of degree at most $m$ and small measure $H$ for which the digit estimate gives $E\ge(1-o(1))mH$ as $H\to0$. The first bound exceeds the asserted scale and Louboutin's asymptotic height bound applies in the second. Under a positive uniform gap there is a fixed $u>0$ with $E\ge u m$ at all these marks. Indeed when $E/\ln p$ is below a sufficiently small fixed threshold, the observed-atom inverse gives either a cyclotomic alternative with $E\gg\min(m,\mathrm{ord}_p x)$ or a nontorsion marked unit with $H\ll E/m$. [All-prime digit estimate, especially (2) and (6)](../../research/lehmer-mahler-measure/certifying-ordinary-binary-growth-by-digit-tests-on-the-original-powers.md) · [Observed-atom inverse at fixed threshold](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

Now $S=2^m/p$ bounds the largest group size from below. In the proof of (3) use independence of the differences **over $\mathbb F_p$**. An affine space of dimension $r$ there still contains at most $2^r$ binary words by projection. For uniform independent labels any $r$ independent equations hold with probability exactly $p^{-r}$. Thus (3) holds with the binomial ratio replaced by $p^{-k-1}$. The resulting pointwise bound gives the first part of (5), since $m=m_X+O(1)$ throughout the prime interval. The fixed positive atom exponent under a gap also proves the required positive constant pointwise.

For the lower construction fix the unit $\alpha$ from the preceding section. It has scalar reductions $x$ of order greater than $p^{1/3}$ at a positive proportion of the primes in each sufficiently large dyadic interval. For example use completely split primes in its fixed splitting field. Those with a reduction of order at most $(2X)^{1/3}$ divide the product of the nonzero norms $N(\alpha^j-1)$ for $j\le(2X)^{1/3}$, whose logarithm is $O_\alpha(X^{2/3})$. This discards a vanishing proportion. At any remaining prime select each integer representative of $v_i$ in $[0,p/m)$ and congruent to $b_i\bmod Q$ from the same encoding. Distinct subset totals are now in $[0,p)$, so equality modulo $p$ forces equality over the integers. Every such equality holds at $\alpha$ and hence at its eligible reduction $x$ for all words simultaneously. Since $mQ=o(p)$, the independent choices have probability at least $(2mQ)^{-m}\ge\exp(-(H+o_\alpha(1))m^2)$. The positive proportion of primes disappears on the normalized log scale. Taking the infimum over fixed sources proves the upper limit in (5) and both converses. [High-order reductions at a fixed source](identifying-one-prime-field-multiplier-by-three-equal-subset-sums.md#a-third-word-and-the-obstruction-at-short-widths)

## A converse at the very same prime by rounding the powers

The exceptional probability also controls the worst original subset count at **each** prime. This comparison uses only the finite group. Put
```math
   g_p=\min_x\frac{\ln|\Sigma_m(x)|}{m},\qquad
   u_p=\min_x-\frac1m\ln\max_y\Pr_I[W_I(x)=y],
   \qquad E_p=-m^{-2}\ln P(p),
```
where $I$ is a fair binary word and the minima use the same multipliers with $m$ distinct powers. Then, for absolute implied constants and all sufficiently large $p$,
```math
   \left(\tfrac12-O(1/m)\right)u_p-O(\ln m/m)
     \ \le\ E_p\ \le
      \ \min\!\left(\frac{\ln p}{m},
          \min_x\frac{\ln|\Sigma_m(x)-\Sigma_m(x)|}{m}
                     +O(\ln m/m)\right)
     \ \le\ 2g_p+O(\ln m/m).                                             \tag{6}
```
In particular $E_p\to0$ if and only if $g_p\to0$ along **any prescribed sequence of primes**, including a sequence of relative density zero. For the reverse implication from small $E_p$ use the first inequality and the ordinary cube shattering bound. If the maximum atom at a minimizing $x$ is $e^{-mu_p}$, a set of $D$ dissociated positions forces $D\ln2\le mu_p$. The support at that $x$ is at most $\sum_{j\le D}\binom mj$, by taking lexicographically first representatives and applying Sauer's inequality. Thus $u_p\to0$ forces $g_p\to0$. [Shattering proof on the original sites](which-short-word-slopes-must-occur-on-the-even-positions.md#direct-bounds-for-the-original-positions)

For the first inequality take $\eta=1$ in the finite-field count and $k=\lfloor\log_2(2^m/p)\rfloor-2=m/2+O(1)$. The trivial peak estimate $2^m e^{-mu_p}\ge1$ absorbs the two repeats in (3). This costs $O(m\ln m)$ in the logarithm.

For the other direction fix a mark $x$ and let $D=|\Sigma_m(x)-\Sigma_m(x)|$. There is a nonzero multiplier $t$ for which every nonzero difference $d$ satisfies
```math
                    \|td/p\|_{\mathbb R/\mathbb Z}>1/(8D),
```
using any integer representative in the numerator. Indeed for each fixed $d$ its nonzero multiples are uniform when $t$ is uniform, and at most $2\lfloor p/(8D)\rfloor$ residues lie in the forbidden arc. Summing the probabilities over the fewer than $D$ nonzero differences gives less than one.

Set $Q=8mD$ and round the numbers $Q[t x^i]_p/p$ to the nearest integers $b_i$, where brackets use residues from zero to $p-1$. For every signed word $\epsilon$, simultaneously,
```math
       \sum_i\epsilon_i b_i=0\bmod Q
                         \quad\Longrightarrow\quad
       \sum_i\epsilon_i x^i=0\bmod p .
```
Indeed rounding contributes at most $m/(2Q)$ to the circular distance of the scaled sum. This is smaller than the separation just proved. If $p\ge4mQ$, drawing each $v_i$ in $[0,p/m)$ and in the class $b_i\bmod Q$ has probability at least $(2mQ)^{-m}$. All subset sums then avoid wraparound and every equal pair at $v$ agrees at $x$. No triple passes in any group. Independently, the one vector $v_i=x^i$ has probability $p^{-m}$ and gives the same obstruction. If $p<4mQ$, that trivial bound already gives $E_p\le(\ln D+O(\ln m))/m$. This proves (6). Thus a bound on the frequency of exceptional random lists would give a quantitative bound on the original geometric subset sums at that same prime.

In particular take the original width $n=\lceil\log_2 p\rceil$. For **every** $x$ with at least $m$ distinct powers,
```math
            |\Sigma_n(x)|\ \ge\ (32m^2)^{-1/4}\,P(p)^{-1/(4m)} .         \tag{7}
```
Indeed both cases of the rounding argument give $P(p)\ge(32m^2D)^{-m}$, while $D\le|\Sigma_m(x)|^2\le|\Sigma_n(x)|^4$ by splitting the word into two intervals. The bound $P(p)\le e^{-\delta m^2}$ therefore gives $\ln|\Sigma_n(x)|\ge(\delta/2-o(1))n$ directly. The remaining orders between $n$ and $m$ already have a positive exponential rate at width $n$ by the order bound. The same block splitting transfers a positive rate to the shorter prefix $\lfloor\log_2 n\rfloor$. [All-prime bound for orders comparable to the logarithmic width](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md)

### An exact probability at seven

At $p=7$ the experiment has $m=6$ and $P(7)=12/7^6$. Precisely the nonzero scalar multiples of the two geometric lists are exceptional.

The eligible marks are $3,5=3^{-1}$. For each, the six weights enumerate the nonzero residues. Under either reading ten subsets have sum zero and nine have each other sum. Indeed the nontrivial Fourier coefficient of the unnormalized count is $\prod_{a=1}^6(1+\zeta^a)=1$ at a primitive seventh root $\zeta$, by evaluating $\Phi_7$ at $-1$. Every largest group for the random labels has at least ten members. If it has no passing triple, the ordered pairs of readings at $3,5$ of its members lie in one row or one column. Otherwise there are two members differing in both readings and they pass with any distinct third member. Here we used the elementary fact that points which pairwise share a coordinate all lie in one row or one column. The largest group must therefore equal the ten zero-sum words at one of the two marks and has size exactly ten.

Index coordinates by the six residues of this geometric reading. The empty subset belongs to the group, so the label sum there is zero. The pairs $`\{1,6\},\{2,5\},\{3,4\}`$ and the triple $`\{1,2,4\}`$ force the six labels in residue order to be $(a,b,a+b,-a-b,-b,-a)$. All six are nonzero and distinct. A zero would add a singleton to the zero group, and a repetition among nonzero values would add a new pair of opposites. Either would give more than ten. Dividing by $a$, the requirement that $\pm1,\pm b/a,\pm(1+b/a)$ be distinct leaves just $b/a=2$ or $4$ modulo seven. The resulting map on residues is multiplication by $a$ after either identity or inversion. This gives exactly the twelve lists asserted, all of which indeed have an exceptional largest group.

## Small increasing perturbations of an arbitrary list

Start with any deterministic increasing list $a_0,\ldots,a_{m-1}$ in $[1,B]$ for $B=\lfloor2^{m/2}\rfloor$. Choose a uniform increasing list $1\le u_0<\cdots<u_{m-1}\le L$ and use $v_i=a_i+u_i$. Fix $\lambda,\gamma\ge0$ with $\lambda+\gamma<9/4$, and put
```math
                    L=\lfloor B e^{-\lambda mF_m}\rfloor,
                    \qquad \eta=e^{-\gamma mF_m}.
```
Uniformly over the initial list, the probability that some pair in a largest final group has at least an $\eta$ fraction of failing third choices is at most
```math
                \exp\!\left[-\big((9/4-\lambda-\gamma)/2-o(1)\big)
                                m^2 F_m\right].
```
Indeed the deterministic size bound gives $S=2^m/(1+m(B+L))$. The pivot argument counts solutions of an inhomogeneous system for the offsets, with binomial ratio $\binom{L}{m-k-1}/\binom Lm$. The extra term in the logarithmic estimate is at most $k\ln((B+L)/L)=k(\lambda mF_m+O(1))$. Hence the same proof applies. In particular an improving perturbation exists at this resolution around every starting list, even a list engineered to fail before the perturbation. Establishing a positive constant in (1) still requires control of the exceptional lists themselves.
