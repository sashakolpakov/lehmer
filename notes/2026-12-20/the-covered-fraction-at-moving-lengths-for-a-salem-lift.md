# The covered fraction at moving lengths for a Salem lift

For a Salem lift of small log measure $g$, the worst covered fraction is **asymptotic to $\sqrt{2g}$**. Every asymptotically minimizing list length is equivalent to $mg^{3/2}/(2\sqrt2)$ at width $m$. The [leading term](#the-leading-term-at-a-salem-lift) follows from a count of long runs and a separate estimate for matched slots. In particular the worst scale lies strictly between the short lists dominated by matched slots and the fixed fractions of the factorial crossing.

## The estimates

Use the [covering problem on the position cycle](the-sum-of-a-returning-list-and-a-set-of-positions.md#a-covering-problem-on-the-cycle-of-positions). In a word of width $m$, sample two independent uniform ordered lists of $j$ positions with repetitions and condition on equality of the two sums of the corresponding powers. Write $I$ for the set of positions appearing in the left list. For a deterministic set $B$ of $b=\lceil m/j\rceil$ positions put

~~~math
      \Psi_j(B)=\frac1m\mathbb E_j|I+B|,\qquad
      \rho=j/m,\qquad B_0=\{0,\ldots,b-1\},
~~~

where $\mathbb E_j$ uses the conditioned law and addition is modulo $m$.

Let the powers be those of a nontorsion algebraic unit of degree $d$ and log Mahler measure $H\to0$. Assume it has a real conjugate of absolute value $e^g>1$ with $H\le C_0 g$ for a fixed $C_0$. We assume

~~~math
                           d\ln(3m)\le mg^2 .
~~~

The estimates apply as well at any reduction to a root $x$ of the minimal polynomial modulo a prime $p$ with

~~~math
                       mH+d\ln(3m)<\ln p .
~~~

In fact all list comparisons through $m$ then lift because a nonzero difference has absolute norm at most $(2m)^d e^{mH}$, and a difference reading zero modulo $p$ has norm divisible by $p$. These hypotheses hold at all sufficiently large bit lengths $m$ for each fixed unit of sufficiently small measure, at primes admitting the reduction. A real conjugate of modulus $e^{-g}$ works too by reversing the positions and using the inverse unit. This operation reflects the shifts, preserving minima and the consecutive choice up to translation.

**Theorem.** Uniformly for $1\le j\le m/2$, with constants depending at most on $C_0$, write

~~~math
              f_g(\rho)=\min\left(1,\frac{\rho}{g}+\frac{g^2}{\rho}\right).
~~~

Then

~~~math
      \boxed{\displaystyle
          f_g(\rho)\ll\min_{|B|=b}\Psi_j(B)
             \le\Psi_j(B_0)
             \ll f_g(\rho)+\frac{\ln(H/g)}{\ln(1/g)}.}                 \tag{1}
~~~

For a Salem lift $H=g$, so the extra term vanishes. In that case

~~~math
       \boxed{\displaystyle
         \min_{1\le j\le m/2}\min_{|B|=\lceil m/j\rceil}\Psi_j(B)
                                      \asymp\sqrt g .}                \tag{2}
~~~

Taking $j=\lfloor mg^{3/2}\rfloor$ and the first $b$ positions attains this order. Conversely any choice with $\Psi_j(B)=O(\sqrt g)$ requires $j\asymp mg^{3/2}$ by (1). The estimates are conditional on the parameters of a lift. They leave open whether such log measures can tend to zero.

Two separate arguments control the upper bound. First we count the occupied intervals at length comparable to $\ln(1/g)/g$ by determining one slot per separated interval from all the others. Then we show that the nonzero multiplicity differences form few runs at this resolution. The second step uses a uniform estimate on visits to a small interval for the real recurrence starting from **any** state.

## Moment estimates and the lower bound

Write $M_j$ for the probability of a return before conditioning, $M_0=1$ and $v_j=M_j/M_{j-1}$. Use the real conjugate $\beta$ with $|\beta|=e^g$. The [two estimates for hitting a translate (2)](the-sum-of-a-returning-list-and-a-set-of-positions.md#two-ways-to-hit-a-random-translate) give

~~~math
                 \Psi_j(B)\gg\max(\sqrt{v_j},\rho/v_j).               \tag{3}
~~~

Their proof also applies before reduction. Use Haar characters $\chi$ of $\mathbb Z[\beta]$ and $z_i=\chi(\beta^i)$. For a nonzero multiplier $1+\beta^h$, including negative $h$, multiplication on this order is injective with a full rank integer matrix. Its dual thus preserves Haar probability. None of these multipliers vanishes.

We claim

~~~math
 \begin{aligned}
       v_j&\asymp \rho &&(0<\rho\le g^2),
       \\ v_j&\asymp (\rho/g)^2 &&(g^2\le\rho\le g/2),
       \\ v_j&\asymp 1 &&(g/2\le\rho\le1/2).
 \end{aligned}                                                        \tag{4}
~~~

For $g^2\le\rho\le g/2$ take $\ell=\lfloor 2j/H\rfloor\le m$ and use just the first $\ell$ positions in both lists. The number of possible single readings is at most $(10m)^d e^{\ell H}$ by [norm packing](halving-a-cayley-return-by-exchanging-two-prefixes.md#the-first-crossing-at-all-lengths). Thus

~~~math
      \ln M_j\ge 2j\ln(\ell/m)-\ell H-d\ln(10m)
                \ge 2j(\ln(2\rho/H)-1)-O(d\ln(3m)).                  \tag{5}
~~~

Log convexity gives $v_j\ge M_j^{1/j}\gg(\rho/g)^2$. For $\rho\ge g/2$ use the same count on all $m$ sites, obtaining $v_j\gg1$. For $\rho\le g^2$ use $M_j\ge(\rho/(2e))^j$ by permutations of distinct lists.

For the upper bounds put $F_m(t)=\mathbb E_\chi\exp(t\sum_{i<m}\Re z_i)$. Uniformly for $0<t\le g$ we have

~~~math
                        \ln F_m(t)\ll m t^2.
~~~

For $g^{5/4}\le t\le g$ this follows from the [real pressure estimate (1)](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#the-estimates) with error $O(mg^{3-1/8})$. A negative $\beta$ gives the same integral by changing signs of the odd powers inside the real parts of characters. For $t<g^{5/4}$ use the [inverse cube bound (1)](../2026-12-19/a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound), with $h=H$ and $\lambda=t/H$. It gives $m^{-1}\ln F_m(t)\ll t^2+H\exp(-c(H/t)^3)\ll t^2$, since $H/t\ge g^{-1/4}$ and $H\ge g$. The limiting log pressure bounds each finite value by supermultiplicativity from nonnegative Fourier coefficients.

Keeping just the terms with $2j$ slots of each sign in $F_m(t)$ gives

~~~math
               M_{2j}^{1/(2j)}\ll(\rho/t)^2\exp(O(t^2/\rho)).
~~~

Choose $t=\min(\sqrt\rho,g)$ and use $v_j\le(M_{2j}/M_j)^{1/j}$ with the preceding lower bounds for $M_j$. This proves (4). Substituting in (3) proves the lower side of (1).

## The number of occupied intervals

For the upper side it suffices to work on $g^2\le\rho\le g/2$. Set $T=\ln(1/g)$, fix a sufficiently large absolute $D$ to be specified later, and put

~~~math
                 L=\lceil D T/g\rceil .
~~~

Divide the positions into successive intervals of length $L$, allowing a shorter last one. Let $K$ be the number of intervals containing a slot on either side. We claim

~~~math
                  \frac{L\mathbb E_j K}{m}\ll f_g(\rho).             \tag{6}
~~~

For $\rho\le g^{7/4}$ use $K\le2j$, since $\rho T/g\ll g^2/\rho$ throughout that range. For the rest we prove $\mathbb E_j K\ll j/T$.

Partition the integer line into cells of length $L$ with an offset $s$ modulo $L$. Delete the first and last $R=\lceil 3T/g\rceil$ positions of each cell to form its interior. Let $k_s$ be the number of cells occupied on either side and $l_s$ the number with an occupied interior. Always $k_s\ge K/2$. For every returning pair there is an offset with $l_s\ge(9/10)k_s$. Indeed, for its set $S$ of occupied positions, summing $k_s$ over all offsets counts $|S+[0,L)|$ on the integers, and summing $l_s$ gives $|S+[0,L-2R)|$. The ratio is at least $1-2R/L$ because $|S+[0,u)|$ is $u$ plus the sum of the gaps between successive elements of $S$ truncated at $u$. Take $D\ge100$.

Fix such an offset, its $k$ occupied cells and the assignment of each of the $2j$ slots to those cells. Mark $\lceil9k/10\rceil$ different cells and one designated slot in the interior of each, using any such choice. For a fixed assignment of slots to cells the number of ways to make these marks is at most $2^{2j}$, by taking a subset of the slots. The positions of the marked slots are determined by all the unmarked positions and the return equation. To see this, compare two different assignments and consider the highest differing marked cell. Let $u$ be the larger of the two exponents there. The contribution to the difference has modulus at least $(1-e^{-g})e^{gu}$. All lower differing cells together contribute at most

~~~math
                   \frac{2\exp(gu-2gR)}{1-\exp(-gL)}
                               <(1-\exp(-g))\exp(gu).
~~~

This works also for negative $\beta$ by the reverse triangle inequality.

There are at most $n=\lceil m/L\rceil+2$ available cells. The number of returning pairs counted for this $k$, allowing every offset, is therefore at most

~~~math
                 L\binom nk\, k^{2j} 2^{2j} L^{2j-9k/10}.
~~~

Divide by the total number $m^{2j}M_j\ge(c j/g)^{2j}$ from (5). For $k\ge j/T$ we have $n/k\ll g/\rho\le g^{-3/4}$ up to an absolute factor, so $\ln(en/k)-(9/10)\ln L\le-T/10$ eventually. The log probability for this $k$ is at most

~~~math
                 \ln L+2j\ln(C kT/j)-kT/10.
~~~

For $k\ge C' j/T$ with $C'$ large enough this is at most $-kT/20$, using $j\gg d\ln(3m)$ and $\ln L=o(j)$. Summing this tail and using $K\le2k$ on the chosen offset gives (6).

## A visit bound from every initial state

Use
$\gamma=e^g$, $\omega=g^{5/2}$ and weights

~~~math
              W(r)=\frac{e^{g\cos r}}{I_0(g)}
                      =\sum_{c\in\mathbb Z}p_c e^{\mathrm i cr},
      \qquad I_0(g)=\frac1{2\pi}\int_0^{2\pi}e^{g\cos r}\,dr .
~~~

Thus $p_0=1$, $p_{-c}=p_c\ge0$, $p_c\le(g/2)^{|c|}/|c|!$ by expansion, and $W(0)\le\gamma$. From a real state $x$ take the step $x\mapsto\gamma x+c$ with weight $p_c$. Write $\mu_n^x$ for the weighted measure of the state after $n$ steps starting at $x$, and $\mu_n^{x,+}$ for the part with final digit nonzero.

We prove that for some fixed absolute $A>20$,

~~~math
 \boxed{\begin{aligned}
   \sup_x\sum_{n\ge0} e^{-\omega n}
                \mu_n^x([-g^A,g^A])&\ll g^{-5/2},
   \\ \sup_x\sum_{n\ge1} e^{-\omega n}
                \mu_n^{x,+}([-g^A,g^A])&\ll g^{1/6}.
 \end{aligned}}                                                        \tag{7}
~~~

This is a version of the [small interval and last digit estimates (7)–(11)](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#a-positive-fourier-sum-compares-the-masses-of-two-small-intervals) with explicit dependence on $g$ and an arbitrary initial state. The weights here allow unbounded digits.

### Comparing the intervals

Truncate all sums at a common arbitrary $N$. Denote the two sums in (7) with exponent $a$ on the radius by $E_a^x,V_a^x$, respectively. Write $E_a=E_a^0$. Put

~~~math
       M(r)=\sum_{n=0}^N e^{-\omega n}
                     \prod_{i=0}^{n-1}W(\gamma^i r),
          \qquad I(R)=\int_0^R M(r)\,dr .
~~~

Every product is nonnegative. By the triangular and squared sinc kernels in the linked comparison,

~~~math
             E_a\asymp g^a I(g^{-a}),\qquad E_a^x\ll E_a .
~~~

For the second bound each product acquires a factor $\exp(\mathrm i r\gamma^n x)$, of modulus one, so the same squared sinc upper bound applies. The mass of $[-B,B]$ for $B\ge1$ is likewise at most $C B I(1)$, uniformly in the initial state, using the kernel at radius $B$.

For fixed $A>20$ we have

~~~math
        I(1)\ll_A (g E_A+T)/\omega,
        \qquad E_4\ll_A E_A+T/g .                                    \tag{8}
~~~

Indeed $M(r)\le1+e^{-\omega}W(r)M(\gamma r)$ and $W(r)\le\gamma$, so $\int_1^\gamma M\ge\omega I(1)-O(1)$. For $r\ge1$ and $\gamma^k r\le g^{-A}$ the product of the first $k$ factors is $O_A(1)$ by the [geometric sum estimate (3)–(4)](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#a-finite-geometric-sum-estimate), since here $\ln W(r)\le g\cos r$. Iteration gives $M(r)\ll_A T/g+M(\gamma^k r)$ in this range. Integrate over $[1,\gamma]$ and average over the last $\lfloor1/g\rfloor$ integers $k$ with $\gamma^{k+1}\le g^{-A}$. The dilated intervals are disjoint up to endpoints, each with $\gamma^{-k}\ll g^A$. This gives $\int_1^\gamma M\ll_A T+g E_A$. For the second bound in (8), use the same iteration on $[1,g^{-4}]$ with $\gamma^{-1}g^{4-A}\le\gamma^k\le g^{4-A}$ to get $E_4\ll_A g^4 I(1)+T/g+E_A$ and apply the first bound.

### Counting terminal nonzero digits

For $b'\ge4$ fixed and $a$ sufficiently large depending on $b'$ we show

~~~math
         V_a^x\ll_{a,b'} g^{8/3}E_{b'}
                        +g^{1/2}(1+V_{b'}^x)+g^6 I(1).               \tag{9}
~~~

We give the details of the changes to the [suffix argument](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#counting-the-last-nonzero-digits). Take $L'=\lceil(b'+2)T/g\rceil$. Reading backwards from the last nonzero digit, stop on reaching a gap larger than $L'$ between nonzero digits, the beginning of the word or a fixed large number $R'$ of nonzero digits. If $h\le R'$ digits are retained, with positions $1=s_1<\cdots<s_h$ measured from the preceding state $y$ and values $c_i\ne0$ in chronological order, the end condition is

~~~math
                \left|y+\sum_{i=1}^h c_i\gamma^{-s_i}\right|
                               \le g^a\gamma^{-s_h}.                 \tag{10}
~~~

All internal gaps are at most $L'$. Drop the suffix discount for upper bounds. The total contribution with some $|c_i|>1/g$ is $O_{a,b'}(g^6 I(1))$. Indeed $|y|\le1+\sum_i|c_i|$ by (10), so the mass of possible preceding states is at most $C(1+\sum_i|c_i|) I(1)$. Summing the weights times this bound over the at most $(L')^{h-1}$ gap choices gives the claim by the factorial tails, for any fixed $R'$. Henceforth use $|c_i|\le1/g$.

Suppose first that $h<R'$ and $|y|\le g^{b'}$. One digit cannot work. For two digits, two magnitudes one cannot work either, by the spacing $1-\gamma^{-1}$. With a larger digit the sum of the weights over digit choices is $O(g^3)$ and the gap is unique if it exists. In general, for fixed digits and all but the last gap, the last gap is unique because the candidate last terms have relative spacing $\gg g$ and each allowed error is at most $g^a$ times that term's magnitude. For $3\le h<R'$ with the last two magnitudes one, the [two-gap estimate (5)](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#two-nearly-cancelling-powers) with exponent $\eta=1/8$ gives $O_{b'}(g^{-1/8})$ choices of the last two gaps after multiplying (10) by $\gamma^{s_{h-2}}$. Otherwise use the single gap uniqueness and an extra factor $O(g)$ in summing the digit weights. The total cost per earlier state is at most

~~~math
       O_{R',b'}\left(g^3+
          \sum_{3\le h\lt R'}(L')^{h-3}
                       (g^{h-1/8}+L'g^{h+1})\right)\ll_{R',b'} g^{8/3}.
~~~

This gives the first term of (9) since $E_{b'}^x\ll E_{b'}$.

For $h<R'$ and $|y|>g^{b'}$, either the preceding nonzero digit gave a state $u$ followed by $l\ge L'$ zeros, or $u=x$ is the initial state followed by some $l\ge0$ zeros. In the former case $|u|=\gamma^{-l}|y|\le g^{b'}$ since $|y|\le1+R'/g$. For fixed $u$, digits and internal gaps there is at most one $l$ since the values $y=\gamma^l u$ of modulus above $g^{b'}$ have spacing at least $(\gamma-1)g^{b'}$. Summing weights gives $O_{R'}(\sum_{h=1}^{R'-1}g^h(L')^{h-1})\ll_{R',b'}g^{1/2}$. This proves the second term of (9), with the one accounting for the initial state.

For $h=R'$ use the [large suffix argument (11)](the-quadratic-shift-of-the-pressure-transition-at-a-real-conjugate.md#a-fixed-large-number-of-nonzero-digits). Here are the uniform bounds needed for the larger digits. Fix the digits, partition the positions through $R'L'$ into intervals of length $L'$ and first include a factor $g$ per digit. For any $K'$ variable positions in one such interval the squared sinc integral from that argument is bounded by

~~~math
     C g^a \int_0^{g^{-a}}\prod_{i=1}^{K'}
          \left|g\sum_{s=1}^{L'}e^{\mathrm i r c_i\gamma^{-s}}\right|dr
                    \ll_{a,b'} g^{10}
~~~

when $K'$ is sufficiently large after $a>b'+16$ is fixed. Indeed through $g^{-b'-4}$ use $gL'$ per factor, and above this cutoff reverse the order and apply the geometric sum bound on pieces of length at most $1/g$. The absolute starting frequencies lie between $g^{-1/16}$ and $g^{-a-2}$, giving a fixed power saving per factor after the logarithm. The tolerance is at most $g^a$ after shifting the offset of the chosen interval in (10).

Take $R'=24K'+2$. If no interval contains $K'$ of the variable positions, choose ten pairwise nonadjacent occupied intervals and select a single variable position in each. Once the other positions are fixed there is at most one assignment to these ten. At the first differing position the change is at least $(1-\gamma^{-1})$ times the larger power, while the later changes are at most $20g^{-1}\gamma^{-L'}$ times that power, and the two tolerances are negligible as well. Thus these ten factors cost $g^{10}$. In both cases the unrestricted positions cost at most $O_{R',b'}((1+T)^{R'})$. Restoring digit weights costs a bounded factor by summing $\prod_i(p_{c_i}/g)$ over the nonzero digits. Integrating over $|y|\le1+R'/g$ loses $O_{R'}(I(1)/g)$. This proves the last term of (9).

### Closing the visit estimate

Start at $b'=4$, apply (9) six times and use each new $a$ as the next $b'$. Take $A$ to be the last exponent. Since $V_4^x\ll E_4$ and $E_{b'}\le E_4$, (8) gives

~~~math
          V_A^x\ll g^{8/3} E_A+g^{1/2}.
~~~

A final zero digit at initial state zero contributes at most $e^{-\omega}E_A$ to $E_A$. Hence $(1-e^{-\omega})E_A\le1+V_A^0$. Since $\omega=g^{5/2}$, we can absorb the term $O(g^{8/3}E_A)$ for small $g$, obtaining $E_A\ll g^{-5/2}$ and $V_A^x\ll g^{1/6}$. The estimates are independent of $N$, proving (7).

## From visits to long gaps

Read the multiplicity differences of a returning pair from highest to lowest power, starting the state at zero and writing $X_i=\gamma X_{i-1}+c_i$ for $1\le i\le m$. For a negative $\beta$ multiply the difference at each odd exponent by $-1$. Thus $X_m=0$ and $\sum_i|c_i|\le2j$. Count the marked times

~~~math
                J=\#\{1\le i\le m:c_i\ne0,\ |X_i|\le g^A\}.
~~~

We claim that for $g^2\le\rho\le g/2$,

~~~math
                \mathbb E_j J\ll
                     \frac{mg^2+j\ln(H/g)}{T}.                        \tag{11}
~~~

To see this, give a path starting at zero the product weight $\prod_i p_{c_i}$ and an extra factor $1+g^{-1/12}$ for each marked time. Sum over all lengths, discounting by $e^{-\omega}$ per step and requiring the final state to be zero. Expand the extra factors by choosing a subset of the marks. Between successive chosen marks, including the stretch up to the first, the discounted sum over lengths and digits is $O(g^{1/6})$ by the second part of (7), uniformly in the starting state. The terminal piece, possibly empty, costs $O(g^{-5/2})$ by the first part. Thus the total is bounded by

~~~math
                 C g^{-5/2}\sum_{l\ge0}(C g^{1/12})^l
                                      \ll g^{-5/2}.
~~~

In the coefficient $p_c$, each pair of multiplicities $u,v$ with $u-v=c$ contributes $(g/2)^{u+v}/(u!v! I_0(g))$. The same holds for $v-u=c$ by symmetry. At length $m$ restrict the two totals to $j$ each. Accounting for the orderings on both sides, this gives

~~~math
        e^{-\omega m} I_0(g)^{-m}
          \frac{(mg/2)^{2j}}{(j!)^2} M_j\,
                    \mathbb E_j(1+g^{-1/12})^J \ll g^{-5/2}.
~~~

By (5) and Stirling the log of the factor preceding the expectation is at least $-2j\ln(H/g)-O(mg^2)$, since $d\ln(3m)\le mg^2$. Jensen and $T\ll\ln m$ prove (11).

Fix the earlier constant $D\ge\max(100,A+10)$. Group the nonzero digits into runs by starting a new run whenever the gap between consecutive nonzero digits exceeds $L$. Let $R$ be the number of runs, zero for the empty support. The final digit of every run is followed by at least $L$ zeros, extending the path by zeros past $m$ as needed. From $X_m=0$,

~~~math
             |X_i|\le \sum_{h>L}\gamma^{-h}|c_{i+h}|
                      \qquad(i\text{ the last digit of a run}).
~~~

Summing over these $i$ gives at most $2j\gamma^{-L}/(\gamma-1)$. Thus the number of such times not counted by $J$ is $O(j g^{D-A-1})$. In particular

~~~math
                    \mathbb E_j R\ll
                       \frac{mg^2+j\ln(H/g)}{T}.                       \tag{12}
~~~

## Covering by consecutive translates

The integer span from the first through the last position of each run lies in the union of occupied intervals counted by $K$. Indeed two successive nonzero digits in that run have gap at most $L$, so there is no completely empty interval between their cells. These spans together have size at most $LK$. Enlarging each span by $B_0$ costs at most $b$ additional sites per run.

A left slot at a site with zero multiplicity difference must match at least one right slot. Let $Z$ count all matched pairs of slots from opposite sides. Deletion of one such pair and (4) give

~~~math
                  \mathbb E_j Z=\frac{j^2}{m v_j}\ll mg^2
                           \qquad(g^2\le\rho\le g/2).
~~~

We therefore have $|I+B_0|\le LK+bR+bZ$, since reduction to the position cycle cannot enlarge any of the sets. Taking expectations and applying (6) and (12) gives

~~~math
            \Psi_j(B_0)\ll
               f_g(\rho)+\frac{g^2}{\rho T}
                          +\frac{\ln(H/g)}{T}
                          +\frac{g^2}{\rho}.
~~~

This proves (1) on the indicated range. Outside it the upper bound follows from $\Psi_j(B_0)\le1$.

For $H=g$, the two contributions $\rho/g$ and $g^2/\rho$ balance at $\rho=g^{3/2}$, proving (2). For a general real conjugate with $H\le C_0 g$ the same length gives an upper bound $O_{C_0}(\sqrt g+\ln(H/g)/\ln(1/g))$. Thus even at a single moving length, consecutive shifts already witness vanishing coverage along such a hypothetical sequence.

## The leading term at a Salem lift

Now let $H=g$ with the width and transfer hypotheses above. Consider the range

~~~math
          g^2=o(\rho),\qquad \rho=o(g),\qquad
                 u=\frac{2\rho}{g},\qquad \lambda=\frac{g}{2u}.
~~~

Here $u,\lambda\to0$ and $\rho=u^2\lambda$. We prove

~~~math
 \boxed{\displaystyle
       \min_{|B|=b}\Psi_j(B)
            \ \sim\ \Psi_j(B_0)\ \sim\ u+\lambda.}                   \tag{13}
~~~

Consequently the minimum in (2) is **asymptotic to $\sqrt{2g}$**. Indeed (1) forces every minimizing length into the range of (13). Balancing $u$ and $g/(2u)$ proves the claim, taking $j$ nearest to $mg^{3/2}/(2\sqrt2)$ with shifts $B_0$ for the upper bound. Every asymptotically minimizing length is equivalent to this one.

For integers $h\asymp j$, (5) and the balanced term of $F_m(g)$ give

~~~math
    \ln M_h=2h\left(\ln\frac{2h}{mg}-1\right)+O(mg^2)
           =2h\left(\ln\frac{2h}{mg}-1\right)+o(j).
~~~

Indeed $d\ln(3m)\le mg^2$ and $\ln F_m(g)\ll mg^2$. By log convexity, taking secants of length $\lfloor\epsilon j\rfloor$ on both sides and then letting $\epsilon\downarrow0$, we get

~~~math
                         v_j\sim v_{j-1}\sim u^2 .                    \tag{14}
~~~

The secant slopes of the main term differ from $2\ln u$ by $O(\epsilon+1/j)$, giving vanishing absolute error in the log ratios.

### Coverage from matched slots

Again let $Z$ count the matched pairs of slots and take an independent uniform $Y$ on the position cycle. Let $Z_Y$ count just the matches in $Y-B$. Then

~~~math
      \mathbb E_j Z=\frac{j^2}{m v_j}\sim j\lambda,\qquad
                 \mathbb E Z_Y=\frac bm\mathbb E_j Z\sim\lambda .
~~~

Here $j\lambda=mg^2/4\to\infty$. For two matches using four distinct slots, the contribution to $\mathbb E Z_Y(Z_Y-1)$ is at most $j^4(b/m^2)^2/(v_jv_{j-1})=O(\lambda^2)$ by deletion. For matches with a shared slot the three positions must coincide. Given the common position, the required difference of the two remaining sums is fixed. Its probability before conditioning is at most $\sqrt{M_{j-1}M_{j-2}}$ by Cauchy–Schwarz on the reading distributions. The contribution is at most

~~~math
         \frac{2j^3b}{m^3}\frac{\sqrt{M_{j-1}M_{j-2}}}{M_j}
             \ll\frac{\rho^2}{u^3}=o(\lambda).
~~~

Thus $\Pr(Z_Y>0)\sim\lambda$. The same bounds with $b=m$ give $\mathbb E_j Z^2=O((j\lambda)^2)$.

Let $`I_*`$ be the left positions absent from the right. If $\Psi_j(B)=o(1)$, the probability that $Y$ lies both in $`I_*+B`$ and in a matched translate is $o(\lambda)$. Indeed sum over the possible matches. Conditional on any specified match, its index is uniform and independent of the residual returning pair. The event $`Y\in I_*+B`$ implies a hit by the residual left list. Averaging over the deleted index gives a factor $b/m$, and the residual covered fraction is bounded by the original $P=|I+B|/m$. This gives the upper bound

~~~math
       \frac bm\,\mathbb E_j[ZP]\ll
                            \lambda\sqrt{\Psi_j(B)}=o(\lambda)         \tag{15}
~~~

by Cauchy–Schwarz and $P^2\le P$.

### A count of left lists with small coverage

We show that for $\lambda=O(u)$ and every deterministic $B$ of the prescribed size,

~~~math
                   \frac1m\mathbb E_j|I_*+B|\ge(1-o(1))u.             \tag{16}
~~~

The bound is uniform. Let $f$ be the probability mass function of the sum of the unconditioned left list and $\pi$ the mass function of the whole left list under the return law. Thus $\pi(\mathcal L)=m^{-j}f(S(\mathcal L))/M_j$, where $S(\mathcal L)$ is its sum. For every fixed $r>1$, the [Hausdorff–Young argument](locating-both-lists-of-an-equal-sum-from-a-short-sample.md#entropy-for-every-division-into-halves) gives

~~~math
     \sum_{\mathcal L}\pi(\mathcal L)^r
        =m^{-j(r-1)}M_j^{-r}\sum_y f(y)^{r+1}
        \le m^{-j(r-1)}M_j^{-r}
                       \left(\mathbb E|V|^{j(r+1)/r}\right)^r,
       \qquad V=\frac1m\sum_{i\lt m}z_i .
~~~

At the unit the law has finite support on the additive group and the transform uses Haar probability. The moment estimate before (14) applies to the exponent here by rounding to the neighboring even integers, at cost $O(1+|\ln u|)=o(j)$ in the main term. It gives

~~~math
     \ln\sum_{\mathcal L}\pi(\mathcal L)^r
       \le -(r-1)j\ln(mu)
         +j\left(r-1+(r+1)\ln\frac{r+1}{2r}\right)+o(j).
~~~

The expression in parentheses is $O((r-1)^2)$ as $r\downarrow1$. By Hölder, a family of size at most $(mu)^j e^{-c j}$ for fixed $c>0$ therefore has exponentially small probability. Choose $r-1$ small in terms of $c$ before taking limits.

Fix $0<\epsilon<1/2$. With probability tending to one, $Z\le j\sqrt u$ by its mean. Delete the left slots that occur also on the right, at most $Z$ slots. Suppose the translates from the remaining slots have union of size at most $(1-\epsilon)um$. Reveal the slots in order, recording the deleted slots and also those undeleted slots that enlarge the running union by at least $\epsilon b/2$. There are at most

~~~math
                j\sqrt u+2um/(\epsilon b)=O_\epsilon(j\sqrt u)
~~~

recorded slots. There are $\exp(o(j))$ choices for their locations and types by the binomial bound. A recorded slot has at most $m$ possible values. At every other step, with current union $E$, the value $i$ must satisfy $|(i+B)\cap E|>(1-\epsilon/2)b$. Since $\sum_i|(i+B)\cap E|=b|E|$, at most $(1-\epsilon)um/(1-\epsilon/2)$ values work. This counts at most

~~~math
      \exp(o(j))\left(\frac{1-\epsilon}{1-\epsilon/2}um\right)^j
~~~

left lists, using $\sqrt u\ln(1/u)\to0$. The exponential probability bound just proved excludes this event with probability tending to one. Letting $\epsilon\downarrow0$ proves (16).

If $\lambda/u\to\infty$ the matched positions alone give the lower bound in (13). On subsequences with $\lambda=O(u)$ use (15) and (16). It suffices to consider choices with $\Psi_j(B)=o(1)$ since a positive lower bound already dominates $u+\lambda$. This proves the full lower bound by subsequence extraction.

### A block traversed at low cost

We sharpen the upper bound by showing that the total length $S$ of the integer spans of the runs in (12) satisfies

~~~math
                         \mathbb E_j S\le(1+o(1))\,2j/g .              \tag{17}
~~~

Keep the same fixed gap threshold $L=\lceil DT/g\rceil$ throughout. Use the recurrence and weights of (7), temporarily dropping the length discount. Expand each digit weight into its two multiplicities as in (11). Thus a block of $n$ steps has total weight $W(0)^n$, and after normalization the total slot count is Poisson of mean $gn$. Given this count the slots have independent uniform positions and independent fair signs. This follows by multiplying the Poisson series, with either sign convention for the odd powers.

Fix $0<\epsilon<1/10$. Choose $0<\alpha<\epsilon^2/8$ and then a large fixed $D_1$ with $\alpha D_1>4D$ and $D_1\epsilon^2>16$. Put

~~~math
                 n=\lceil D_1 T/g\rceil,\qquad n_1=\lfloor\alpha n\rfloor .
~~~

For arbitrary initial state and any cap $B'\ge1$, the weight of paths of any length $k\le n$ with final state in $[-B',B']$ is at most $O_{D_1}(B'(1+T))$. Indeed the squared sinc kernel bounds this weight by

~~~math
                 C B'\int_0^1\prod_{i=0}^{k-1}W(\gamma^i r)\,dr .
~~~

Through $\gamma^{-k}$ use $\gamma^k$ for the product. On $[\gamma^{-l},\gamma^{1-l}]$, $1\le l\le k$, the first $l$ factors cost at most $\gamma^l$ and the rest are bounded in product by the geometric sum estimate used in (8), with upper frequency $g^{-D_1-1}$. The integral is thus $O_{D_1}(1+kg)$ as claimed.

Consider a full block of $n$ steps satisfying the following requirements.

* The first $\lfloor n_1/2\rfloor$ sites contain a nonzero digit.
* The states at steps $n_1$ and $n$ have absolute values at most $B_1,B_2$ respectively, both at least one as caps.
* The total number of slots in the block is at most $(1-\epsilon)gn$.

We claim the total weight is, uniformly over initial states,

~~~math
                        O_{\epsilon,D,D_1}( B_1B_2 g^{1/2}).         \tag{18}
~~~

Take a sufficiently large fixed $K'$ depending on $D_1,\alpha$. If the first $n_1$ steps have fewer than $K'$ slots, there must be one slot in the first half of that prefix. Given its sign and all other prefix slots, at most $1+C B_1g^{-1}\gamma^{-n_1/2}$ positions can work for that slot. Indeed its contribution to the state at step $n_1$ has spacing at least $(1-\gamma^{-1})\gamma^{n_1/2}$ in absolute value. The fraction of admissible positions among $n_1$ possibilities is $O(B_1g)$ since $\alpha D_1>4D$. The unrestricted prefix weight at fewer than $K'$ slots is at most $O_{K',D_1}((1+T)^{K'})$ by expansion, and the choice of distinguished slot costs at most $K'$. Apply the preceding cap bound to the remaining steps starting from the prefix output. This proves (18) in this case after absorbing the powers of $T$.

If the prefix has at least $K'$ slots, drop the first-half nonzero requirement and the intermediate cap at $n_1$ for an upper bound. Condition on the prefix count, the count on the rest, the signs, and all positions except those of $K'$ specified prefix slots, using a uniform ordering within the prefix. The free positions remain independent uniform in $[1,n_1]$. The end condition after division by $\gamma^n$ restricts their signed sum of powers $\gamma^{-s}$ to an interval of radius $B_2\gamma^{-n}$. Its probability is at most

~~~math
     C B_2 g^{D_1}\int_0^{g^{-D_1}}
          \left|\frac1{n_1}\sum_{s=1}^{n_1}
                     e^{\mathrm i r\gamma^{-s}}\right|^{K'}dr
                   \ll_{\epsilon,D_1} B_2 g^{D_1(1-\alpha)-2}.
~~~

Indeed cover by $O(B_2)$ intervals of radius $g^{D_1}$ and use the squared sinc kernel. Through $g^{-\alpha D_1-2}$ bound the integrand by one. Above it the geometric sum estimate after reversal, as in (9), gives a fixed power saving per factor. Taking $K'$ sufficiently large proves the bound. The total weight before imposing the state constraint, with the indicated upper bound on slots, is at most

~~~math
        W(0)^n \Pr(\mathop{\mathrm{Pois}}(gn)\le(1-\epsilon)gn)
                               \le\exp((1-\epsilon^2/2)gn)
~~~

by the exponential Markov bound. Multiplication proves (18) since $D_1(\epsilon^2/2-\alpha)-2>1/2$.

### Counting the full blocks of the runs

At fixed width $m$, the unrestricted path weights with both slot totals $j$ and endpoint zero have total

~~~math
                I_0(g)^{-m}\frac{(mg/2)^{2j}}{(j!)^2} M_j
                                              =\exp(o(j))
~~~

by the moment estimate before (14). On normalization they give exactly the returning law for the multiplicities. From the exponential moment in the proof of (11), for each fixed $\delta>0$,

~~~math
                   \Pr_j(R>\delta j/T)\le\exp(-c_\delta j)
~~~

for large inputs, since $mg^2=o(j)$ and the deterministic error after (11) is $o(j/T)$. We take $\delta$ small enough depending on $\epsilon,D_1$.

It remains to count paths with $R\le\delta j/T$ but $S>(1+4\epsilon)2j/g$. We can locate the spans by specifying $R$ intervals in $[1,m]$. The number of choices is at most $\exp(O(\delta j)+o(j))$ at fixed $\delta$, by the binomial bound on the $R$ starting and $R$ ending positions. Indeed $\ln(mT/(\delta j))\le 2T+\ln(T/\delta)$ eventually. Partition the line into blocks of length $n$ with an offset to be chosen modulo $n$. Keep every full block inside the spans. The discarded pieces of spans have total length at most $2Rn$, so the number $k$ of full blocks satisfies

~~~math
             k\ge S/n-2R\ge(1+3\epsilon)\frac{2j}{gn}
~~~

for sufficiently small $\delta$. Each full block has a nonzero digit in the first $\lfloor n_1/2\rfloor$ steps because this length exceeds $L$. At least $\epsilon k$ full blocks have at most $(1-\epsilon)gn$ slots each. Otherwise the total would exceed $(1-\epsilon)^2(1+3\epsilon)2j>2j$.

There is an offset such that the sum of the absolute states at steps $n_1,n$ of all full blocks is $O(j/T)$. Indeed $X_m=0$ gives

~~~math
               \sum_{i=1}^m |X_i|
                 \le\sum_{i=1}^m\sum_{h\ge1}\gamma^{-h}|c_{i+h}|
                 \le 2j/(\gamma-1).
~~~

Averaging the indicated state sum over offsets costs at most $2/n$ times this bound. For a good offset impose positive integer caps equal to one plus the floors of these absolute values. Their sum is $O(k+j/T)=O_{\epsilon,D_1}(k)$, so there are $\exp(O_{\epsilon,D_1}(k))$ choices and the product of the caps is bounded likewise. Allow all choices of the blocks designated to have few slots.

For any of these specifications sum weights from left to right in the order of the recurrence. Each unrestricted full block with its final cap costs at most $C B_2(1+T)$ and each designated block costs at most $C B_1 B_2 g^{1/2}$ by (18), uniformly in its starting state. Partial pieces cost at most $\exp(2Rgn)$ together. Outside the spans the digit is zero with weight one. In this upper bound the only constraints on the two slot totals retained are those in the designated blocks. Thus for fixed spans and offset, including the choices of caps and designated blocks, the weight is at most

~~~math
                \exp\left(2Rgn-\epsilon kT/2+
                                  O_{\epsilon,D,D_1}(k\ln(1+T))\right).
~~~

The negative term has magnitude at least a fixed positive multiple of $\epsilon j/D_1$. The first term is $O(\delta D_1 j)$, and the last error is $o(kT)$. Sum over the choices of spans and the $n$ offsets, using $\ln m=o(j)$. Taking $\delta$ sufficiently small gives a total exponentially small in $j$, even after normalizing by the weight $\exp(o(j))$ above. Since $S\le m$ this also discards $o(j/g)$ in expectation. Sending $\epsilon\downarrow0$ proves (17).

Finally $|I+B_0|\le S+bR+bZ$. By (12), $b\mathbb E_j R/m=O(\lambda/T)$, and the matched slots cost $b\mathbb E_j Z/m\sim\lambda$. Substituting (17) gives $\Psi_j(B_0)\le(1+o(1))(u+\lambda)$. Together with the lower bound this proves (13).
