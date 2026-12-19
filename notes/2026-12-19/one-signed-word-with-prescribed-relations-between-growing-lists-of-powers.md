# One signed word with prescribed relations between growing lists of powers

Write $S_i$ for the log number of ordinary binary sums at $y^i$ on $n$ positions. We show that if $S_1$ is small at a minimum, then the reading at the largest count in a list retains almost its entire log count after requiring the readings at **all the other powers to vanish**. The same signed coefficients are used at all powers. The list can grow until the sum of its ordinary log counts reaches $n(\ln2)/69$.

There is also a simultaneous statement for the faster powers. A family of $\exp(n/20000)$ binary words can agree at the first $\lfloor\sqrt k/100\rfloor$ powers and be pairwise distinct at every prime index $q$ with $k/2\le q\le k$, as well as almost all integer indices in that interval. Here $k$ is approximately $n(\ln2)/S_1$.

## Finite statements

Use either of the [two settings at a binary minimum](the-leading-coefficient-of-the-reciprocal-rate-at-a-binary-minimum.md#the-two-finite-settings), with $k\to\infty$. More explicitly, $y$ is a multiplier modulo an odd prime of at least $n$ bits, of order at least $n$. Write

~~~math
    A_i(m)=\{W(y^i):W(T)=\textstyle\sum_{j=0}^{m-1}b_jT^j,
                       \ b_j\in\{0,1\}\},\qquad S_i=\ln|A_i(n)|.
~~~

* At the original minimum, take any minimizing pair at a given prime bit length $b\ge n$, minimizing $S_1$ over primes of this length and multipliers of order at least $b$. Use $k=\lceil n(\ln2)/S_1\rceil-1$. As in the linked theorem, take $2^j\le n<2^{j+1}$ off an exceptional set of $j$ with finite sum of reciprocals.
* At a selected first crossing, let $u=(\ln2)/k$ and $n=v_k$ be the first width at which some nontorsion algebraic unit has log count per bit below $u$. Take any $y$ as above with $S_1<nu$. Assume the least positive log measure of a unit of degree at most $n$ is at least $(1-o(1))u$, as on the [selected intervals](all-strides-at-the-first-binary-crossing.md#selecting-entire-intervals-of-thresholds).

In either case $S_1\sim n(\ln2)/k$. For a nonempty set $`I\subseteq\{1,\ldots,k\}`$ and $a\in I$, put

~~~math
  \mathcal T_a(I,m)=
     \{D(y^a):D\in\{-1,0,1\}[T]_{\lt m},
                     \ D(y^i)=0\ \text{for all }i\in I\setminus\{a\}\}.
~~~

Here the polynomial notation means all signed words of width $m$.

**Theorem 1.** Suppose

~~~math
                       \sum_{i\in I}S_i\le n(\ln2)/69 .               \tag{1}
~~~

Uniformly for every $a$ attaining $\max_{i\in I} S_i$,

~~~math
             \boxed{\ln|\mathcal T_a(I,n)|=(1+o(1))S_a.}              \tag{2}
~~~

In fact there is a family of $\exp((1-o(1))S_a)$ **binary** words giving distinct values at $y^a$ and the same tuple of values on the other coordinates. Subtracting one of its members gives the signed conclusion. Sorting the first $k$ indices by $S_i$ with arbitrary tie breaking, (2) applies at every rank up to $\lfloor\sqrt k/6\rfloor$ with all preceding ranks set to zero. Indeed the $`j`$th smallest count is at most $jS_1$ by concatenation, so the sum through these ranks is at most $(1+o(1))n(\ln2)/72$.

For example take $I$ consisting of all positive integers through $\lfloor\sqrt k/10\rfloor$ together with any prime $a\in[k/300,k/200]$. Condition (1) follows from $S_i\le iS_1$. By the [prime estimates at the two minima](the-leading-coefficient-of-the-reciprocal-rate-at-a-binary-minimum.md#the-sorted-rates) we have $S_a\sim aS_1$ since the degree stays unchanged at primes. Thus

~~~math
 \ln\#\{D(y^a):D\in\{-1,0,1\}[T]_{\lt n},
                 \ D(y^i)=0\ (1\le i\le\sqrt k/10)\}\ \ge\ n/500 .
~~~

**Theorem 2.** Let $L=\lfloor\sqrt k/6\rfloor$ and $m=\lfloor kn/L\rfloor$. With the longer word the slowest coordinate can be kept instead. In particular

~~~math
 \boxed{\displaystyle
      \ln|\mathcal T_1(\{1,\ldots,L\},m)|
          \sim (m/n)S_1\sim \frac{n\ln2}{L}.}                         \tag{3}
~~~

The same holds if, at any of the indices $2\le i\le L$ with $S_i\ge(3/4)iS_1$, we prescribe

~~~math
        D(y^i)=F_i(y)D(y),\qquad
        F_i\in\mathbb Z[T],\quad \deg F_i\le(i-1)m,\quad
                               \|F_i\|_1\le k^C                       \tag{4}
~~~

for an arbitrary fixed $C>0$. The one-norm is the sum of absolute coefficient values. At all remaining indices $2\le i\le L$ require zero as before. The choices in (4) can be made independently before choosing the signed word. All primes in this interval satisfy the count test, and the proportion of integers there satisfying it tends to one. Under degree preservation through $L$, (4) is available at every such integer.

**Theorem 3.** There is one family of at least $\exp(n/20000)$ binary words of width $n$ such that

* their readings agree at every $y^i$ for $1\le i\le\lfloor\sqrt k/100\rfloor$,
* their readings are pairwise distinct at **each** $y^q$ with $q\le k$ and $S_q\ge n/100$.

The latter indices include every prime in $[k/2,k]$ and all but $o(k)$ of the integers there. In particular the differences from any fixed member give a single family of signed words, each vanishing on the first interval, that can be distinguished at any of these faster powers.

## One lift and a bound on the excess at each power

Use the unit $\beta$ from [the comparison (6) and its verification in the two cases](the-leading-coefficient-of-the-reciprocal-rate-at-a-binary-minimum.md#why-the-degree-losses-disappear). Write $P$ for its minimal polynomial, $d$ for the degree, $H=\ln M(\beta)$ and

~~~math
   e_i=[\mathbb Q(\beta):\mathbb Q(\beta^i)],\qquad t_i=i/e_i,
                          \qquad h_i=\ln M(\beta^i)=t_i H .
~~~

We have $H\sim (\ln2)/k$, $H\le S_1/n<(\ln2)/k$, $d=o(n/k)$, $e_i\mid i$, and $e_i=1$ at every prime. Also [the subgroup count (4)](the-leading-coefficient-of-the-reciprocal-rate-at-a-binary-minimum.md#a-uniform-tail-on-the-subgroups) gives, uniformly in $Y,T\ge1$,

~~~math
      \sum_{i\le Y}(e_i-1)=o(Y),\qquad \#\{i\ge1:t_i\le T\}\ll T.     \tag{5}
~~~

For monic $R$ let $E_R(w)$ be the log Euclidean volume of its first $w$ coefficient shifts less $w\ln M(R)$. Put

~~~math
                      Z=E_P(n)+d+n k^{-3}=o(S_1).
~~~

The estimate on $E_P(n)$ is one of the [fixed power theorem hypotheses (1)](excluding-every-fixed-power-collision-by-counting-over-the-powered-field.md#theorem-and-applications), verified for this lift in both cases. We have the additional bound $d\ln k=O(Z)$. Indeed $d=o(n/k)$, so use the [fourth-root determinant bound (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) for $P$ with $kd$ shifts. The linear part $kdH$ is $O(d)$ and the lower bound is $\gg d k^{1/4}(\ln k)^{3/4}$.

Let $G_i$ be the minimal polynomial at $\beta^i$. Uniformly for integers $n\le m$ and $im\le kn$,

~~~math
                          E_{G_i}(m)=O(Z).                            \tag{6}
~~~

Indeed $G_i$ is the first powered layer at exponent $i$. By [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) with block width $2m$ and the [angular width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),

~~~math
 E_{G_i}(m)\le E_P(2im)+idH
        \ll (E_P(n)+d)\frac{\ln(2kn/d)}{\ln(n/d)}+d\ll Z.
~~~

It follows that for any fixed $C'>0$, all words of width $m$ with integer digits bounded in modulus by $k^{C'}$ have log count at $y^i$ at most

~~~math
                           m h_i+O_{C'}(Z).                           \tag{7}
~~~

Use reduction and count first at $\beta^i$. The [remainder volume estimates (7)–(9)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space) for the binary cube with polynomial $G_i$ costs at most $m h_i+O(E_{G_i}(m)+d)$ for the log volume after adjoining unit cells, since $h_i\le kH\le\ln2$. Enlarging the digit range dilates this cube by $O(k^{C'})$ and adds $O_{C'}(d\ln k)$ in the remainder space. This proves (7).

## The number of joint readings

Write $`h_*=\frac12\ln(49/48)`$. For any nonempty $I$ with $`\sum_{i\in I} h_i\le h_*`$ and $n\le m$, $m\max I\le kn$, put

~~~math
      B=\{(W(y^i))_{i\in I}:W\text{ binary of width }m\}.
~~~

We have

~~~math
              \ln|B|=m\sum_{i\in I}h_i+O(|I|Z).                     \tag{8}
~~~

Only the lower bound remains after (7). First use $\beta$ in place of $y$. The irreducible polynomials $G_i$ are pairwise distinct, since all roots of $G_i$ have absolute logarithmic Weil height $iH/d$. Take all their roots of modulus greater than one, each once. Represent a real root by one real coordinate and a complex conjugate pair by one complex coordinate. Let $T$ multiply each coordinate by the reciprocal of the corresponding root, and take $b$ with every coordinate one. By Vandermonde the vector $b$ is cyclic over the reals. The real determinant has absolute value $\exp(-\sum h_i)\ge\sqrt{48/49}$.

By the [determinant condition (1)](a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md), the compact set of all infinite sign sums in $T^jb$ has positive volume. Cutting the sums after $m$ terms covers the set by translates of its image under $T^m$, so there are at least $\exp(m\sum h_i)$ distinct prefixes as vectors. Changing signs to bits, reversing the word and scaling each coordinate converts equality of prefixes to agreement at all the chosen roots. Each polynomial has an expanding root, and agreement at this root is equivalent to agreement at $\beta^i$ by irreducibility. This proves the native lower bound.

By the [weighted lift (1) and its fiber estimate](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) on the sites $0,i,\ldots,(m-1)i$, each modular reading at $y^i$ has at most $\exp(O(m k^{-4}))$ native readings at $\beta^i$. These sites lie in $[0,kn)$ and $m k^{-4}\le n k^{-3}\le Z$. Multiplying these bounds over $I$ proves (8).

For use with the finite count condition, the same lift at width $n$ and the [single-coordinate lower bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) give

~~~math
        S_i/n\ge\min\{h_i,(\ln2)/68\}-O(k^{-4})
                           \qquad(1\le i\le k).                      \tag{9}
~~~

Thus (1) implies $h_i\le(\ln2)/69+O(k^{-4})<(\ln2)/68$ individually, and summing gives $`\sum h_i\le(\ln2)/69+O(k^{-3})<h_*`$. By (7) and (9),

~~~math
          S_i=n h_i+O(Z)=(1+o(1))t_i S_1\qquad(i\in I),             \tag{10}
~~~

uniformly since $t_i\ge1$ and $Z=o(S_1)$.

## Fibers and covers

Assume the hypotheses of (8) and fix $a\in I$. For $i\ne a$ take $F_i=0$ except that if $a=1$ and $e_i=1$, any choice as in (4) is allowed. Map a tuple $w\in B$ to

~~~math
                        (w_i-F_i(y)w_a)_{i\ne a}.
~~~

The log number of outputs is at most $m\sum_{i\ne a}h_i+O_C(|I|Z)$. Indeed at the zero choices use (7) directly. For nonzero choices the coordinate is an integer word at $y$ of width $im$, with coefficients bounded in absolute value by $1+k^C$. Apply (7) at the base and use $imH=mh_i$. Therefore one fiber contains at least $\exp(mh_a-O_C(|I|Z))$ tuples, with distinct $a$-coordinates. Taking one binary representative for each tuple and subtracting a common member proves

~~~math
      \boxed{\displaystyle
         \ln|\mathcal T_{a,F}|=m h_a+O_C(|I| Z),}                    \tag{11}
~~~

where $\mathcal T_{a,F}$ denotes signed readings at $y^a$ subject to the prescribed equations $D(y^i)=F_i(y)D(y^a)$ for $i\ne a$. The upper bound follows from (7).

In fact $A_a(m)$ is covered by at most $\exp(O_C(|I|Z))$ translates of $\mathcal T_{a,F}$. To see this, put $v_a(t)=t$ and $v_i(t)=F_i(y)t$ for $i\ne a$. Choose a maximal pairwise disjoint collection of translates $B+v(t)$ for $t\in A_a(m)$. Their union has log size at most $m\sum h_i+O_C(|I|Z)$, by the same coordinate estimates with sums in place of differences and digits at most two on coordinate $a$. By (8) the number of translates has the claimed bound. For any $t$ the corresponding translate intersects one selected at $t'$. Thus $v(t-t')$ is a difference of two tuples in $B$, proving $t-t'\in\mathcal T_{a,F}$.

## Applying the bounds

For Theorem 1, maximality of $S_a$ and (10) give $t_i\le2t_a$ throughout $I$ for large $k$. Hence $|I|\ll t_a$ by (5), so $|I|Z=o(S_a)$. The fiber argument and (11) with all $F_i=0$ give the claims.

For Theorem 2 the total measure satisfies

~~~math
      \sum_{i\le L}h_i\le L(L+1)H/2\le (1+o(1))(\ln2)/72.
~~~

In this range (7) and (9) give (10), so $S_i\ge(3/4)i S_1$ holds precisely when $e_i=1$ for sufficiently large $k$. The assertion about the proportion follows from (5). Now $mH\sim n(\ln2)/L$ and $L Z=o(mH)$ since $L^2=O(k)$. Equation (11) gives (3) and its version with (4).

Finally, for Theorem 3 choose a largest fiber of binary words of width $n$ agreeing on all the first $J=\lfloor\sqrt k/100\rfloor$ coordinates. Its size is at least $2^n\exp(-\sum_{i\le J}S_i)$ with

~~~math
              \sum_{i\le J}S_i\le J(J+1)S_1/2
                           \le (1+o(1))n(\ln2)/20000.
~~~

For any index $q$ with $S_q\ge n/100$, each single reading there is attained by at most $2^n\exp(-n/9600)$ words by the [largest atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Greedily choose a word in the fiber and discard all words agreeing with it at any of these indices through $k$, including the word itself. There are such indices by (9), since every $q\in[k/2,k]$ with $e_q=1$ qualifies. These include all the stated primes and all but $o(k)$ integers there by (5). Each choice costs at most $k2^n\exp(-n/9600)$ words. The resulting family has log size at least

~~~math
          n/9600-\sum_{i\le J}S_i-\ln k\ge n/20000
~~~

for large $k$, since $k<n$ by $S_1\ge\ln2$. This proves Theorem 3. The argument does not bound $k$ or give a positive absolute rate at $y$ itself.
