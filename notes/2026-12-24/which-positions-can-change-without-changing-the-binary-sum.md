# Which positions can change without changing the binary sum?

## A conditional law for the positions themselves

Use the [retained powers and sample size](the-number-of-small-binary-sumsets-below-the-growth-scale.md#lists-covered-by-the-formula) that would occur under failure of uniform growth. Thus we work in the prime cycle, with $`y_i=x^{ri}`$ for $`0\le i<n`$ and a uniform $b$-set $I$ of positions. Write $`s(u)=\sum u_i y_i`$ for a binary sum, $A(V)$ for the sums on $V$ and $M(V)$ for the maximum number of words giving a single sum there. Use **bits** for the two counts

~~~math
    S(V)=\log_2|A(V)|,\qquad P(V)=|V|-\log_2 M(V)\le S(V).
~~~

Use natural logs for probabilities. Set $h=S([0,n))\ln2/n$, $L=\ln(nh/b)$ and $d=b/L$. For fixed $\tau>1$ condition on

~~~math
        E=\{S(I)\le\tau d\}.
~~~

For each $U\subseteq I$ measure how many of its positions can change **simultaneously** without changing the sum,

~~~math
      R_I(U)=\max_{\substack{u,v\in\{0,1\}^I\\s(u)=s(v)}}
                        |\{i\in U:u_i\ne v_i\}|.
~~~

This is also the largest number of nonzero coefficients in $U$ of a signed return on $I$ with coefficients $0,\pm1$.

**Theorem.** With conditional probability tending to one, $I$ has a partition $J\sqcup O$ with $`|O|=\lfloor(\tau-1)d\rfloor`$ such that for each fixed $C>0$, simultaneously for every $U\subseteq I$ of size at most $Cd$,

~~~math
 \boxed{\begin{aligned}
      R_I(U)&=|U\cap J|+o(d),
      \\ P(I\setminus U)&=d+|O\setminus U|+o(d),
      \\ S(I\setminus U)&=d+|O\setminus U|+o(d).
 \end{aligned}}                                                       \tag{1}
~~~

More precisely, for any fixed $C$ and positive error tolerance in units of $d$, the conditional probability of failure is at most $\exp(-c b)$ for some $c>0$. The last two counts are min-entropy and log support. They bound the Shannon entropy of a uniform word’s sum from below and above, so it obeys the same formula.

The partition is determined up to $o(d)$ changes by the equalities of binary sums. In fact one can take $O$ to minimize $`R_I`$ among sets of its size. Every minimizer differs from the displayed $O$ in $o(d)$ positions by the first line with $C>\tau$. Every two words in one fiber agree on all but $o(d)$ of these outside positions, even in a fiber of just two words.

## How often every proposed outside set contains changes

For fixed $`0<z<a`$ with $w=\tau-a+z>1$ put

~~~math
    Z_a(I)=\min_{\substack{U\subseteq I\\ |U|=\lfloor a d\rfloor}}R_I(U),
       \qquad E_{a,z}=E\cap\{Z_a(I)\ge z d\}.
~~~

Then

~~~math
 \boxed{\displaystyle
      \frac1b\ln\Pr\{Z_a(I)\ge z d\mid E\}
          =-(w-1-\ln w)+o(1).}                                     \tag{2}
~~~

Under this additional conditioning the same conclusion (1) holds with $`|O|=\lfloor(\tau-w)d\rfloor`$ and with $wd$ replacing the first $d$ on the right sides of the last two lines. Thus the number of outside sites drops to $(a-z)d+O(1)$. The error scale is still $d$.

For instance, taking $a=\tau-1$ gives $w=1+z$ and the exponent $\ln(1+z)-z$. The maximum in the definition of $`R_I(U)`$ can use a different signed return for each $U$. This lets us count exceptions without requiring any single relation to vary on nearly all of $I$.

## Estimates used in the proof

The retained powers lift with log measure $H\sim h$, degree $f$ satisfying $f\ln(4n)=o(d)$ and $L=o(\ln(1/H))$. Here $L\to\infty$, $d\to\infty$. Put

~~~math
    j=b-\tau d,\qquad B_0=-L-\ln L+\ln(\ln2)+\tau-1,\qquad
    Q(t)=t-1-\ln t .
~~~

The [small sumset count (1)](the-number-of-small-binary-sumsets-below-the-growth-scale.md#the-change-at-one) gives $`\ln\Pr(E)=b B_0+o(b)`$.

**Large fibers.** For a uniform set $V$ of size $b-c d+o(d)$ with $c\ge0$ fixed and any fixed $v>0$,

~~~math
  \frac1b\ln\Pr\{P(V)\le v d\}
       = B_0+c+v-\tau-Q(\min(v,1))+o(1).                            \tag{3}
~~~

Indeed use the [large-fiber count and its two tails](the-number-of-positions-carrying-a-large-binary-fiber.md) at threshold $`|V|-v d`$. Its parameter $\Lambda$ is $L-\ln(\ln2)+o(1)$, its threshold divided by $`|V|`$ tends to one, and the function $F$ there tends to one. Expanding the exponent gives (3). Integer rounding by one bit costs $o(b)$ in the exponent. In particular a threshold of $j-o(d)$ on $`\log_2 M(V)`$ has rate $`B_0-Q(\min(\tau-c,1))+o(1)`$ when $`c<\tau`$.

We also use the spread estimate there. Suppose $`|V|=j+t d+o(d)`$ with $t>1$ fixed and $`\log_2 M(V)\ge j-o(d)`$. For fixed $`1<u<t`$, the joint probability of this and of finding **no** subset of $V$ of size at most $j+u d$ with log multiplicity at least the original threshold minus $2\delta d$ has log divided by $b$ at most

~~~math
                      B_0-Q(u)+o(1),\qquad
                \delta=\sqrt{(1+\ln L)/L}.                          \tag{4}
~~~

Indeed the allowed loss in that theorem is $(1+o(1))\delta d$. Use its second tail with a parameter slightly below $u$ and then pass to $u$. In applying (4) the original threshold is deterministic.

**Random extensions.** Suppose $V$ has been fixed, $`|V|\le b`$, $S(V)=O(d)$ and $D$ is a uniform set of $m=c d+o(d)$ positions off $V$, where $c>0$ is fixed. The [arbitrary starting set estimate (1)](the-cost-of-adding-random-powers-to-an-arbitrary-set.md) at $A(V)$ implies, for fixed $`0<q\le c`$,

~~~math
 \frac1b\ln\Pr\{S(V\cup D)\le S(V)+m-q d\}\le -q+o(1).              \tag{5}
~~~

Indeed $`\ln(nh/m)=L+\ln L+O_c(1)`$, and one can first take any loss fraction below $q/c$. Conditioning the sample to avoid $V$ costs $\exp(o(b))$ since $b/n=o(1)$.

**One signed return.** For the same extension we have an estimate even for a single pair,

~~~math
       \frac1b\ln\Pr\{R_{V\cup D}(D)\ge q d\}\le -q+o(1).             \tag{6}
~~~

To see this, set $\lambda=H/L$ and let $\mu$ be uniform probability on the prime characters. The polynomial

~~~math
         \prod_{i\lt n}(1+\lambda\Re\chi(y_i))
~~~

is nonnegative. Its integral is at most $\exp(o(b))$. In fact all signed zero readings lift, so at the lift we can bound the integral by the exponential integral at $\lambda$. The [arbitrary gaps bound](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#arbitrary-gaps-between-the-selected-positions) and the [inverse cube bound](../2026-12-19/a-weighted-projection-and-the-inverse-cube-in-the-sparse-pressure.md#the-uniform-bound) give a log bound for some absolute $`c_1>0`$ of $`O(nH e^{-c_1L^3}+n\lambda^2)=o(b)`$ since $nH\sim b e^L$ and $L=o(\ln(1/H))$.

Every Fourier coefficient is bounded by the same integral. The coefficient at any given target counts signed words of weight $k$ with factor $(\lambda/2)^k$, summed over $k$. Restrict to words supported off $V$. Each such support lies in $D$ with probability at most $`(m/(n-|V|))^k`$. Sum over $k\ge q d$ and over the at most $2^{2S(V)}$ targets in $A(V)-A(V)$. Since $`2m/((n-|V|)\lambda)=O_c(e^{-L})`$, this gives (6). The proof also works for any fixed target set of size $\exp(O(d))$.

In all that follows we can label any bounded number of subsets of $I$ of size $O(d)$ at cost $\exp(o(b))$, by the binomial bound. Given the complementary set in a uniform partition of specified sizes, the omitted positions are uniform in the remaining population.

## Revealing several signed returns

We record a consequence of (6) for a fixed $a,z$ as in (2). Suppose we have exposed $V\subseteq I$ of size $b-c d+o(d)$ with $c\ge0$ fixed, leaving a uniform completion. Put $`t_0=\tau-c`$, possibly negative. Uniformly in $V$,

~~~math
 \frac1b\ln\Pr\{E_{a,z}\mid V\text{ exposed}\}
           \le -(w-t_0)_++o(1).                                    \tag{7}
~~~

If $S(V)>\tau d$ the event is impossible. Until at most $\lfloor ad\rfloor$ positions remain unexposed, mark $\lfloor ad\rfloor$ of them. Some signed return must change at least $zd$ marked positions. Label **all** as yet unexposed positions where this return is nonzero and expose just these, adjoining them to $V$. Repeat while more than $\lfloor ad\rfloor$ positions remain. There are at most $c/z+O(1)$ steps. Once at most $\lfloor ad\rfloor$ positions remain, mark them all, filling the quota from exposed sites. If more than $(a-z)d+O(1)$ sites are still unexposed, this forces one more block of changes. Thus altogether we can expose at least

~~~math
                  (c-a+z)d-O(1)=(w-t_0)d-O(1)
~~~

fresh positions when the right side is positive, with an additional $o(d)$ rounding error if the initial size is only specified asymptotically.

For rigor give the unexposed draws labels before sampling. Union over all choices of the ordered blocks of labels, at cost $`\exp(O_{a,c,z}(d))`$. For a fixed choice test each block using only that block and the preceding sites. The supporting return has zero coefficients on all later sites. Require $S\le\tau d$ on every exposed set, a necessary condition. The proof of (6) for a whole block of $k$ changes bounds its conditional probability by $\exp(-k L+o(b))$, uniformly for $k=O(d)$, including small $k$. Multiplying these conditional bounds proves (7).

## A bound that also controls every small deletion

For $c\ge0$ fixed, consider the event that **some** $T\subseteq I$ of size $b-c d+o(d)$ has $P(T)\le v d$ for fixed $v>0$. The size here is a deterministic sequence. We claim

~~~math
  \frac1b\ln\Pr\{E_{a,z}\text{ and such a }T\text{ exists}\}
        \le B_0+1-w+\ln v+o(1).                                     \tag{8}
~~~

For $v\le1$ combine (3) on $T$ with (7) on its completion. The exponent is at most

~~~math
      B_0+c+v-\tau-Q(v)-(w-\tau+c)_+
                    \le B_0+1-w+\ln v .
~~~

For $v>1$ put $`j_T=|T|-vd`$ and use the large-fiber estimates (3)–(4) with $`j_T`$ in place of $j$. This amounts to replacing $\tau$ there by $c+v+o(1)$ and $`B_0`$ by $`B_0+c+v-\tau+o(1)`$. In particular the same $\delta$ in (4) suffices.

Take a fixed grid $`1=t_0'<t_1'<\cdots<t_N'=v`$ of mesh at most $\epsilon$. At level $i$ look inside $T$ for a subset $`V_i`$ with

~~~math
       |V_i|=\lfloor j_T+t_i' d\rfloor,\qquad
       \log_2 M(V_i)\ge j_T-3(N+1-i)\delta d .
~~~

The last level succeeds with $`V_N=T`$. Consider the **first** success. For $i\ge2$ the required multiplicity on $`V_i`$ together with failure at the preceding level inside $`V_i`$ has log probability divided by $b$ at most

~~~math
                 B_0+c+v-\tau-Q(t_{i-1}')+o(1)
~~~

by (4). The spacing of the thresholds permits the loss there. A smaller witness could be enlarged to the preceding size. For $i=0,1$ use (3) with no $Q$ penalty. These tests now concern $`V_i`$ alone, so we can apply (7) to the rest of $I$, ignoring the other requirements on $T$. Here $`t_0=\tau-c-v+t_i'`$. The total log probability divided by $b$, allowing $\exp(o(b))$ choices of labels, is at most

~~~math
 \begin{aligned}
    B_0+c+v-\tau-Q(t_i')+\epsilon-(w-\tau+c+v-t_i')_++o(1)
       &\le B_0+t_i'-w-Q(t_i')+\epsilon+o(1)
       \\ &\le B_0+1-w+\ln v+\epsilon+o(1).
 \end{aligned}
~~~

We used $0\le Q'(t)\le1$ above one. Send $\epsilon$ to zero.

For the upper bound in (2), using $v=\tau$ in (8) would lose a constant. Instead take $T=I$ and the same grid **stopped at $w$** with $`j_T=j`$. Every successful level has the bound just proved with $\ln w$ in place of $\ln v$ since $`t_i'\le w`$. If none works then $M(I)\ge2^j$ on $E$ and (4) with $u=w$ gives the same bound $`B_0-Q(w)+o(1)`$. This proves the upper estimate.

## Attaining the exception rate

Fix $`w<t<\tau`$. Require exactly $l=\lfloor j+t d\rfloor$ positions of $I$ in the initial segment of length

~~~math
       m=\left\lfloor\frac{(l-j)\ln2-f\ln(4n)}{H}\right\rfloor .
~~~

Call these positions $`J_t`$. The [segment calculation](the-number-of-positions-carrying-a-large-binary-fiber.md#planting-a-segment-and-ruling-out-smaller-witnesses) gives $`S(J_t)\le l-j`$ and planting probability $`\exp(b(B_0-Q(t))+o(b))`$. In particular $E$ holds. To see the exponent directly, $m\sim t d\ln2/H$, $`m/n\sim t\ln2\,e^{-L}/L`$ and $b/m\to0$. Thus the log hypergeometric probability divided by $b$ is $`(l/b)\ln(m/n)+o(1)=B_0-Q(t)+o(1)`$.

With probability tending to one given this planting, every $`T\subseteq J_t`$ obtained by deleting at most $ad$ sites satisfies $P(T)\ge (t-o(1))d$. In fact for any fixed $`0<v<t`$ and $`k=|T|=l-O(d)`$ apply the [common-sum moment (2)](the-largest-binary-fiber-at-a-prescribed-loss-of-bits.md#a-moment-for-several-words-giving-one-sum) on the $m$ positions with $K=\lceil L/(v\ln2)\rceil$ and $u=(1-\eta)KH$ for small fixed $\eta>0$. For a uniform $k$-set there,

~~~math
     \Pr\{P(T)\le v d\}
       \le \frac{2^{(K+1)v d}\exp(o(b))}{\binom mk u^k}.
~~~

Indeed the largest individual atom gives the indicated contribution to the moment and $mu2^{-K}=o(b)$. The log bound divided by $b$ tends to $`-\ln((1-\eta)t/v)<0`$ for small enough $\eta$. Union over the $\exp(o(b))$ possible deletions.

Now every candidate marked set meets $`J_t`$ on at least $(a-\tau+t)d-O(1)$ positions. Apply the same largest-fiber projection and Hamming distance argument as for (1) on these positions of $`J_t`$. It gives $`Z_a(I)\ge (a-\tau+t)d-o(d)>z d`$. Taking $t$ down to $w$ proves (2).

## Recovering the partition under either conditioning

We now use either $E$ alone with $w=1$, or $`E_{a,z}`$ with $w>1$ as in (2). We have proved that the conditioning event has log probability divided by $b$ equal to $`B_0-Q(w)+o(1)`$. Except with exponentially small conditional probability, every $V$ obtained by removing at most $C d$ positions from $I$ satisfies

~~~math
                            P(V)\ge(w-o(1))d .                        \tag{9}
~~~

Here and below an $o(1)$ with exponential exceptions means that for each fixed tolerance the exceptional probability is $\exp(-\Omega(b))$. For $w>1$, use (8) with any $`v<w`$. After conditioning, the log probability divided by $b$ is at most $\ln(v/w)+o(1)$. The union over sizes costs $\exp(o(b))$ and the bound is uniform by taking subsequences with $`|I\setminus V|/d`$ convergent.

For $E$ alone, suppose $P(V)/d$ is near $`v<1`$ and $`|I\setminus V|/d\to c`$. By (3) the exponent relative to $E$ is at most $c+v-\tau-Q(v)$ before drawing the missing sites. Since $P(V)\le S(V)\le\tau d$ on the event, (5) subtracts at least $`(c+v-\tau)_+`$ from this exponent, giving at most $-Q(v)$. For detail, bin $v$ in intervals of width $\epsilon$ and use the upper endpoint in (3), the lower endpoint in (5). This costs at most $\epsilon$ outside the $Q$ term, including in the first bin starting at zero. No extension estimate is needed if $c=0$. For $v$ bounded away from one on the left, sufficiently small fixed $\epsilon$ gives a strict negative bound. This proves (9) also in this case.

Fix $\alpha>0$ small with $`w+\alpha<\tau`$ and, if $w>1$, with $w-\alpha>1$. Pigeonholing on $E$ gives $M(I)\ge 2^j$. By (4), except with conditional probability at most $\exp(-b(Q(w+\alpha)-Q(w))+o(b))$, some $J'$ of size $\lfloor j+(w+\alpha)d\rfloor$ has $`\log_2 M(J')\ge j-2\delta d`$. Enlarge a witness to this size if necessary.

For $w>1$, (9) also ensures that $J'$ contains no subset of size at most $j+(w-\alpha)d$ with log multiplicity at least $j-4\delta d$. Otherwise enlarging to the floor of that size contradicts (9) with tolerance $\alpha/2$. Thus the required conditions on $J'$ alone have log probability divided by $b$ at most $`B_0-Q(w-\alpha)+o(1)`$ by (4). For $w=1$, (3) gives $`B_0+o(1)`$ directly.

Fix any small $\beta>0$ and take $\alpha$ sufficiently small that $`\beta<\tau-w-\alpha`$ and $`Q(w)-Q(\max(1,w-\alpha))<\beta/2`$. Then except with exponentially small conditional probability every such $J'$ satisfies

~~~math
        S(J')\le(w+\alpha+\beta)d,\qquad
        R_I(I\setminus J')\le\beta d .
~~~

If the first inequality fails, the outside sample loses at least $\beta d-O(1)$ bits, so apply (5). For the second apply (6). Either cost beats the loss in the exponent and the union over witnesses.

Remove enough sites from $J'$ to leave $J$ of size $b-\lfloor(\tau-w)d\rfloor$ and let $O=I\setminus J$. Thus $S(J)\le(w+\alpha+\beta)d$ and $`R_I(O)\le(\alpha+\beta)d+O(1)`$. We may take $\alpha,\beta$ arbitrarily small.

For $U$ as in (1) put $T=J\setminus U$ and $D=O\setminus U$. Apply (9) with an enlarged constant to obtain $P(T)\ge(w-o(1))d$. In a fiber on $I\setminus U$, the possible patterns on $D$ are within Hamming distance $o(d)$ of one another, since we may extend the words by zeros. There are only $2^{o(d)}$ such patterns by the binomial bound. Each has at most $M(T)$ completions, whence

~~~math
      P(T)+|D|-o(d)\le P(I\setminus U)\le S(I\setminus U)
           \le S(J)+|D|.
~~~

This proves the last two lines of the partition formula.

For the first line, the upper bound follows from $`R_I(O)=o(d)`$. In a largest fiber on $J$, the number of patterns realized on $W=U\cap J$ is at least

~~~math
              M(J)/M(J\setminus W)\ge 2^{|W|-o(d)}
~~~

by (9) and the upper bound on $S(J)$. Any family of that size on $`k=|W|=O(d)`$ bits contains two words at distance at least $k-o(d)$. Indeed the distance of a uniform word to the family changes by at most one per coordinate, so the bounded differences inequality bounds the probability of distance zero by $\exp(-2m^2/k)$ for mean distance $m$ and $k>0$. Thus $m=o(d)$. Some word and its complement have combined distance at most $2m$ to the family, proving the assertion. Lifting the two patterns to their common fiber proves the partition formula.

## A finite test by signed returns

Take $\tau=2$ with $a=1$ and $z=1/2$. Use the same dyadic indices, minimizing pairs, retained integer strides and small-rate alternative as in the [finite test for small sumsets](the-number-of-small-binary-sumsets-below-the-growth-scale.md#a-sufficient-inequality-entirely-in-the-prime-cycle). On the small-rate branch choose some minimizing pair and some retained stride with $1\le b\le n$ and $L>1$. Form the family of $b$-sets with at most $2^{2d}$ sums. It suffices to show that this family is nonempty and that at least the fraction

~~~math
       \left(\frac{3}{2\sqrt e}\,e^\epsilon\right)^b
~~~

of its members have the following property, for some absolute $\epsilon>0$.

* For **each** choice of $\lfloor d\rfloor$ marked sites in the member, one can find two words giving the same sum that differ on at least $d/2$ marked sites.

Indeed if uniform growth fails, (2) gives the fraction $(3/(2\sqrt e)+o(1))^b$ on all sufficiently large retained indices, uniformly in the permitted choices. The omitted indices have finite reciprocal sum. Thus the fixed gain on a set of indices of divergent reciprocal sum, allowing the same alternative when the minimum rate is bounded below, implies uniform growth. Proving that gain remains open.
