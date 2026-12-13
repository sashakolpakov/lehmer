# How many triple collisions a Salem number near one can have

There is an absolute $H_*>0$ with the following property. Let $\beta$ be a Salem number of degree $d$ and $H=\ln\beta<H_*$. Consider all nonzero polynomials with coefficients in $\{0,1,-1\}$ that vanish at $\beta$ and have at most six nonzero terms. Identify translations of the exponent set and changes of overall sign. There are at most two such polynomials, at all widths combined. If there are any, they all have six terms, and are exactly of the form
$$
             T^m B(T)+\epsilon B^*(T),\qquad
             B=T^D-T^r-1,\quad 0<r<D,\quad m>40D .
$$
Here $B^*=T^D B(1/T)$. The shift $m$ and sign $\epsilon$ depend only on the Salem number. If two choices of $B$ occur, they are $T^{3p}-T^p-1$ and $T^{5p}-T^{4p}-1$ for the same positive integer $p$. The catalogue may be empty.

For $\epsilon=-1$, every repeated sum on the layer of three original positive sites has exactly two representations. They are reflections of one another. The number of distinct repeated values among the sites $[0,n)$ is exactly
$$
                   \sum_B(n-m-\deg B)_+ .                                  \tag{1}
$$
On an arbitrary mask, count only the translations of a displayed six-site support that are entirely retained. When the catalogue is empty or $\epsilon=+1$, there are no repeated triple sums. In every case, any prescribed mask contains a submask of at least half its sites on which all subset sums using at most three sites are distinct, including comparisons between different sizes. The density bound holds at every finite width. The entropy rate on the full binary cube remains open.

## One positive root for all the trinomials

The two arithmetic inputs concern individual polynomials. The six-term factor gap excludes all relations with at most five terms when $\beta$ is sufficiently close to one. For six it forces a reciprocal or antireciprocal pair of signed trinomials, as displayed above but initially without prescribing the signs inside $B$. The seed width satisfies $D\le35d$. The sparse-factor inequality of Dobrowolski gives $(m+D)(\beta-1)\gg d$ for six terms. Hence $m/D\to\infty$ whenever $H\to0$, uniformly over every choice of relation at each source. [Six-term gap and the width bound](../../solved-conjectures/research/lehmer-mahler-measure/a-factor-gap-for-six-signed-terms-outside-reciprocal-trinomial-pairs.md)

The positive-root theorem for these pairs now gives $B=T^D-T^r-1$ and a positive real root $\theta>1$ of $B$ with $|D\ln(\beta/\theta)|\le e^{-cd}$, for an absolute $c>0$ along every such sequence. This is the only positive root of $B$ above one, by its defining equation $\theta^D(1-\theta^{r-D})=1$. We have $D\ln\theta\ge\ln2$, so $\ln\theta/H\to1$. Also $1\ge\theta^D(1-\theta^{-1})$, giving $D\ll H^{-1}\ln(2/H)$. The ordinary Dobrowolski bound gives $H^{-1}\ll(\ln(2d))^3$ along these sequences and $d\to\infty$ by Northcott. Thus all these widths are $O((\ln(2d))^4)$. [Positive-root approximation](../../solved-conjectures/research/lehmer-mahler-measure/the-real-exterior-root-in-a-six-term-salem-factor.md) · [Voutier's explicit form of the degree bound](https://arxiv.org/abs/1211.3110)

Consider two choices at the same $\beta$. If $\theta_1\ne\theta_2$, their monic minimal polynomials $Q_i$ differ, since $B_1$ has only one real zero greater than one. All roots of $B_i$ have modulus at most two. The nonzero integer resultant of $Q_1,Q_2$ gives $|\theta_1-\theta_2|\ge 4^{-D_1D_2}$. The root approximations bound the same distance by $O(e^{-cd})$, impossible for $d$ sufficiently large. A failure for a sequence $H\to0$ would give just such a pair, so an absolute $H_*$ suffices simultaneously for every relation at a source.

Ljunggren's theorem gives $B_i=Q C_i$, with the common $Q$ the minimal polynomial of $\theta$ and $C_i$ a product of cyclotomic polynomials. The factor $T-1$ is absent, so the monic $C_i$ are reciprocal with positive constant term. Consequently $B_i^*/B_i=Q^*/Q$ as rational functions. Neither numerator nor denominator vanishes at $\beta$: if one vanished then the original relation would force both to vanish, whereas $B_i+B_i^*=-T^{r_i}-T^{D_i-r_i}$ is strictly negative on the positive real axis. Thus $\beta^{m_i}=-\epsilon_i Q^*(\beta)/Q(\beta)$ forces both the sign and the integer $m_i$. [Ljunggren, Theorem 3](https://tidsskrift.dk/math/article/view/10593) · [Archival application to signed trinomials](../../solved-conjectures/research/lehmer-mahler-measure/why-signed-trinomials-attain-the-mahler-rate-for-binary-sums.md)

## Classifying the common trinomials

Write $s=D-r$. The rational function
$$
           1+B^*/B=\frac{T^r+T^s}{1+T^r-T^{r+s}}
$$
determines $p=\min(r,s)$ by its least exponent at zero. If $r=s=p$, the leading coefficient is two and this determines the seed uniquely. Otherwise put $h=|r-s|>0$, $z=T^p$. The reciprocal of the displayed function times $T^p$ is
$$
  \frac{1+z-z^2 T^h}{1+T^h} \quad(r=p),\qquad
  \frac{1+z(1-z)T^h}{1+T^h}\quad(s=p).
$$
In each expression its value at any fixed $0<T<1$ increases strictly with $h$. Thus there is at most one seed of each type. If the two types agree as rational functions, with respective exponents $h,j$, then
$$
              T^p(1-T^{h+j})=(1+T^{2p})(T^h-T^j).
$$
Positivity gives $h<j$ and comparison of the lowest terms gives $h=p$. Substitution leaves $T^{2p}=T^{j-p}$, hence $j=3p$. This gives precisely the displayed pair. The polynomial identity $T^{5p}-T^{4p}-1=(T^{2p}-T^p+1)(T^{3p}-T^p-1)$ realizes the common rational function. Whether a near-one Salem source admits this pair remains open.

## The positive layer and a mask of density one half

Canceling any common sites in two distinct equal triples would give an excluded relation of at most four terms. Hence the triples are disjoint. Equal positive triple sums require $\epsilon=-1$, by evaluation at one. A normalized return then has plus sites $D-r,D,m+D$ and minus sites $0,m,m+r$, reflected about $(m+D)/2$. Let $\iota$ be the automorphism of $\mathbb Q(\beta)$ sending $\beta$ to $\beta^{-1}$. At a nonzero common value $y$, the center of any such reflection is prescribed: if the reflected index is $c-a$ then $\beta^c=y/\iota(y)$. Each given row therefore has at most one partner, even if the search includes all integer exponents. Different normalized shapes or translations give different pairs and consequently different repeated targets. Counting translations proves (1). Equivalently the repeated endpoints form at most two disjoint finite geometric progressions, with common ratio $\beta$.

Every six-site support in the catalogue contains both $0$ and $m$, independent of its seed and sign. Retain the heavier of the two classes $\lfloor i/m\rfloor\bmod2$ in the mask, or retain everything for an empty catalogue. No translated forbidden support fits. A collision between any subsets of size at most three would give one of those supports upon cancellation. At a degree-one prime with reduction $x$, the native and reduced assertions hold identically for these size comparisons whenever $6^d\beta^{n-1}<p$. Each nonzero comparison of two such sums has norm bounded by $6^d\beta^{n-1}$. This includes every sufficiently large reducing prime at $n=\lceil\log_2p\rceil$ for each fixed source in the stated range.
