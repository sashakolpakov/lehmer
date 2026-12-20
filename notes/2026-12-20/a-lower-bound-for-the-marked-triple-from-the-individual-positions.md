# A lower bound for the marked triple from the individual positions

## A strict improvement on the unconditioned probability

Use the [marked triple experiment](a-pointwise-ratio-for-random-subsets-of-available-positions.md#a-test-with-integer-counts) with $n$ available labels $g_i=x^i$ for $0\le i<n$, at an $n$-bit prime with $x$ of order at least $n$. Choose a uniform $j$-set of offered positions and retain each with probability $1/2$. Make three independent choices and condition on all three sums agreeing. Let $B_j$ be the probability that a uniform mark among the offered positions on each side, independently, is unused on all three sides. Write $\delta=j/n$.

**Theorem.** There are absolute $c,\delta_0>0$ such that for every sufficiently large $n$ and $1\le j\le\delta_0 n$,

~~~math
   \boxed{\displaystyle
   B_j\ge\min\left\{\frac13,\ \frac18+
                \frac1n\exp\big(c\delta^{-1/3}\ln(1/\delta)\big)\right\}.} \tag{1}
~~~

In particular $B_j>1/8$, its value before conditioning, uniformly over this entire interval. Equivalently the probability of a common sum strictly decreases at each step. The required inequality $B_j>8/27$ at a fixed density remains open.

We give a bound involving the number of independent real directions left after discounting short relations. Let $\Lambda$ be the lattice of integer relations of the labels modulo the prime. Minimize

~~~math
          9(n-\mathop{\rm rank} L)+\ln\det L,\qquad L\subseteq\Lambda ,
~~~

taking a greatest-rank minimizer and using Euclidean covolume in the span. Put $d=n-\mathop{\rm rank} L$. On the same range, whenever $B_j\le1/3$,

~~~math
    \boxed{\displaystyle
       B_j-\frac18 \gg \frac{d}{j\ln(e/\delta)},\qquad
             \ln d\gg\delta^{-1/3}\ln(1/\delta).}                    \tag{2}
~~~

All logarithms are natural. The argument first uses only toggling a retained bit into an unused bit or conversely on one offered site. The degree and arithmetic of the powers enter at the end.

## A drift inequality by toggling one position

For now take any list of $n$ labels in a finite abelian group. Write $U$ for the retained sites, $V$ for the offered sites and $Y$ for the sum on $U$. Let $P$ be the original single-experiment law of $Y$. Given the common sum, all three experiments are independent with the original conditional laws given that sum, and the common law of $Y$ is

~~~math
                    \pi(y)=P(y)^3/\sum_a P(a)^3 .
~~~

Use $\mathbb E$ for this tilted law with a conditional experiment and $\mathbb E_i$ for uniform averaging on the $n$ sites. Define

~~~math
     Z=|U|/j,\qquad z=\mathbb E[Z\mid Y],\qquad v=\mathop{\rm Var}(Z\mid Y).
~~~

Then $B_j=\mathbb E(1-z)^3$. Our first estimate for all sufficiently small $\delta$ is

~~~math
   \mathcal E=\sum_i\|\tau_{g_i}\sqrt\pi-\sqrt\pi\|_2^2,\qquad
   \boxed{\displaystyle B_j-\frac18\ge c_1\frac{\mathcal E}{n}-C_1/j,} \tag{3}
~~~

with absolute positive constants. Here $\tau_g f(y)=f(y-g)$ and the norm uses counting measure.

The useful weights depend on the retained fraction. For each site set

~~~math
 \begin{aligned}
 t_i&=\delta^{-1}\mathbb E[(1+Z)\mathbf1_{\{i\in U\}}\mid Y],
 \\ b_i&=\delta^{-1}\mathbb E[(1+Z+1/j)\mathbf1_{\{i\in V\setminus U\}}\mid Y].
 \end{aligned}
~~~

Set both to zero off the support. Toggling site $i$ preserves the original weight of the experiment. It gives the exact relation

~~~math
        P(y)t_i(y)=P(y-g_i)b_i(y-g_i),\qquad
        \mathbb E t_i^3=\mathbb E b_i^3 .                            \tag{4}
~~~

The means over the sites and the exact excess of the third moment are

~~~math
 \begin{aligned}
    A&=\mathbb E_i t_i=z+z^2+v,
    \\ C&=\mathbb E_i b_i=1-z^2-v+(1-z)/j,
    \\ D&=\mathbb E_i t_i^3-A^3=\mathbb E_i(t_i-A)^2(t_i+2A).
 \end{aligned}
~~~

Conditional on $U$ the extra offered sites are uniform on its complement. Consequently

~~~math
    b_i=\mathbb E[(1+Z)f(Z)(1-\mathbf1_{\{i\in U\}})\mid Y],
    \qquad f(w)=\frac{1-w}{1-\delta w}\frac{1+w+1/j}{1+w}.
~~~

For $\delta\le1/2$ the function $f$ and its derivative are absolutely bounded. Replacing $f(Z)$ by $f(z)$ in just the term involving the indicator gives a site-independent quantity minus $\delta f(z)t_i$ plus errors of mean square $O(\delta v)$ over the sites. Indeed by Cauchy–Schwarz the squared error at $i$ is bounded by $O(v)\Pr(i\in U\mid Y)$ and this last probability averages to $\delta z$. Since the $b_i$ are bounded, we have

~~~math
      \mathbb E_i b_i^3-C^3\ll\mathop{\rm Var}_i b_i
                  \ll\delta^2\mathop{\rm Var}_i t_i+\delta v .
~~~

Also $\mathop{\rm Var}_i t_i\ll D+(z-1/2)^2$. For $z\ge1/4$ use $A\ge z$ in the formula for $D$. Otherwise use $\mathbb E_i t_i^2\le1+\mathbb E_i t_i^3$ and $(z-1/2)^2\ge1/16$.

The scalar inequality needed here is

~~~math
      A^3-C^3\ge \frac{81}{16}(z-1/2)+
                         c_2((z-1/2)^2+v)-O(1/j).
~~~

Dropping the term of size $1/j$ costs $O(1/j)$. The derivative in $v$ of the remaining difference is at least $3/2$, since the two bases sum to $1+z$. At $v=0$ the difference equals $2(z-1/2)(1+z)^3(z^2-z+1)$, and the derivative of $(1+z)^3(z^2-z+1)$ is $(1+z)^2(5z^2-2z+2)\ge1$.

Take expectations in (4), average over $i$ and absorb the small multiples of $D,(z-1/2)^2,v$. Using the tangent at $1/2$ of $(1-z)^3$ gives

~~~math
          B_j-1/8\ge c_3\,\mathbb E[D+(Z-1/2)^2]-O(1/j).
~~~

Finally (4) identifies $t_i^{3/2}\sqrt\pi$ with the translate of $b_i^{3/2}\sqrt\pi$. Both multipliers can be compared to $(3/4)^{3/2}$ in mean square at cost $O(\mathbb E[D+(Z-1/2)^2]+1/j^2)$ averaged over the sites. For $t_i$ first compare with $A^{3/2}$ using $|t^{3/2}-A^{3/2}|^2\ll(t-A)^2(t+2A)$, then use $|A-3/4|\ll |z-1/2|+v$. For $b_i$ use boundedness, the variance bound and $|C-3/4|\ll|z-1/2|+v+1/j$. The triangle inequality proves (3).

## Entropy gained by adding independent masks

We will use the following estimate for an arbitrary probability $\nu$ on the group. Let $\mathcal E_\nu$ be (3)'s energy with $\nu$ in place of $\pi$, and let $R_t$ be the sum law with independent Bernoulli digits of parameter $0<t\le1/2$ at every site. With $\mathsf H$ denoting Shannon entropy and $`*`$ independent addition,

~~~math
 \begin{aligned}
   \mathsf H(\nu*P)-\mathsf H(\nu)&\ll \delta\ln(e/\delta)\,\mathcal E_\nu,
   \\ \mathsf H(\nu*R_t)-\mathsf H(\nu)&\ll t\ln(e/t)\,\mathcal E_\nu .
 \end{aligned}                                                       \tag{5}
~~~

To see this use squared Hellinger distance $`d_H^2(F,G)=\|\sqrt F-\sqrt G\|_2^2`$. If $F\le K G$ pointwise, $K\ge1$, then

~~~math
           D_{\rm KL}(F\Vert G)\ll \ln(eK)d_H^2(F,G).
~~~

Indeed $u\ln u-u+1\ll\ln(eK)(\sqrt u-1)^2$ on $[0,K]$ by Taylor expansion near one and direct comparison away from one. Squared Hellinger distance is jointly convex by Cauchy–Schwarz. Thus the information a Bernoulli digit of parameter $t$ gives about the output when added with label $g_i$ to noise $\nu$ is at most $O(t\ln(e/t))d_H^2(\nu,\tau_{g_i}\nu)$. Compare both conditional laws to the mixture with $K=1/t$ and use convexity. Subsequent independent noise only decreases each gain, proving the second line.

For the first line start with noise of law $\nu$ and sample an ordered list of the $j$ offered positions uniformly without replacement. The entropy increase is the mutual information of the output with the entire list and the retention bits. After revealing the whole list, the bits contribute at most $O(\delta)\mathcal E_\nu$ in expectation, by the preceding argument with $t=1/2$ on the offered sites.

Reveal the ordered list one position at a time without revealing any bits yet. After a prefix of size $a$, let $F_i$ be the law of the output given the prefix and next label index $i$, and $F$ its average over the remaining $n-a$ positions. We have $F_i\le K F$ with $K=(n-a)/(j-a)$ since prescribing that next position has the same effect on the output as requiring that $i$ occur anywhere in the remaining list. This uses that the bits are independent and identically distributed. For two possible indices $i,k$, couple the remaining ordered choices by swapping $i,k$ in one list to obtain the other, and take the same bits in the same slots. The resulting displacement is zero or $\pm(g_i-g_k)$. Joint convexity and the triangle inequality give

~~~math
           d_H^2(F_i,F_k)\le
             2d_H^2(\nu,\tau_{g_i}\nu)+2d_H^2(\nu,\tau_{g_k}\nu).
~~~

Average in $i,k$ and the prefix. Each index is marginally uniform over all sites, so the contribution to mutual information from the next slot is $O(\ln(eK))\mathcal E_\nu/n$. Summing proves (5) since $\sum_{a=0}^{j-1}\ln(e(n-a)/(j-a))\le j\ln(e^2/\delta)$.

The tilt gives $\mathsf H(\pi)\le\mathsf H(P)$, since the entropy of probabilities proportional to $P(y)^r$ has derivative $-r$ times their variance of $\ln P(y)$. Therefore

~~~math
 \begin{aligned}
   \mathsf H(P*R_t)-\mathsf H(P)
     &\le\mathsf H(\pi*P*R_t)-\mathsf H(\pi)
     \\ &\ll\big(\delta\ln(e/\delta)+t\ln(e/t)\big)\mathcal E .
 \end{aligned} \tag{6}
~~~

In the upper bound apply (5) with $\nu=\pi$, using that each entropy gain decreases under other independent additions.

## A lower bound from a real projection

Assume the list generates the finite group. Let $\Pi$ be orthogonal projection off the real span of the minimizing lattice $L$ and write

~~~math
          v_i=\Pi e_i,\quad \ell=\max_i\|v_i\|^2,\quad
          \Gamma=\Pi\Lambda,\quad \sum_i v_i v_i^*=\mathrm{Id}
~~~

on the $d$-dimensional image. The group maps to this space modulo $\Gamma$ by sending $g_i$ to $v_i$ modulo the lattice. The lattice $e^{-9}\Gamma$ is weakly stable by the [minimizing lattice comparison](../2026-12-19/the-projection-bound-for-conditional-intersections.md#a-lattice-of-approximate-constraints).

If $100\delta\le t\le1/2$ and $\ell\le t$, then

~~~math
             \mathsf H(P*R_t)-\mathsf H(P)\gg d.                     \tag{7}
~~~

We may suppose $d>0$. Write $X$ for the centered projected sum of the retained digits of the original single experiment before reduction by $\Gamma$, and $W=\sum_i(\xi_i-t)v_i$ for the independently centered projected sum with digits $\xi_i$ of mean $t$. The centering constants are deterministic. The covariance of the retained indicator vector has constant diagonal at most $\delta/2$ and constant nonpositive off-diagonal of magnitude $\delta(1-\delta)/(4(n-1))$ for $n\ge2$, from sampling without replacement. Thus $`\mathbb E\|X\|^2\le\delta d`$.

Let $G$ be an independent centered Gaussian with covariance $`t\,\mathrm{Id}`$ on the image and write $\mathsf h$ for differential entropy, using Lebesgue volume on a fundamental domain on the torus. The left side of (7) is the information about the digits $\xi_i$ in the group sum. By projecting, centering and adding noise, then discarding the independent $X$ for a lower bound on output entropy, we get

~~~math
 \begin{aligned}
   \mathsf H(P*R_t)-\mathsf H(P)
    &\ge \mathsf h((X+W+G)\bmod\Gamma)-\mathsf h((X+G)\bmod\Gamma)
    \\ &\ge \mathsf h((W+G)\bmod\Gamma)-\mathsf h(X+G).
 \end{aligned}
~~~

Here wrapping decreases entropy by the conditional entropy of the lattice translate given the wrapped point. By the Gaussian maximum entropy property and the trace estimate,

~~~math
       \mathsf h(X+G)\le \mathsf h(G)+\frac d2\ln(1+\delta/t)
                         \le\mathsf h(G)+d/200 .
~~~

For the gain in $\mathsf h(W+G)$ over $\mathsf h(G)$, mutual information with all the digits dominates the sum of the individual informations by independence. For $v_i\ne0$ project onto its unit direction. The two conditional densities $a,b$ there have means separated by $`l=\|v_i\|`$ and variances at most $2t$ by the frame identity. Centering at the midpoint of their means and applying Cauchy–Schwarz yields

~~~math
          \int\frac{(a-b)^2}{a+b}\ \ge\ \frac{l^2}{4t+l^2/2}.
~~~

Relative entropy dominates squared Hellinger distance by Jensen applied to the square root of the likelihood ratio. Minimizing the weighted sum of squared distances of $\sqrt a,\sqrt b$ to a common vector gives the individual information lower bound

~~~math
           t(1-t)d_H^2(a,b)\ge
             \frac{t(1-t)}2\int\frac{(a-b)^2}{a+b}\ge l^2/18
~~~

since $l^2\le t$. Summing gives at least $d/18$.

To bound the loss from wrapping, take the nearest lattice point to $W+G$ as the translate. In each unit direction the centered reading has moment generating function at most $\exp((t+1/4)u^2/2)$ at real argument $u$, by the Gaussian formula, Hoeffding's inequality for each bounded summand and the frame identity. If $a\in\Gamma$ is nearest, then $`\langle W+G,a\rangle\ge\|a\|^2/2`$. Exponential Markov gives probability at most $`\exp(-\|a\|^2/10)`$ for this translate. Its entropy is bounded above by its Rényi entropy of order $1/2$, hence at most

~~~math
       2\ln\sum_{a\in\Gamma}\exp(-\|a\|^2/20)\lt d/1000 .
~~~

For the strict inequality use the [weakly stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) on $e^{-9}\Gamma$ with squared width $10e^{-18}$. This proves (7).

## Forcing many directions at the original prime

Return to the eligible powers. Work along any sequence with $\delta\to0$ and $B_j\le1/3$. Then $j\to\infty$ since at fixed $j$ the empty choice alone dominates the triple experiment. Indeed the probability of any particular sum for a nonempty fixed size $l$ is at most $1/(n-l+1)$ by exposing all but one position. Thus the only sum of nonvanishing mass is zero, attained by the empty set with probability $2^{-j}$ and by other sets with probability $o(1)$.

We first show that $S$, the log number of all binary sums, satisfies

~~~math
                      S/n\ll\delta\ln(e/\delta).                      \tag{8}
~~~

By Jensen, $\mathbb E Z\ge1-3^{-1/3}>1/4$. Thus with at least a fixed positive probability the first list under the common-sum law retains at least $j/4$ sites. For the uniform $l$-subset sum law $Q_l$, Hölder gives

~~~math
  \Pr(jZ=l)=\binom jl 2^{-j}\frac{\sum_y P(y)^2 Q_l(y)}{\sum_y P(y)^3}
               \le\binom jl 2^{-j}\frac{\|Q_l\|_3}{\|P\|_3}.
~~~

Consequently for some $j/4\le l\le j$ we have $`\|Q_l\|_3\gg2^{-j}`$, using $P(0)\ge2^{-j}$. The collision probability at size $l$ is at least $`\|Q_l\|_3^2`$. Move to two independent ordered lists of length $l$ with replacement by requiring the entries within each to be distinct, at cost $\exp(-O(j^2/n))$. By Fourier inversion for uniform frequency $\xi$,

~~~math
     \mathbb E_\xi\left|n^{-1}\sum_i e^{2\pi\mathrm i \xi g_i/p}\right|^{2l}
                         \ge e^{-Cj}.
~~~

There are absolute $a>0$ and $C'>0$ such that the modulus is at least $a$ on a proportion at least $e^{-C'j}$ of frequencies. By the [dissociated set estimate (4)](the-first-crossing-of-a-positive-cayley-walk-and-disjoint-equal-sums.md#a-lower-bound-on-the-increase-of-the-normalized-moments) this proportion is at most $\exp(-c_a S/\ln(en/S))$. To use cutoff $a$ in place of $1/4$, in that proof take the initial length $\lfloor an/8\rfloor$, so the error in averaging shifted means is at most $a/4$, and test the dissociated subset at modulus $a/2$. The block count and exponential estimate only change by constants depending on $a$. This gives (8), directly if $S\ge j$ and trivially otherwise.

### An endpoint estimate using only the size of a dissociated set

We improve the logarithmic loss in (8) for the projection itself. Set $m=\lfloor an/8\rfloor$ and let $b$ be the largest number of sites among $[0,m)$ on which all binary sums are different. The shifted means argument just used gives $b\ll j$ directly. Indeed it gives the upper bound $O_a(e^{-c_a b})$ on the proportion of frequencies before comparing $b$ to $S$.

For each width $w$ use the minimizing lattice $L_w$ at threshold $9$ and corresponding projection $\Pi_w$ and lattice $\Gamma_w$ as above. We claim

~~~math
                       \ell\ll b/m .
~~~

Every site of $[0,n)$ can be taken as one endpoint of a subinterval of length $w=\lceil n/2\rceil$. By [nesting of the minimizing lattices](../2026-12-19/the-projection-bound-for-conditional-intersections.md#leverage-at-all-positions), a shorter interval's minimizing lattice padded by zeroes belongs to that on a containing interval. The lattice of relations is unchanged by shifting the whole interval since $x$ is invertible. Thus projection length for a site can only decrease when enlarging the interval. It suffices to bound $`\lambda=\|\Pi_w e_r\|^2`$ at either endpoint $r=0,w-1$. Assume $\lambda>0$.

On the first $m$ sites take a random mask $F$ of independent availability $q=\lambda/64$, then independent fair bits on that mask, giving a binary vector $A$ with zeroes elsewhere. Write $Y_F$ for its sum in the group. Write $d_h$ for the rank of $\Pi_h$ at width $h$. We will show

~~~math
                       \mathsf H(Y_F\mid F)\ge qm/3 .
~~~

Take $r=w-1$ and reveal digits from the right, using the reverse order and reindexing the remaining interval for $r=0$. For any remaining prefix of length $h\le m$, the corresponding endpoint weight $`\lambda_h=\|\Pi_h e_{h-1}\|^2`$ is at least $\lambda$ by nesting. Write $A_h$ for the remaining vector, and $Q_h=\Pi_h A_h$ in this argument. The scalar product of $A_h$ with $\Pi_h e_{h-1}$ is determined by $Q_h$. Conditional on availability of the endpoint, the other terms in this scalar product, after centering by their known means given the mask, have variance at most $q\lambda_h/4$ averaged over the remaining mask. The signal from the unknown fair bit is $\lambda_h$. The midpoint rule therefore has error probability at most $q/\lambda_h\le1/64$ by Chebyshev. The digits outside the prefix give no information about this bit given the mask. It follows that

~~~math
             I(A_{h-1}^{\rm bit};Q_h\mid F,\text{revealed digits})
                        \ge q(\ln2-h_2(1/64))\ge q/2 ,
~~~

where $A_{h-1}^{\rm bit}$ denotes the digit at site $h-1$ and $h_2$ is binary entropy. Indeed the entropy of a binary digit given the estimate is at most the entropy of its error indicator.

It costs very little extra information to supply the sequence of projections in this procedure. At width $m$ consider two independent vectors with the conditional law given $F,Y_F$. Their projected difference lies in $\Gamma_m$ of rank $d_m$. After each endpoint digit has been revealed at width $h\ge2$, supply $Q_{h-1}$ given $Y_F$, the projections already supplied including $Q_h$, the revealed digits and the mask. For two conditionally independent copies, the projected difference at width $h-1$ lies in $\Gamma_{h-1}$, since the copies have the same group sum. The difference padded with a zero lies in the real span of $L_h$ since $Q_h$ agrees. The possible projected differences lie in a subspace of dimension at most

~~~math
            \dim\mathop{\rm span}L_h-\dim\mathop{\rm span}L_{h-1}
                             =1+d_{h-1}-d_h .
~~~

Indeed the difference with zero last digit belongs to the span of $L_h$, and projection off the span of $L_{h-1}$ annihilates that whole padded subspace by nesting.

In either comparison let $D$ denote the difference of the vectors before projection in the relevant prefix. Each copy separately has unconditionally independent Bernoulli digits of parameter $q/2$. For any real vector $b$ there, Cauchy–Schwarz gives, with $v=\ln(1/q)$,

~~~math
 \mathbb E e^{b\cdot D}\le
   \prod_i \big(1+q(1-q/2)(\cosh(2b_i)-1)\big)^{1/2}
                    \le\exp(4\|b\|^2/v).
~~~

For the last inequality the log of a factor is bounded by $|b_i|$ when $|b_i|\ge v/4$, and by $b_i^2 e^{-v/2}$ otherwise. Thus the projected difference equals a prescribed $\gamma$ with probability at most $`\exp(-v\|\gamma\|^2/16)`$ by testing with $b=v\gamma/8$. As before the entropy of that difference is at most twice the logarithm of the sum of square roots of these bounds over the lattice restricted to its indicated subspace. The same weak stability holds for the restricted lattice. At squared width $16e^{-18}/v$ the Gaussian estimate above makes this entropy at most $q^{10}$ times the dimension bound.

The conditional entropy of a projection to be supplied is at most the unconditional entropy of its difference from a conditionally independent copy, by revealing the copy. Thus all extra conditional entropies together are at most

~~~math
            q^{10}\left(d_m+\sum_{h=2}^m(1+d_{h-1}-d_h)\right)
                         \le mq^{10}.
~~~

In the entropy chain rule start with the information in $Y_F$ given $F$, supply each $Q_h$ and then reveal the endpoint digit. Supplying a projection increases the entropy of the observations given the mask and previously revealed digits by at most the cost just bounded. Conditioning on the next digit decreases this entropy by at least $q/2$ since $Q_h$ is among the observations. Nonnegativity of the final entropy proves the claim.

Finally, for each fixed mask, keeping the lexicographically first word for each sum gives a family of VC dimension at most $b$, as in the dissociated set estimate above. The Sauer–Shelah bound gives at most $\sum_{k\le b}\binom{|F|}k\le 8^b(1+1/8)^{|F|}$ values. Hence $qm/3\le b\ln8+qm/8$. Thus $\lambda\ll b/m$, proving the claim at either endpoint.

Taking $t=C_0\delta$ with a sufficiently large absolute constant in (6) and (7) now yields

~~~math
              \mathcal E\gg \frac d{\delta\ln(e/\delta)} .         \tag{9}
~~~

### The degree of the factor in this projection

By (8), the [common lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) gives a nontorsion unit $\beta$ at which every row in the minimizing lattice at a threshold $s\ge9$ vanishes. This includes the rows of $L$ at threshold $9$ by the [nesting argument](../2026-12-19/the-projection-bound-for-conditional-intersections.md#leverage-at-all-positions). Thus $\deg\beta\le d$, since the space of polynomial multiples of its minimal polynomial in width $n$ has dimension $n-\deg\beta$.

Write $H=\ln M(\beta)$. We need the sharper $H\ll\delta$ for this very unit. For $0<u\le H$ put

~~~math
          Z(u)=\mathbb E_\xi\prod_i
                   (1+u\cos(2\pi \xi g_i/p)).
~~~

The [transfer bound (3)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#transferring-the-signed-series) with $q=u/(1+u)$ and the [pressure estimate before replacing the unit by the local cutoff](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#arbitrary-gaps-between-the-selected-positions) give

~~~math
             n^{-1}\ln Z(u)\ll H e^{-c_4(H/u)^3}+u^2 .
~~~

Here $Z(u)$ equals the signed series at $u/2$ by expansion. The transfer costs $O(nu^3)$ or less in the logarithm since the threshold is at least nine.

If $H/\delta$ were unbounded, pass to a subsequence tending to infinity and take $u=K\delta$ with $K$ a sufficiently large fixed constant. The upper bound is $o(u)$. For a lower bound rotate every phase by the same angle. The resulting integral is at most $Z(u)$ by taking absolute values of the coefficients after expansion. One of the four quarter-turns makes the mean cosine at least $a/2$ on at least a quarter of the frequency set just obtained. Using $\ln(1+v)\ge v-2v^2$ for $|v|\le1/2$ there gives

~~~math
             n^{-1}\ln Z(u)\ge au/2-2u^2-C'\delta-(\ln4)/n.
~~~

This contradicts the upper bound by taking $K$ large, since $j\to\infty$. Thus $H\ll\delta$. The [degree lower bound used in the projection argument](../2026-12-19/the-projection-bound-for-conditional-intersections.md#passing-to-a-lifting-degree) gives $\ln d\gg\delta^{-1/3}\ln(1/\delta)$.

Finally substitute (9) into (3). The degree bound makes $1/j$ negligible against $d/(j\ln(e/\delta))$. This proves (2) uniformly for sufficiently small $\delta$ and sufficiently large $n$, since the argument works on every sequence with $\delta\to0$ and $B_j\le1/3$. Decreasing the constant in the exponential gives (1).

At fixed small density the remaining loss is the factor $d/n$ in the projection estimate. A lower bound on the marked probability by $8/27$ with strict inequality at one absolute density would prove uniform growth. The result here guarantees strict improvement over $1/8$ with an explicit error scale.
