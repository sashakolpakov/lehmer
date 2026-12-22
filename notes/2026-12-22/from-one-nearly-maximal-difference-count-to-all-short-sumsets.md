# From one nearly maximal difference count to all short sumsets

We prove an upper bound at the Abel threshold from near equality of **one coefficient**. It applies to arbitrary lists in finite abelian groups. For consecutive powers, translated copies of the same sample can be included, and a band of large Fourier coefficients on the whole list has a forced size. There is no hypothesis on the growth after the first block.

## Statement

Take a list $`y_1,\ldots,y_n`$ in a finite abelian group. Let $`Y_U`$ denote the set of subset sums on an index set $U$, and $`X_U`$ a sum with independent fair bits. Repeated occurrences of a site in a list have independent bits. Use $N(U)$ for the largest multiplicity of any subset sum. For each reading $a$ let $`\mathcal D_a(U)`$ be the distinct symmetric differences of two subsets of $U$ both giving $a$. Use the [weighted count and Abel average](abel-averaging-and-recovery-for-differences-in-one-class.md#a-finite-inequality)

~~~math
 B_*(U)=\max_a\sum_{W\in\mathcal D_a(U)}
                \frac1{N(W)N(U\setminus W)},\qquad
 f_k=\mathbb E_{|U|=k}\ln B_*(U),\qquad
 A(z)=(1-z)^2\sum_{k=0}^n f_kz^k.
~~~

Expectations over sets of a given size use the uniform law. Suppose

~~~math
            m\to\infty,\qquad m=o(n),\qquad
                      f_{2m}=2m\ln2-o(m).                            \tag{1}
~~~

Then for every $k=O(m)$ the following three quantities differ from $\min(k,m)\ln2$ by $o(m)$ in mean absolute error on a uniform $k$-set $U$,

~~~math
             k\ln2-\ln N(U),\qquad
             \mathsf H(X_U),\qquad
             \ln|Y_U|.                                                \tag{2}
~~~

Entropy is conditional on the index set, in nats. The log support assertion also holds with value $m\ln2+o(m)$ for the sum of any fixed positive number of uniform $m$-sets, with **any dependence** among those sets. In particular the sets can coincide. At every $t>0$,

~~~math
 \limsup A(e^{-t/m})\le 2\ln2\,(e^{-t}-e^{-2t}),
       \qquad \limsup\sup_{0\lt z<1}A(z)\le\tfrac12\ln2.                  \tag{3}
~~~

Equality asymptotically in the last bound forces the full coefficient profile of the [Tauberian theorem](abel-averaging-and-recovery-for-differences-in-one-class.md#the-tauberian-direction).

There is also a quantitative estimate for the original **full** support. Write

~~~math
 \varepsilon_0=\min\left(1,\frac{1+2m\ln2-f_{2m}}m\right),\qquad
                 \delta=\varepsilon_0^{1/4}\ln(3/\varepsilon_0).
~~~

With an absolute constant, for sufficiently small $`\varepsilon_0`$ and $3m\le n$,

~~~math
         \ln|Y_{[n]}|\le m\ln2+O\big(n\sqrt\delta\,\ln(3/\delta)\big).
                                                                         \tag{4}
~~~

In particular if $`n\sqrt\delta\,\ln(3/\delta)=o(m)`$, then $`\ln|Y_{[n]}|\sim m\ln2`$ by (2) and (4). We first align two disjoint samples. Repeated replacements then concentrate almost all excess bits at a small number of sites. A translation coupling passes the resulting entropy bound to the full count of distinct readings, including those attained only by atypical words.

## Aligning two disjoint samples

For a uniform $2m$-set $V$ write $`\Delta(V)=2m\ln2-\ln B_*(V)`$. For a given $V$ choose a maximizing class $\mathcal F$. Give $W$ probability proportional to the summand in that class. Relative to independent fair bits on $V$, its relative entropy plus the expectation of $\ln N(W)+\ln N(V\setminus W)$ is exactly $\Delta(V)$. We may symmetrize this law by an independent decision whether to complement $W$. The sum of the two costs can only decrease.

A law on $r$ bits of entropy at least $r\ln2-D$ can be coupled to fair independent bits with mean Hamming distance at most $\sqrt{rD/2}$. Indeed couple each conditional bit optimally to a new fair bit and use Pinsker, the chain rule and Cauchy–Schwarz. Couple $W$ to fair bits in this manner and adjust the latter uniformly to a set $U$ of exactly $m$ sites by adding or deleting bits. Then $U$ is uniform given $V$, and

~~~math
      \mathbb E|U\mathbin{\triangle} W|\ll
                \mathbb E\sqrt{m\Delta(V)}+\sqrt m\ll m\sqrt{\varepsilon_0} .
~~~

Adding or deleting a site changes $\ln N$ by at most $\ln2$. Hence $`\mathbb E\ln N(U)\ll m\sqrt{\varepsilon_0}`$. This proves the lower bounds in (2) at $k=m$.

We claim more. For a uniform ordered pair of disjoint $m$-sets $U,U'$ there are couplings of their fair sums, given the sets, such that

~~~math
       \mathbb E_{U,U'}\mathsf H(X_U+X_{U'})
                            \ll m\sqrt{\varepsilon_0}\,\ln(3/\varepsilon_0).                    \tag{5}
~~~

Here only the marginals have to be fair, and the coupling in (5) is used for comparisons. Indeed take $U'=V\setminus U$. Draw a uniform word in $\mathcal F$ independently of $W$ given $V$. Its two restrictions to $W$ and $V\setminus W$ have, given $V,W$, entropies at least $`\ln|\mathcal F|-\ln N(V\setminus W)`$ and $`\ln|\mathcal F|-\ln N(W)`$ respectively, by counting completions. Their total deficiency from the fair entropies has expectation at most $2\mathbb E\Delta(V)$, since $`|\mathcal F|^2\ge B_*(V)`$. Couple each restriction to fair bits by the preceding bound, still given $V,W$. We can do this also given $U$ since the original word was independent of the set choices. On moving the split to $U,U'$ keep the matched fair bits on the unchanged sites and use fresh fair bits on moved sites. The two sides are separately fair given $U,U'$.

Their total differs from the fixed reading of $\mathcal F$ by a sum on $V$ with coefficients in $`\{-1,0,1\}`$ and expected number of nonzero coefficients $`O(m\sqrt{\varepsilon_0})`$. The conditional entropy of that vector, averaged over the sets, is $`O(m\sqrt{\varepsilon_0}\ln(3/\varepsilon_0))`$ by summing coordinate entropies and using concavity. This proves (5).

For a sum with any independent noise, replacing one fair $m$-set by another changes the entropy by at most the entropy of their coupled sum. Indeed negate the old sum, which only translates its distribution by symmetry of the bits, then add the coupled sum to recover the new one. The reverse comparison is identical. For any jointly permutation-invariant pair of uniform $m$-sets, we can therefore replace one by the other at the mean cost of twice (5), by going through an additional uniform $m$-set disjoint from both. The mean is over the masks. The law of the independent noise can depend on all of them, since the comparison is conditional.

## Concentrating the additional bits

Write $`h_j=\mathbb E_{|U|=j}\mathsf H(X_U)`$. For every fixed integer $r\ge2$ we have

~~~math
                         h_{rm}\le m\ln2+O_r(m\delta)                  \tag{6}
~~~

when $rm\le n$ and $3m\le n$. Take $`t=\lceil \varepsilon_0^{-1/4}\rceil`$, $l=\lfloor m/t\rfloor$. In a uniform $rm$-set reserve $l$ sites as a set $T$. At each step replace a uniformly chosen group of $m$ unreserved sites by a fresh $m$-set containing $T$ and otherwise disjoint from all retained sites. Keep the new copy of $T$ in reserve too. All choices are invariant under permutations, and every occurrence of every site in a sum still has its own independent fair bit. In particular (5) applies to the comparison at each step through the disjoint intermediate set, whatever the other summands.

Do $(r-1)t$ steps. Before the last one there are $rm-(r-1)tl\ge m$ unreserved sites, and throughout the construction one may use sites just removed. At the end there are at most $`m+O_r(t)`$ unreserved sites and $1+(r-1)t$ copies of $T$. The final entropy is at most

~~~math
                   (m+O_r(t))\ln2+l\ln(2+(r-1)t).
~~~

Add the total replacement cost $`O_r(tm\sqrt{\varepsilon_0}\ln(3/\varepsilon_0))`$. Since $`\varepsilon_0\ge1/m`$ for small $`\varepsilon_0`$, this proves (6).

The same estimate up to $o(m)$ applies to the entropy of the sum from $r$ uniform $m$-sets with arbitrary dependence. To see this, independently choose an ordered disjoint uniform list of $r$ new $m$-sets, then replace the old sets one at a time by these new sets. Each old and new pair is jointly permutation-invariant, which is all that is needed in the comparison. In particular the two sets may originally have been identical.

## From entropy to support by moving along a translation orbit

For a probability measure $\mu$ on a finite abelian group, and a fixed step $y$, let $t$ be its total variation distance from its translate by $y$. We can couple $Z\sim\mu$ to $Z'\sim\mu(\cdot-y)$ with

~~~math
          Z'=Z+Jy,\qquad \Pr(J\ne0)=t,\qquad
                       J\ge0,\quad \mathbb E J\le1 .                  \tag{7}
~~~

Indeed decompose $\mu$ along each translation cycle into its superlevel sets with Lebesgue weight in the level. On a proper interval of $b$ consecutive occupied points, transport mass to its one-step translate by leaving the overlap fixed and moving just the initial point $b$ steps. A full cycle stays fixed. At each level the mass moved is the number of proper intervals, which integrates to the total positive variation along the cycles, namely $t$. The total length transported is bounded by the integral of the number of occupied points, namely one.

Let $`Z_0`$ be any independent noise, and add $r$ independent fair bits along a list of $r$ steps, in order. Write $`Z_i`$ for the partial noisy sum after $i$ bits. Use $`t_i`$ for (7) with the law of $`Z_{i-1}`$ and the next step $`y_i`$. Then

~~~math
 \sum_i t_i^2\le2(\mathsf H(Z_r)-\mathsf H(Z_0)),\qquad
 \ln|Y|\le\mathsf H(Z_r)+O\left(\sum_i t_i\ln(3/t_i)\right),          \tag{8}
~~~

where $Y$ is the entire support without the noise and zero terms are read as zero. The first inequality is Pinsker applied to each of the two laws and their equally weighted mixture.

For the second choose a word of possibly dependent bits whose sum is uniform on $Y$, independently of the noise. Replace these bits successively by fresh fair bits, comparing entropies of the total noisy reading. At step $i$ the noise from the earlier fair bits and $`Z_0`$ has law $`Z_{i-1}`$ and is independent of all remaining original bits. By (7) one can couple the noisy sum with the current original bit to the sum omitting it, at difference $`b_i J y_i`$ where $`b_i`$ is that bit. Indeed conditional on the remaining word use the coupling when the current bit is one and the identity otherwise. The sum omitting the bit has the correct law in either case. The integer $`b_iJ`$ is nonzero with probability at most $`t_i`$ and has mean at most one. Its entropy is $`O(t_i\ln(3/t_i))`$ by the geometric entropy bound conditional on positivity. Adding the independent fair bit to the sum omitting the bit cannot decrease entropy. Thus the drop in this replacement costs at most the displayed amount, even with arbitrary dependence on later bits. The initial entropy was at least $`\ln|Y|`$. This proves (8).

For the support of any bounded number of uniform $m$-sets take as noise an independent fair sum on one additional uniform $m$-set. By (5)–(6) and the bound on $\mathbb E\ln N(U)$, the mean initial entropy is at least $`m\ln2-O(m\sqrt{\varepsilon_0})`$, and the mean final entropy is at most $`m\ln2+O_r(m\delta)`$. Thus (8), Cauchy–Schwarz and concavity give a mean log support at most

~~~math
                       m\ln2+O_r(m\sqrt\delta\,\ln(3/\delta)).
~~~

The matching lower bound follows from a single $m$-set. For a uniform $k$-set with $m\le k=O(m)$ use containment in a bounded number of disjoint uniform $m$-sets. The negative log peak cannot decrease on adding sites. For $k\le m$ use the earlier bound for $\mathbb E\ln N$ by inclusion in a uniform $m$-set. This proves (2) including mean absolute errors.

For (4) the increments of $`h_j`$ are nonincreasing. Indeed the entropy gained by adding one independent bit decreases on adding independent noise, by data processing, and we may average in a uniform order. Thus $`h_n\le m\ln2+O(n\delta)`$ by (6) and the lower bound on $`h_m`$. Take a uniform $m$-set as the initial noise mask in (8) and add the whole list. The mean final entropy is at most $`h_n+O(m\delta)`$, since the cost of duplicating that mask is at most its cost when starting from just the mask, by data processing and the overlapping version of (6). This proves (4).

## The Abel upper bound

At every $U$ one has

~~~math
  \ln B_*(U)\le
      2\min\{\ln N(U),\ln|Y_U|\}.
~~~

Indeed one can count pairs for the first bound and use $`N(W)N(U\setminus W)\ge2^{|U|}/|Y_U|^2`$ for the second. Also $`B_*(U)\ge1`$ by using a largest fiber, fixing its first word and using $N(W)N(U\setminus W)\le N(U)$. From (2), uniformly on bounded intervals of $k/m$,

~~~math
    f_k/m\le g(k/m)+o(1),\qquad
             g(u)=2\ln2\,\min\{(u-1)_+,1\}.                          \tag{9}
~~~

Riemann sums with the bound $`f_k\le k\ln2`$ give (3) on compact positive $t$-intervals. For $t\to\infty$ use $`f_k\le2\mathbb E\ln N(U)=o(m)`$ for $k\le m$, sharpened to $o(k)$ there by superadditivity of the expected log peak multiplicity on disjoint sets. Indeed $N(A\cup B)\ge N(A)N(B)$ for disjoint sets, so one may use $\lfloor m/k\rfloor$ disjoint groups. The remaining geometric tail tends to zero. For $t\downarrow0$ partition each uniform $k$-set into at most $1+k/(rm)$ groups of size at most $rm$ for an arbitrary fixed $r$. The product bound on supports and (2) give $`f_k\le 2(1+k/(rm))(m\ln2+o_r(m))`$. Its Abel contribution has limsup at most $2\ln2/r$. Let $r$ tend to infinity. This proves (3) uniformly over $z=e^{-t/m}$.

If the maximum tends to $(\ln2)/2$, any asymptotically maximizing $t$ tends to $\ln2$ by uniqueness in (3). The nonnegative deficits from (9), up to its uniform $o(1)$, have vanishing integral on every compact subinterval of the positive axis. Indeed the kernel there is bounded below and the upper envelope has exactly the limiting integral, with the tails uniformly negligible by $`f_k\le k\ln2`$. A deficit bounded away from zero at any converging sequence of positive scaled indices would persist over a preceding interval of positive scaled length by [the one-step inequality (3)](abel-averaging-and-recovery-for-differences-in-one-class.md#the-tauberian-direction), a contradiction. Hence $`f_k/m=g(k/m)+o(1)`$ uniformly on compact intervals, also at zero.

## Consecutive powers and a band of frequencies

Now let $`y_i=x^{i-1}`$ at an $n$-bit prime, with $x\ne0$. If $U$ is a uniform $m$-set and $`a_1,\ldots,a_r`$ are fixed nonzero integers, then under (1) for any fixed $r$ and shifts $`|h_i|=o(n)`$,

~~~math
       \ln|a_1x^{h_1}Y_U+\cdots+a_rx^{h_r}Y_U|
                            =m\ln2+o(m)                              \tag{10}
~~~

in mean absolute error. The integer coefficients here are scalar multipliers. First wrap each index shift modulo $n$. Each shifted mask is uniform, and repeated copies and signs are allowed in the support upper bound since negating the full cube translates it. Restore the true powers by changing an expected $o(m)$ sites, which costs $o(m)$ in log support. The lower bound follows from one summand.

There is also a two-sided estimate on the whole interval. Put

~~~math
   \Omega_\epsilon=\left\{a\in\mathbb F_p:
       \frac1n\sum_{i=1}^n\sin^2(\pi a y_i/p)\le\epsilon\right\}.
~~~

Then

~~~math
       \lim_{\epsilon\downarrow0}\limsup
             \left|\frac1m\ln\frac p{|\Omega_\epsilon|}-\ln2\right|=0. \tag{11}
~~~

To prove it write $`b_i(a)=\cos^2(\pi a y_i/p)`$. The collision probability on a mask $U$ is $`p^{-1}\sum_a\prod_{i\in U} b_i(a)`$ by character orthogonality. Take a uniform $rm$-set for a fixed integer $r$. Its expected collision probability is at least $\exp(-m\ln2-o(m))$ by (6) and Jensen. At $a$ outside the band the mean of the product is at most $`(1-\epsilon)^{rm}\exp(O_r(m^2/n))`$ by conditioning independent draws on distinctness. Taking $r>2/\epsilon$ gives $`|\Omega_\epsilon|/p\ge\exp(-m\ln2-o_\epsilon(m))`$.

For the reverse take a uniform $m$-set $U$. Inside the band the mean of the product is at least $(1-2\epsilon)^m$ since after fewer than $m$ draws the remaining mean is at least $1-2\epsilon$. The function $\ln N(U)$ changes by at most $\ln2$ under a single exchange, by comparison with the common subset. Revealing the ordered sample one site at a time gives a martingale with differences bounded by $\ln2$, by coupling continuations through a transposition. Hence for a sufficiently large absolute $C$ and each fixed small $\epsilon>0$,

~~~math
         \Pr(\ln N(U)>C\sqrt\epsilon\,m)\le e^{-6\epsilon m}
~~~

eventually, using (2) and Azuma. Removing that event still leaves mean product at least $\frac12(1-2\epsilon)^m$ per frequency inside the band, for small fixed $\epsilon$ and large $m$. On the retained samples the collision probability is at most $`2^{-m}\exp(C\sqrt\epsilon\,m)`$ by the peak bound. Summing over the band proves (11).

The assumption (1) is forced by the full limiting profile in the vanishing last-block regime. It is not assumed for general inputs in the proposed strict Abel bound. The results here do not establish that strict inequality.
