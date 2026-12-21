# The two readings after reduction by an ideal

Consider the [finite probability test at a multiplier and its square](the-zeros-of-a-polynomial-counting-exact-subset-sums-at-the-square.md#a-single-series-from-independent-draws). If uniform growth fails, one can also require that a reading at a much smaller prime distinguish almost all the remaining information after the original sum is known. The extra prime needs only one seventh as many bits as there are sampled positions.

## A test with an additional prime

Fix $0\lt\epsilon\lt3/70$. For $k$ sufficiently large, choose the following before sampling.

* Choose $k\le n\le k^2$, an $n$-bit prime $p$ and $x\bmod p$ of order greater than $p^{1/3}$.
* Choose a $\lfloor k/7\rfloor$-bit prime $\ell$ and $y\bmod\ell$ of order greater than $\ell^{1/3}$.

Draw $i_1,\ldots,i_k$ independently and uniformly from $[n]=[0,n)\cap\mathbb Z$. For a binary word $b$ let

~~~math
       X_j(b)=\sum_{a=1}^k b_a x^{j i_a}\bmod p,\qquad
       Z(b)=\sum_{a=1}^k b_a y^{i_a}\bmod\ell .
~~~

Count success if the following three conditions hold.

~~~math
 \begin{aligned}
     |\mathop{\mathrm{im}}X_2|&=2^k,
     \\ |\mathop{\mathrm{im}}X_1|&\le 2^{(6/7+\epsilon)k},
     \\ \max_{u,v}\#\{b:X_1(b)=u,\ Z(b)=v\}&\le 2^{\epsilon k}.
 \end{aligned}                                                        \tag{1}
~~~

Let $c_k'$ be the maximum success probability, zero for an empty list of inputs. All parts of this test use finite prime fields. Uniform growth means an absolute positive exponential rate for the ordinary binary support at every sufficiently large prime and every multiplier of order at least the bit length.

**Corollary.** Under uniform growth, $\limsup_k (c_k')^{1/k}\lt1$. If uniform growth fails, $(c_k')^{1/k}\to1$.

Indeed $6/7+\epsilon\lt9/10$, so the first direction follows from the original test. The third line of (1) implies $`|\mathop{\mathrm{im}}X_1|\ge2^{(6/7-\epsilon)k}`$ by counting the possible pairs. We prove the converse below by choosing $x$ and $y$ as reductions of one unit and its square. Thus the smaller field can retain the missing fraction of the bits. A fixed exponential saving on any infinite subsequence for (1) would suffice for uniform growth. This saving is still open.

## The largest fiber after reduction

Let $\theta$ be a nontorsion algebraic unit of degree $d$ with $\beta=\theta^2$ also of degree $d$. Set

~~~math
     H=\ln M(\theta),\qquad M=nH,\qquad O=\mathbb Z[\beta],
        \qquad H\to0,\qquad d\ln(6n)=o(M),
~~~

where $M(\theta)$ denotes Mahler measure. In particular $\ln M(\beta)=2H$. Fix an integer $r\ge1$. For each input take an ideal $\mathfrak a$ of $O$ with

~~~math
        T=\ln[O:\mathfrak a]=(2/r+o(1))M .
~~~

It is fixed before sampling. Let $A$ be a uniform $k$-subset of $[n]$, with $k/M$ tending to a positive finite limit. Given $A$, use independent fair bits $b_i$ and let

~~~math
      X=\sum_{i\in A} b_i\theta^i,\qquad
      Y=\sum_{i\in A} b_i\beta^i,\qquad
      p_\ast(A)=\max_{u,v}\Pr(X=u,\ Y\bmod\mathfrak a=v\mid A).
~~~

**Theorem.** For each fixed $\eta>0$, except on a set of masks of probability at most $\exp(-\Omega_\eta(M))$,

~~~math
    \boxed{\displaystyle
       \left|-\ln p_\ast(A)-\min\{k\ln2,M+T\}\right|\le\eta M .}           \tag{2}
~~~

The estimates are for each prescribed ideal. They do not require simultaneous success over every ideal of the given index. The easy upper bound on $-\ln p_\ast$ follows from the $2^k$ words and from the embedding bound $`|\mathop{\mathrm{supp}} X|\le e^M(6n)^d`$ times $e^T$. For the embedding bound, in each real coordinate or conjugate pair the absolute value is at most $n\max(1,|z|)^n$ at the image $z$ of $\theta$. Distinct algebraic integers differ by at least one in some coordinate by the nonzero integral norm. Count cells of diameter less than one.

## Independent probes for the exact pair

We verify the extension needed from the [largest fiber argument (3)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes). Use either the single reading $\xi=\theta$, with $h=H$, or the **exact** pair $\xi=(\theta,\beta)$ with $h=3H$. Operations in the pair are componentwise. For a fixed finite set of integer vectors of a fixed dimension $b$, prescribe any subset $\mathcal D_i$ of those vectors at each of a finite set of integer sites. Write $d_i$ for its rational rank. Independently for each such vector $v$ at $i$, offer a Poisson number of copies of $v\xi^i$ of mean $\delta h/p_0$. Reveal the counts $F$, and include each copy independently with probability $p_0$.

For either reading, given $\epsilon_0>0$, on a further subsequence of every subsequence there is a fixed $L_0$ such that for every sufficiently small fixed $\delta>0$, with $p_0=\exp(-L_0/\delta)$, the sum $S$ satisfies

~~~math
       \mathsf H(S\mid F)\ge h\sum_{i\in I}d_i-\epsilon_0 h |I|
                                  -o(h|I|) .                           \tag{3}
~~~

Here $I$ is the site set, and all entropies are in nats. It suffices to use (3) with $|I|\asymp n$. A larger fixed $L_0$ is allowed by applying the bound at a smaller $\delta$ with the same $p_0$, then independently adding the extra Poisson copies. Revealing the split leaves the conditional law of the sum unchanged.

For the single reading this is the cited estimate. For the pair, the additive group is the order $\mathbb Z[\xi]$ in the product of the two fields. If $P,P_2$ are the minimal polynomials of $\theta,\beta$, the kernel of polynomial evaluation is $(PP_2)$. Indeed the polynomials have unequal log measures, are coprime over the rationals and are monic. Thus $PP_2$ is squarefree, its constant term is a unit, and multiplication by $\xi$ is an automorphism of this order. The contracting roots form a conjugation-invariant set of **distinct** nonzero points of total log mass $h=3H$.

Here are details on applying the [sparse entropy proof with revealed flags](../2026-12-20/sparse-entropy-after-revealing-the-available-positions.md#independent-steps-with-known-flags) in this order.

1. Use the union of the contracting roots in the [selection argument (2)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#selecting-the-two-sets-of-roots), with $h$ for the total mass. The [fourth moment extraction](../2026-12-19/a-grid-piece-from-a-large-fourth-moment.md#statement) applies to any such set. For this entropy application all outer signs of the auxiliary steps are fixed positive. We need the operator and coefficient bounds on the polynomials, with no character-mean requirement.
2. In the [separation of the grid parts](../2026-12-19/separating-finitely-many-grids-with-integer-polynomials.md#increasing-the-set-of-memberships) take the choice bound $U=1$ and its common multiple $D=1$ at every stage, and all the integers $u_{Mjl}=1$ in the filters. The spectral tests, moves increasing membership and cross-operator bounds there are valid for all choices from $1$ through $U$. In [choosing differences for the remaining roots](../2026-12-19/avoiding-resonances-on-the-remaining-conjugates.md#choosing-the-differences) every difference from $1$ through $\lfloor h^{-a_\ast/4}\rfloor$ is available. Use the exceptional arc bound and the averaging estimate (6) there with availability fraction one. These two simplifications omit only the steps establishing positive character means. All projections, spectral measures and operator estimates use just the selected roots. The numbers of factors in the filters remain bounded along the extracted subsequence.
3. Use the [covariance schedule and information lower bounds](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#a-deterministic-schedule-for-random-steps) and the [flagged coin calculation](../2026-12-20/sparse-entropy-after-revealing-the-available-positions.md#information-of-the-flagged-coins). Every evaluation on a selected grid and every projection of the remaining coefficients is determined by the exact pair. Indeed two polynomials giving the same pair differ by a multiple of $PP_2$, hence have identical evaluations at all selected roots. Subtraction of earlier steps and division by $\xi^i$ are valid in the order. Thus both information sums use **one** observation of the pair. This gives the auxiliary sum (2) of the flagged proof with $h$ in place of $H$. In particular the bound on the number of signed powers per label is fixed before the sparsity parameter there is chosen.
4. The [charging and translation steps](../2026-12-20/sparse-entropy-after-revealing-the-available-positions.md#charging-the-gains-to-the-list-of-available-positions) use independence, the shift automorphism and the entropy upper bound $wh+o_w(w)$ at width $w$ for fixed $\xi$. The latter follows by summing the [embedding budgets (3)](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) for the two coordinates. These steps first take $w\to\infty$ at fixed $\xi$, then give the scalar probe bound uniformly on arbitrary site sets by translation and submodularity. There is no lower requirement on $n$ from this auxiliary width limit. Passing to integer directions as in the cited proof of (3) uses only the additive group and injectivity of multiplication by a fixed nonzero integer. This holds in the order.

This proves (3). In particular the common denominator used to clear rational row operations in the direction argument is used **before** any ideal reduction.

## Using the ideal on one interval

Now use probes with step

~~~math
       v\left(\theta^i,\ \beta^i\bmod\mathfrak a\right),
            \qquad \sigma=(1+2/r)H,
~~~

and offer mean $\delta\sigma/p_0$ on $[n]$. Choose the same $p_0$ for the two applications of (3) by using $\delta_h=\delta\sigma/h$ and taking a common sufficiently large exponent constant. This is possible by consecutive subsequence extractions and the enlargement observation after (3). For the sum $S'$ of the reduced probes we claim that for arbitrary fixed tolerance $\epsilon_1>0$,

~~~math
       \mathsf H(S'\mid F)\ge \sigma\sum_i d_i-\epsilon_1 M-o(M).       \tag{4}
~~~

Partition $[n]$ into $r$ consecutive intervals of lengths differing by at most one. Trim each to the same length

~~~math
   w=\min\left\{\left\lfloor n/r\right\rfloor,
          \left\lfloor\frac{T-4d\ln n}{2H}\right\rfloor\right\}
            =n/r-o(n) .
~~~

The length is eventually positive. The removed independent probes can be ignored for a lower bound conditional on the counts. Write $X_j,Y_j$ for the exact vector sums on the trimmed intervals $I_j$, and choose $j_0$ maximizing $\sum_{i\in I_j}d_i$. This choice depends only on the direction lists.

Let $N$ be the total number of offers. At fixed probe parameters $\mathbb E N=O(n)$, $\mathbb E N^2=O(n^2)$. Given $F$, the total $X'=\sum X_j$ determines the list of $X_j$ up to entropy $o(M)$ in the mean. To see this, split at any one boundary $a$. Divide the right-hand sum by $\theta^a$. For any two possibilities consistent with $X'$, the difference of each scaled coordinate is an algebraic integer. At a conjugate of modulus at most one the right-hand sum gives a bound $C N$ on the modulus of the difference. At a larger conjugate use the difference of the left-hand sums divided by $\theta^a$ instead, with the same bound. The integral norm and packing therefore give at most $(C'(1+N))^{bd}$ choices. Use all $r-1$ boundaries and Jensen's inequality to obtain $O_{b,r}(d\ln n)=o(M)$ conditional entropy.

With the list known, additionally revealing all the coins outside $I_{j_0}$ can only lower the conditional entropy of the reduced second sum. Independence across intervals therefore gives

~~~math
 \begin{aligned}
    \mathsf H(S'\mid F)
       &\ge \sum_{j=1}^r \mathsf H(X_j\mid F)
           +\mathsf H(Y_{j_0}\bmod\mathfrak a\mid X_{j_0},F)-o(M).
 \end{aligned}                                                        \tag{5}
~~~

For $N\le n^2$, reduction is injective on the possible $Y_{j_0}$ at fixed $F$. Shift that interval to zero by a power of the unit $\beta$, preserving the ideal. A nonzero coordinate difference $u$ has

~~~math
       \ln|N_{\mathbb Q(\beta)/\mathbb Q}(u)|
            \le 2Hw+d\ln(C n^2)\lt T
~~~

for all large $n$. But $u\in\mathfrak a$ would imply $uO\subseteq\mathfrak a$ and the index of $uO$ is the absolute norm. This proof works for a nonmaximal order. On $N>n^2$ the entropy loss is at most $N\ln2$ for that list of counts, of mean contribution $O(1)=o(M)$ by the second moment.

Thus we use the exact pair term in (5) at $j_0$ and just the single reading elsewhere. Applying (3) with sufficiently small error gives, apart from $\epsilon_1 M+o(M)$,

~~~math
       H\sum_{j=1}^r\sum_{i\in I_j}d_i+
                  2H\sum_{i\in I_{j_0}}d_i
                  \ \ge\ (1+2/r)H\sum_{i\in[n]}d_i-o(M).
~~~

Indeed the omitted rank sum is $o(n)$ since the vector dimension is fixed. This proves (4).

## Passing to a random mask

Apply the [many words in one fiber argument](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber) to the steps $(\theta^i,\beta^i\bmod\mathfrak a)$ with binary digits. We give the details of how (4) enters. For the largest fiber size $D(A)=2^k p_\ast(A)$, weight masks by $D(A)^s$ at a fixed $s>0$ and take an integer $b'>\max(1,s)$ independent uniform words in a maximizing fiber given the mask. Order the positions uniformly. The $b'-1$ differences from the first word sum to zero in the product group. The ordered-letter entropy identity (5) of that argument, the exchangeable prefix and block comparison (6), and the independent probe comparison for marked letters all hold in any abelian group. At the independent probe step the set of directions is a subset of a fixed finite list of integer vectors. Equation (4) gives exactly the lower estimate (7) there with $n\sigma$ for the scale. No multiplication by an integer needs to be injective on the ideal quotient.

The [rank count and threshold argument](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#counting-letters-of-a-given-rank) now yields

~~~math
       \ln\mathbb E D(A)^s\le
         \max_{0\le z\le1}
          \{k\ln(1+(2^s-1)z)-s n\sigma z\}+o(M).
~~~

As there, the probe statement on a further subsequence of any subsequence suffices, by starting on a violating subsequence. Uniformly in $z$ the first term is $ksz\ln2+O(ks^2)$ for small $s$. Thus the log moment is at most $s(k\ln2-n\sigma)_++O(ks^2)+o(M)$. Take a sufficiently small fixed $s$ for the desired tolerance and apply Markov's inequality. Since $n\sigma=M+T+o(M)$, this proves (2).

## Conditional residues and products of signed sums

Suppose $k\ln2\ge M+T-o(M)$. The theorem implies that, for typical masks, the conditional distribution of $Y\bmod\mathfrak a$ given the first reading has largest mass at most $\exp(-T+o(M))$ for typical values of $X$. More precisely, at a fixed tolerance $\eta>0$ use (2) with error $\eta M$. Values $u$ with $\Pr(X=u\mid A)\lt e^{-M-\eta M}$ have total probability at most $e^{-\eta M+o(M)}$ by the support bound. At every other $u$,

~~~math
       \max_v\Pr(Y\bmod\mathfrak a=v\mid A,X=u)
                    \le e^{-T+2\eta M+o(M)}.                          \tag{6}
~~~

For each tolerance the exceptional mask probability remains exponentially small after conditioning on **any** family of masks of probability $\exp(-o(M))$. In particular this applies to the successful masks constructed below.

Consider $\mathfrak a=2^t O$ with $td\ln2=T$. Estimate (6) gives the same bound with $T$ replaced by $sd\ln2$ for every $0\le s\le t$ by counting lifts. There is also a product statement. Take a fixed number $b$ of independent binary words on the same mask and condition separately on typical first readings as in (6). Let $Y_1,\ldots,Y_b$ be their second sums. For any fixed nonconstant integer polynomial $g$ of degree at most one in each variable,

~~~math
   \max_v\Pr\big(g(Y_1,\ldots,Y_b)=v\bmod 2^sO\mid
                    A,\text{ first readings}\big)
       \le \exp(-sd\ln2+2b\eta M+o(M))\qquad(0\le s\le t).           \tag{7}
~~~

This includes products of differences formed from separate pairs of words. The bound is on the exponential scale. It allows exact congruences on a bounded number of binary digits, such as $Y\equiv X^2\bmod 2\mathbb Z[\theta]$.

To prove (7), let $O_K$ be the maximal order of $K=\mathbb Q(\beta)$. The index $[O_K:O]$ is at most the square root of the absolute polynomial discriminant of $\beta$. By Hadamard on its Vandermonde matrix the log of this square root is at most $(d/2)\ln d+2(d-1)H=o(M)$. The map $O/2^sO\to O_K/2^s O_K$ has kernel of size at most $[O_K:O]$, by dividing representatives in the kernel by $2^s$ and reducing modulo $O$. Thus moving the inputs to the maximal order costs only $\exp(o(M))$ in the point-mass estimate. Equality in the original output quotient implies equality in the larger order's quotient. By independence, it remains to bound the output masses for uniform inputs in $O_K/2^s O_K$.

Choose a nonconstant monomial of $g$ maximal under inclusion of its variable set, with coefficient $a\ne0$. At a prime ideal above $2$ let the residue field size be $Q$, the ramification index $e$ and the normalized valuation $v_\pi$. In the local quotient of length $l=se$, the probability of any one value at uniform independent inputs is at most

~~~math
                         Q^{-l+v_\pi(a)}(l+1)^{b-1}.                 \tag{8}
~~~

For $b=1$ this is the linear congruence bound. For a variable in the chosen monomial condition on all other inputs. The slope $c$ is a polynomial in those inputs, and the conditional probability is at most $Q^{-l} Q^{\min(l,v_\pi(c))}$. If the chosen monomial was linear then $c=a$ by maximality. Otherwise apply the induction hypothesis at each length $j\le l$ to the slope, with the same maximal coefficient. Using
$Q^{\min(l,v_\pi(c))}\le1+\sum_{j=1}^l Q^j \mathbf1_{v_\pi(c)\ge j}$
gives (8), since $1+\sum_{j=1}^l (j+1)^{b-2}\le(l+1)^{b-1}$.

The Chinese remainder theorem multiplies these local bounds. The factors $Q^{v_\pi(a)}$ cost $2^{d v_2(a)}$, and the other losses cost at most $(1+td)^{bd}=\exp(o(M))$ since $d\ln n=o(M)$. This proves (7) after comparison with the input point-mass bounds. Thus even after the first readings are revealed, these signed products attain the largest possible negative log peak up to the stated errors.

## Returning to the finite test

Suppose uniform growth fails. Use the [construction of units retaining their degree under all powers](when-one-power-becomes-hard-to-detect-in-random-order.md#prescribing-the-scale-and-excluding-all-short-relations) to take a sequence $\theta$ as above with $H\to0$. Set

~~~math
             r=12,\qquad n=\left\lceil\frac{6 k\ln2}{7H}\right\rceil .
~~~

Let the index in the sequence increase sufficiently slowly with $k$ that $k\le n\le k^2$, $d\ln(6n)=o(k)$ and the [large-order reductions](the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#reduction-preserving-the-entire-pair-sumset) exist for $\theta$ at $n$ bits and $\beta$ at $\lfloor k/7\rfloor$ bits. This is possible for every sufficiently large $k$ since each fixed unit admits such reductions at every sufficiently large bit length. Choose $p,x$ and $\ell,y$ independently at the two lengths using those units. The kernel $\mathfrak a$ of $O\to\mathbb F_\ell$ sending $\beta$ to $y$ has index $\ell$. We have

~~~math
       M=(6/7)k\ln2+o(k),\qquad
       T=(1/7)k\ln2+o(k)=(2/r+o(1))M .
~~~

All binary equalities at the first two readings modulo $p$ lift to $\theta,\beta$, since the log absolute norm of a nonzero binary difference is at most $d\ln(2n)+2nH\lt\ln p$ eventually. Consequently the embedding count ensures the second line of (1) on every mask. For a uniform $k$-set the third line holds except on a set of probability $\exp(-\Omega_\epsilon(k))$ by (2). In the third line we deliberately keep the second component reduced modulo $\mathfrak a$.

For the first line use the [deletion estimate (4)](distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#enlarge-before-counting-relations) at $\beta$. There is slack because

~~~math
                \frac{2M}{k\ln3}\longrightarrow
                       \frac{12\ln2}{7\ln3}>1.03 .
~~~

As in the [removal of deletions](the-zeros-of-a-polynomial-counting-exact-subset-sums-at-the-square.md#removing-deletions-at-subexponential-cost), a uniform set of size $\lfloor1.03k\rfloor$ has with probability tending to one a deletion of $o(k)$ positions leaving all binary sums distinct at $\beta$. A uniform $k$-subset avoids the deletion with probability $\exp(-o(k))$, by the ratio of binomial coefficients. It is unconditionally a uniform $k$-set. Hence the first line holds with probability at least $\exp(-o(k))$, and subtracting the exceptional probability for the third line preserves this lower bound. Finally the independent draws have no repeats with probability at least $(1-k/n)^k=\exp(-o(k))$. Given no repeats they give a uniform set. This proves the corollary.

On the same inputs one may additionally take $t$ nearest to $k/(7d)$ and apply (2) to $2^tO$. A union bound over these two prescribed ideals still permits the conditioning on success. In fact on typical successful masks the **joint** largest mass at every precision $s\ge0$ satisfies

~~~math
     -\ln\max_{u,v}\Pr(X=u,\ Y=v\bmod 2^s O\mid A)
                   =\min(k\ln2, M+sd\ln2)+o(k)
~~~

simultaneously. Below $t$, count at most $2^{(t-s)d}$ lifts of a residue, and above $t$ use monotonicity. The opposite bound is by the word and support counts. As in (6), typicality here means that for each fixed positive tolerance times $k$, the exceptional probability given success tends to zero.

The dyadic estimate (7) concerns the lifted sums at $\beta$ and makes no identification between a residue modulo $p$ and a residue modulo $2^t$.
